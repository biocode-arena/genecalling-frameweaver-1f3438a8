// Divisive clustering of contigs with strand-symmetric third-order Markov models.
#include "cluster.h"

#include "genome.h"

namespace fw {
namespace {

constexpr int kMers = 256;
using Profile = std::array<float, kMers>;   // strand-averaged 4-mer counts of one contig
using Model = std::array<double, kMers>;    // log p(last base | first three)

int reverse_mer(int m) {
    int r = 0;
    for (int j = 0; j < 4; j++, m >>= 2) r = r * 4 + (3 - (m & 3));
    return r;
}

Model estimate(const std::vector<Profile>& p, const std::vector<int>& members, const std::vector<double>& w) {
    std::array<double, kMers> n;
    n.fill(0.5);
    for (size_t i = 0; i < members.size(); i++)
        if (w[i] > 0)
            for (int m = 0; m < kMers; m++) n[m] += w[i] * p[members[i]][m];
    Model lp;
    for (int c = 0; c < kMers; c += 4) {
        const double s = n[c] + n[c + 1] + n[c + 2] + n[c + 3];
        for (int b = 0; b < 4; b++) lp[c + b] = std::log(n[c + b] / s);
    }
    return lp;
}

double likelihood(const Profile& p, const Model& m) {
    double v = 0;
    for (int i = 0; i < kMers; i++) v += p[i] * m[i];
    return v;
}

}  // namespace

std::vector<int> group_contigs(const Genome& g, int threads, int verbose, int& groups) {
    const int n = (int)g.contigs.size();
    std::vector<int> label(n, 0);
    groups = 1;
    if (n < 4 || g.bases < 2 * tune.min_group) return label;

    std::vector<Profile> prof(n);
    std::vector<double> size(n, 0.0), gc(n, 0.0);
    std::vector<int> first(n + 1, 0);
    for (const Segment& s : g.segs) first[s.contig + 1]++;
    for (int i = 0; i < n; i++) first[i + 1] += first[i];
    parallel_for(threads, n, [&](int64_t c, int) {
        std::array<int, kMers> k{};
        for (int s = first[c]; s < first[c + 1]; s++) {
            const Segment& sg = g.segs[s];
            for (int i = 3; i < sg.len; i++) k[sg.k8[0][i] & 255]++;
            size[c] += sg.len;
            gc[c] += sg.gc[sg.len];
        }
        for (int m = 0; m < kMers; m++) prof[c][m] = 0.5f * (k[m] + k[reverse_mer(m)]);
        gc[c] /= std::max(1.0, size[c]);
    });

    std::vector<std::vector<int>> todo{{}};
    for (int c = 0; c < n; c++) todo[0].push_back(c);
    std::vector<std::vector<int>> done;
    while (!todo.empty()) {
        std::vector<int> mem = std::move(todo.back());
        todo.pop_back();
        const int m = (int)mem.size();
        double bases = 0;
        for (int c : mem) bases += size[c];
        if (m < 4 || bases < 2 * tune.min_group) {
            done.push_back(std::move(mem));
            continue;
        }
        const Model one = estimate(prof, mem, std::vector<double>(m, 1.0));
        double base = 0;
        for (int c : mem) base += likelihood(prof[c], one);
        // start from two different partitions: by G+C, and by the longest contig versus the rest
        double best = -1e300;
        std::vector<char> best_side;
        for (int init = 0; init < 3; init++) {
            std::vector<char> side(m, 0);
            std::vector<double> key(m);
            const int longest = (int)(std::max_element(mem.begin(), mem.end(), [&](int a, int b) { return size[a] < size[b]; }) - mem.begin());
            const Model seed = estimate(prof, {mem[longest]}, {1.0});
            for (int i = 0; i < m; i++) {
                const int c = mem[i];
                const double per = 1 / std::max(1.0, size[c]);
                key[i] = init == 0 ? gc[c] : init == 1 ? (likelihood(prof[c], seed) - likelihood(prof[c], one)) * per
                                                       : (prof[c][0] + prof[c][255] + prof[c][51] + prof[c][204]) * per;
            }
            std::vector<int> ord(m);
            for (int i = 0; i < m; i++) ord[i] = i;
            std::sort(ord.begin(), ord.end(), [&](int a, int b) { return key[a] != key[b] ? key[a] < key[b] : a < b; });
            double acc = 0;
            for (int i : ord) {
                side[i] = acc > bases / 2;
                acc += size[mem[i]];
            }
            double total = 0;
            for (int it = 0; it < 30; it++) {
                std::vector<double> w0(m), w1(m);
                for (int i = 0; i < m; i++) w0[i] = !side[i], w1[i] = side[i];
                const Model a = estimate(prof, mem, w0), b = estimate(prof, mem, w1);
                std::vector<double> la(m), lb(m);
                parallel_for(m > 2000 ? threads : 1, m, [&](int64_t i, int) {
                    la[i] = likelihood(prof[mem[i]], a);
                    lb[i] = likelihood(prof[mem[i]], b);
                });
                bool moved = false;
                total = 0;
                for (int i = 0; i < m; i++) {
                    const char s = lb[i] > la[i];
                    moved |= s != side[i];
                    side[i] = s;
                    total += std::max(la[i], lb[i]);
                }
                if (!moved) break;
            }
            if (total > best) best = total, best_side = side;
        }
        double part[2] = {0, 0};
        std::vector<int> kid[2];
        for (int i = 0; i < m; i++) {
            kid[(int)best_side[i]].push_back(mem[i]);
            part[(int)best_side[i]] += size[mem[i]];
        }
        const double gain = (best - base) / bases;
        const bool ok = gain > tune.split_gain && std::min(part[0], part[1]) >= tune.min_group;
        if (verbose)
            std::fprintf(stderr, "split of %d contigs (%.0f kb): %.0f + %.0f kb, gain %.5f per base%s\n", m, bases / 1e3, part[0] / 1e3,
                         part[1] / 1e3, gain, ok ? ", accepted" : "");
        if (!ok) {
            done.push_back(std::move(mem));
        } else {
            todo.push_back(std::move(kid[0]));
            todo.push_back(std::move(kid[1]));
        }
    }
    groups = (int)done.size();
    for (int k = 0; k < groups; k++)
        for (int c : done[k]) label[c] = k;
    return label;
}

Genome subset(const Genome& g, const std::vector<int>& label, int which, int threads) {
    Genome out;
    out.contigs = g.contigs;
    for (const Segment& s : g.segs)
        if (label[s.contig] == which) {
            Segment p;
            p.contig = s.contig;
            p.offset = s.offset;
            p.len = s.len;
            p.s[0] = s.s[0];
            out.segs.push_back(std::move(p));
        }
    finish_genome(out, threads);
    return out;
}

}  // namespace fw
