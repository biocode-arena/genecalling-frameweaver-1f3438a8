// Self-training gene finder: score ORFs, decode the lattice, re-estimate, repeat.
#include "annotator.h"

#include "cluster.h"
#include "dev_params.h"
#include "genome.h"

namespace fw {
namespace {

constexpr double kKeepOrf = -2;       // ORFs below this log-odds never enter the lattice
constexpr double kKeepStart = 12;     // starts this far below the best one are dropped
constexpr int kMaxStarts = 16;

}  // namespace

LengthLaw::LengthLaw() : full(4001), cut(4001) { set(prior::kLenMu, prior::kLenSigma); }

void LengthLaw::set(double m, double s) {
    mu = m;
    sigma = s;
    mean_log_ = mu + 0.5 * sigma * sigma;
    for (int i = 1; i <= 4000; i++) {
        const double x = (std::log((double)i) - mu) / sigma;
        full[i] = -0.5 * x * x - std::log(i * sigma * std::sqrt(2 * M_PI)) - tune.short_cost * std::min(1.0, std::max(0.0, (60 - i) / 20.0));
        cut[i] = std::log(0.5 * std::erfc(x / std::sqrt(2.0)) + 1e-12) - mean_log_;
    }
    full[0] = full[1];
    cut[0] = cut[1];
}

void LengthLaw::train(double n, double sum, double sum_sq) {
    const double n0 = tune.length_prior, mu0 = prior::kLenMu, var0 = prior::kLenSigma * prior::kLenSigma;
    const double m = (n0 * mu0 + sum) / (n0 + n);
    const double v = (n0 * (var0 + mu0 * mu0) + sum_sq) / (n0 + n) - m * m;
    set(m, std::sqrt(std::max(0.2, v)));
}

void Annotator::reset(double sharpness) {
    const auto prior = prior_codons(g_.gc(), code_, sharpness);
    codon_prior_ = prior;
    cod_ = coding_tables(nullptr, prior);
    bak_ = background_tables(nullptr, g_.comp);
    mask_.assign(g_.segs.size(), {});
    for (Orf& o : set_.orfs) o.counted = -1;
    for (Start& a : set_.starts) a.used = 0;
    ref_ = bak_;
    generic_.resize(kGrid);
    for (int i = 0; i < kGrid; i++) {
        const double gc = 0.15 + 0.025 * i;
        const auto p = prior_codons(gc, code_);
        for (int c = 0; c < 64; c++) {
            double q = 1;
            for (int b : {c >> 4, (c >> 2) & 3, c & 3}) q *= b == C || b == G ? gc / 2 : (1 - gc) / 2;
            generic_[i][c] = (float)(tune.coding_scale * std::log((p[c] + 1e-6) / q));
        }
    }
    for (auto& p : phase_comp_) p.fill(0);
    for (int c = 0; c < 64; c++) {
        phase_comp_[0][c >> 4] += prior[c];
        phase_comp_[1][(c >> 2) & 3] += prior[c];
        phase_comp_[2][c & 3] += prior[c];
    }
    bg_comp_ = g_.comp;
    site_ = SiteModel();
    site_.train({}, bg_comp_, phase_comp_);
    gaps_ = GapModel();
    length_ = LengthLaw();
    double z = 0;
    for (int k = 0; k < 3; k++) {
        stop_use_[k] = (code_.stops >> k) & 1 ? prior::kStopUse[k] : 0;
        z += stop_use_[k];
    }
    for (double& s : stop_use_) s = std::log(std::max(1e-9, s / z));
}

void Annotator::score_orfs() {
    const bool held = tune.held_out > 0;
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2; b++) {
            const auto &c = a && held ? cod_.held : cod_.all, &n = b && held ? bak_.held : bak_.all;
            llr_[a][b].resize(kMers8);
            for (int i = 0; i < kMers8; i++) llr_[a][b][i] = (float)(tune.coding_scale * (c[i] - n[i]));
        }
    const auto &full = length_.full, &part = length_.cut;
    const int64_t n = (int64_t)set_.orfs.size(), block = 512;
    parallel_for(opt_.threads, (n + block - 1) / block, [&](int64_t blk, int) {
        for (int64_t i = blk * block; i < std::min(n, (blk + 1) * block); i++) {
            Orf& o = set_.orfs[i];
            const Segment& sg = g_.segs[o.seg];
            const uint16_t* k8 = sg.k8[o.strand].data();
            const uint8_t* s = sg.s[o.strand].data();
            o.best = kNegInf;
            o.post = 0;
            const double tail = o.stop == 3 ? 0 : stop_use_[o.stop] - bak_.all[k8[o.end + 2]];
            Start* st = &set_.starts[o.first];
            double ceiling = kNegInf;
            // everything except the site context; returns the best total over all starts
            auto pass = [&](auto&& codon) {
                float cum = 0;
                double top = kNegInf;
                int pos = o.end - 3;
                for (int k = 0; k < o.count; k++) {
                    Start& a = st[k];
                    for (; pos > a.pos; pos -= 3) cum += codon(pos);
                    a.coding = cum + (a.kind == EDGE ? codon(a.pos) : 0);
                    const int codons = std::min(4000, (o.tail() - a.pos) / 3);
                    if (a.kind == EDGE)
                        a.total = (float)(a.coding + tail + (o.stop == 3 ? length_.spanning(codons) : part[codons]));
                    else
                        a.total = (float)(a.coding + tail + (o.stop == 3 ? part[codons] : full[codons]) + site_.codon(a.kind) -
                                          bak_.all[k8[a.pos + 2]] + tune.insert_bias);
                    top = std::max<double>(top, a.total);
                }
                return top;
            };
            o.model = -1;
            const uint8_t* mask = mask_[o.seg].empty() ? nullptr : mask_[o.seg].data();
            const int counted = o.counted < 0 ? o.end : o.counted;
            auto native = [&](int p) {
                const bool hidden = !mask || mask[o.strand ? sg.len - 2 - p : p + 1];
                return llr_[p >= counted][!hidden][k8[p + 2]];
            };
            ceiling = pass(native);
            if (tune.generic > -50 && generic_on_) {
                const int lo = st[o.count - 1].pos, hi = o.end;
                const int l = o.strand ? sg.len - hi : lo, r = o.strand ? sg.len - lo : hi;
                const int model = grid_index((sg.gc[r] - sg.gc[l]) / (double)std::max(1, r - l));
                const float* t = generic_[model].data();
                const double alt = pass([&](int p) { return t[k8[p + 2] & 63]; }) + tune.generic;
                if (alt > ceiling) {
                    o.model = (int8_t)model;
                    ceiling = alt;
                    for (int k = 0; k < o.count; k++) st[k].total += (float)tune.generic;
                } else {
                    pass(native);
                }
            }
            for (int k = 0; k < o.count; k++) st[k].site = st[k].post = 0;
            // the site context is the expensive part: only evaluate competitive starts
            if (ceiling < kKeepOrf - 12) continue;
            for (int k = 0; k < o.count; k++) {
                Start& a = st[k];
                if (a.total < ceiling - 20) {
                    a.total = kNegInf;
                    continue;
                }
                if (a.kind != EDGE) {
                    a.site = (float)(tune.site_scale * site_.context(s, a.pos, sg.len, a.used));
                    a.total += a.site;
                }
                o.best = std::max(o.best, a.total);
            }
            // annotated starts lean towards the outermost plausible one
            double cost = 0;
            const float limit = o.best - 15;
            for (int k = o.count - 1; k >= 0; k--) {
                Start& a = st[k];
                const bool rival = a.total > limit;
                a.total -= (float)cost;
                if (rival && a.kind != EDGE) cost = std::min(cost + tune.skip, 5 * tune.skip);
            }
            o.best = kNegInf;
            for (int k = 0; k < o.count; k++) o.best = std::max(o.best, st[k].total);
        }
    });
}

// Long segments are decoded in fixed blocks with margins on both sides; a gene keeps
// the posterior from the block that holds its 3' end. Block limits do not depend on
// the number of threads, so neither does the result.
double Annotator::decode() {
    constexpr int kBlock = 400000, kMargin = 60000;  // the margin exceeds the longest known bacterial genes
    const int ns = (int)g_.segs.size();
    std::vector<int> begin(ns + 1, 0), live;  // live: ORFs worth decoding, grouped by segment
    for (int i = 0; i < (int)set_.orfs.size(); i++) {
        const Orf& o = set_.orfs[i];
        if (o.best < kKeepOrf) continue;
        live.push_back(i);
        begin[o.seg + 1]++;
    }
    for (int i = 0; i < ns; i++) begin[i + 1] += begin[i];
    struct Block {
        int seg, from, to;  // owned 3' ends: [from, to)
        double z;
    };
    std::vector<Block> blocks;
    for (int i = 0; i < ns; i++) {
        const int n = std::max(1, g_.segs[i].len / kBlock);
        for (int k = 0; k < n; k++)
            blocks.push_back({i, (int)((int64_t)g_.segs[i].len * k / n), (int)((int64_t)g_.segs[i].len * (k + 1) / n), 0});
    }
    std::vector<std::vector<Node>> pool(blocks.size());
    auto make_nodes = [&](int i, std::vector<std::pair<float, int>>& rank, std::vector<Node>& out, int lo_lim, int hi_lim) {
        const Orf& o = set_.orfs[i];
        const Segment& sg = g_.segs[o.seg];
        rank.clear();
        for (int k = 0; k < o.count; k++) {
            const float t = set_.starts[o.first + k].total;
            if (t > o.best - kKeepStart) rank.push_back({-t, k});
        }
        std::sort(rank.begin(), rank.end());
        if ((int)rank.size() > kMaxStarts) rank.resize(kMaxStarts);
        for (const auto& [neg, k] : rank) {
            const Start& a = set_.starts[o.first + k];
            Node nd{};
            const int lo = a.pos, hi = o.tail() - 1;
            nd.left = o.strand ? sg.len - 1 - hi : lo;
            nd.right = o.strand ? sg.len - 1 - lo : hi;
            if (nd.left < lo_lim || nd.right >= hi_lim) continue;
            nd.strand = o.strand;
            const bool cut5 = a.kind == EDGE, cut3 = o.stop == 3;
            nd.open_left = o.strand ? cut3 : cut5;
            nd.open_right = o.strand ? cut5 : cut3;
            nd.orf = i;
            nd.start = o.first + k;
            nd.score = -neg;
            out.push_back(nd);
        }
    };
    parallel_for(opt_.threads, (int64_t)blocks.size(), [&](int64_t bi, int) {
        Block& blk = blocks[bi];
        const Segment& sg = g_.segs[blk.seg];
        const int lo_lim = blk.from == 0 ? 0 : blk.from - kMargin, hi_lim = blk.to == sg.len ? sg.len : blk.to + kMargin;
        std::vector<Node> nodes;
        std::vector<std::pair<float, int>> rank;
        for (int q = begin[blk.seg]; q < begin[blk.seg + 1]; q++) {
            const int i = live[q];
            const Orf& o = set_.orfs[i];
            const int stop = o.strand ? sg.len - o.tail() : o.tail();  // forward coordinate of the 3' end
            if (stop < lo_lim || stop > hi_lim) continue;
            make_nodes(i, rank, nodes, lo_lim, hi_lim);
        }
        auto part = [&](const Node& a, int l, int r) {
            // coding log-odds of gene a over forward positions l..r
            const Orf& o = set_.orfs[a.orf];
            const Start& st = set_.starts[a.start];
            const int lo = a.strand ? sg.len - 1 - r : l, hi = a.strand ? sg.len - 1 - l : r;
            const uint16_t* k8 = sg.k8[a.strand].data();
            double v = 0;
            int p = st.pos + (std::max(0, lo - st.pos) + 2) / 3 * 3;
            for (; p + 2 <= hi && p < o.end; p += 3) v += codon_score(o, k8[p + 2]);
            return v;
        };
        auto overlap = [&](const Node& a, const Node& b, int l, int r) {
            if (r - l < 6) return 0.0;
            return std::max(0.0, std::min(part(a, l, r), part(b, l, r)));
        };
        blk.z = run_lattice(nodes, sg.len, gaps_, overlap);
        size_t keep = 0;
        for (const Node& nd : nodes) {
            // ownership goes by the 3' end, which all starts of an ORF share
            const int stop = nd.strand ? nd.left : nd.right;
            if (stop >= blk.from && stop < blk.to) nodes[keep++] = nd;
        }
        nodes.resize(keep);
        pool[bi] = std::move(nodes);
    });
    double sum = 0;
    for (size_t b = 0; b < blocks.size(); b++) {
        sum += blocks[b].z;
        for (const Node& nd : pool[b]) {
            set_.starts[nd.start].post = (float)nd.post;
            set_.orfs[nd.orf].post += (float)nd.post;
        }
    }
    return sum;
}

void Annotator::retrain() {
    const int T = std::max(1, opt_.threads);
    const int64_t n = (int64_t)set_.orfs.size();
    std::vector<Counts8> c8(T, Counts8(kMers8, 0));
    const int ns = (int)g_.segs.size();
    auto& mask = mask_;
    for (int i = 0; i < ns; i++) mask[i].assign(g_.segs[i].len, 0);
    for (Orf& o : set_.orfs) o.counted = -1;
    for (Start& a : set_.starts) a.used = 0;

    struct Pick {
        int orf, start;
        int left, right;
    };
    std::vector<Pick> picks;
    for (int64_t i = 0; i < n; i++) {
        const Orf& o = set_.orfs[i];
        if (o.post < tune.keep) continue;
        int b = o.first;
        for (int k = o.first; k < o.first + o.count; k++)
            if (set_.starts[k].post > set_.starts[b].post) b = k;
        const Segment& sg = g_.segs[o.seg];
        const int lo = set_.starts[b].pos, hi = o.tail() - 1;
        const int l = o.strand ? sg.len - 1 - hi : lo, r = o.strand ? sg.len - 1 - lo : hi;
        std::fill(mask[o.seg].begin() + l, mask[o.seg].begin() + r + 1, 1);
        if (o.post < 0.5f) continue;
        picks.push_back({(int)i, b, l, r});
        set_.orfs[i].counted = lo;
    }
    // coding counts, weighted by the posterior of the ORF
    parallel_for(T, ((int64_t)picks.size() + 63) / 64, [&](int64_t blk, int tid) {
        for (size_t q = blk * 64; q < std::min(picks.size(), (size_t)(blk + 1) * 64); q++) {
            const Orf& o = set_.orfs[picks[q].orf];
            const Start& a = set_.starts[picks[q].start];
            const int w = (int)std::lround(std::min(1.0f, o.post) * kCountUnit);
            const uint16_t* k8 = g_.segs[o.seg].k8[o.strand].data();
            for (int p = a.pos + (a.kind == EDGE ? 0 : 3); p < o.end; p += 3) c8[tid][k8[p + 2]] += w;
        }
    });
    for (int t = 1; t < T; t++)
        for (int i = 0; i < kMers8; i++) c8[0][i] += c8[t][i];
    // background counts from uncovered positions, both strands
    std::vector<Counts6> c6(T, Counts6(4096, 0));
    parallel_for(T, ns, [&](int64_t i, int tid) {
        const Segment& sg = g_.segs[i];
        const uint16_t* k8 = sg.k8[0].data();
        int run = 0;
        for (int p = 0; p < sg.len; p++) {
            run = mask[i][p] || sg.s[0][p] == UNK ? 0 : run + 1;
            if (run >= 6) c6[tid][k8[p] & 4095] += kCountUnit;
        }
    });
    Counts6 bc(4096, 0);
    for (int t = 0; t < T; t++)
        for (int i = 0; i < 4096; i++) {
            int r = 0;
            for (int j = 0, x = i; j < 6; j++, x >>= 2) r = r * 4 + (3 - (x & 3));
            bc[i] += c6[t][i];
            bc[r] += c6[t][i];
        }
    cod_ = coding_tables(&c8[0], codon_prior_);
    bak_ = background_tables(&bc, g_.comp);

    double np[3][4], nb[4] = {0, 0, 0, 0};
    const auto& prior = codon_prior_;
    for (auto& r : np) std::fill(r, r + 4, 0.0);
    auto add = [&](int c, double w) {
        np[0][c >> 4] += w;
        np[1][(c >> 2) & 3] += w;
        np[2][c & 3] += w;
    };
    for (int c = 0; c < 64; c++) add(c, 50 * prior[c]);
    for (int i = 0; i < kMers8; i++) add(i & 63, (double)c8[0][i] / kCountUnit);
    for (int i = 0; i < 4096; i++) nb[i & 3] += (double)bc[i] / kCountUnit;
    double z = 0;
    for (int b = 0; b < 4; b++) z += nb[b] += 200 * g_.comp[b];
    for (int b = 0; b < 4; b++) bg_comp_[b] = nb[b] / z;
    for (int j = 0; j < 3; j++) {
        const double s = np[j][0] + np[j][1] + np[j][2] + np[j][3];
        for (int b = 0; b < 4; b++) phase_comp_[j][b] = np[j][b] / s;
    }

    // gene length, complete genes only
    double ln = 0, ls = 0, lq = 0;
    for (const Pick& q : picks) {
        const Orf& o = set_.orfs[q.orf];
        if (o.stop == 3 || set_.starts[q.start].kind == EDGE) continue;
        const double x = std::log((q.right - q.left + 1) / 3.0);
        ln += 1, ls += x, lq += x * x;
    }
    length_.train(ln, ls, lq);

    // start sites
    std::vector<SiteObs> obs;
    double stops[3];
    for (int k = 0; k < 3; k++) stops[k] = (code_.stops >> k) & 1 ? 20 * prior::kStopUse[k] : 0;
    for (const Pick& q : picks) {
        const Orf& o = set_.orfs[q.orf];
        if (o.stop < 3) stops[o.stop] += 1;
        if (o.post < 0.9f) continue;
        const Segment& sg = g_.segs[o.seg];
        for (int k = o.first; k < o.first + o.count; k++) {
            Start& a = set_.starts[k];
            if (a.kind == EDGE || a.post < 0.02f) continue;
            a.used = a.post;
            obs.push_back({sg.s[o.strand].data(), a.pos, sg.len, a.kind, a.post});
        }
    }
    site_.train(obs, bg_comp_, phase_comp_);
    const double zs = stops[0] + stops[1] + stops[2];
    for (int k = 0; k < 3; k++) stop_use_[k] = std::log(std::max(1e-9, stops[k] / zs));

    // neighbour distances
    std::vector<std::pair<int, int>> d;
    std::sort(picks.begin(), picks.end(), [&](const Pick& a, const Pick& b) {
        const int sa = set_.orfs[a.orf].seg, sb = set_.orfs[b.orf].seg;
        if (sa != sb) return sa < sb;
        return a.right != b.right ? a.right < b.right : a.left < b.left;
    });
    for (size_t i = 1; i < picks.size(); i++) {
        const Orf &a = set_.orfs[picks[i - 1].orf], &b = set_.orfs[picks[i].orf];
        if (a.seg == b.seg) d.push_back({GapModel::kind(a.strand, b.strand), picks[i].left - picks[i - 1].right - 1});
    }
    gaps_.train(d);
}

// log Z of the fitted gene model against the initial composition-only background.
// Unlike log Z against each fit's own background, this is comparable between fits.
double Annotator::common_score() {
    std::swap(bak_, ref_);
    score_orfs();
    const double z = decode();
    std::swap(bak_, ref_);
    return z;
}

double Annotator::fit(int rounds, bool verbose, double sharpness) {
    if (set_.orfs.empty()) set_ = find_orfs(g_, code_, opt_.threads);
    reset(sharpness);
    double z = 0;
    for (int r = 0;; r++) {
        generic_on_ = r > 0;  // the first round uses the generic prior as its native model anyway
        score_orfs();
        z = decode();
        if (verbose) {
            double genes = 0;
            for (const Orf& o : set_.orfs) genes += o.post;
            std::fprintf(stderr, "table %d round %d: logZ %.1f genes %.1f%s\n", code_.table, r, z, genes, site_.describe().c_str());
        }
        if (r >= rounds) break;
        retrain();
    }
    return z;
}

double Annotator::fit_best(int rounds, const std::vector<double>& levels) {
    double best = 0;
    for (double s : levels) {
        fit(rounds, false, s);
        const double share = recoded_share(), c = common_score();
        if (opt_.verbose) std::fprintf(stderr, "table %d prior sharpness %.1f: common log Z %.1f\n", code_.table, s, c);
        if (s == levels[0] || c > best + 2) best = c, sharpness_ = s, share_ = share;
    }
    return best;
}

double Annotator::recoded_share() const {
    constexpr int kStopCodon[3] = {T * 16, T * 16 + G, T * 16 + G * 4};
    double with = 0, all = 0;
    for (const Orf& o : set_.orfs) {
        if (o.post < 0.5f) continue;
        int b = o.first;
        for (int k = o.first; k < o.first + o.count; k++)
            if (set_.starts[k].post > set_.starts[b].post) b = k;
        const uint16_t* k8 = g_.segs[o.seg].k8[o.strand].data();
        bool hit = false;
        for (int p = set_.starts[b].pos; p < o.end && !hit; p += 3)
            for (int k = 0; k < 3; k++) hit |= !((code_.stops >> k) & 1) && (k8[p + 2] & 63) == kStopCodon[k];
        with += hit;
        all += 1;
    }
    return all > 0 ? with / all : 0;
}

// Fits a bounded sample under each stop codon assignment. A reassignment must
// explain the sequence clearly better and must be used by many genes.
void Annotator::choose_code() {
    constexpr int64_t kSample = 300000;
    constexpr double kMinGain = 0.03, kMinShare = 0.22;
    const GeneticCode codes[3] = {{11, 7}, {4, 3}, {15, 5}};
    Genome part;
    if (g_.bases > kSample * 5 / 4) part = sample_genome(g_, kSample, opt_.threads);
    const Genome& ref = part.segs.empty() ? g_ : part;
    const std::vector<double> levels = tune.flat > 0 ? std::vector<double>{1.0, 0.6, 0.3} : std::vector<double>{1.0};
    // jobs: the standard code from every prior, the recodings from the two extremes
    struct Job {
        int code;
        double level, z, share;
    };
    std::vector<Job> jobs;
    for (int k = 0; k < 3; k++)
        for (double s : levels)
            if (k == 0 || s != 0.6) jobs.push_back({k, s, 0, 0});
    parallel_for(std::min<int>(jobs.size(), opt_.threads), (int64_t)jobs.size(), [&](int64_t i, int) {
        Options o = opt_;
        o.threads = 1;
        Annotator a(ref, o);
        a.set_code(codes[jobs[i].code]);
        jobs[i].z = a.fit_best(3, {jobs[i].level});
        jobs[i].share = a.share();
    });
    double z[3], share[3], sharp[3];
    for (int k = 0; k < 3; k++) z[k] = -1e300;
    for (const Job& j : jobs)
        if (z[j.code] < -1e299 || j.z > z[j.code] + 2) z[j.code] = j.z, share[j.code] = j.share, sharp[j.code] = j.level;
    int best = 0;
    for (int k = 1; k < 3; k++)
        if (z[k] > z[0] + std::max(15.0, kMinGain * std::fabs(z[0])) && share[k] >= kMinShare && z[k] > z[best]) best = k;
    if (opt_.verbose)
        std::fprintf(stderr, "logZ per table: 11 %.1f, 4 %.1f (%.2f), 15 %.1f (%.2f)\n", z[0], z[1], share[1], z[2], share[2]);
    code_ = codes[best];
    sharpness_ = sharp[best];
}

std::vector<Call> Annotator::run() {
    if (opt_.force_table) {
        for (const GeneticCode& c : {GeneticCode{11, 7}, GeneticCode{4, 3}, GeneticCode{15, 5}})
            if (c.table == opt_.force_table) code_ = c;
    } else {
        choose_code();
    }
    fit((int)tune.rounds, opt_.verbose > 0, sharpness_);
    if (!opt_.dump.empty()) dump();
    return collect();
}

std::vector<Call> Annotator::collect() const {
    std::vector<Call> out;
    for (const Orf& o : set_.orfs) {
        if (o.post < tune.call_at) continue;
        int b = o.first;
        for (int k = o.first; k < o.first + o.count; k++)
            if (set_.starts[k].post > set_.starts[b].post) b = k;
        const Start& a = set_.starts[b];
        const Segment& sg = g_.segs[o.seg];
        const int lo = a.pos, hi = o.tail() - 1;
        const int l = o.strand ? sg.len - 1 - hi : lo, r = o.strand ? sg.len - 1 - lo : hi;
        out.push_back({sg.contig, sg.offset + l + 1, sg.offset + r + 1, o.strand ? '-' : '+', std::min(1.0f, o.post), a.total,
                       a.kind == EDGE, o.stop == 3, a.kind, code_.table});
    }
    return out;
}

std::vector<Call> annotate(const Genome& g, const Options& opt) {
    int k = 1;
    const auto label = group_contigs(g, opt.threads, opt.verbose, k);
    std::vector<Call> out;
    if (k == 1) {
        out = Annotator(g, opt).run();
    } else {
        std::vector<std::vector<Call>> part(k);
        Options inner = opt;
        inner.threads = std::max(1, opt.threads / k);
        inner.dump.clear();
        parallel_for(std::min(k, opt.threads), k, [&](int64_t i, int) {
            const Genome sub = subset(g, label, (int)i, inner.threads);
            part[i] = Annotator(sub, inner).run();
        });
        for (auto& p : part) out.insert(out.end(), p.begin(), p.end());
    }
    std::sort(out.begin(), out.end(), [](const Call& a, const Call& b) {
        if (a.contig != b.contig) return a.contig < b.contig;
        if (a.left != b.left) return a.left < b.left;
        if (a.right != b.right) return a.right < b.right;
        return a.strand < b.strand;
    });
    return out;
}

void Annotator::dump() const {
    FILE* fh = std::fopen(opt_.dump.c_str(), "w");
    if (!fh) return;
    std::fprintf(fh, "contig\tstrand\tleft\tright\tkind\tcut3\tcoding\tup\tdown\tsite\ttotal\tpost\torfpost\n");
    for (const Orf& o : set_.orfs) {
        if (o.best < kKeepOrf) continue;
        const Segment& sg = g_.segs[o.seg];
        for (int k = o.first; k < o.first + o.count; k++) {
            const Start& a = set_.starts[k];
            if (a.total < o.best - 15) continue;
            const int lo = a.pos, hi = o.tail() - 1;
            const int l = o.strand ? sg.len - 1 - hi : lo, r = o.strand ? sg.len - 1 - lo : hi;
            std::fprintf(fh, "%s\t%c\t%d\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.4f\t%.4f\n", g_.contigs[sg.contig].id.c_str(),
                         o.strand ? '-' : '+', sg.offset + l + 1, sg.offset + r + 1, a.kind, o.stop == 3, a.coding,
                         a.site - site_.after(sg.s[o.strand].data(), a.pos, sg.len), site_.after(sg.s[o.strand].data(), a.pos, sg.len), a.site, a.total,
                         a.post, o.post);
        }
    }
    std::fclose(fh);
}

}  // namespace fw
