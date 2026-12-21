// FASTA input and the packed two-strand representation.
#include "genome.h"

#include <cstring>

namespace fw {
namespace {

std::array<uint8_t, 256> make_code() {
    std::array<uint8_t, 256> t;
    t.fill(UNK);
    t['A'] = t['a'] = A;
    t['C'] = t['c'] = C;
    t['G'] = t['g'] = G;
    t['T'] = t['t'] = T;
    t['U'] = t['u'] = T;
    return t;
}

void pack(const std::vector<uint8_t>& s, std::vector<uint16_t>& k) {
    k.resize(s.size());
    uint16_t v = 0;
    for (size_t i = 0; i < s.size(); i++) {
        // an isolated unknown base is read as C, which never makes a stop codon
        v = (uint16_t)((v << 2) | (s[i] == UNK ? C : s[i]));
        k[i] = v;
    }
}

}  // namespace

void finish_genome(Genome& g, int threads) {
    parallel_for(threads, (int64_t)g.segs.size(), [&](int64_t i, int) {
        Segment& sg = g.segs[i];
        sg.s[1].resize(sg.len);
        for (int k = 0; k < sg.len; k++) {
            const uint8_t b = sg.s[0][sg.len - 1 - k];
            sg.s[1][k] = b == UNK ? UNK : 3 - b;
        }
        for (int x = 0; x < 2; x++) pack(sg.s[x], sg.k8[x]);
        sg.gc.resize(sg.len + 1);
        sg.gc[0] = 0;
        for (int k = 0; k < sg.len; k++) sg.gc[k + 1] = sg.gc[k] + (sg.s[0][k] == C || sg.s[0][k] == G);
    });
    int64_t known = 0, strong = 0;
    for (const Segment& sg : g.segs) {
        strong += sg.gc[sg.len];
        for (uint8_t b : sg.s[0]) known += b != UNK;
    }
    g.bases = known;
    const double gc = (strong + 1) / (known + 2.0);
    g.comp = {(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2};
}

Genome sample_genome(const Genome& g, int64_t max_bases, int threads) {
    Genome out;
    out.contigs = g.contigs;
    int64_t total = 0;
    for (const Segment& sg : g.segs) total += sg.len;
    constexpr int kPiece = 50000;
    const double share = std::min(1.0, (double)max_bases / std::max<int64_t>(1, total));
    double credit = 0;  // take a piece whenever enough sampling credit has accumulated
    for (const Segment& sg : g.segs)
        for (int a = 0; a < sg.len; a += kPiece) {
            const int len = std::min(kPiece, sg.len - a);
            credit += share * len;
            if (credit < 0.5 * len) continue;
            credit -= len;
            Segment p;
            p.contig = sg.contig;
            p.offset = sg.offset + a;
            p.len = len;
            p.s[0].assign(sg.s[0].begin() + a, sg.s[0].begin() + a + len);
            out.segs.push_back(std::move(p));
        }
    finish_genome(out, threads);
    return out;
}

bool read_genome(const std::string& path, int threads, Genome& g, std::string& error) {
    FILE* fh = std::fopen(path.c_str(), "rb");
    if (!fh) {
        error = "cannot open " + path;
        return false;
    }
    std::string text;
    std::vector<char> buf(1 << 20);
    for (size_t n; (n = std::fread(buf.data(), 1, buf.size(), fh)) > 0;) text.append(buf.data(), n);
    std::fclose(fh);

    static const auto code = make_code();
    std::vector<std::vector<uint8_t>> seqs;
    const char *p = text.data(), *end = p + text.size();
    while (p < end) {
        const char* nl = (const char*)std::memchr(p, '\n', end - p);
        const char* e = nl ? nl : end;
        if (*p == '>') {
            const char* a = p + 1;
            while (a < e && std::isspace((unsigned char)*a)) a++;
            const char* b = a;
            while (b < e && !std::isspace((unsigned char)*b)) b++;
            g.contigs.push_back({std::string(a, b), 0});
            seqs.emplace_back();
        } else if (!seqs.empty()) {
            auto& s = seqs.back();
            for (const char* q = p; q < e; q++)
                if (!std::isspace((unsigned char)*q)) s.push_back(code[(unsigned char)*q]);
        }
        p = e + 1;
    }
    std::string().swap(text);

    for (size_t c = 0; c < seqs.size(); c++) {
        const auto& s = seqs[c];
        const int n = (int)s.size();
        g.contigs[c].len = n;
        int i = 0;
        while (i < n) {
            while (i < n && s[i] == UNK) i++;
            int j = i, last = i;  // last = end of the known sequence so far
            while (j < n && !(s[j] == UNK && j - last + 1 >= kGapRun)) {
                if (s[j] != UNK) last = j + 1;
                j++;
            }
            if (last > i) {
                Segment sg;
                sg.contig = (int)c;
                sg.offset = i;
                sg.len = last - i;
                sg.s[0].assign(s.begin() + i, s.begin() + last);
                g.segs.push_back(std::move(sg));
            }
            i = std::max(j, last) + (j < n ? 1 : 0);
        }
    }
    finish_genome(g, threads);
    if (g.contigs.empty()) {
        error = "no FASTA records in " + path;
        return false;
    }
    return true;
}

}  // namespace fw
