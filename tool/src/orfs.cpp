// Enumeration of open reading frames and their candidate starts.
#include "orfs.h"

namespace fw {
namespace {

int codon(int a, int b, int c) { return a * 16 + b * 4 + c; }

// codon -> start kind (or -1) and stop index (or -1)
struct CodonClass {
    int8_t start[64], stop[64];
    explicit CodonClass(const GeneticCode& gc) {
        for (int i = 0; i < 64; i++) start[i] = stop[i] = -1;
        start[codon(A, T, G)] = ATG;
        start[codon(G, T, G)] = GTG;
        start[codon(T, T, G)] = TTG;
        if (gc.stops & 1) stop[codon(T, A, A)] = 0;
        if (gc.stops & 2) stop[codon(T, A, G)] = 1;
        if (gc.stops & 4) stop[codon(T, G, A)] = 2;
    }
};

struct Chunk {
    int seg, strand, frame;
    std::vector<Orf> orfs;
    std::vector<Start> starts;
};

void scan(const Segment& sg, const CodonClass& cc, Chunk& c) {
    const auto& k8 = sg.k8[c.strand];
    std::vector<Start> open;  // starts since the last stop, 5' to 3'
    if (sg.len < c.frame + 3) return;
    open.push_back({c.frame, EDGE});
    auto close = [&](int end, int stop) {
        const int tail = stop == 3 ? end : end + 3;
        Orf o{c.seg, (uint8_t)c.strand, stop == 3, (uint8_t)stop, end, (int)c.starts.size(), 0};
        for (size_t i = open.size(); i-- > 0;) {
            const Start& s = open[i];
            const bool partial = s.kind == EDGE || stop == 3;
            if (tail - s.pos < (partial ? kMinPartial : kMinGene)) continue;
            c.starts.push_back(s);
        }
        o.count = (int)c.starts.size() - o.first;
        if (o.count) c.orfs.push_back(o);
        open.clear();
    };
    int i = c.frame;
    for (; i + 3 <= sg.len; i += 3) {
        const int cd = k8[i + 2] & 63;
        if (cc.stop[cd] >= 0)
            close(i, cc.stop[cd]);
        else if (cc.start[cd] >= 0)
            open.push_back({i, (uint8_t)cc.start[cd]});
    }
    close(i, 3);
}

}  // namespace

OrfSet find_orfs(const Genome& g, const GeneticCode& code, int threads) {
    const CodonClass cc(code);
    std::vector<Chunk> chunks;
    for (int s = 0; s < (int)g.segs.size(); s++)
        for (int x = 0; x < 2; x++)
            for (int f = 0; f < 3; f++) chunks.push_back({s, x, f, {}, {}});
    parallel_for(threads, (int64_t)chunks.size(), [&](int64_t i, int) { scan(g.segs[chunks[i].seg], cc, chunks[i]); });
    OrfSet out;
    size_t no = 0, ns = 0;
    for (auto& c : chunks) no += c.orfs.size(), ns += c.starts.size();
    out.orfs.reserve(no);
    out.starts.reserve(ns);
    for (auto& c : chunks) {
        const int base = (int)out.starts.size();
        for (Orf o : c.orfs) {
            o.first += base;
            out.orfs.push_back(o);
        }
        out.starts.insert(out.starts.end(), c.starts.begin(), c.starts.end());
        Chunk().starts.swap(c.starts);
    }
    return out;
}

}  // namespace fw
