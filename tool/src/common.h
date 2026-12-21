// FrameWeaver: shared types and a small deterministic parallel loop.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <thread>
#include <vector>

namespace fw {

constexpr int A = 0, C = 1, G = 2, T = 3, UNK = 4;
constexpr float kNegInf = -1e30f;

// One gap-free stretch of a contig, stored on both strands.
// s[1] is the reverse complement; k8[x][i] packs the 8-mer that ends at base i.
struct Segment {
    int contig = 0;
    int offset = 0;  // position of base 0 on the contig
    int len = 0;
    std::vector<uint8_t> s[2];
    std::vector<uint16_t> k8[2];
    std::vector<int32_t> gc;  // gc[i]: number of G or C among the first i forward bases
};

struct Contig {
    std::string id;
    int len = 0;
};

struct Genome {
    std::vector<Contig> contigs;
    std::vector<Segment> segs;
    int64_t bases = 0;
    std::array<double, 4> comp{};  // strand-symmetric base composition
    double gc() const { return comp[C] + comp[G]; }
};

// Model settings that can be overridden on the command line (--set name=value).
struct Tuning {
    double coding_scale = 0.8;    // tempering of the coding log-odds
    double site_scale = 1.0;      // tempering of the whole start-site score
    double up_scale = 0.8;        // weight of the upstream base composition
    double down_scale = 1.0;      // weight of the composition after the start codon
    double call_at = 0.5;         // posterior needed for a call
    double insert_bias = 0;       // added to every gene hypothesis
    double free_motif = 1;        // learn a second, unconstrained motif
    double context_prior = 40;    // pseudo-observations per context position
    double start_prior = 30;      // pseudo-observations behind start codon usage
    double coding_alpha = 80;     // smoothing of the coding Markov chain
    double back_alpha = 60;       // smoothing of the background chain
    double codon_prior = 150;     // pseudo-observations behind the codon prior
    double upstream = 40;         // context window before the start codon
    double rounds = 4;            // re-estimation rounds
    double generic = -7;          // log prior of the composition-matched generic model
    double flat = 1;              // also fit from flattened priors
    double skip = 0.3;            // cost of each competitive start left upstream of the chosen one
    double length_prior = 60;     // genes' worth of evidence behind the prior length law
    double min_group = 50000;     // smallest contig group that gets its own models, in bases
    double split_gain = 0.004;    // log-likelihood per base needed to split a collection
    double short_cost = 2;        // penalty for genes of 40 codons or fewer, fading out at 60
    double held_out = 1;          // score training material with leave-one-out estimates
    double keep = 0.3;            // posterior that masks a region from background training
    bool set(const std::string& name, double v) {
        const std::pair<const char*, double*> all[] = {
            {"coding_scale", &coding_scale}, {"site_scale", &site_scale}, {"up_scale", &up_scale},
            {"down_scale", &down_scale}, {"call_at", &call_at}, {"insert_bias", &insert_bias},
            {"free_motif", &free_motif}, {"context_prior", &context_prior}, {"start_prior", &start_prior},
            {"coding_alpha", &coding_alpha}, {"back_alpha", &back_alpha}, {"codon_prior", &codon_prior},
            {"upstream", &upstream}, {"rounds", &rounds}, {"held_out", &held_out}, {"short_cost", &short_cost}, {"min_group", &min_group}, {"split_gain", &split_gain}, {"length_prior", &length_prior}, {"skip", &skip}, {"flat", &flat}, {"generic", &generic}, {"keep", &keep}};
        for (const auto& [n, p] : all)
            if (name == n) {
                *p = v;
                return true;
            }
        return false;
    }
};
inline Tuning tune;

inline double logadd(double a, double b) {
    if (a < b) std::swap(a, b);
    const double d = b - a;
    return d < -40 ? a : a + std::log1p(std::exp(d));
}

// Runs f(i) for i in [0,n). Work is handed out dynamically, so f must only
// write to slots owned by i (or use integer accumulators) to stay deterministic.
template <class F>
void parallel_for(int threads, int64_t n, F f) {
    if (threads <= 1 || n <= 1) {
        for (int64_t i = 0; i < n; i++) f(i, 0);
        return;
    }
    std::atomic<int64_t> next{0};
    auto work = [&](int tid) {
        for (int64_t i; (i = next.fetch_add(1)) < n;) f(i, tid);
    };
    const int m = (int)std::min<int64_t>(threads, n);
    std::vector<std::thread> pool;
    for (int t = 1; t < m; t++) pool.emplace_back(work, t);
    work(0);
    for (auto& t : pool) t.join();
}

}  // namespace fw
