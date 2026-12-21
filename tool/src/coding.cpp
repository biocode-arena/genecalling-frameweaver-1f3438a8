// Three-periodic and homogeneous Markov models with hierarchical smoothing.
#include "coding.h"

#include "dev_params.h"

namespace fw {
namespace {

constexpr int kOrder = 5;

// Markov chain of order kOrder with hierarchical smoothing: the estimate for a
// context of length k is shrunk towards the one for length k-1.
struct Chain {
    int from = 0;                            // context length served by the caller's base estimate
    double alpha = 0;
    std::vector<double> n[kOrder + 1];       // counts of (k+1)-mers
    std::vector<double> total[kOrder + 1];   // counts of the k-mer contexts

    Chain(const std::vector<double>& n6, int from_, double alpha_) : from(from_), alpha(alpha_) {
        for (int k = from + 1; k <= kOrder; k++) {
            const int size = 1 << (2 * (k + 1));
            n[k].assign(size, 0.0);
            total[k].assign(size >> 2, 0.0);
            for (int i = 0; i < 4096; i++) {
                n[k][i & (size - 1)] += n6[i];
                total[k][(i & (size - 1)) >> 2] += n6[i];
            }
        }
    }
    // p(last base | five before) of a 6-mer, with `drop` occurrences removed
    double p(int mer, double base, double drop) const {
        for (int k = from + 1; k <= kOrder; k++) {
            const int m = mer & ((1 << (2 * (k + 1))) - 1);
            base = (std::max(0.0, n[k][m] - drop) + alpha * base) / (std::max(0.0, total[k][m >> 2] - drop) + alpha);
        }
        return base;
    }
};

}  // namespace

std::array<double, 64> prior_codons(double gc, const GeneticCode& code, double sharpness) {
    gc = std::min(0.80, std::max(0.15, gc));
    const double x = std::log(gc / (1 - gc));
    std::array<double, 64> p{};
    double z = 0;
    for (int c = 0; c < 64; c++) {
        const int b[3] = {c >> 4, (c >> 2) & 3, c & 3};
        if ((c == 48 && (code.stops & 1)) || (c == 50 && (code.stops & 2)) || (c == 56 && (code.stops & 4))) continue;
        double e = prior::kCodonBias[c];
        for (int k = 0; k < 3; k++)
            if (b[k] == C || b[k] == G) e += x * prior::kGcSlope[k];
        const double flat = ((b[0] == C || b[0] == G) + (b[1] == C || b[1] == G) + (b[2] == C || b[2] == G)) * x;
        z += p[c] = std::exp(sharpness * e + (1 - sharpness) * flat);
    }
    for (double& v : p) v /= z;
    return p;
}

CodonTables coding_tables(const Counts8* counts, const std::array<double, 64>& prior) {
    std::vector<double> n8(kMers8, 0.0);
    if (counts)
        for (int i = 0; i < kMers8; i++) n8[i] = (double)(*counts)[i] / kCountUnit;
    // smoothed codon usage; m[j] sums it over the bases after position j
    std::vector<double> m[3];
    for (int j = 0; j < 3; j++) m[j].assign(1 << (2 * (j + 1)), 0.0);
    double tot = 0;
    for (int i = 0; i < kMers8; i++) tot += n8[i];
    for (int i = 0; i < kMers8; i++)
        for (int j = 0; j < 3; j++) m[j][(i & 63) >> (2 * (2 - j))] += n8[i];
    for (int c = 0; c < 64; c++)
        for (int j = 0; j < 3; j++) m[j][c >> (2 * (2 - j))] += tune.codon_prior * prior[c] + 1e-7 * (tot + 1);
    std::vector<Chain> chain;
    for (int j = 0; j < 3; j++) {
        std::vector<double> n6(4096, 0.0);
        for (int i = 0; i < kMers8; i++) n6[(i >> (2 * (2 - j))) & 4095] += n8[i];
        chain.emplace_back(n6, j, tune.coding_alpha);
    }
    // every factor depends on one 6-mer only, so the 8-mer tables are sums of three small ones
    auto factors = [&](double drop) {
        std::array<std::vector<double>, 3> lp;
        for (int j = 0; j < 3; j++) {
            lp[j].resize(4096);
            const int mask = (1 << (2 * (j + 1))) - 1;
            for (int i = 0; i < 4096; i++) {
                const double d = std::min(drop, chain[j].n[kOrder][i]);
                const int c = i & mask, ctx = c & ~3;
                const double s = m[j][ctx] + m[j][ctx + 1] + m[j][ctx + 2] + m[j][ctx + 3];
                lp[j][i] = std::log(chain[j].p(i, std::max(1e-9, m[j][c] - d) / std::max(2e-9, s - d), d));
            }
        }
        return lp;
    };
    const auto all = factors(0), held = factors(1);
    CodonTables t{std::vector<float>(kMers8), std::vector<float>(kMers8)};
    for (int i = 0; i < kMers8; i++) {
        t.all[i] = (float)(all[0][(i >> 4) & 4095] + all[1][(i >> 2) & 4095] + all[2][i & 4095]);
        t.held[i] = (float)(held[0][(i >> 4) & 4095] + held[1][(i >> 2) & 4095] + held[2][i & 4095]);
    }
    return t;
}

CodonTables background_tables(const Counts6* counts, const std::array<double, 4>& comp) {
    std::vector<double> n6(4096, 0.0);
    if (counts)
        for (int i = 0; i < 4096; i++) n6[i] = (double)(*counts)[i] / kCountUnit;
    double tot = 0;
    std::array<double, 4> n1{};
    for (int i = 0; i < 4096; i++) n1[i & 3] += n6[i], tot += n6[i];
    const Chain chain(n6, 0, tune.back_alpha);
    auto log_p = [&](double drop) {
        std::vector<double> lp(4096);
        for (int i = 0; i < 4096; i++) {
            const double d = std::min(drop, n6[i]);
            const double base = (n1[i & 3] - d + 200 * comp[i & 3]) / (tot - d + 200);
            lp[i] = std::log(chain.p(i, base, d));
        }
        return lp;
    };
    const auto all = log_p(0), held = log_p(1);
    CodonTables t{std::vector<float>(kMers8), std::vector<float>(kMers8)};
    for (int i = 0; i < kMers8; i++) {
        t.all[i] = (float)(all[(i >> 4) & 4095] + all[(i >> 2) & 4095] + all[i & 4095]);
        t.held[i] = (float)(held[(i >> 4) & 4095] + held[(i >> 2) & 4095] + held[i & 4095]);
    }
    return t;
}

}  // namespace fw
