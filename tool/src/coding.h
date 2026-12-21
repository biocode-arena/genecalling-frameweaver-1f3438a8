#pragma once
#include "common.h"
#include "orfs.h"
namespace fw {

// Tables are indexed by the 8-mer (5 context bases + codon) ending at the last codon base.
constexpr int kMers8 = 65536;

using Counts8 = std::vector<int64_t>;  // kMers8, codon counts with context
using Counts6 = std::vector<int64_t>;  // 4096, strand-symmetric 6-mer counts
constexpr int kCountUnit = 16;         // integer weight of one full observation

// Expected codon usage (sums to 1 over sense codons) at the given GC content.
// sharpness < 1 pulls the usage towards plain base composition.
std::array<double, 64> prior_codons(double gc, const GeneticCode& code, double sharpness = 1);

// log P(codon | 5 preceding bases). `held` is the leave-one-out version, used for
// codons that were themselves counted: one occurrence of the 8-mer is removed from
// every count it contributed to, so that a gene does not vouch for itself.
struct CodonTables {
    std::vector<float> all, held;
};
CodonTables coding_tables(const Counts8* counts, const std::array<double, 64>& prior);
CodonTables background_tables(const Counts6* counts, const std::array<double, 4>& comp);

}  // namespace fw
