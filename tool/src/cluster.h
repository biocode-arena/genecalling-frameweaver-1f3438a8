#pragma once
#include "common.h"
namespace fw {
// Groups contigs of a mixed collection by sequence composition. Returns one label
// per contig, 0..k-1; a single genome normally yields one group.
std::vector<int> group_contigs(const Genome& g, int threads, int verbose, int& groups);
// The contigs with the given label, as a genome of their own (contig ids are kept).
Genome subset(const Genome& g, const std::vector<int>& label, int which, int threads);
}  // namespace fw
