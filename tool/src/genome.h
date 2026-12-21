#pragma once
#include "common.h"
namespace fw {
// Reads FASTA (plain text). Runs of >= kGapRun unknown bases split a contig.
constexpr int kGapRun = 20;
bool read_genome(const std::string& path, int threads, Genome& g, std::string& error);
// Fills the derived members (reverse strand, 8-mers, G+C sums, composition).
void finish_genome(Genome& g, int threads);
// An evenly spread subset of at most max_bases, used to choose the genetic code.
Genome sample_genome(const Genome& g, int64_t max_bases, int threads);
}  // namespace fw
