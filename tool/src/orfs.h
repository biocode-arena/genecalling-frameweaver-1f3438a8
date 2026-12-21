#pragma once
#include "common.h"
namespace fw {

// Bit 0: TAA, bit 1: TAG, bit 2: TGA act as stops.
struct GeneticCode {
    int table = 11;
    int stops = 7;
};

enum StartKind : uint8_t { ATG, GTG, TTG, EDGE, kKinds };

struct Start {
    int pos;            // strand coordinate of the first base
    uint8_t kind;       // StartKind
    float coding = 0;   // coding log-odds from here to the stop
    float site = 0;     // start-site log-odds (codon, motif, context)
    float total = 0;    // complete gene log-odds
    float post = 0;     // posterior probability of this exact gene
    float used = 0;     // weight with which it trained the current site model
};

// A maximal open reading frame; starts are ordered from the stop outwards.
struct Orf {
    int seg;
    uint8_t strand;
    bool open3;   // runs off the 3' end of the segment
    uint8_t stop; // 0 TAA, 1 TAG, 2 TGA, 3 none
    int end;      // strand coordinate just past the last coding codon (first stop base)
    int first;    // index of the first Start
    int count;    // number of starts
    float best = kNegInf;  // best total
    float post = 0;        // summed posterior
    int8_t model = -1;     // -1: native coding model, otherwise a generic one
    int counted = -1;      // codons from here to the stop trained the current coding model
    int tail() const { return stop == 3 ? end : end + 3; }
};

struct OrfSet {
    std::vector<Orf> orfs;
    std::vector<Start> starts;
};

constexpr int kMinGene = 90;      // nt including the stop codon
constexpr int kMinPartial = 30;   // nt, for genes cut by a segment end

OrfSet find_orfs(const Genome& g, const GeneticCode& code, int threads);
}  // namespace fw
