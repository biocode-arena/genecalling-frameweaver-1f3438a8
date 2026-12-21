#pragma once
#include "common.h"
namespace fw {

// Log densities of the signed distance between neighbouring genes, by relative
// orientation: 0 same strand, 1 convergent (+ -), 2 divergent (- +).
class GapModel {
   public:
    GapModel();
    static int kind(int strand_a, int strand_b) { return strand_a == strand_b ? 0 : strand_a == 0 ? 1 : 2; }
    double score(int kind, int gap) const;
    // Re-estimates bins from observed neighbour distances, shrunk to the prior.
    void train(const std::vector<std::pair<int, int>>& obs);
    static constexpr int kMaxOverlap = 250;
    static constexpr int kFar = 600;          // distances beyond use the open tail
    static constexpr double kTail = 5000;     // decay length of the open tail
   private:
    void finish(const std::vector<double> (&n)[3]);
    std::vector<double> prior_[3], logd_[3];
    std::vector<int16_t> bin_;
};

// A gene hypothesis on one segment, forward coordinates, zero-based inclusive.
struct Node {
    int left, right;
    uint8_t strand;
    bool open_left, open_right;
    int orf, start;
    double score;
    double fwd = 0, bwd = 0, post = 0;
};

// Sums over all chains of compatible genes. overlap(a, b, l, r) must return the
// score to subtract because positions l..r are explained twice.
// Nodes come back sorted; returns log Z relative to "no gene at all".
double run_lattice(std::vector<Node>& nodes, int len, const GapModel& gaps,
                   const std::function<double(const Node&, const Node&, int, int)>& overlap);

}  // namespace fw
