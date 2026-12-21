#pragma once
#include "common.h"
#include "orfs.h"
namespace fw {

// One accepted translation start used for training.
struct SiteObs {
    const uint8_t* s;  // strand sequence
    int pos, len;
    uint8_t kind;
    double w;
};

// Generative model of a translation start: start codon usage, position-specific
// context on both sides, and a mixture of "no motif" and spaced upstream motifs.
class SiteModel {
   public:
    static constexpr int kUp = 40;      // upstream positions
    static constexpr int kDown = 12;    // positions after the start codon
    static constexpr int kWidth = 6;    // motif width
    static constexpr int kMotifs = 2;   // ribosome binding site, free motif
    static constexpr int kMinGap = 2;   // bases between motif and start codon
    static constexpr int kOffsets = kUp - kWidth - kMinGap + 1;

    SiteModel();
    // Log ratio of the start context versus the non-coding background, without the codon.
    // `used` is the weight this start had in training; its own share is taken out again.
    double context(const uint8_t* s, int pos, int len, double used = 0) const;
    // The part of context() that lies after the start codon.
    double after(const uint8_t* s, int pos, int len) const;
    double codon(uint8_t kind) const { return kind_[kind]; }
    // Re-estimates all parts from weighted starts. bg: background composition,
    // coding: composition per codon phase.
    void train(const std::vector<SiteObs>& obs, const std::array<double, 4>& bg,
               const std::array<std::array<double, 4>, 3>& coding);
    std::string describe() const;

   private:
    void window(const uint8_t* s, int pos, int len, uint8_t* w) const;
    double mixture(const uint8_t* w, double* resp) const;
    void seed_free_motif(const std::vector<SiteObs>& obs);

    std::array<double, 4> bg_;
    double kind_[kKinds];
    double up_[kUp][5];                       // log ratio per upstream position
    double down_[kDown][5];
    double n_up_[kUp][5], z_up_[kUp];         // counts behind up_ and down_
    double n_down_[kDown][5], z_down_[kDown];
    double pwm_[kMotifs][kWidth][5];          // log ratio versus bg_
    double off_[kMotifs][kOffsets];           // log offset distribution (0 = closest)
    double weight_[kMotifs + 1];              // log mixture weights, last = no motif
    bool free_seeded_ = false;
};

}  // namespace fw
