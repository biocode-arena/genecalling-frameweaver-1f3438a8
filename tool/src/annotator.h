#pragma once
#include "coding.h"
#include "common.h"
#include "lattice.h"
#include "orfs.h"
#include "site.h"
namespace fw {

struct Call {
    int contig, left, right;  // one-based inclusive
    char strand;
    float post, score;
    bool cut5, cut3;
    uint8_t kind;
    int table;
};

// Log-normal law of gene length in codons (start and stop included).
struct LengthLaw {
    double mu, sigma;
    std::vector<double> full, cut;  // log density of complete and of truncated genes
    LengthLaw();
    void set(double m, double s);
    // Shrinks the observed mean and spread of log length towards the prior law.
    void train(double n, double sum, double sum_sq);
    double spanning(int codons) const { return cut[std::min(codons, 4000)] + mean_log_; }

   private:
    double mean_log_ = 0;
};

struct Options {
    int threads = 1;
    int verbose = 0;
    int force_table = 0;
    std::string dump;
};

class Annotator {
   public:
    Annotator(const Genome& g, const Options& o) : g_(g), opt_(o) {}
    // Uses a fixed genetic code instead of choosing one.
    void set_code(const GeneticCode& c) { code_ = c; }
    // Re-estimates from the codon prior; returns log Z.
    double fit(int rounds, bool verbose, double sharpness = 1);
    std::vector<Call> run();
    // Fits from the prior at each of the given sharpness levels and keeps the most likely
    // one; returns its log Z on the common background.
    double fit_best(int rounds, const std::vector<double>& levels);
    double share() const { return share_; }
    double sharpness() const { return sharpness_; }
    int table() const { return code_.table; }

   private:
    void choose_code();
    void reset(double sharpness);
    double common_score();
    void score_orfs();
    double decode();
    void retrain();
    double recoded_share() const;  // genes with an in-frame reassigned stop, as a share of all genes
    std::vector<Call> collect() const;
    void dump() const;

    const Genome& g_;
    Options opt_;
    GeneticCode code_;
    OrfSet set_;
    CodonTables cod_, bak_;                // log P under the coding and background models
    std::vector<float> llr_[2][2];         // scaled ratio; [codon was counted][background was counted]
    std::vector<std::vector<uint8_t>> mask_;  // per segment: 1 where a gene hides the background
    // Generic codon log-odds against a background of the same composition, on a G+C grid.
    static constexpr int kGrid = 29;
    static int grid_index(double gc) { return std::max(0, std::min(kGrid - 1, (int)std::lround((gc - 0.15) / 0.025))); }
    std::vector<std::array<float, 64>> generic_;
    double codon_score(const Orf& o, uint16_t mer) const { return o.model < 0 ? llr_[1][0][mer] : generic_[o.model][mer & 63]; }
    std::array<std::array<double, 4>, 3> phase_comp_{};
    std::array<double, 4> bg_comp_{};
    SiteModel site_;
    GapModel gaps_;
    LengthLaw length_;
    double stop_use_[3];
    std::array<double, 64> codon_prior_{};
    CodonTables ref_;  // background of the initial model
    bool generic_on_ = false;
    double sharpness_ = 1, share_ = 0;
};

// Groups the contigs, annotates every group on its own and merges the calls in order.
std::vector<Call> annotate(const Genome& g, const Options& opt);

}  // namespace fw
