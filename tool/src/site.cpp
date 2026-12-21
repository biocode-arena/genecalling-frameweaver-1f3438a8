// Translation start model and its expectation-maximisation updates.
#include "site.h"

#include "dev_params.h"

namespace fw {
namespace {
// The 3' tail of 16S rRNA pairs with AGGAGG; used only as a starting point.
constexpr int kSeed[SiteModel::kWidth] = {A, G, G, A, G, G};
constexpr double kSeedMass = 0.60;
constexpr double kPwmPrior = 6;      // pseudo-observations per motif column
constexpr double kOffsetPrior = 6;
constexpr double kMixPrior = 6;
}  // namespace

SiteModel::SiteModel() {
    bg_.fill(0.25);
    for (int k = 0; k < EDGE; k++) kind_[k] = std::log(prior::kStartUse[k]);
    kind_[EDGE] = 0;
    for (auto& r : up_) std::fill(r, r + 5, 0.0);
    for (auto& r : down_) std::fill(r, r + 5, 0.0);
    double z = 0;
    for (int o = 0; o < kOffsets; o++) {
        const double d = (o + kMinGap - 7) / 2.5;
        z += off_[0][o] = std::exp(-0.5 * d * d) + 1e-3;
        off_[1][o] = -std::log((double)kOffsets);
    }
    for (int o = 0; o < kOffsets; o++) off_[0][o] = std::log(off_[0][o] / z);
    for (int j = 0; j < kWidth; j++) {
        for (int b = 0; b < 4; b++) {
            pwm_[0][j][b] = std::log((b == kSeed[j] ? kSeedMass : (1 - kSeedMass) / 3) / 0.25);
            pwm_[1][j][b] = 0;
        }
        pwm_[0][j][4] = pwm_[1][j][4] = 0;
    }
    weight_[0] = std::log(0.5);
    weight_[1] = kNegInf;
    weight_[2] = std::log(0.5);
}

// w[0] is the base right before the start codon, w[1] the one before it, ...
void SiteModel::window(const uint8_t* s, int pos, int len, uint8_t* w) const {
    (void)len;
    for (int i = 0; i < kUp; i++) w[i] = pos - 1 - i >= 0 ? s[pos - 1 - i] : (uint8_t)UNK;
}

// Log of the mixture ratio; fills responsibilities [motif*kOffsets+offset], last = none.
double SiteModel::mixture(const uint8_t* w, double* resp) const {
    double pre[kUp + 1];
    pre[0] = 0;
    for (int i = 0; i < kUp; i++) pre[i + 1] = pre[i] + up_[i][w[i]];
    const double all = pre[kUp];
    double terms[kMotifs * kOffsets + 1];
    double top = terms[kMotifs * kOffsets] = weight_[kMotifs];
    for (int m = 0; m < kMotifs; m++) {
        for (int o = 0; o < kOffsets; o++) {
            double& t = terms[m * kOffsets + o];
            if (weight_[m] < -1e20) {
                t = kNegInf;
                continue;
            }
            const int lo = o + kMinGap;  // window index of the 3'-most motif base
            t = weight_[m] + off_[m][o] - (pre[lo + kWidth] - pre[lo]);
            for (int j = 0; j < kWidth; j++) t += pwm_[m][j][w[lo + kWidth - 1 - j]];
            top = std::max(top, t);
        }
    }
    double z = 0;
    constexpr int n = kMotifs * kOffsets + 1;
    if (!resp) {
        for (int i = 0; i < n; i++)
            if (terms[i] > top - 12) z += std::exp(terms[i] - top);
    } else {
        for (int i = 0; i < n; i++) z += resp[i] = terms[i] > top - 30 ? std::exp(terms[i] - top) : 0;
        for (int i = 0; i < n; i++) resp[i] /= z;
    }
    return all + top + std::log(z);
}

double SiteModel::context(const uint8_t* s, int pos, int len, double used) const {
    uint8_t w[kUp];
    window(s, pos, len, w);
    double v = mixture(w, nullptr) + after(s, pos, len);
    if (used > 0 && tune.held_out > 0) {
        // log of (n - used) / (z - used) relative to n / z at every context position
        double ratio = 0;
        for (int i = 0; i < kUp && i < tune.upstream; i++)
            if (w[i] < 4) ratio += tune.up_scale * std::log((1 - used / (n_up_[i][w[i]] + used)) / (1 - used / (z_up_[i] + used)));
        for (int i = 0; i < kDown && pos + 3 + i < len; i++) {
            const uint8_t b = s[pos + 3 + i];
            if (b < 4) ratio += tune.down_scale * std::log((1 - used / (n_down_[i][b] + used)) / (1 - used / (z_down_[i] + used)));
        }
        v += ratio;
    }
    return v;
}

double SiteModel::after(const uint8_t* s, int pos, int len) const {
    double v = 0;
    for (int i = 0; i < kDown && pos + 3 + i < len; i++) v += down_[i][s[pos + 3 + i]];
    return v;
}

// Finds the 6-mer and offset region that is most over-represented given the
// positional composition, and turns it into the initial free motif.
void SiteModel::seed_free_motif(const std::vector<SiteObs>& obs) {
    std::vector<double> seen(4096 * kOffsets, 0.0), expct(4096 * kOffsets, 0.0);
    double freq[kUp][4];
    double tot = 0;
    for (auto& r : freq) std::fill(r, r + 4, 0.5);
    uint8_t w[kUp];
    for (const auto& ob : obs) {
        window(ob.s, ob.pos, ob.len, w);
        for (int i = 0; i < kUp; i++)
            if (w[i] < 4) freq[i][w[i]] += ob.w;
        tot += ob.w;
        for (int o = 0; o < kOffsets; o++) {
            int k = 0;
            bool ok = true;
            for (int j = 0; j < kWidth; j++) {
                const uint8_t b = w[o + kMinGap + kWidth - 1 - j];
                ok &= b < 4;
                k = k * 4 + (b & 3);
            }
            if (ok) seen[k * kOffsets + o] += ob.w;
        }
    }
    constexpr int kSpan = 5;  // offsets pooled around the best one
    double best = 0;
    int bk = -1, bo = 0;
    for (int k = 0; k < 4096; k++) {
        double e[kOffsets];
        for (int o = 0; o < kOffsets; o++) {
            e[o] = tot;
            for (int j = 0; j < kWidth; j++) {
                const double* f = freq[o + kMinGap + kWidth - 1 - j];
                e[o] *= f[(k >> (2 * (kWidth - 1 - j))) & 3] / (f[0] + f[1] + f[2] + f[3]);
            }
        }
        for (int o = 0; o + kSpan <= kOffsets; o++) {
            double s = 0, x = 0.5;
            for (int q = o; q < o + kSpan; q++) s += seen[k * kOffsets + q], x += e[q];
            const double gain = s > x ? s * std::log(s / x) - (s - x) : 0;
            if (gain > best) best = gain, bk = k, bo = o + kSpan / 2;
        }
    }
    if (bk < 0 || best < 12) return;
    double z = 0;
    for (int o = 0; o < kOffsets; o++) {
        const double d = (o - bo) / 3.0;
        z += off_[1][o] = std::exp(-0.5 * d * d) + 1e-3;
    }
    for (int o = 0; o < kOffsets; o++) off_[1][o] = std::log(off_[1][o] / z);
    for (int j = 0; j < kWidth; j++)
        for (int b = 0; b < 4; b++) {
            const bool hit = ((bk >> (2 * (kWidth - 1 - j))) & 3) == b;
            pwm_[1][j][b] = std::log((0.6 * hit + 0.4 * bg_[b]) / bg_[b]);
        }
    const double share = 0.1;
    weight_[0] += std::log(1 - share);
    weight_[2] += std::log(1 - share);
    weight_[1] = std::log(share);
    free_seeded_ = true;
}

void SiteModel::train(const std::vector<SiteObs>& obs, const std::array<double, 4>& bg,
                      const std::array<std::array<double, 4>, 3>& coding) {
    bg_ = bg;
    // start codon usage
    double use[EDGE], tot = 0;
    for (int k = 0; k < EDGE; k++) use[k] = tune.start_prior * prior::kStartUse[k];
    double n_obs = 0;
    for (const auto& ob : obs) {
        if (ob.kind < EDGE) use[ob.kind] += ob.w;
        n_obs += ob.w;
    }
    for (double u : use) tot += u;
    for (int k = 0; k < EDGE; k++) kind_[k] = std::log(use[k] / tot);
    // context after the start codon
    for (int i = 0; i < kDown; i++) {
        double n[4], z = 0;
        const auto& f = coding[i % 3];
        for (int b = 0; b < 4; b++) n[b] = tune.context_prior * f[b];
        for (const auto& ob : obs) {
            const int p = ob.pos + 3 + i;
            if (p < ob.len && ob.s[p] < 4) n[ob.s[p]] += ob.w;
        }
        for (double v : n) z += v;
        z_down_[i] = z;
        for (int b = 0; b < 4; b++) n_down_[i][b] = n[b];
        for (int b = 0; b < 4; b++) down_[i][b] = tune.down_scale * std::log(n[b] / z / f[b]);
    }
    // upstream motifs and context
    if (tune.free_motif > 0 && !free_seeded_ && n_obs > 200) seed_free_motif(obs);
    constexpr int kTerms = kMotifs * kOffsets + 1;
    std::vector<double> resp(kTerms);
    uint8_t w[kUp];
    const double prior_mass = 1 - kSeedMass;
    for (int round = 0; round < 4; round++) {
        double nup[kUp][4], npwm[kMotifs][kWidth][4], noff[kMotifs][kOffsets], nmix[kMotifs + 1];
        for (auto& r : nup)
            for (int b = 0; b < 4; b++) r[b] = tune.context_prior * bg_[b];
        for (int m = 0; m < kMotifs; m++) {
            nmix[m] = m == 0 ? kMixPrior / 2 : 0.01;
            double z = 0;
            for (int o = 0; o < kOffsets; o++) {
                const double d = (o + kMinGap - 7) / 2.5;
                z += noff[m][o] = m == 0 ? std::exp(-0.5 * d * d) + 1e-3 : 1.0;
            }
            for (int o = 0; o < kOffsets; o++) noff[m][o] *= kOffsetPrior / z;
            for (int j = 0; j < kWidth; j++)
                for (int b = 0; b < 4; b++)
                    npwm[m][j][b] = kPwmPrior * (m == 0 ? (b == kSeed[j] ? kSeedMass : prior_mass / 3) : bg_[b]);
        }
        nmix[kMotifs] = kMixPrior / 2;
        for (const auto& ob : obs) {
            window(ob.s, ob.pos, ob.len, w);
            if (w[kUp - 1] == UNK) continue;  // truncated context
            mixture(w, resp.data());
            nmix[kMotifs] += ob.w * resp[kTerms - 1];
            double covered[kUp + 1] = {0};  // difference array of motif coverage
            for (int m = 0; m < kMotifs; m++)
                for (int o = 0; o < kOffsets; o++) {
                    const double r = ob.w * resp[m * kOffsets + o];
                    if (r < 1e-6) continue;
                    nmix[m] += r;
                    noff[m][o] += r;
                    const int lo = o + kMinGap;
                    for (int j = 0; j < kWidth; j++) {
                        const uint8_t b = w[lo + kWidth - 1 - j];
                        if (b < 4) npwm[m][j][b] += r;
                    }
                    covered[lo] += r;
                    covered[lo + kWidth] -= r;
                }
            double cov = 0;
            for (int i = 0; i < kUp; i++) {
                cov += covered[i];
                if (w[i] < 4) nup[i][w[i]] += std::max(0.0, ob.w - cov);
            }
        }
        double zmix = 0;
        for (double v : nmix) zmix += v;
        for (int m = 0; m <= kMotifs; m++) weight_[m] = weight_[m] < -1e20 ? kNegInf : std::log(nmix[m] / zmix);
        for (int m = 0; m < kMotifs; m++) {
            double z = 0;
            for (double v : noff[m]) z += v;
            for (int o = 0; o < kOffsets; o++) off_[m][o] = std::log(noff[m][o] / z);
            for (int j = 0; j < kWidth; j++) {
                const double zz = npwm[m][j][0] + npwm[m][j][1] + npwm[m][j][2] + npwm[m][j][3];
                for (int b = 0; b < 4; b++) pwm_[m][j][b] = std::log(npwm[m][j][b] / zz / bg_[b]);
            }
        }
        for (int i = 0; i < kUp; i++) {
            const double z = nup[i][0] + nup[i][1] + nup[i][2] + nup[i][3];
            z_up_[i] = z;
            for (int b = 0; b < 4; b++) n_up_[i][b] = nup[i][b];
            for (int b = 0; b < 4; b++) up_[i][b] = i >= tune.upstream ? 0 : tune.up_scale * std::log(nup[i][b] / z / bg_[b]);
        }
    }
}

std::string SiteModel::describe() const {
    std::string out;
    char buf[128];
    for (int m = 0; m < kMotifs; m++) {
        if (weight_[m] < -1e20) continue;
        std::string cons;
        for (int j = 0; j < kWidth; j++) {
            int b = 0;
            double p = 0;
            for (int k = 0; k < 4; k++) {
                const double q = std::exp(pwm_[m][j][k]) * bg_[k];
                if (q > p) p = q, b = k;
            }
            cons += p > 0.5 ? "ACGT"[b] : "acgt"[b];
        }
        const int o = (int)(std::max_element(off_[m], off_[m] + kOffsets) - off_[m]);
        std::snprintf(buf, sizeof buf, " motif%d %s w=%.2f gap=%d;", m, cons.c_str(), std::exp(weight_[m]), o + kMinGap);
        out += buf;
    }
    std::snprintf(buf, sizeof buf, " ATG=%.2f GTG=%.2f TTG=%.2f", std::exp(kind_[0]), std::exp(kind_[1]), std::exp(kind_[2]));
    return out + buf;
}

}  // namespace fw
