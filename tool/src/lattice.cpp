// Forward-backward over chains of gene hypotheses (a generalised hidden Markov
// model whose states are whole genes and whose transitions are signed gaps).
#include "lattice.h"

#include "dev_params.h"

namespace fw {

GapModel::GapModel() {
    const double* src[3] = {prior::kGap_tandem, prior::kGap_convergent, prior::kGap_divergent};
    constexpr int B = prior::kGapBins;
    for (int k = 0; k < 3; k++) {
        prior_[k].resize(B);
        for (int b = 0; b < B; b++) {
            // light smoothing along the axis, then a floor that keeps every distance possible
            const double l = b > 0 ? src[k][b - 1] : 0, r = b + 1 < B ? src[k][b + 1] : 0;
            const double w = b + 1 < B ? prior::kGapEdge[b + 1] - prior::kGapEdge[b] : 1000;
            const double lw = b > 0 ? prior::kGapEdge[b] - prior::kGapEdge[b - 1] : w;
            const double rw = b + 2 < B ? prior::kGapEdge[b + 2] - prior::kGapEdge[b + 1] : w;
            prior_[k][b] = 0.8 * src[k][b] + 0.1 * w * (l / lw + r / rw) + (prior::kGapEdge[b] < -30 ? 0.05 : 0.2);
        }
    }
    bin_.resize(kMaxOverlap + kFar + 1);
    for (int d = -kMaxOverlap; d <= kFar; d++) {
        int b = 0;
        while (b + 1 < B && prior::kGapEdge[b + 1] <= d) b++;
        bin_[d + kMaxOverlap] = (int16_t)b;
    }
    finish(prior_);
}

void GapModel::finish(const std::vector<double> (&n)[3]) {
    constexpr int B = prior::kGapBins;
    double by_kind[3], all = 0;
    for (int k = 0; k < 3; k++) {
        by_kind[k] = 0;
        for (double v : n[k]) by_kind[k] += v;
        all += by_kind[k];
    }
    // the next gene keeps the strand with probability `same`
    const double same = by_kind[0] / all;
    for (int k = 0; k < 3; k++) {
        logd_[k].resize(B);
        const double pk = k == 0 ? same : 1 - same;
        for (int b = 0; b < B; b++) {
            const double w = b + 1 < B ? prior::kGapEdge[b + 1] - prior::kGapEdge[b] : kTail;
            logd_[k][b] = std::log(pk * n[k][b] / by_kind[k] / w);
        }
    }
}

void GapModel::train(const std::vector<std::pair<int, int>>& obs) {
    constexpr double kWeight[3] = {60, 30, 30};
    std::vector<double> n[3];
    for (int k = 0; k < 3; k++) {
        double z = 0;
        for (double v : prior_[k]) z += v;
        n[k] = prior_[k];
        for (double& v : n[k]) v *= kWeight[k] / z;
    }
    for (const auto& [k, d] : obs)
        if (d >= -kMaxOverlap) n[k][bin_[std::min(d, kFar) + kMaxOverlap]] += 1;
    finish(n);
}

double GapModel::score(int kind, int gap) const {
    if (gap < -kMaxOverlap) return kNegInf;
    if (gap >= kFar) return logd_[kind].back() - (gap - kFar) / kTail;
    return logd_[kind][bin_[gap + kMaxOverlap]];
}

double run_lattice(std::vector<Node>& v, int len, const GapModel& gaps,
                   const std::function<double(const Node&, const Node&, int, int)>& overlap) {
    constexpr double kTail = GapModel::kTail;
    // probability that a segment end falls inside a gene on a given strand, or in a gap
    const double log_in = std::log(0.45), log_out = std::log(0.05);
    auto edge_gap = [&](int d) { return log_out - std::log(150.0) - 2 * std::log1p(std::min(d, 3000) / 150.0) - d / kTail; };
    const double null_path = -len / kTail;
    const int n = (int)v.size();
    if (!n) return 0;
    std::sort(v.begin(), v.end(), [](const Node& a, const Node& b) {
        if (a.right != b.right) return a.right < b.right;
        if (a.left != b.left) return a.left < b.left;
        if (a.strand != b.strand) return a.strand < b.strand;
        return a.start < b.start;
    });
    std::vector<int> right(n);
    for (int i = 0; i < n; i++) right[i] = v[i].right;

    struct Link {
        int from;
        double w;
    };
    std::vector<Link> links;
    std::vector<int64_t> first(n + 1, 0);
    std::vector<int> far(n);  // nodes [0, far) end so early that only the open tail applies
    std::vector<double> acc[2];
    for (auto& a : acc) a.assign(n + 1, kNegInf);

    double z = null_path;
    for (int i = 0; i < n; i++) {
        Node& h = v[i];
        double f = (h.open_left ? log_in : edge_gap(h.left)) + 0.0;
        far[i] = (int)(std::upper_bound(right.begin(), right.begin() + i, h.left - 1 - GapModel::kFar) - right.begin());
        for (int s = 0; s < 2; s++)
            if (far[i] > 0 && acc[s][far[i]] > kNegInf / 2)
                f = logadd(f, acc[s][far[i]] + gaps.score(GapModel::kind(s, h.strand), GapModel::kFar) - (h.left - 1 - GapModel::kFar) / kTail);
        for (int j = far[i]; j < i; j++) {
            const Node& g = v[j];
            if (g.orf == h.orf || g.left >= h.left || g.right >= h.right) continue;
            const int d = h.left - g.right - 1;
            if (d < -GapModel::kMaxOverlap) break;  // sorted by right end
            double w = gaps.score(GapModel::kind(g.strand, h.strand), d);
            if (d < 0) w -= overlap(g, h, h.left, g.right);
            if (g.fwd + w < f - 30) continue;
            links.push_back({j, w});
            f = logadd(f, g.fwd + w);
        }
        first[i + 1] = (int64_t)links.size();
        h.fwd = f + h.score;
        for (int s = 0; s < 2; s++) acc[s][i + 1] = acc[s][i];
        acc[h.strand][i + 1] = logadd(acc[h.strand][i + 1], h.fwd + h.right / kTail);
        z = logadd(z, h.fwd + (h.open_right ? log_in : edge_gap(len - 1 - h.right)));
    }

    std::vector<double> back(n);
    for (int i = 0; i < n; i++) back[i] = v[i].open_right ? log_in : edge_gap(len - 1 - v[i].right);
    std::vector<double> later[2];
    for (auto& a : later) a.assign(n + 1, kNegInf);  // later[s][k]: genes whose far limit is k, seen from strand s
    double run[2] = {kNegInf, kNegInf};
    for (int i = n - 1; i >= 0; i--) {
        for (int s = 0; s < 2; s++) run[s] = logadd(run[s], later[s][i + 1]);
        Node& h = v[i];
        h.bwd = back[i];
        if (run[h.strand] > kNegInf / 2) h.bwd = logadd(h.bwd, run[h.strand] + h.right / kTail);
        const double out = h.score + h.bwd;
        for (int64_t e = first[i]; e < first[i + 1]; e++) back[links[e].from] = logadd(back[links[e].from], links[e].w + out);
        if (far[i] > 0)
            for (int s = 0; s < 2; s++)
                later[s][far[i]] = logadd(later[s][far[i]], out + gaps.score(GapModel::kind(s, h.strand), GapModel::kFar) -
                                                                (h.left - 1 - GapModel::kFar) / kTail);
        h.post = std::exp(std::min(0.0, h.fwd + h.bwd - z));
    }
    return z - null_path;
}

}  // namespace fw
