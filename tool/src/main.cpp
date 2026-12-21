// Command line entry point: frameweaver <genome.fna> <out.gff3> <threads> [options]
#include <cstdlib>
#include <cstring>

#include "annotator.h"
#include "genome.h"

using namespace fw;

namespace {

bool write_gff(const std::string& path, const Genome& g, const std::vector<Call>& calls) {
    FILE* fh = std::fopen(path.c_str(), "wb");
    if (!fh) return false;
    static const char* kName[] = {"ATG", "GTG", "TTG", "edge"};
    std::fprintf(fh, "##gff-version 3\n");
    int last = -1, index = 0;
    for (const Call& c : calls) {
        if (c.contig != last) {
            last = c.contig;
            index = 0;
            std::fprintf(fh, "##sequence-region %s 1 %d\n", g.contigs[c.contig].id.c_str(), g.contigs[c.contig].len);
        }
        const bool cut_left = c.strand == '+' ? c.cut5 : c.cut3, cut_right = c.strand == '+' ? c.cut3 : c.cut5;
        std::fprintf(fh, "%s\tFrameWeaver\tCDS\t%d\t%d\t%.3f\t%c\t0\tID=cds_%d_%d;partial=%d%d;start_type=%s;transl_table=%d;log_odds=%.2f\n",
                     g.contigs[c.contig].id.c_str(), c.left, c.right, c.post, c.strand, c.contig + 1, ++index, cut_left, cut_right,
                     kName[c.kind], c.table, c.score);
    }
    return std::fclose(fh) == 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "usage: %s <genome.fna> <out.gff3> <threads> [-v] [--table N] [--dump FILE] [--set name=value]\n", argv[0]);
        return 2;
    }
    Options opt;
    opt.threads = std::max(1, std::min(256, std::atoi(argv[3])));
    for (int i = 4; i < argc; i++) {
        const std::string a = argv[i];
        if (a == "-v") opt.verbose++;
        else if (a == "--table" && i + 1 < argc) opt.force_table = std::atoi(argv[++i]);
        else if (a == "--dump" && i + 1 < argc) opt.dump = argv[++i];
        else if (a == "--set" && i + 1 < argc) {
            const std::string kv = argv[++i];
            const auto eq = kv.find('=');
            if (eq == std::string::npos || !tune.set(kv.substr(0, eq), std::atof(kv.c_str() + eq + 1))) {
                std::fprintf(stderr, "frameweaver: unknown setting %s\n", kv.c_str());
                return 2;
            }
        }
    }
    Genome g;
    std::string error;
    if (!read_genome(argv[1], opt.threads, g, error)) {
        std::fprintf(stderr, "frameweaver: %s\n", error.c_str());
        return 1;
    }
    const auto calls = annotate(g, opt);
    if (!write_gff(argv[2], g, calls)) {
        std::fprintf(stderr, "frameweaver: cannot write %s\n", argv[2]);
        return 1;
    }
    return 0;
}
