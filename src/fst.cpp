#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include "fst.hpp"
#include "io.hpp"
#include "logger.hpp"

// F = 1 - D_S/D_T per segment, D_S weighted by group size; groups with 2+ present samples.
void compute_fst(const CalOpt& opt, const Ref& ref, const Groups& grp) {
    const std::string in = result_path(opt, ".cal.bed.gz"), path = result_path(opt, ".fst.bed.gz");
    const size_t G = grp.name.size();
    stage_stream() << "Computing the syntenic Fst between " << G << " groups ...\n";
    std::vector<std::string> head = result_header(opt, ref);
    head.push_back("##START, END: segment on the reference, 0-based, END excluded");
    head.push_back("##Grouped_Syntenic_Diversity: syntenic diversity among the samples of the groups with 2+ genomes present (in a whole row, placed); NA if fewer than 2 such groups");
    for (const std::string& x : grp.name) head.push_back("##" + x + "_Syntenic_Diversity: syntenic diversity within group " + x + "; NA if fewer than 2 of its genomes are present");
    head.push_back("##Syntenic_Fst: max(0, 1 - size-weighted mean of the group diversities / Grouped_Syntenic_Diversity); NA if fewer than 2 groups have 2+ genomes present or Grouped_Syntenic_Diversity is 0");
    head.push_back("#CHROM\tSTART\tEND\tGrouped_Syntenic_Diversity");
    for (const std::string& x : grp.name) head.back() += '\t' + x + "_Syntenic_Diversity";
    head.back() += "\tSyntenic_Fst";
    Handle<SegReader> r = seg_read_open(in);
    Handle<TextOut> o = open_text(path, head, opt.threads);
    int64_t n_seg = 0, n_fst = 0;
    Seg g;
    std::string div;
    while (seg_read(*r, g)) {
        if (g.pairs.size() != G + 2) {
            error_stream() << in << " does not have the columns of the " << G << " groups in " << opt.groups << '\n';
            std::exit(1);
        }
        double ws = 0.0;
        int64_t ns = 0, nv = 0;
        div.clear();
        for (size_t k = 2; k < G + 2; ++k) {
            if (g.pairs[k] == 0) {
                div += "\tNA";
                continue;
            }
            const int64_t n = c2_inv(g.pairs[k]);
            const double d = static_cast<double>(g.pairs[k] - g.syn[k]) / static_cast<double>(g.pairs[k]);
            ws += static_cast<double>(n) * d, ns += n, ++nv;
            div += '\t' + format_float(d);
        }
        std::string line = g.chrom + '\t' + std::to_string(g.p0) + '\t' + std::to_string(g.p1);
        if (nv < 2) {
            line += "\tNA" + div + "\tNA";
        } else {
            const double dt = static_cast<double>(g.pairs[1] - g.syn[1]) / static_cast<double>(g.pairs[1]), f = 1.0 - ws / static_cast<double>(ns) / dt;
            line += '\t' + format_float(dt) + div + '\t' + (g.syn[1] == g.pairs[1] ? "NA" : format_float(f < 1e-12 ? 0.0 : f));
            n_fst += g.syn[1] != g.pairs[1];
        }
        write_text(*o, line);
        ++n_seg;
    }
    close_text(std::move(o));
    log_stream() << "  - Segments: " << format_count(n_seg) << " (" << format_count(n_fst) << " with an Fst value)\n";
}
