#include <algorithm>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "ProgramMetadata.hpp"
#include "io.hpp"
#include "logger.hpp"
#include "window.hpp"

// Prefix sums; div in long double, so a short window late on a long sequence keeps its digits.
struct Prefix {
    int64_t syn = 0, other = 0, def = 0;
    long double div = 0.0L;
    void add(const Seg& g, int64_t l) {
        syn += l * g.syn[0], other += g.region != RG_BASE ? l : 0;
        if (g.pairs[0] > 0) def += l, div += static_cast<long double>(l) * static_cast<long double>(g.pairs[0] - g.syn[0]) / static_cast<long double>(g.pairs[0]);
    }
};

// Windows: integer sums within base rows, else the length-weighted mean of the row diversities.
void average_windows(const WindowOpt& opt, const std::string& cal, const std::string& win) {
    stage_stream() << "Averaging syntenic diversity in " << format_count(opt.win_size) << " bp windows every " << format_count(opt.win_step) << " bp ...\n";
    Handle<SegReader> ra = seg_read_open(cal), re = seg_read_open(cal);
    Handle<TextOut> out = open_text(win, {"##SynDiv", std::string("##Version: ") + program::version, "##Command: " + opt.command,
                                              "##START, END: window on the reference, 0-based, END excluded",
                                              "##Syntenic_Diversity: mean over the window, weighted by length, of the rows with Pairs above 0; NA if none", "#CHROM\tSTART\tEND\tSyntenic_Diversity"}, 1);
    Seg ga, ge;
    int64_t n_win = 0, n_seq = 0;
    for (bool ok = seg_read(*ra, ga) && seg_read(*re, ge); ok; ++n_seq) {
        const std::string chrom = ga.chrom;
        const int64_t L = ga.len;
        Prefix pa, pe;
        for (int64_t a = 0; a < L; a += opt.win_step, ++n_win) {
            const int64_t e = a + std::min(opt.win_size, L - a);
            for (; ge.p1 < e; seg_read(*re, ge)) pe.add(ge, ge.p1 - ge.p0);
            for (; ga.p1 <= a; seg_read(*ra, ga)) pa.add(ga, ga.p1 - ga.p0);
            Prefix x = pe, y = pa;
            x.add(ge, e - ge.p0), y.add(ga, a - ga.p0);
            std::string v = "NA";
            if (x.other == y.other) {
                const int64_t A = ga.pairs[0], sum = x.syn - y.syn, all = (e - a) * A;
                if (A > 0) v = format_float(static_cast<double>(all - sum) / static_cast<double>(all));
            } else if (ga.p0 == ge.p0) {
                if (ga.pairs[0] > 0) v = format_float(static_cast<double>(ga.pairs[0] - ga.syn[0]) / static_cast<double>(ga.pairs[0]));
            } else if (x.def > y.def) {
                v = format_float(static_cast<double>((x.div - y.div) / static_cast<long double>(x.def - y.def)));
            }
            write_text(*out, chrom + '\t' + std::to_string(a) + '\t' + std::to_string(e) + '\t' + v);
        }
        while ((ok = seg_read(*ra, ga)) && ga.p0 > 0) {}
        while (seg_read(*re, ge) && ge.p0 > 0) {}
    }
    close_text(std::move(out));
    log_stream() << "  - Windows: " << format_count(n_win) << " on " << format_count(n_seq) << " sequence" << (n_seq == 1 ? "" : "s") << " in " << win << '\n';
}
