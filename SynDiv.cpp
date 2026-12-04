#include <iomanip>
#include <string>
#include <utility>
#include <vector>

#include "cal.hpp"
#include "fst.hpp"
#include "get_time.hpp"
#include "group.hpp"
#include "html.hpp"
#include "io.hpp"
#include "logger.hpp"
#include "map.hpp"
#include "options.hpp"
#include "region.hpp"
#include "ProgramMetadata.hpp"
#include "sys.hpp"
#include "window.hpp"

namespace {

void run_command(const Command& cmd) {
    switch (cmd.kind) {
    case Command::CAL: {
        const CalOpt& opt = cmd.opt;
        Ref ref = read_ref(opt);
        const BedRegions bed = read_regions(opt, ref);
        std::vector<Sample> smp = read_samples(opt);
        Groups grp = read_groups(opt, smp);
        if (Handle<SegWriter> w = seg_open(opt, ref, smp, grp, region_header(opt, ref, bed))) {
            map_genomes(opt, ref, smp);
            std::vector<SeqStat> st(ref.seq.size());
            for (int tid = 0; tid < static_cast<int>(ref.seq.size()); ++tid) {
                Handle<Spool> sp = open_spool(opt, tid, static_cast<int>(smp.size()));
                std::vector<Query> qry;
                std::vector<Junc> jn = lift_samples(opt, ref, tid, smp, *sp, qry, !bed.whole[tid].empty(), st[tid]);
                const std::vector<Unit> unit = find_units(opt, ref, tid, bed, smp, qry, *sp, st[tid]);
                if (!unit.empty()) mask_junctions(unit, ref.seq[tid].len, jn, *sp);
                const std::vector<InsRow> row = group_junctions(opt, ref, tid, smp, qry, jn, *sp, st[tid]);
                if (opt.ins) write_ins(*w, ref.seq[tid].name, smp, qry, row);
                count_states(opt, ref, tid, smp, qry, grp, unit, *sp, *w, st[tid]);
            }
            log_summary(ref, st);
            seg_close(std::move(w));
        } else {
            log_regions(result_path(opt, ".cal.bed.gz"));
        }
        average_windows(opt.win, result_path(opt, ".cal.bed.gz"), result_path(opt, ".win.bed.gz"));
        if (!grp.name.empty()) compute_fst(opt, ref, grp);
        write_html(opt, ref, smp, grp);
        return;
    }
    case Command::WINDOW:
        average_windows(cmd.opt.win, cmd.opt.win.input, cmd.opt.win.output);
        return;
    case Command::NONE:
        return;
    }
}

}

int main(int argc, char** argv) {
    const Command cmd = parse_command(argc, argv);
    if (cmd.kind == Command::NONE) return cmd.status;
    set_debug(cmd.opt.debug);
    const double start_time = realtime();
    log_stream() << "Version: " << program::version << '\n';
    log_stream() << "Date: " << getTime() << '\n';
    log_stream() << "Command: " << cmd.opt.win.command << '\n';
    run_command(cmd);
    stage_stream() << "Real time: " << std::fixed << std::setprecision(3) << realtime() - start_time
                   << " sec; CPU: " << cputime() << " sec; Peak RSS: "
                   << peakrss() / 1024.0 / 1024.0 / 1024.0 << " GB\n";
    return 0;
}
