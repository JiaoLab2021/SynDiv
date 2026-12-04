#pragma once

#include <vector>

#include "io.hpp"
#include "region.hpp"

// keep: also spool the SYNAL blocks.
std::vector<Junc> lift_samples(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, Spool& sp, std::vector<Query>& qry, bool keep, SeqStat& ss);
void count_states(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, const std::vector<Query>& qry, const Groups& grp, const std::vector<Unit>& unit, Spool& sp,
                  SegWriter& w, SeqStat& st);
void log_summary(const Ref& ref, const std::vector<SeqStat>& st);
