#pragma once

#include <cstdint>
#include <vector>

#include "io.hpp"

// Group the active junctions, then the inserted bases; return the rows of ins.bed.gz.
std::vector<InsRow> group_junctions(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, const std::vector<Query>& qry, std::vector<Junc>& jn, Spool& sp, SeqStat& st);
void merge_runs(std::vector<GrpRun>& run);
