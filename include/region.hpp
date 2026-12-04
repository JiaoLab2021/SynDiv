#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "io.hpp"

std::vector<std::string> region_header(const CalOpt& opt, const Ref& ref, const BedRegions& bed);
// The --whole and --skip intervals of tid, the whole ones with the classes of their sequences.
std::vector<Unit> find_units(const CalOpt& opt, const Ref& ref, int tid, const BedRegions& bed, const std::vector<Sample>& smp, const std::vector<Query>& qry, Spool& sp, SeqStat& st);
// Drop the junctions touching a unit or overlapping a whole segment; their bases go on their own.
void mask_junctions(const std::vector<Unit>& unit, int64_t L, std::vector<Junc>& jn, Spool& sp);
void unit_counts(const Unit& u, const Groups& grp, std::vector<int64_t>& pairs, std::vector<int64_t>& syn);
void log_regions(const std::string& cal);
