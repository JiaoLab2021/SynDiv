#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "syndiv.hpp"
#include "synteny.hpp"

struct LiftSeg {
    int64_t p0, p1, u0;
    int8_t dir;
};

inline Ival lift_image(const LiftSeg& g, int64_t p, int64_t q) {
    const int64_t v = g.u0 + g.dir * (p - g.p0), lo = g.dir < 0 ? v - (q - p) + 1 : v;
    return {lo, g.dir == 0 ? v + 1 : lo + (q - p)};
}

std::vector<LiftSeg> build_lift(const Blocks& bl, const std::vector<int>& synal, const std::vector<std::pair<int64_t, int64_t>>& syn);
void map_block(const Block& b, const std::vector<uint32_t>& ops, std::vector<LiftSeg>& ab, std::vector<LiftSeg>& ba);
void merge_ivals(std::vector<Ival>& a);
