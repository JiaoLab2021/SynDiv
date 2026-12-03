#pragma once

#include <cstdint>
#include <vector>

struct Hit {
    int64_t a0, a1, b0, b1;
    bool rev;
    int32_t rec;
};

struct Block {
    int64_t a0, a1, b0, b1;
    int32_t rec, part;
    int32_t iden;
    uint32_t op0, op1;
    bool rev;
};

struct Blocks {
    std::vector<Block> b;
    std::vector<uint32_t> ops;
};

// Cut at indels over 100 bp; keep pieces over 100 bp with identity above min_iden (SyRI).
void split_alignment(const Hit& h, const uint32_t* cg, uint32_t n_cg, double min_iden, Blocks& out);
// Flip the query frame when reverse blocks cover more reference; true if flipped.
bool orient_blocks(Blocks& bl, int64_t qlen, double& rv);
// SYNAL of SyRI 1.8.2, sorted by a0.
std::vector<int> find_synal(const std::vector<Block>& b);
