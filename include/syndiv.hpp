#pragma once

#include <cstdint>
#include <string>
#include <vector>

struct Ival {
    int64_t p0, p1;
};

struct RefSeq {
    std::string name;
    int64_t len;
    std::vector<Ival> gap;  // non-ACGT runs
};

struct Ref {
    std::vector<RefSeq> seq;
};

struct Sample {
    std::string name, path;
};

struct Query {
    std::string name;
    int64_t len = 0;
    bool flip = false, present = false;
};

struct Groups {
    std::vector<std::string> name;
    std::vector<int> of;
};

// Query gap [q0,q1) of sample s at anchor [x,y); its index is its representative id.
struct Junc {
    int32_t s = 0;
    int64_t q0 = 0, q1 = 0, x = 0, y = 0, d0 = 0, d1 = 0;
    uint64_t jrec_off = 0, dom_off = 0, ins_off = 0;
    uint32_t lift_n = 0, dom_n = 0, ins_n = 0, dr_n = 0;
    uint64_t hash = 0;
    bool back = false;  // x is the start of the right block, y the end of the left one
};

struct InsRow {
    int64_t x, y;
    int32_t s;
    int64_t o0, o1, len, carriers, pairs, syn;
};

enum { ST_ACT = 0, ST_SYN = -1, ST_ZERO = -2, ST_LONE = -3 };
enum { RG_BASE, RG_WHOLE, RG_SKIP };

// A whole or skipped region; cls[s] and ref: the classes of the samples and the reference, -1 if not callable.
struct Unit {
    int64_t p0, p1;
    int kind;
    std::vector<int32_t> cls;
    int32_t ref = -1;
    std::vector<Ival> seg;
};

struct SeqStat {
    int64_t len = 0, n_present = 0, n_missing = 0, n_flip = 0, n_junc = 0, n_aligned = 0, whole = 0, skip = 0, def = 0;
    double lo = 1.0, hi = 0.0, div = 0.0;
};

struct GrpRun {
    int64_t p0, p1;
    int32_t rep;
};
