#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "options.hpp"
#include "synteny.hpp"
#include "syndiv.hpp"

struct Target;

// Map every sample; each reference sequence keeps the query sequence with the most aligned bases.
void map_genomes(const CalOpt& opt, const Ref& ref, const std::vector<Sample>& smp);
std::shared_ptr<Target> index_seq(const CalOpt& opt, const std::string& seq);
int64_t index_bytes(const Target& t);
void map_seq(const CalOpt& opt, const Target& t, const std::string& query, std::vector<Hit>& hits, std::vector<uint32_t>& cg, std::vector<uint32_t>& cg_off);

struct Chain {
    int64_t a0, a1, b0, b1, mlen;
    double div;
    bool rev;
};
// Primary chains without base-level alignment.
void map_chains(const CalOpt& opt, const Target& t, const std::string& query, std::vector<Chain>& out);

// Bottom-SKETCH minimizer hashes, sorted; add_sketch merges those of seq into s.
const size_t SKETCH = 256;
void add_sketch(const CalOpt& opt, const std::string& seq, std::vector<uint64_t>& s);
double sketch_sim(const uint64_t* a, size_t na, const uint64_t* b, size_t nb);  // bottom-SKETCH Jaccard
