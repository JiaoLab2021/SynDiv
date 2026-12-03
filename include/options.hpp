#pragma once

#include <cstdint>
#include <string>
#include <vector>

struct WindowOpt {
    std::string command, input, prefix = "out", output = "out.win.bed.gz";
    int64_t win_size = 5000, win_step = 1000;
};

// k, w and zdrop: the preset's when -1.
struct CalOpt {
    std::string reference, groups, whole, skip;
    std::vector<std::string> genomes;
    std::string preset = "asm10";
    int k = -1, w = -1, zdrop = -1, max_occ = 100;
    double min_freq = 2e-4;
    int64_t batch = 2000000000;
    double min_iden = 0.9, whole_cov = 0.17;
    int max_tests = 4, max_pairs = 16;
    int64_t win_flank = 1000;
    int threads = 10;
    bool ins = false, resume = false, debug = false;
    WindowOpt win;
};

// Kind NONE: nothing to run, exit with status.
struct Command {
    enum Kind { NONE, CAL, WINDOW } kind = NONE;
    CalOpt opt;
    int status = 0;
};

Command parse_command(int argc, char** argv);
std::string format_bases(int64_t n);
