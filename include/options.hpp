#pragma once

#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

namespace syndiv {

enum class Command { Multiinter, Coor, NoSyn, Cal, Window, Fst };

struct MultiinterOptions {
    std::vector<std::string> syri_files;
    std::vector<std::string> names;
    std::string output_file;
};

struct CoorOptions {
    std::string syn_file;
    std::vector<std::string> aligns_files;
    std::vector<std::string> names;
    std::string output_file;
    uint32_t threads = 30;
};

struct NoSynOptions {
    std::string coor_file;
    std::vector<std::string> length_files;
    std::vector<std::string> names;
    std::string output_file;
};

struct CalOptions {
    std::string reference_file;
    std::string coor_file;
    std::string no_syn_file;
    std::string syri_config_file;
    std::vector<std::string> aligns_files;
    std::vector<std::string> names;
    std::string output_file;
    uint32_t threads = 30;
    uint32_t buffer_mb = 1;
    bool fast = false;
};

struct WindowOptions {
    std::string reference_file;
    std::string cal_file;
    std::string output_file;
    uint32_t window_size = 5000;
    uint32_t step_size = 1000;
};

struct FstOptions {
    std::vector<std::string> cal_files;
    std::string output_file;
};

struct Config {
    Command command = Command::Multiinter;
    bool debug = false;
    MultiinterOptions multiinter;
    CoorOptions coor;
    NoSynOptions no_syn;
    CalOptions cal;
    WindowOptions window;
    FstOptions fst;
};

struct ParseResult {
    Config config;
    bool run = false;
    int status = 0;
};

// Parse "SynDiv_c <command> [options]"; run is false when help was shown or the command line is wrong.
ParseResult parse_command(int argc, char** argv);

// Print the list of commands.
void print_help(std::ostream& out, const char* executable);

}
