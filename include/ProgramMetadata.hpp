#pragma once
#include <algorithm>
#include <iterator>
#include <sstream>
#include <string>

namespace program {

inline constexpr const char* name        = "SynDiv";
inline constexpr const char* description = "A tool for quick and accurate calculation of syntenic diversity.";
inline constexpr const char* version     = "1.2-r9";
inline constexpr const char* build_date  = "2026/12/01";
inline constexpr const char* author      = "Zezhen Du";
inline constexpr const char* email       = "dzz0539@gmail.com or dzz0539@163.com";

// The command line as one string, for the log header.
inline std::string cmdline(int argc, char** argv) {
    std::ostringstream oss;
    std::copy(argv, argv + argc, std::ostream_iterator<const char*>(oss, " "));
    std::string s = oss.str();
    if (!s.empty() && s.back() == ' ')
        s.pop_back();
    return s;
}

}
