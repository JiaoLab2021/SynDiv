#pragma once
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <string>

inline bool DEBUG_ENABLED = false;

inline void set_debug(bool on) { DEBUG_ENABLED = on; }

inline std::ostream& diagnostic_stream() { return std::cerr; }
inline std::ostream& output_stream() { return std::cout; }

namespace logger_detail {
inline const auto start_wall = std::chrono::steady_clock::now();
inline const std::clock_t start_cpu = std::clock();
inline const bool line_buffered = (std::setvbuf(stderr, nullptr, _IOLBF, BUFSIZ), std::cerr.unsetf(std::ios::unitbuf), true);

inline std::string format_function(const char* function) {
    std::string text(function);
    text.resize(10, '.');
    return text;
}

inline std::string format_number(double number, std::size_t width) {
    std::string text(std::to_string(number));
    width = std::max(width, std::min(text.find('.'), text.size()));
    text.resize(width, '.');
    return text;
}

// Write "[L::function::wall*cpu] " to the diagnostic stream.
inline std::ostream& write_prefix(char level, const char* function) {
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_wall).count();
    double cpu = wall > 0.0 ? double(std::clock() - start_cpu) / CLOCKS_PER_SEC / wall : 0.0;
    return diagnostic_stream() << '[' << level << "::" << format_function(function) << "::" << format_number(wall, 6) << '*' << format_number(cpu, 4) << "] ";
}

class NullBuffer : public std::streambuf {
    int_type overflow(int_type c) override { return traits_type::not_eof(c); }
};

inline std::ostream& null_stream() {
    thread_local NullBuffer buffer;  // one per thread: workers write to it at the same time
    thread_local std::ostream stream(&buffer);
    return stream;
}
}

// A whole number with thousands separators, for log details.
inline std::string format_count(unsigned long long number) {
    std::string text = std::to_string(number);
    for (int i = static_cast<int>(text.size()) - 3; i > 0; i -= 3) text.insert(static_cast<size_t>(i), ",");
    return text;
}

#define log_stream() logger_detail::write_prefix('M', __func__)
#define stage_stream() (diagnostic_stream().put('\n'), logger_detail::write_prefix('M', __func__))
#define warning_stream() logger_detail::write_prefix('W', __func__)
#define error_stream() logger_detail::write_prefix('E', __func__)
#define debug_stream() (DEBUG_ENABLED ? logger_detail::write_prefix('D', __func__) : logger_detail::null_stream())
