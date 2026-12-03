#pragma once
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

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

// A message "[L::function::wall*cpu] ...", written to the diagnostic stream in one piece when the statement ends, so threads do not interleave.
class Message {
public:
    Message(char level, const char* function, bool stage = false) {
        double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_wall).count();
        double cpu = wall > 0.0 ? double(std::clock() - start_cpu) / CLOCKS_PER_SEC / wall : 0.0;
        if (stage) text_ << '\n';
        text_ << '[' << level << "::" << format_function(function) << "::" << format_number(wall, 6) << '*' << format_number(cpu, 4) << "] ";
    }
    ~Message() { diagnostic_stream() << text_.str(); }
    std::ostream& stream() { return text_; }

private:
    std::ostringstream text_;
};

class NullBuffer : public std::streambuf {
    int_type overflow(int_type c) override { return traits_type::not_eof(c); }
};

inline std::ostream& null_stream() {
    thread_local NullBuffer buffer;  // one per thread: workers write to it at the same time
    thread_local std::ostream stream(&buffer);
    return stream;
}

inline void write_lines(char level, const char* function, const std::vector<std::string>& lines) {
    for (const std::string& line : lines) Message(level, function).stream() << line << '\n';
}
}

// A whole number with thousands separators, for log details.
inline std::string format_count(unsigned long long number) {
    std::string text = std::to_string(number);
    for (int i = static_cast<int>(text.size()) - 3; i > 0; i -= 3) text.insert(static_cast<size_t>(i), ",");
    return text;
}

// A number as printf's %g.
inline std::string format_float(double x) {
    char text[32];
    std::snprintf(text, sizeof(text), "%g", x);
    return text;
}

// A number with a fixed number of decimals.
inline std::string format_fixed(double x, int decimals) {
    char text[32];
    std::snprintf(text, sizeof(text), "%.*f", decimals, x);
    return text;
}

// A bordered log table; each align has a letter per column, for the header and for the rows: 'l' left, 'c' centre, 'r' right, 'n' numbers right-aligned and centred as a block
inline std::vector<std::string> format_table(const std::vector<std::string>& header, const std::vector<std::vector<std::string>>& rows, const std::string& header_align, const std::string& row_align) {
    std::vector<size_t> width(header.size()), block(header.size(), 0);
    for (size_t k = 0; k < header.size(); ++k) {
        for (const std::vector<std::string>& row : rows) block[k] = std::max(block[k], row[k].size());
        width[k] = std::max(block[k], header[k].size());
    }
    std::string border = "  +";
    for (size_t w : width) border += std::string(w + 2, '-') + '+';
    auto format_line = [&](const std::vector<std::string>& cells, const std::string& align) {
        std::string line = "  |";
        for (size_t k = 0; k < cells.size(); ++k) {
            const size_t space = width[k] - cells[k].size(), wide = std::max(block[k], cells[k].size());
            const size_t before = align[k] == 'l' ? 0 : align[k] == 'r' ? space : align[k] == 'c' ? space / 2 : (width[k] - wide) / 2 + wide - cells[k].size();
            line += ' ' + std::string(before, ' ') + cells[k] + std::string(space - before, ' ') + " |";
        }
        return line;
    };
    std::vector<std::string> lines{border, format_line(header, header_align), border};
    for (const std::vector<std::string>& row : rows) lines.push_back(format_line(row, row_align));
    lines.push_back(border);
    return lines;
}

#define log_stream() logger_detail::Message('M', __func__).stream()
#define stage_stream() logger_detail::Message('M', __func__, true).stream()
#define warning_stream() logger_detail::Message('W', __func__).stream()
#define error_stream() logger_detail::Message('E', __func__).stream()
#define log_lines(lines) logger_detail::write_lines('M', __func__, lines)
#define debug_stream() (DEBUG_ENABLED ? logger_detail::Message('D', __func__).stream() : logger_detail::null_stream())
#define debug_lines(lines) (DEBUG_ENABLED ? logger_detail::write_lines('D', __func__, lines) : void())
