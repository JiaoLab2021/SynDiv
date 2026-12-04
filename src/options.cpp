#include "options.hpp"

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <getopt.h>
#include <ostream>
#include <string>
#include <vector>

#include "HelpPrinter.hpp"
#include "ProgramMetadata.hpp"
#include "logger.hpp"

std::string format_bases(int64_t n) {
    const char* unit = "GMK";
    for (int64_t d = 1000000000; d >= 1000; d /= 1000, ++unit)
        if (n % d == 0) return std::to_string(n / d) + *unit;
    return std::to_string(n);
}

namespace {

enum { OPT_GROUPS = 256, OPT_WHOLE, OPT_SKIP, OPT_MIN_FREQ, OPT_MAX_OCC, OPT_INS, OPT_WIN_SIZE, OPT_WIN_STEP, OPT_MIN_IDEN, OPT_WHOLE_COV, OPT_MAX_TESTS, OPT_MAX_PAIRS, OPT_WIN_FLANK, OPT_RESUME };

void print_author(std::ostream& out) {
    out << "Author: " << program::author << '\n';
    out << "Contact: " << program::email << "\n\n";
}

void print_help(std::ostream& out, bool advanced) {
    out << "Usage: " << program::name << " <command> [options]\n\n";
    out << program::description << "\n\n";
    out << "Version: " << program::version << '\n';
    out << "Date: " << program::build_date << (advanced ? "\n" : "\n\n");
    if (advanced) print_author(out);
    HelpPrinter h;
    h.section("Commands");
    h.line("cal", "", "compute syntenic diversity at each reference position");
    h.line("window", "", "average syntenic diversity in sliding windows");
    h.blank();
    h.section("General options");
    h.line("-h, --help", "", "show this help");
    h.line("-H, --advanced", "", "also show the advanced options");
    h.line("--version", "", "show the program version");
    h.print(out);
}

void print_cal_help(std::ostream& out, bool advanced) {
    const CalOpt d;
    out << "Usage: " << program::name << " cal -r FILE -g FILE ... [options]\n\n";
    out << "Compute syntenic diversity at each reference position\n\n";
    if (advanced) print_author(out);
    HelpPrinter h;
    h.section("Input/Output");
    h.line("-r, --reference", "FILE", "reference genome (FASTA)");
    h.line("-g, --genomes", "FILE ...", "genomes: FASTA files, or files listing one path per line");
    h.line("--groups", "FILE", "sample<TAB>group per line; also compute Fst between the groups");
    h.line("--whole", "FILE", "BED of regions compared as whole sequences, e.g. centromeres");
    h.line("--skip", "FILE", "BED of regions to leave out");
    h.line("-p, --prefix", "STR", "prefix of the output files in 02-result/ [" + d.win.prefix + "]");
    h.line("", "", " * <prefix>.{cal,ins,win,fst}.bed.gz");
    h.line("", "", " * <prefix>.html");
    h.blank();
    if (advanced) {
        h.section("Index options");
        h.line("-k, --kmer", "INT", "k-mer length of the minimizers [19]");
        h.line("-w, --window", "INT", "minimizer window [19]");
        h.blank();
    }
    h.section("Alignment options");
    h.line("-x, --preset", "STR", "minimap2 preset: asm5, asm10 or asm20 [" + d.preset + "]");
    if (advanced) {
        h.line("-z, --zdrop", "INT", "stop extending an alignment where its score drops INT below the best [200]");
        h.line("-K, --batch", "NUM", "minibatch size for alignment [" + format_bases(d.batch) + "]");
        h.line("--min_freq", "FLOAT", "ignore the most repetitive FLOAT fraction of minimizers [" + format_float(d.min_freq) + "]");
        h.line("--max_occ", "INT", "ignore minimizers seen more than INT times [" + std::to_string(d.max_occ) + "]");
    }
    h.blank();
    h.section("Diversity options");
    h.line("--ins", "", "also compute the diversity of inserted sequences");
    h.line("--win_size", "INT", "window size in bp [" + std::to_string(d.win.win_size) + "]");
    h.line("--win_step", "INT", "step size in bp [" + std::to_string(d.win.win_step) + "]");
    if (advanced) {
        h.blank();
        h.section("Syntenic options");
        h.line("--min_iden", "FLOAT", "min identity of a syntenic block [" + format_float(d.min_iden) + "]");
        h.line("--whole_cov", "FLOAT", "min share of two --whole sequences in syntenic blocks to count as syntenic [" + format_float(d.whole_cov) + "]");
        h.line("--max_tests", "INT", "test each base against at most INT representatives; 0: no limit [" + std::to_string(d.max_tests) + "]");
        h.line("--max_pairs", "INT", "representatives to align each sequence to; 0: all [" + std::to_string(d.max_pairs) + "]");
        h.line("--win_flank", "INT", "after the first alignment, align only INT bp around the tested bases; 0 aligns whole sequences [" + std::to_string(d.win_flank) + "]");
    }
    h.blank();
    h.section("General options");
    h.line("-t, --threads", "INT", "number of threads [" + std::to_string(d.threads) + "]");
    h.line("--resume", "", "reuse the files an earlier run finished");
    h.line("-d, --debug", "", "print debug messages");
    h.line("-h, --help", "", "show this help");
    h.line("-H, --advanced", "", "also show the advanced options");
    h.print(out);
}

void print_window_help(std::ostream& out) {
    const WindowOpt d;
    out << "Usage: " << program::name << " window -i FILE [options]\n\n";
    out << "Average syntenic diversity in sliding windows\n\n";
    HelpPrinter h;
    h.section("Input/Output");
    h.line("-i, --input", "FILE", "<prefix>.cal.bed.gz from cal");
    h.line("-o, --output", "FILE", "output file [" + d.output + "]");
    h.blank();
    h.section("Diversity options");
    h.line("--win_size", "INT", "window size in bp [" + std::to_string(d.win_size) + "]");
    h.line("--win_step", "INT", "step size in bp [" + std::to_string(d.win_step) + "]");
    h.blank();
    h.section("General options");
    h.line("-h, --help", "", "show this help");
    h.print(out);
}

// Exit on an unknown option or a missing value.
void check_option(int c, char** av) {
    if (c == ':' || (optarg && optarg[0] == '-' && optarg[1] != '\0' && optarg == av[optind - 1])) {
        error_stream() << av[optind - (c == ':' ? 1 : 2)] << " needs a value\n";
        std::exit(1);
    }
    if (c == '?') {
        error_stream() << "unknown option '" << (optopt ? std::string("-") + char(optopt) : std::string(av[optind - 1])) << "'\n";
        std::exit(1);
    }
}

// The values of a list option, up to the next option.
void read_values(int ac, char** av, std::vector<std::string>& values) {
    values.push_back(optarg);
    while (optind < ac && av[optind][0] != '-') values.push_back(av[optind++]);
}

int64_t parse_int(const char* name, const char* s, int64_t lo, int64_t hi) {
    char* end;
    errno = 0;
    const long long x = std::strtoll(s, &end, 10);
    if (end == s || *end != '\0' || errno == ERANGE || x < lo || x > hi) {
        error_stream() << name << " needs an integer from " << lo << " to " << hi << ", not '" << s << "'\n";
        std::exit(1);
    }
    return x;
}

double parse_fraction(const char* name, const char* s, bool one = false) {
    char* end;
    const double x = std::strtod(s, &end);
    if (end == s || *end != '\0' || !(x >= 0.0 && (x < 1.0 || (one && x == 1.0)))) {
        error_stream() << name << " needs a number from 0 to " << (one ? "1" : "below 1") << ", not '" << s << "'\n";
        std::exit(1);
    }
    return x;
}

// A base count with an optional K/M/G suffix, as in minimap2.
int64_t parse_bases(const char* name, const char* s) {
    char* end;
    double x = std::strtod(s, &end);
    if (end != s && (*end == 'G' || *end == 'g')) x *= 1e9, ++end;
    else if (end != s && (*end == 'M' || *end == 'm')) x *= 1e6, ++end;
    else if (end != s && (*end == 'K' || *end == 'k')) x *= 1e3, ++end;
    if (end == s || *end != '\0' || !(x >= 1.0 && x <= 4e18)) {
        error_stream() << name << " needs 1 to 4e18 bases (K/M/G suffix allowed), not '" << s << "'\n";
        std::exit(1);
    }
    return static_cast<int64_t>(x + .499);
}

Command parse_cal(int argc, char** argv) {
    static const option longopts[] = {
        {"reference", required_argument, nullptr, 'r'},
        {"genomes", required_argument, nullptr, 'g'},
        {"groups", required_argument, nullptr, OPT_GROUPS},
        {"whole", required_argument, nullptr, OPT_WHOLE},
        {"skip", required_argument, nullptr, OPT_SKIP},
        {"prefix", required_argument, nullptr, 'p'},
        {"kmer", required_argument, nullptr, 'k'},
        {"window", required_argument, nullptr, 'w'},
        {"preset", required_argument, nullptr, 'x'},
        {"zdrop", required_argument, nullptr, 'z'},
        {"batch", required_argument, nullptr, 'K'},
        {"min_freq", required_argument, nullptr, OPT_MIN_FREQ},
        {"max_occ", required_argument, nullptr, OPT_MAX_OCC},
        {"ins", no_argument, nullptr, OPT_INS},
        {"win_size", required_argument, nullptr, OPT_WIN_SIZE},
        {"win_step", required_argument, nullptr, OPT_WIN_STEP},
        {"min_iden", required_argument, nullptr, OPT_MIN_IDEN},
        {"whole_cov", required_argument, nullptr, OPT_WHOLE_COV},
        {"max_tests", required_argument, nullptr, OPT_MAX_TESTS},
        {"max_pairs", required_argument, nullptr, OPT_MAX_PAIRS},
        {"win_flank", required_argument, nullptr, OPT_WIN_FLANK},
        {"threads", required_argument, nullptr, 't'},
        {"resume", no_argument, nullptr, OPT_RESUME},
        {"debug", no_argument, nullptr, 'd'},
        {"help", no_argument, nullptr, 'h'},
        {"advanced", no_argument, nullptr, 'H'},
        {nullptr, 0, nullptr, 0}
    };
    Command cmd;
    CalOpt& opt = cmd.opt;
    const int ac = argc - 1;
    char** av = argv + 1;
    if (ac < 2) {
        print_cal_help(diagnostic_stream(), false);
        cmd.status = 1;
        return cmd;
    }
    int c;
    while ((c = getopt_long(ac, av, "+:r:g:p:k:w:x:z:K:t:dhH", longopts, nullptr)) != -1) {
        check_option(c, av);
        switch (c) {
        case 'r': opt.reference = optarg; break;
        case 'g': read_values(ac, av, opt.genomes); break;
        case OPT_GROUPS: opt.groups = optarg; break;
        case OPT_WHOLE: opt.whole = optarg; break;
        case OPT_SKIP: opt.skip = optarg; break;
        case 'p': opt.win.prefix = optarg; break;
        case 'k': opt.k = parse_int("-k", optarg, 1, 28); break;
        case 'w': opt.w = parse_int("-w", optarg, 1, 255); break;
        case 'x':
            opt.preset = optarg;
            if (opt.preset != "asm5" && opt.preset != "asm10" && opt.preset != "asm20") {
                error_stream() << "-x needs asm5, asm10 or asm20, not '" << opt.preset << "'\n";
                std::exit(1);
            }
            break;
        case 'z': opt.zdrop = parse_int("-z", optarg, 0, INT32_MAX); break;
        case 'K': opt.batch = parse_bases("-K", optarg); break;
        case OPT_MIN_FREQ: opt.min_freq = parse_fraction("--min_freq", optarg); break;
        case OPT_MAX_OCC: opt.max_occ = parse_int("--max_occ", optarg, 1, INT32_MAX); break;
        case OPT_INS: opt.ins = true; break;
        case OPT_WIN_SIZE: opt.win.win_size = parse_int("--win_size", optarg, 1, INT32_MAX); break;
        case OPT_WIN_STEP: opt.win.win_step = parse_int("--win_step", optarg, 1, INT32_MAX); break;
        case OPT_MIN_IDEN: opt.min_iden = parse_fraction("--min_iden", optarg); break;
        case OPT_WHOLE_COV: opt.whole_cov = parse_fraction("--whole_cov", optarg, true); break;
        case OPT_MAX_TESTS: opt.max_tests = parse_int("--max_tests", optarg, 0, INT32_MAX); break;
        case OPT_MAX_PAIRS: opt.max_pairs = parse_int("--max_pairs", optarg, 0, INT32_MAX); break;
        case OPT_WIN_FLANK: opt.win_flank = parse_int("--win_flank", optarg, 0, INT32_MAX); break;
        case 't': opt.threads = parse_int("-t", optarg, 1, INT32_MAX); break;
        case OPT_RESUME: opt.resume = true; break;
        case 'd': opt.debug = true; break;
        case 'h': print_cal_help(output_stream(), false); return cmd;
        case 'H': print_cal_help(output_stream(), true); return cmd;
        }
    }
    if (optind < ac) {
        error_stream() << "unexpected argument '" << av[optind] << "'\n";
        std::exit(1);
    }
    if (opt.reference.empty()) {
        error_stream() << "-r is required: give the reference genome FASTA\n";
        std::exit(1);
    }
    if (opt.genomes.empty()) {
        error_stream() << "-g is required: give the genome FASTA files\n";
        std::exit(1);
    }
    if (opt.win.prefix.find('/') != std::string::npos) {
        error_stream() << "-p needs a name without '/': the output files go to 02-result/\n";
        std::exit(1);
    }
    cmd.kind = Command::CAL;
    return cmd;
}

Command parse_window(int argc, char** argv) {
    static const option longopts[] = {
        {"input", required_argument, nullptr, 'i'},
        {"output", required_argument, nullptr, 'o'},
        {"win_size", required_argument, nullptr, OPT_WIN_SIZE},
        {"win_step", required_argument, nullptr, OPT_WIN_STEP},
        {"help", no_argument, nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };
    Command cmd;
    WindowOpt& opt = cmd.opt.win;
    const int ac = argc - 1;
    char** av = argv + 1;
    if (ac < 2) {
        print_window_help(diagnostic_stream());
        cmd.status = 1;
        return cmd;
    }
    int c;
    while ((c = getopt_long(ac, av, "+:i:o:h", longopts, nullptr)) != -1) {
        check_option(c, av);
        switch (c) {
        case 'i': opt.input = optarg; break;
        case 'o': opt.output = optarg; break;
        case OPT_WIN_SIZE: opt.win_size = parse_int("--win_size", optarg, 1, INT32_MAX); break;
        case OPT_WIN_STEP: opt.win_step = parse_int("--win_step", optarg, 1, INT32_MAX); break;
        case 'h': print_window_help(output_stream()); return cmd;
        }
    }
    if (optind < ac) {
        error_stream() << "unexpected argument '" << av[optind] << "'\n";
        std::exit(1);
    }
    if (opt.input.empty()) {
        error_stream() << "-i is required: give the <prefix>.cal.bed.gz of cal\n";
        std::exit(1);
    }
    cmd.kind = Command::WINDOW;
    return cmd;
}

}

Command parse_command(int argc, char** argv) {
    opterr = 0, optind = 0;
    const std::string name = argc > 1 ? argv[1] : "";
    if (name == "cal" || name == "window") {
        Command cmd = name == "cal" ? parse_cal(argc, argv) : parse_window(argc, argv);
        cmd.opt.win.command = program::cmdline(argc, argv);
        return cmd;
    }
    Command cmd;
    if (name == "-h" || name == "--help" || name == "-H" || name == "--advanced") {
        print_help(output_stream(), name == "-H" || name == "--advanced");
        return cmd;
    }
    if (name == "--version") {
        output_stream() << program::version << '\n';
        return cmd;
    }
    if (!name.empty()) error_stream() << "unknown command '" << name << "'\n\n";
    print_help(diagnostic_stream(), false);
    cmd.status = 1;
    return cmd;
}
