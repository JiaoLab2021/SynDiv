#include "../include/options.hpp"

#include <cctype>
#include <climits>
#include <getopt.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "../include/HelpPrinter.hpp"
#include "../include/ProgramMetadata.hpp"
#include "../include/logger.hpp"

using namespace std;

namespace syndiv {

void print_help(ostream& out, const char* executable) {
    out << "Usage: " << executable << " <command> [options]\n\n";
    out << program::description << "\n\n";
    out << "Version: " << program::version << '\n';
    out << "Date: " << program::build_date << '\n';
    out << "Author: " << program::author << '\n';
    out << "Contact: " << program::email << "\n\n";

    HelpPrinter help;
    help.section("Commands");
    help.line("multiinter", "", "find the syntenic intervals (SYNAL) shared by the syri.out files");
    help.line("coor", "", "find the query coordinates of the shared syntenic intervals");
    help.line("no_syn", "", "find the non-syntenic coordinates of the query genomes");
    help.line("cal", "", "compute syntenic diversity at each reference position");
    help.line("window", "", "average syntenic diversity in sliding windows");
    help.line("Fst", "", "compute syntenic Fst between subgroups");
    help.blank();
    help.section("General options");
    help.line("-h, --help", "", "show this help");
    help.line("--version", "", "show the program version");
    help.print(out);
}

namespace {

// Codes of the long options that have no short form.
enum : int { OPT_DEBUG = 256, OPT_COOR, OPT_NO_SYN, OPT_SYRI_OUTS, OPT_ALIGNS, OPT_LENGTHS, OPT_BUFFER, OPT_FAST };

using HelpFunction = void (*)(ostream&, const char*);

// Read a whole number in [minValue, maxValue]; throws std::logic_error otherwise.
uint32_t parse_uint(const char* text, uint32_t minValue, uint32_t maxValue) {
    const string value(text);
    if (value.empty() || value.find_first_not_of("0123456789") != string::npos) throw invalid_argument(value);
    const unsigned long number = stoul(value);
    if (number < minValue || number > maxValue) throw out_of_range(value);
    return static_cast<uint32_t>(number);
}

// The name of an option as typed, for error messages.
string option_name(const struct option* long_options, int code) {
    if (code < 128 && isalpha(code)) return string("-") + static_cast<char>(code);
    for (const struct option* entry = long_options; entry->name != nullptr; ++entry) {
        if (entry->val == code) return string("--") + entry->name;
    }
    return string(1, static_cast<char>(code));
}

// Add the value of a list option and the words after it up to the next option; throws when the value is missing.
void read_values(int argc, char** argv, vector<string>& values) {
    if (optarg[0] == '\0' || (optarg[0] == '-' && optarg == argv[optind - 1])) throw invalid_argument(optarg);
    values.push_back(optarg);
    while (optind < argc && argv[optind][0] != '-') values.push_back(argv[optind++]);
}

// Report a wrong command line with the command's help and return the failed result.
ParseResult& reject(ParseResult& result, HelpFunction help, const char* executable, const string& message) {
    if (!message.empty()) error_stream() << "Parameter error: " << message << "\n\n";
    help(diagnostic_stream(), executable);
    result.status = 1;
    return result;
}

void help_multiinter(ostream& out, const char* executable) {
    out << "Usage: " << executable << " multiinter -i FILE FILE ... [options]\n\n";
    out << "find the syntenic intervals (SYNAL) shared by the syri.out files\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("-i, --inputs", "FILE ...", "syri.out files, one per sample");
    help.line("-n, --names", "STR ...", "sample names, one per -i file [taken from the file names]");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("General options");
    help.line("--debug", "", "print debug messages");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

void help_coor(ostream& out, const char* executable) {
    const CoorOptions defaults;
    out << "Usage: " << executable << " coor -s FILE -i FILE FILE ... [options]\n\n";
    out << "find the query coordinates of the shared syntenic intervals\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("-s, --syn", "FILE", "shared syntenic intervals, output of 'SynDiv_c multiinter'");
    help.line("-i, --inputs", "FILE ...", "show-aligns files (.aligns), one per sample");
    help.line("-n, --names", "STR ...", "sample names, one per -i file [taken from the file names]");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("General options");
    help.line("-t, --threads", "INT", "number of threads [" + to_string(defaults.threads) + "]");
    help.line("--debug", "", "print debug messages");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

void help_no_syn(ostream& out, const char* executable) {
    out << "Usage: " << executable << " no_syn --coor FILE --lengths FILE FILE ... [options]\n\n";
    out << "find the non-syntenic coordinates of the query genomes\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("--coor", "FILE", "syntenic coordinates, output of 'SynDiv_c coor'");
    help.line("--lengths", "FILE ...", "chromosome lengths of the query genomes (chr<TAB>length), one per sample");
    help.line("-n, --names", "STR ...", "sample names, one per --lengths file [taken from the file names]");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("General options");
    help.line("--debug", "", "accepted; no debug messages in this command");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

void help_cal(ostream& out, const char* executable) {
    const CalOptions defaults;
    out << "Usage: " << executable << " cal -r FILE --coor FILE --no_syn FILE --syri_outs FILE --aligns FILE FILE ... [options]\n\n";
    out << "compute syntenic diversity at each reference position (insertions go to <output>.ins)\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("-r, --reference", "FILE", "reference FASTA");
    help.line("--coor", "FILE", "syntenic coordinates, output of 'SynDiv_c coor'");
    help.line("--no_syn", "FILE", "non-syntenic coordinates, output of 'SynDiv_c no_syn'");
    help.line("--syri_outs", "FILE", "sample-pair synteny, output of 'SynDiv_p' (sample1<TAB>sample2<TAB>*.syn.out)");
    help.line("--aligns", "FILE ...", "show-aligns files (.aligns), one per sample");
    help.line("-n, --names", "STR ...", "sample names, one per --aligns file [taken from the file names]");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("General options");
    help.line("-t, --threads", "INT", "number of threads [" + to_string(defaults.threads) + "]");
    help.line("--buffer", "INT", "read buffer per input file in MB [" + to_string(defaults.buffer_mb) + "]");
    help.line("--fast", "", "faster, uses more memory");
    help.line("--debug", "", "print debug messages and use one thread");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

void help_window(ostream& out, const char* executable) {
    const WindowOptions defaults;
    out << "Usage: " << executable << " window -r FILE -i FILE [options]\n\n";
    out << "average syntenic diversity in sliding windows\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("-r, --reference", "FILE", "reference FASTA");
    help.line("-i, --input", "FILE", "syntenic diversity, output of 'SynDiv_c cal'");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("Windows");
    help.line("-w, --window", "INT", "window size in bp [" + to_string(defaults.window_size) + "]");
    help.line("-s, --step", "INT", "step size in bp [" + to_string(defaults.step_size) + "]");
    help.blank();
    help.section("General options");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

void help_fst(ostream& out, const char* executable) {
    out << "Usage: " << executable << " Fst -c FILE FILE FILE ... [options]\n\n";
    out << "compute syntenic Fst between subgroups\n\n";
    HelpPrinter help;
    help.section("Input/output");
    help.line("-c, --cal", "FILE ...", "outputs of 'SynDiv_c cal': one per subgroup and one of the whole group (the file with the most genomes)");
    help.line("-o, --output", "FILE", "output file [stdout]");
    help.blank();
    help.section("General options");
    help.line("-h, --help", "", "show this help");
    help.print(out);
}

// Check what every command needs after its options: at least one option and no stray words.
bool check_rest(ParseResult& result, HelpFunction help, int argc, char** argv) {
    if (argc <= 2) {
        reject(result, help, argv[0], "");
        return false;
    }
    if (optind < argc - 1) {
        reject(result, help, argv[0], "unexpected argument '" + string(argv[optind + 1]) + "'.");
        return false;
    }
    return true;
}

// Check that -n, when given, names every input file.
bool check_names(ParseResult& result, HelpFunction help, char** argv, const vector<string>& names, const vector<string>& files, const string& option) {
    if (names.empty() || names.size() == files.size()) return true;
    reject(result, help, argv[0], "-n gives " + to_string(names.size()) + " names for " + to_string(files.size()) + " " + option + " files.");
    return false;
}

ParseResult parse_multiinter(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Multiinter;
    MultiinterOptions& options = result.config.multiinter;
    static const struct option long_options[] = {
        {"inputs", required_argument, 0, 'i'},
        {"names", required_argument, 0, 'n'},
        {"output", required_argument, 0, 'o'},
        {"debug", no_argument, 0, OPT_DEBUG},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "i:n:o:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'i': read_values(argc - 1, argv + 1, options.syri_files); break;
            case 'n': read_values(argc - 1, argv + 1, options.names); break;
            case 'o': options.output_file = optarg; break;
            case OPT_DEBUG: result.config.debug = true; break;
            case 'h': help_multiinter(output_stream(), argv[0]); return result;
            default: return reject(result, help_multiinter, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_multiinter, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_multiinter, argc, argv)) return result;
    if (options.syri_files.size() < 2) return reject(result, help_multiinter, argv[0], "-i needs at least two syri.out files.");
    if (!check_names(result, help_multiinter, argv, options.names, options.syri_files, "-i")) return result;
    result.run = true;
    return result;
}

ParseResult parse_coor(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Coor;
    CoorOptions& options = result.config.coor;
    static const struct option long_options[] = {
        {"syn", required_argument, 0, 's'},
        {"inputs", required_argument, 0, 'i'},
        {"names", required_argument, 0, 'n'},
        {"output", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"debug", no_argument, 0, OPT_DEBUG},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "s:i:n:o:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 's': options.syn_file = optarg; break;
            case 'i': read_values(argc - 1, argv + 1, options.aligns_files); break;
            case 'n': read_values(argc - 1, argv + 1, options.names); break;
            case 'o': options.output_file = optarg; break;
            case 't': options.threads = parse_uint(optarg, 1, INT_MAX); break;
            case OPT_DEBUG: result.config.debug = true; break;
            case 'h': help_coor(output_stream(), argv[0]); return result;
            default: return reject(result, help_coor, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_coor, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_coor, argc, argv)) return result;
    if (options.syn_file.empty()) return reject(result, help_coor, argv[0], "-s is required.");
    if (options.aligns_files.size() < 2) return reject(result, help_coor, argv[0], "-i needs at least two .aligns files.");
    if (!check_names(result, help_coor, argv, options.names, options.aligns_files, "-i")) return result;
    result.run = true;
    return result;
}

ParseResult parse_no_syn(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::NoSyn;
    NoSynOptions& options = result.config.no_syn;
    static const struct option long_options[] = {
        {"coor", required_argument, 0, OPT_COOR},
        {"lengths", required_argument, 0, OPT_LENGTHS},
        {"names", required_argument, 0, 'n'},
        {"output", required_argument, 0, 'o'},
        {"debug", no_argument, 0, OPT_DEBUG},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "n:o:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case OPT_COOR: options.coor_file = optarg; break;
            case OPT_LENGTHS: read_values(argc - 1, argv + 1, options.length_files); break;
            case 'n': read_values(argc - 1, argv + 1, options.names); break;
            case 'o': options.output_file = optarg; break;
            case OPT_DEBUG: result.config.debug = true; break;
            case 'h': help_no_syn(output_stream(), argv[0]); return result;
            default: return reject(result, help_no_syn, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_no_syn, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_no_syn, argc, argv)) return result;
    if (options.coor_file.empty()) return reject(result, help_no_syn, argv[0], "--coor is required.");
    if (options.length_files.size() < 2) return reject(result, help_no_syn, argv[0], "--lengths needs at least two length files.");
    if (!check_names(result, help_no_syn, argv, options.names, options.length_files, "--lengths")) return result;
    result.run = true;
    return result;
}

ParseResult parse_cal(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Cal;
    CalOptions& options = result.config.cal;
    static const struct option long_options[] = {
        {"reference", required_argument, 0, 'r'},
        {"coor", required_argument, 0, OPT_COOR},
        {"no_syn", required_argument, 0, OPT_NO_SYN},
        {"syri_outs", required_argument, 0, OPT_SYRI_OUTS},
        {"aligns", required_argument, 0, OPT_ALIGNS},
        {"names", required_argument, 0, 'n'},
        {"output", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"buffer", required_argument, 0, OPT_BUFFER},
        {"fast", no_argument, 0, OPT_FAST},
        {"debug", no_argument, 0, OPT_DEBUG},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "r:n:o:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'r': options.reference_file = optarg; break;
            case OPT_COOR: options.coor_file = optarg; break;
            case OPT_NO_SYN: options.no_syn_file = optarg; break;
            case OPT_SYRI_OUTS: options.syri_config_file = optarg; break;
            case OPT_ALIGNS: read_values(argc - 1, argv + 1, options.aligns_files); break;
            case 'n': read_values(argc - 1, argv + 1, options.names); break;
            case 'o': options.output_file = optarg; break;
            case 't': options.threads = parse_uint(optarg, 1, INT_MAX); break;
            case OPT_BUFFER: options.buffer_mb = parse_uint(optarg, 1, 2047); break;
            case OPT_FAST: options.fast = true; break;
            case OPT_DEBUG: result.config.debug = true; break;
            case 'h': help_cal(output_stream(), argv[0]); return result;
            default: return reject(result, help_cal, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_cal, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_cal, argc, argv)) return result;
    if (options.reference_file.empty()) return reject(result, help_cal, argv[0], "-r is required.");
    if (options.coor_file.empty()) return reject(result, help_cal, argv[0], "--coor is required.");
    if (options.no_syn_file.empty()) return reject(result, help_cal, argv[0], "--no_syn is required.");
    if (options.syri_config_file.empty()) return reject(result, help_cal, argv[0], "--syri_outs is required.");
    if (options.aligns_files.size() < 2) return reject(result, help_cal, argv[0], "--aligns needs at least two .aligns files.");
    if (!check_names(result, help_cal, argv, options.names, options.aligns_files, "--aligns")) return result;
    result.run = true;
    return result;
}

ParseResult parse_window(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Window;
    WindowOptions& options = result.config.window;
    static const struct option long_options[] = {
        {"reference", required_argument, 0, 'r'},
        {"input", required_argument, 0, 'i'},
        {"output", required_argument, 0, 'o'},
        {"window", required_argument, 0, 'w'},
        {"step", required_argument, 0, 's'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "r:i:o:w:s:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'r': options.reference_file = optarg; break;
            case 'i': options.cal_file = optarg; break;
            case 'o': options.output_file = optarg; break;
            case 'w': options.window_size = parse_uint(optarg, 1, UINT32_MAX); break;
            case 's': options.step_size = parse_uint(optarg, 1, UINT32_MAX); break;
            case 'h': help_window(output_stream(), argv[0]); return result;
            default: return reject(result, help_window, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_window, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_window, argc, argv)) return result;
    if (options.reference_file.empty()) return reject(result, help_window, argv[0], "-r is required.");
    if (options.cal_file.empty()) return reject(result, help_window, argv[0], "-i is required.");
    result.run = true;
    return result;
}

ParseResult parse_fst(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Fst;
    FstOptions& options = result.config.fst;
    static const struct option long_options[] = {
        {"cal", required_argument, 0, 'c'},
        {"output", required_argument, 0, 'o'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    while ((c = getopt_long(argc - 1, argv + 1, "c:o:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'c': read_values(argc - 1, argv + 1, options.cal_files); break;
            case 'o': options.output_file = optarg; break;
            case 'h': help_fst(output_stream(), argv[0]); return result;
            default: return reject(result, help_fst, argv[0], "");
            }
        } catch (const logic_error&) {
            return reject(result, help_fst, argv[0], option_name(long_options, c) + ". Invalid value '" + optarg + "'.");
        }
    }
    if (!check_rest(result, help_fst, argc, argv)) return result;
    if (options.cal_files.size() < 3) return reject(result, help_fst, argv[0], "-c needs at least three files: two or more subgroups and the whole group.");
    result.run = true;
    return result;
}

}

ParseResult parse_command(int argc, char** argv) {
    const string command = argv[1];
    if (command == "multiinter") return parse_multiinter(argc, argv);
    if (command == "coor") return parse_coor(argc, argv);
    if (command == "no_syn") return parse_no_syn(argc, argv);
    if (command == "cal") return parse_cal(argc, argv);
    if (command == "window") return parse_window(argc, argv);
    if (command == "Fst") return parse_fst(argc, argv);

    error_stream() << command << ": command not found\n\n";
    print_help(diagnostic_stream(), argv[0]);
    ParseResult result;
    result.status = 1;
    return result;
}

}
