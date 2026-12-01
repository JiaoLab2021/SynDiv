#include <exception>
#include <iomanip>
#include <string>

#include "include/Fst.hpp"
#include "include/ProgramMetadata.hpp"
#include "include/cal.hpp"
#include "include/coor.hpp"
#include "include/get_time.hpp"
#include "include/logger.hpp"
#include "include/multiinter.hpp"
#include "include/no_syn.hpp"
#include "include/options.hpp"
#include "include/sys.hpp"
#include "include/window.hpp"

using namespace std;

namespace {

// The name of an output file in the log.
string output_name(const string& file) { return file.empty() ? "to stdout" : "'" + file + "'"; }

// "1 chromosome", "5 chromosomes".
string count_chromosomes(size_t number) { return to_string(number) + (number == 1 ? " chromosome" : " chromosomes"); }

// Run the parsed command: call its steps in order.
void run_command(const syndiv::Config& config) {
    switch (config.command) {
    case syndiv::Command::Multiinter: {
        const syndiv::MultiinterOptions& options = config.multiinter;
        stage_stream() << "Reading the syntenic intervals of " << options.syri_files.size() << " samples ...\n";
        const auto chrLineSynVecMap = MULTIINTER::load_syn_intervals(options.syri_files, options.names);

        stage_stream() << "Finding the intervals shared by the samples ...\n";
        const auto [outChrStartEndLineVecMap, idxLineMap] = MULTIINTER::find_shared_intervals(chrLineSynVecMap);
        size_t intervals = 0;
        for (const auto& [chromosome, startEndLineVecMap] : outChrStartEndLineVecMap) {
            for (const auto& [start, endLineVec] : startEndLineVecMap) intervals += endLineVec.size();
        }
        log_stream() << "  - Shared intervals: " << format_count(intervals) << " on " << count_chromosomes(outChrStartEndLineVecMap.size()) << '\n';

        stage_stream() << "Writing " << output_name(options.output_file) << " ...\n";
        MULTIINTER::save_result(outChrStartEndLineVecMap, idxLineMap, options.output_file);
        return;
    }
    case syndiv::Command::Coor: {
        const syndiv::CoorOptions& options = config.coor;
        stage_stream() << "Reading the shared syntenic intervals ...\n";
        const auto synLocSampleVecMap = COOR::load_shared_intervals(options.syn_file);

        stage_stream() << "Finding their coordinates on " << options.aligns_files.size() << " query genomes ...\n";
        const auto sampleChrStartSynQryLocMap = COOR::find_qry_syn_coors(options.aligns_files, options.names, synLocSampleVecMap, options.threads);

        stage_stream() << "Writing " << output_name(options.output_file) << " ...\n";
        COOR::save_result(synLocSampleVecMap, sampleChrStartSynQryLocMap, options.output_file);
        return;
    }
    case syndiv::Command::NoSyn: {
        const syndiv::NoSynOptions& options = config.no_syn;
        stage_stream() << "Reading the chromosome lengths of " << options.length_files.size() << " query genomes ...\n";
        NOSYN::LENGTH lengthClass(options.length_files, options.names);
        lengthClass.load_lengths();

        stage_stream() << "Reading the syntenic coordinates ...\n";
        NOSYN::NOSYNCOOR noSynCoor(options.coor_file);
        noSynCoor.load_coor();

        stage_stream() << "Finding the non-syntenic coordinates ...\n";
        noSynCoor.find_no_syn_coor(lengthClass);

        stage_stream() << "Writing " << output_name(options.output_file) << " ...\n";
        noSynCoor.save_result(options.output_file);
        return;
    }
    case syndiv::Command::Cal: {
        const syndiv::CalOptions& options = config.cal;
        const uint32_t threads = config.debug ? 1 : options.threads;
        const size_t bufferSize = static_cast<size_t>(options.buffer_mb) * 1024 * 1024;

        stage_stream() << "Reading the inputs ...\n";
        const auto [alignsMap, insChrStartSampleLociTupMap, sampleSampleSyriMap] = CALNAME::load_cal_inputs(options.names, options.aligns_files, options.no_syn_file, options.syri_config_file);
        CALNAME::SYNCOOR synCoor(options.coor_file);
        synCoor.load_coor();
        if (synCoor.sampleNameVec.empty()) {  // no syntenic row at all: the samples come from --aligns
            synCoor.sampleNameVec.push_back("reference");
            for (const auto& [sample, file] : alignsMap) synCoor.sampleNameVec.push_back(sample);
        }
        const uint32_t allSynNum = synCoor.sampleNameVec.size() * (synCoor.sampleNameVec.size() - 1) / 2;  // n*(n-1)/2
        vector<string> refChrOrder;  // FASTA order, the order of the .aligns sections
        const map<string, uint32_t> refLenMap = CALNAME::read_fasta_lengths(options.reference_file, &refChrOrder);
        uint64_t referenceLength = 0;
        for (const auto& [chromosome, length] : refLenMap) referenceLength += length;
        log_stream() << "  - Genomes: " << synCoor.sampleNameVec.size() << " (the reference and " << options.aligns_files.size() << " samples)\n";
        log_stream() << "  - Reference: " << count_chromosomes(refLenMap.size()) << ", " << format_count(referenceLength) << " bp\n";

        stage_stream() << "Computing syntenic diversity" << (options.fast ? " (fast mode)" : "") << " ...\n";
        if (options.fast) {
            CALNAME::calculate_fast(refLenMap, refChrOrder, synCoor, sampleSampleSyriMap, alignsMap, insChrStartSampleLociTupMap, allSynNum, options.output_file, threads, bufferSize);
        } else {
            CALNAME::calculate(refLenMap, refChrOrder, synCoor, sampleSampleSyriMap, alignsMap, insChrStartSampleLociTupMap, allSynNum, options.output_file, threads, bufferSize);
        }
        return;
    }
    case syndiv::Command::Window: {
        const syndiv::WindowOptions& options = config.window;
        stage_stream() << "Making " << options.window_size << " bp windows every " << options.step_size << " bp ...\n";
        const map<string, uint32_t> refLenMap = CALNAME::read_fasta_lengths(options.reference_file);
        Window::WINDOW windowClass(refLenMap, options.cal_file, options.output_file, options.window_size, options.step_size);
        windowClass.build_windows();
        size_t windows = 0;
        for (const auto& [chromosome, winInfoTupVec] : windowClass.chrWinInfoTupVecMap_) windows += winInfoTupVec.size();
        log_stream() << "  - Windows: " << format_count(windows) << " on " << count_chromosomes(refLenMap.size()) << '\n';

        stage_stream() << "Averaging syntenic diversity in the windows ...\n";
        windowClass.load_scores();
        windowClass.average_windows();

        stage_stream() << "Writing " << output_name(options.output_file) << " ...\n";
        windowClass.save_result();
        return;
    }
    case syndiv::Command::Fst: {
        const syndiv::FstOptions& options = config.fst;
        stage_stream() << "Counting the genomes of each group ...\n";
        Fst::Fst fstClass(options.cal_files, options.output_file);
        fstClass.count_genomes();
        fstClass.open_cal_files();

        stage_stream() << "Computing syntenic Fst, writing " << output_name(options.output_file) << " ...\n";
        fstClass.calculate_fst();
        return;
    }
    }
}

}

// Parse the command line, run one SynDiv_c command and return its exit status.
int main(int argc, char** argv) {
    if (argc < 2) {
        syndiv::print_help(diagnostic_stream(), argv[0]);
        return 1;
    }
    const string command = argv[1];
    if (command == "-h" || command == "--help") {
        syndiv::print_help(output_stream(), argv[0]);
        return 0;
    }
    if (command == "--version") {
        output_stream() << program::version << '\n';
        return 0;
    }
    try {
        const string command_line = program::cmdline(argc, argv);  // before getopt reorders argv
        const syndiv::ParseResult parsed = syndiv::parse_command(argc, argv);
        if (!parsed.run) return parsed.status;
        set_debug(parsed.config.debug);

        const double start_time = realtime();
        log_stream() << "Version: " << program::version << '\n';
        log_stream() << "Date: " << getTime() << '\n';
        log_stream() << "Command: " << command_line << '\n';

        run_command(parsed.config);

        stage_stream() << "Real time: " << fixed << setprecision(3) << (realtime() - start_time)
                       << " sec; CPU: " << cputime() << " sec; Peak RSS: "
                       << peakrss() / 1024.0 / 1024.0 / 1024.0 << " GB\n";
        return 0;
    } catch (const invalid_argument& error) {  // std::stoul on a non-numeric field
        error_stream() << "An input file has a non-numeric value where a number is expected (" << error.what()
                       << "); check that the input files are complete and in the expected format.\n";
        return 1;
    } catch (const out_of_range& error) {  // a number too large, or a name missing from another input (map::at)
        error_stream() << "An input file has a number out of range or a name missing from the other inputs (" << error.what()
                       << "); check that all input files belong to the same reference and samples.\n";
        return 1;
    } catch (const exception& error) {
        error_stream() << error.what() << '\n';
        return 1;
    }
}
