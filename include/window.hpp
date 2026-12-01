#pragma once
#include <cctype>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "GzChunkReader.hpp"
#include "logger.hpp"
#include "save.hpp"

using namespace std;

namespace Window
{
    // Statistics by window
    class WINDOW
    {
    private:
        // chromosome length
        map<string, uint32_t> refLenMap_;  // map<chr, length>

        // cal calculated score
        string calFileName_;

        // output file
        string outputFileName_;

        // window and step size
        uint32_t windowSize_;
        uint32_t stepSize_;

        // index of cal
        map<string, vector<double> > chrScoreVecMap_;  // map<chr, vector<score> >

    public:
        // Window division and average score
        map<string, vector<tuple<uint32_t, uint32_t, double> > > chrWinInfoTupVecMap_;  // map<chr, vector<tuple<start, end, score> > >

        WINDOW(
            const map<string, uint32_t>& refLenMap,
            const string& calFileName,
            string outputFileName = "",
            uint32_t windowSize = 5000,
            uint32_t stepSize = 1000
        )
        {
            refLenMap_ = refLenMap;
            calFileName_ = calFileName;
            outputFileName_ = outputFileName;
            windowSize_ = windowSize;
            stepSize_ = stepSize;
        }
        ~WINDOW() {}

        // Make the windows of every chromosome.
        int build_windows() {

            for (const auto& [chromosome, length] : refLenMap_) {
                // variable binding
                auto& WinInfoTupVec = chrWinInfoTupVecMap_[chromosome];

                // Step count (64-bit, so large window and step sizes cannot wrap)
                const uint64_t stepsNumber = (static_cast<uint64_t>(length) + stepSize_ - 1) / stepSize_;

                // Make step size dictionary
                for (uint64_t i = 0; i < stepsNumber; i++) {
                    const uint64_t stepStart = i * stepSize_ + 1;
                    const uint64_t stepEnd = stepStart + windowSize_ - 1;
                    // Cannot exceed chromosome length
                    WinInfoTupVec.push_back(make_tuple(static_cast<uint32_t>(stepStart), static_cast<uint32_t>(min<uint64_t>(stepEnd, length)), 0.0));

                    // The last window and the position is less than the chromosome length
                    if (i == stepsNumber - 1 && stepEnd < length) {
                        WinInfoTupVec.push_back(make_tuple(static_cast<uint32_t>(stepEnd + 1), length, 0.0));
                    }
                }
            }

            return 0;
        }


        // Read the syntenic diversity of every position from the cal output.
        int load_scores()
        {

            string chromosome;
            uint32_t length = 0;

            // variable binding
            vector<double>* ScoreVec = nullptr;

            // open file
            GzChunkReader GzChunkReaderClass(calFileName_);
            // read line
            string line;
            while (GzChunkReaderClass.read_line(line)) {
                // Skip empty lines
                if (line.empty() || line[0] == '#') {
                    continue;
                }

                // split
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                // Check the number of columns
                if (lineVec.size() != 5) {
                    throw runtime_error("'" + calFileName_ + "' must have five columns.");
                }

                string chromosomeTmp = lineVec[0];  // temporary chromosome number
                uint32_t position = stoul(lineVec[1]);  // loci
                string scoreS = lineVec[4];

                // Check if it is a number
                if (!isdigit(scoreS[0])) {
                    throw runtime_error("'" + calFileName_ + "': non-numeric value '" + scoreS + "' in column 5.");
                }

                if (chromosomeTmp != chromosome) {
                    chromosome = chromosomeTmp;

                    // Check if the chromosome is in the reference genome
                    if (refLenMap_.find(chromosome) == refLenMap_.end()) {
                        throw runtime_error("the reference genome does not contain '" + chromosome + "'.");
                    }

                    length = refLenMap_[chromosome];

                    // initialization (a chromosome seen again keeps its scores)
                    ScoreVec = &chrScoreVecMap_.try_emplace(chromosome, length, 0.0).first->second;
                }

                if (position < 1 || position > length) {
                    throw runtime_error("'" + calFileName_ + "': position " + to_string(position) + " is outside " + chromosome + " (1-" + to_string(length) + ").");
                }

                // Assignment (positions are 1-based)
                (*ScoreVec)[position - 1] = stod(scoreS);
            }

            return 0;
        }


        // The mean of v[start_index..end_index] (0-based, inclusive).
        double average(const vector<double>& v, uint32_t start_index, uint32_t end_index)
        {
            auto first = v.begin() + start_index;
            auto last = v.begin() + end_index + 1;
            double sum = accumulate(first, last, 0.0);
            return sum / (end_index - start_index + 1);
        }


        // Compute the mean of every window.
        int average_windows() {

            for (auto& [chromosome, WinInfoTupVec] : chrWinInfoTupVecMap_) {  // map<chr, vector<tuple<start, end, score> > >
                if (WinInfoTupVec.empty()) continue;  // an empty chromosome has no windows

                // Score vector map<chr, vector<score> > corresponding to the chromosome
                const auto findIter = chrScoreVecMap_.find(chromosome);
                if (findIter == chrScoreVecMap_.end()) {
                    throw runtime_error("'" + calFileName_ + "' has no scores for " + chromosome + " of the reference genome.");
                }
                const auto& ScoreVec = findIter->second;

                for (auto& WinInfoTup : WinInfoTupVec) {  // vector<tuple<start, end, score> >
                    get<2>(WinInfoTup) = average(ScoreVec, get<0>(WinInfoTup) - 1, get<1>(WinInfoTup) - 1);
                }
            }

            return 0;
        }


        // Write the windows: chromosome, start, end and mean.
        int save_result() {

            SAVE SAVEClass(outputFileName_);

            stringstream outStream; // Use stringstream instead of string concatenation
            static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // Cache size is 10mb
            outStream << "#CHROM\tSTART\tEND\tSyntenic_Diversity\n";

            for (auto& [chromosome, WinInfoTupVec] : chrWinInfoTupVecMap_) {  // map<chr, vector<tuple<start, end, score> > >
                for (auto& WinInfoTup : WinInfoTupVec) {  // vector<tuple<start, end, score> >
                    outStream << chromosome << "\t" << get<0>(WinInfoTup) << "\t" << get<1>(WinInfoTup) << "\t"
                            << get<2>(WinInfoTup) << "\n";
                    if (outStream.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                        string outTxt = outStream.str();
                        SAVEClass.save(outTxt);
                        // Clear stringstream
                        outStream.str(string());
                        outStream.clear();
                    }
                }

                if (outStream.tellp() > 0) {  // Write for the last time
                    string outTxt = outStream.str();
                    SAVEClass.save(outTxt);
                    // Clear stringstream
                    outStream.str(string());
                    outStream.clear();
                }
            }
            SAVEClass.close();
            return 0;
        }
    };
}
