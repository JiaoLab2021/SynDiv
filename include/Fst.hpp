#pragma once
#include <cctype>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "GzChunkReader.hpp"
#include "logger.hpp"
#include "save.hpp"

using namespace std;

namespace Fst {

// Calculate population differentiation index Fst
class Fst {
private:
    // Syntenic diversity results files (SynDiv_c cal)
    vector<string> calFileVec_;

    // Output file
    string outputFileName_;

    // Population number
    map<uint32_t, vector<string> > nFileVecMap_;  // map<population number, vector<syntenic diversity file> >

    vector<string> fileVec_;  // File name
    vector<uint32_t> numberVec_;  // Number of populations
    vector<std::unique_ptr<GzChunkReader> > gzReaderVec_;  // File handle


    // The number of genomes n from the number of genome pairs n(n-1)/2; 0 if states_number is not such a count.
    uint32_t calculateN_(uint32_t states_number) {
        double n = (1 + std::sqrt(1 + 8.0 * states_number)) / 2;
        return n == static_cast<uint32_t>(n) ? static_cast<uint32_t>(n) : 0;
    }

public:
    Fst(
        const vector<string>& calFileVec,
        string outputFileName = ""
    ) {
        calFileVec_ = calFileVec;
        outputFileName_ = outputFileName;
    }
    ~Fst() {}


    // Read the number of genomes of each file from its first data row.
    int count_genomes() {

        for (const auto & calFile : calFileVec_) {
            // open file
            GzChunkReader GzChunkReaderClass(calFile);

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
                    throw runtime_error("'" + calFile + "' must have five columns.");
                }

                // Get the number of states
                uint32_t states_number = stoul(lineVec[2]);

                // Calculate the number of populations
                uint32_t n = calculateN_(states_number);

                if (n == 0) {
                    throw runtime_error("'" + calFile + "': column 3 (" + lineVec[2] + ") is not a number of genome pairs n(n-1)/2.");
                }

                // Save the number of populations
                nFileVecMap_[n].push_back(calFile);

                // Print the number of populations
                log_stream() << "  - " << calFile << ": " << n << " genomes\n";

                break;
            }
        }


        return 0;
    }


    // Open the files: the one with the most genomes is the whole group, the others are the subgroups.
    int open_cal_files() {
        // Number of genomes and files for the total population
        auto maxElement = std::prev(nFileVecMap_.end());
        uint32_t nPopulation = maxElement->first;
        vector<string> populationFileVec = maxElement->second;
        // Check if the number of files under the current group number is greater than 1, if so, report an error
        if (populationFileVec.size() > 1) {
            throw runtime_error("the whole group (" + to_string(nPopulation) + " genomes) must be given by exactly one file, but " + to_string(populationFileVec.size()) + " files have that size.");
        }

        // Subpopulation number and file
        for (auto [n, fileVec] : nFileVecMap_) {
            if (n == nPopulation) {
                continue;
            }

            for (auto file : fileVec) {
                fileVec_.push_back(file);
                numberVec_.push_back(n);
                gzReaderVec_.push_back(std::make_unique<GzChunkReader>(file));
            }
        }

        // Population number and file
        fileVec_.push_back(populationFileVec[0]);
        numberVec_.push_back(nPopulation);
        gzReaderVec_.push_back(std::make_unique<GzChunkReader>(populationFileVec[0]));

        return 0;
    }


    // Read the next data row of a cal output: chromosome, position and diversity.
    tuple<string, uint32_t, double> read_file(string syndivFileName, std::unique_ptr<GzChunkReader>& syndivFileReader) {
        string line;
        while (syndivFileReader->read_line(line)) {
            // Skip empty lines
            if (line.empty() || line[0] == '#') {
                continue;
            }

            // split
            std::istringstream iss(line);
            vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

            // Check the number of columns
            if (lineVec.size() != 5) {
                throw runtime_error("'" + syndivFileName + "' must have five columns.");
            }

            // Location
            string chromosome = lineVec[0];
            uint32_t location = stoul(lineVec[1]);
            // Syntenic diversity
            double syndiv = stod(lineVec[4]);

            return make_tuple(chromosome, location, syndiv);
        }

        return make_tuple("", 0, 0.0);
    }


    // Write the diversity of each subgroup and of the whole group, and the syntenic Fst, at every position.
    int calculate_fst() {

        // ------ Save result ------
        SAVE SAVEClass(outputFileName_);

        stringstream outStream; // Use stringstream instead of string concatenation
        static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // Cache size is 10mb
        outStream << "#CHROM\tPOS\t";
        for (size_t i = 0; i < fileVec_.size() - 1; i++) {
            outStream << fileVec_[i] << "\t";
        }
        outStream << "Population_SynDiv\tSyn_Fst\n";

        // ------ Calculate Fst ------
        uint32_t populationNum = numberVec_.size();  // The number of populations
        uint32_t nPopulation = numberVec_.back();  // Total number of populations
        vector<tuple<string, uint32_t, double> > chrLocSynDivTupVec;  // tuple<chromosome, location, syntenic diversity>
        chrLocSynDivTupVec.resize(populationNum - 1);
        string line;

        while (gzReaderVec_.back()->read_line(line)) {
            // Skip empty lines
            if (line.empty() || line[0] == '#') {
                continue;
            }

            // split
            std::istringstream iss(line);
            vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

            // Check the number of columns
            if (lineVec.size() != 5) {
                throw runtime_error("'" + fileVec_.back() + "' must have five columns.");
            }

            // Location
            string populationChr = lineVec[0];
            uint32_t populationLoc = stoul(lineVec[1]);
            // Syntenic diversity
            double populationSynDiv = stod(lineVec[4]);

            // Syntenic diversity vector
            vector<double> synDivVec(populationNum, 0.0);

            // Subpopulation
            for (size_t i = 0; i < gzReaderVec_.size() - 1; i++) {
                // Chromosome || Location
                while (
                    populationChr != get<0>(chrLocSynDivTupVec[i]) ||
                    populationLoc > get<1>(chrLocSynDivTupVec[i])
                ) {
                    auto [subChr, subLoc, subSynDiv] = read_file(fileVec_[i], gzReaderVec_[i]);
                    // End of the file
                    if (subChr.empty()) {  // EOF
                        chrLocSynDivTupVec[i] = make_tuple("", 0u, 0.0);
                        synDivVec[i] = 0.0;
                        break;
                    }
                    chrLocSynDivTupVec[i] = make_tuple(subChr, subLoc, subSynDiv);
                    synDivVec[i] = subSynDiv;
                }
            }

            synDivVec.back() = populationSynDiv;

            // Calculate Fst
            // Components
            double numerator = 0.0, denominator = 0.0;
            double weightedSubPopTerm = 0.0, subPopTermSum = 0.0;

            // Total Population Term
            double totalTerm = 2 * populationSynDiv * (1 - populationSynDiv);

            // Subpopulation Contributions
            for (size_t i = 0; i < chrLocSynDivTupVec.size(); ++i) {
                auto [subChr, subLoc, subSynDiv] = chrLocSynDivTupVec[i];
                if (subChr != populationChr || subLoc != populationLoc) {
                    continue;
                }

                double subTerm = 2 * subSynDiv * (1 - subSynDiv);
                weightedSubPopTerm += (subTerm * numberVec_[i]) / nPopulation;
                subPopTermSum += subTerm;
            }

            // Numerator and Denominator
            numerator = totalTerm - weightedSubPopTerm;
            denominator = totalTerm;

            double Fst = 0.0;
            if (totalTerm != 0) {
                Fst = (numerator / denominator) + (totalTerm - subPopTermSum);
                if (Fst <= 0) {
                    Fst = 0;
                }
            }

            // ------ Save result ------
            outStream << populationChr << "\t" << populationLoc << "\t";
            for (size_t i = 0; i < synDivVec.size(); i++) {
                outStream << synDivVec[i] << "\t";
            }
            outStream << Fst << "\n";

            if (outStream.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                string outTxt = outStream.str();
                SAVEClass.save(outTxt);
                // Clear stringstream
                outStream.str(string());
                outStream.clear();
            }
        }

        // ------ Save result ------
        if (outStream.tellp() > 0) {  // Write for the last time
            string outTxt = outStream.str();
            SAVEClass.save(outTxt);
            // Clear stringstream
            outStream.str(string());
            outStream.clear();
        }
        SAVEClass.close();

        return 0;
    }
};
}
