#pragma once
#include <cstdint>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "GzChunkReader.hpp"
#include "cal.hpp"
#include "strip_split_join.hpp"

using namespace std;

namespace NOSYN {
    // Chromosome length of all query genomes
    class LENGTH
    {
    private:
        // chromosome length file
        vector<string> lengthsVec_;
        vector<string> lengthsTitles_;

        // Length information for all samples
        unordered_map<string, unordered_map<string, uint32_t> > sampleChrLenMap;  // map<sample, map<chr, chrLen> >
    public:
        LENGTH(
            vector<string> lengthsVec,
            vector<string> lengthsTitles
        ) {
            lengthsVec_ = lengthsVec;
            lengthsTitles_ = lengthsTitles;
        }
        ~LENGTH() {}

        // Read the chromosome lengths of every sample.
        void load_lengths() {
            for (size_t i = 0; i < lengthsVec_.size(); i++) {
                // chromosome length file
                string lengthFileName = lengthsVec_[i];

                // title
                string sampleName = "";


                // If title is included, use the one in the list. If not, extract it based on the file name.
                if (lengthsTitles_.size() > 0) {
                    sampleName = lengthsTitles_[i];
                } else {
                    vector<string> lengthFileNameVec = split(lengthFileName, "/");  // path splitting
                    string baseName = lengthFileNameVec.back();  // file name
                    vector<string> baseNameVec = split(baseName, ".");  // Split by '.'
                    sampleName = baseNameVec[0];  // The sample name is the first element in the list
                }

                // initialize dictionary
                sampleChrLenMap[sampleName];

                // open file
                GzChunkReader GzChunkReaderClass(lengthFileName);
                // read line
                string line;
                while (GzChunkReaderClass.read_line(line)) {
                    // Skip empty lines
                    if (line.empty()) {
                        continue;
                    }

                    // split
                    std::istringstream iss(line);
                    vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                    // Check whether the number of columns meets the requirements
                    if (lineVec.size() != 2) {
                        throw runtime_error("'" + lengthFileName + "': the number of columns is not 2 -> " + line);
                    }

                    // Chromosome number and length information
                    string chromosome = lineVec[0];
                    uint32_t chrLen = stol(lineVec[1]);

                    // storage
                    sampleChrLenMap[sampleName][chromosome] = chrLen;
                }
            }
        }

        // The length of a chromosome of a sample.
        uint32_t get_length(
            const string & sample,
            const string & chr
        ) {
            // Find chromosome length
            // sample
            auto findIter1 = sampleChrLenMap.find(sample);
            // If not, report an error
            if (findIter1 == sampleChrLenMap.end()) {
                throw runtime_error("'" + sample + "' has no --lengths file.");
            }
            // find chromosome
            auto findIter2 = findIter1->second.find(chr);
            if (findIter2 == findIter1->second.end()) {
                throw runtime_error("the length of '" + chr + "' was not found for " + sample + ".");
            }

            // chromosome length
            return findIter2->second;
        }
    };


    // The coor table (as read by cal) and the non-syntenic regions found from it
    class NOSYNCOOR:public CALNAME::SYNCOOR
    {
    private:

    public:
        // Record non-collinear coordinates
        map<string, map<uint32_t, map<string, vector<tuple<uint32_t, uint32_t> > > > > chrStartSampleLociVecMap; // map<chr, map<refStart, map<sample, vector<tuple<start, end> > > > >

        // Output string
        string outTxt;

        NOSYNCOOR() {}
        NOSYNCOOR(string fileName) {
            init(fileName);
        }
        ~NOSYNCOOR() {}

        void find_no_syn_coor(
            LENGTH & lengthClass
        );

        // Write the non-syntenic coordinates.
        void save_result(const string & outputFileName);
    };
}
