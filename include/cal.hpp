#pragma once
#include <cctype>
#include <cstdint>
#include <iterator>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "GzChunkReader.hpp"

using namespace std;


namespace CALNAME {
    // Read the inputs of cal: the .aligns file of each sample, the insertions of no_syn and the pair files of no_syn_alignment.
    tuple<map<string, string>, unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > >, map<string, map<string, string> > > load_cal_inputs(
        const vector<string> & alignsTitles,
        const vector<string> & alignsVec,
        const string & noSynFileName,
        const string & syriConfigFileName
    );


    struct CALSTRUCTURE {
        // sampleName
        string sampleName;

        // Number of syntenic pairs at each change point (positions on the reference)
        map<string, map<uint32_t, uint32_t> > sampleSynOutMap;  // map<chr, map<refLoci, synNum> >

        // Record the count of syntenic sites (insertions) whose locations cannot be found in the reference genome
        map<string, map<uint32_t, float> > sampleSynOutInsMap;  // map<chr, map<refLoci, synNumAve> >

        // Record the sample name and position corresponding to site syntenic
        map<string, map<uint32_t, string> > sampleSynOutMapTmp;  // map<chr, map<refLoci, sampleName> >  name2:pos1-pos2;name3:pos1-pos3
    };


    // Coordinate transformation
    class SYNCOOR {
    private:
        // Collinear coordinate file 'coor' output results
        string fileName_;

        // Determine whether 'sampleNameVec' contains all samples
        bool sampleNameVecBool = false;
    public:
        // collinear coordinates
        map<string, map<int, map<string, tuple<uint32_t, uint32_t> > > > coorChrLociSampleLociMap;  // map<refChr, map<refStart, map<sample, tuple(start, end)> > >

        // sample name
        vector<string> sampleNameVec;

        SYNCOOR() {}
        SYNCOOR(string fileName) {
            fileName_ = fileName;
        }
        ~SYNCOOR() {}

        // Initialization interface for use by inherited classes
        void init(string fileName) {
            fileName_ = fileName;
        }

        // build index
        void load_coor() {
            // open file
            GzChunkReader GzChunkReaderClass(fileName_);

            // read line
            string line;
            while (GzChunkReaderClass.read_line(line)) {
                // Skip empty lines
                if (line.empty()) continue;

                // Split line into words
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                // Ensure the number of columns is a multiple of three
                if (lineVec.size() % 3 != 0) {
                    throw runtime_error("'" + fileName_ + "': the number of columns is not a multiple of three.");
                }

                // Declare a pointer to the map
                map<string, tuple<uint32_t, uint32_t> >* coorSampleLociMapPtr = nullptr;

                // Process every three columns
                for (size_t i = 0; i < lineVec.size(); i += 3) {
                    string sampleNameTmp = lineVec[i];
                    uint32_t qryStartTmp = isdigit(lineVec[i + 1][0]) ? stoul(lineVec[i + 1]) : 0;
                    uint32_t qryEndTmp = isdigit(lineVec[i + 2][0]) ? stoul(lineVec[i + 2]) : 0;

                    // For the first group, initialize map and set chromosome and reference start
                    if (i == 0) {
                        // Initialize pointer to the map
                        coorSampleLociMapPtr = &coorChrLociSampleLociMap[sampleNameTmp][qryStartTmp];

                        sampleNameTmp = "reference";
                    }

                    // Record 'sampleName', only record the first line
                    if (!sampleNameVecBool) {
                        sampleNameVec.push_back(sampleNameTmp);
                    }

                    // Add to total hash table
                    (*coorSampleLociMapPtr)[sampleNameTmp] = make_tuple(qryStartTmp, qryEndTmp);
                }

                // Only record the 'sampleName' of the first row
                sampleNameVecBool = true;
            }
        }
    };


    // Coordinate transformation
    class COORTRANS {
    private:
        // show-align output 'xx.aligns'
        string aliFileName_;

        // sampleName
        string sampleName;

        // open file
        unique_ptr<GzChunkReader> GzChunkReaderClass_;
        bool endBool = false;  // Record whether the file has been traversed

        // Log whether to loop through the next lines
        bool chrBool = true;  // Record whether the chromosome pair meets the requirements. Currently, the chromosome number is consistent. If it is inconsistent, skip it.
        bool aliBool = true;  // Record whether the start and end of the alignment are what you want
        bool findChrBool = true;  // Record whether the chromosome number you are looking for is consistent with the current chromosome number

        // Values changed while traversing the file
        // chromosome
        string chr = "";
        // The direction, start and end of alignment
        string aliRefStrand = "";
        uint32_t aliRefStart = 0;
        uint32_t aliRefEnd = 0;
        string aliQryStrand = "";
        uint32_t aliQryStart = 0;
        uint32_t aliQryEnd = 0;
        // Comparison information of the line where the file stream pointer is located
        uint32_t refStart = 0;
        string refSeq = "";
        uint32_t refEnd = 0;
        uint32_t qryStart = 0;
        string qrySeq = "";
        uint32_t qryEnd = 0;
        // The record traverses to '_ref_seq' and the corresponding coordinates
        uint32_t refLoci = 0;
        int idxTmp = -1;  // Record the index at the end of the previous find_loci() function, and the next loop can directly skip those indexes
        uint32_t qryLoci = 0;

        tuple<string, uint32_t, uint32_t> get_alignment_loc(
            string infoTmp
        );
        int next_loci();  // The coordinates of the next comparison segment
        void clear_alignment();  // Forget the alignment block and row of the previous section
        void seek_chromosome(const string & chr_);  // Move to the section of chr_ (reading the file again if it lies behind)

        // Chromosome sections: the one last requested, those read in this pass, those of the whole file (known after one full pass)
        size_t bufferSize_ = 0;
        string reqChr_ = "";
        set<string> seenChrs_;
        set<string> fileChrs_;
        string lastChr_ = "";  // the chromosome of the last same-name section read
        bool allSeen_ = false;
    public:
        COORTRANS() {}

        COORTRANS(string aliFileName, size_t bufferSize)
            : aliFileName_(aliFileName), GzChunkReaderClass_(std::make_unique<GzChunkReader>(aliFileName_, bufferSize)), bufferSize_(bufferSize) {}

        COORTRANS(const COORTRANS& other) = delete;
        COORTRANS& operator=(const COORTRANS& other) = delete;
        COORTRANS(COORTRANS&& other) noexcept = default;
        COORTRANS& operator=(COORTRANS&& other) noexcept = default;

        // Find coordinates
        uint32_t find_loci(
            const string & chr_,
            uint32_t refLoci_
        );
    };


    // The SYNAL blocks of one sample pair (*.syn.out) per chromosome, looked up in any order
    class SYRIOUT
    {
    private:
        unordered_map<string, vector<pair<uint32_t, uint32_t> > > chrBlockVecMap_;  // map<chr, vector<pair<start, end> > >, sorted by start
        unordered_map<string, vector<uint32_t> > chrMaxEndVecMap_;  // map<chr, running maximum of the block ends>

        // The block found by the last find_loci()
        string chr = "";
        uint32_t refStart = 0;
        uint32_t refEnd = 0;
    public:
        SYRIOUT() {}
        explicit SYRIOUT(const string & fileName);

        // 1 if a block of chr_ contains refLoci_ (the first one by start), else 0.
        int find_loci(
            const string & chr_,
            uint32_t refLoci_
        );

        tuple<string, uint32_t, uint32_t> get_alignment_loc() const {
            return make_tuple(chr, refStart, refEnd);
        }
    };


    // Read the chromosome lengths of a FASTA, and optionally their order.
    map<string, uint32_t> read_fasta_lengths(
        const string & referenceFileName,
        vector<string> * refChrOrder = nullptr
    );


    // ------ Calculate syntenic diversity ------
    // Count, for one sample, the syntenic pairs it forms with every later sample at each reference position (change points only).
    CALSTRUCTURE calculate_run(
        const string sampleName,
        const map<string, uint32_t> & refLenMap,
        const vector<string> & refChrOrder,
        const SYNCOOR & SynCoorTmp,
        const map<string, map<string, string> > & sampleSampleSyriMap,
        const map<string, string> & alignsMap,
        const unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > > & insChrStartSampleLociTupMap,
        size_t bufferSize
    );


    // ------ Memory-saving mode ------

    // Add the counts of one sample to the per-base totals, and its insertion scores to theirs.
    int merge(
        const CALSTRUCTURE& calOutStr,
        const map<string, uint32_t> & refLenMap,
        map<string, vector<uint32_t> >& chrSynNumVecMap,
        map<string, map<uint32_t, float> > & chrLociAveSynNumInsMap
    );


    // Compute and write syntenic diversity, merging samples as their tasks finish (low memory).
    int calculate(
        const map<string, uint32_t> & refLenMap,
        const vector<string> & refChrOrder,
        const SYNCOOR & SynCoorTmp,
        const map<string, map<string, string> > & sampleSampleSyriMap,
        const map<string, string> & alignsMap,
        const unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > > & insChrStartSampleLociTupMap,
        const uint32_t & allSynNum,
        const string & outputFileName,
        uint32_t threads,
        size_t bufferSize
    );


    // ------ Quick mode ------

    // The per-base totals and insertion scores of one chromosome from the results of all samples.
    tuple<string, vector<uint32_t>, map<uint32_t, float> > merge_fast(
        string chromosome,
        uint32_t chrLen,
        const vector<CALSTRUCTURE> & CALSTRUCTUREVec
    );


    // Compute and write syntenic diversity, keeping all samples and merging chromosomes in parallel (fast mode).
    int calculate_fast(
        const map<string, uint32_t> & refLenMap,
        const vector<string> & refChrOrder,
        const SYNCOOR & SynCoorTmp,
        const map<string, map<string, string> > & sampleSampleSyriMap,
        const map<string, string> & alignsMap,
        const unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > > & insChrStartSampleLociTupMap,
        const uint32_t & allSynNum,
        const string & outputFileName,
        uint32_t threads,
        size_t bufferSize
    );
}
