#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;

namespace COOR
{
    struct synAllStructure
    {
        string sampleName;
        unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > chrStartSynQryLocMap;  // map<chr, map<synStart, tuple<qrySynStart, qrySynEnd> > >
        uint32_t reverseSkipped = 0;  // reverse alignments skipped
        uint32_t chromosomeSkipped = 0;  // alignments between different chromosomes skipped
    };


    // Parse '+1 278 - 1703' of a '-- BEGIN alignment' line into strand, start and end.
    tuple<string, uint32_t, uint32_t> get_alignment_loc(string informationTmp);


    // The query coordinate of a reference position in one alignment row (0 when the row does not contain it).
    uint32_t find_qry_syn(
        const uint32_t & synLoc,
        uint32_t refStart,
        uint32_t refEnd,
        const string & refSeq,
        const string & AliQryStrand,
        uint32_t qryStart,
        uint32_t qryEnd,
        const string & qrySeq
    );


    // Record the query start and end of the current interval found in an alignment row, and move to the next interval when done.
    // blockQrySynStart: the query start of the interval in the current alignment block (0 if the block does not contain the start).
    uint32_t syn_all_loc_push(
        synAllStructure & chrStartSynQryLocMap,
        const string & refChr,
        const uint32_t & qrySynStartTmp,
        const uint32_t & qrySynEndTmp,
        uint32_t blockQrySynStart,
        const uint32_t & refStart,
        const uint32_t & refEnd,
        const uint32_t & qryStart,
        const uint32_t & qryEnd,
        const uint32_t & synStart,
        const uint32_t & synEnd,
        uint32_t & qrySynStart,
        uint32_t & qrySynEnd,
        bool & whileBool,
        int32_t & aliRowStartNum,
        int32_t & aliRowEndNum
    );


    // Move to the next interval of the chromosome that contains the sample.
    int renew_syn_loc(
        const string& sampleName,
        const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
        const string& synChr,
        uint32_t& synIdx,
        uint32_t& synStart,
        uint32_t& synEnd,
        uint32_t& qrySynStart,
        uint32_t& qrySynEnd,
        bool& whileBool
    );


    // Read the intervals written by multiinter: map<chr, vector<tuple<start, end, samples> > >.
    map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > > load_shared_intervals(const string & inputFileName);


    // The query start and end of every interval in one sample, from its show-aligns file.
    synAllStructure get_syn_coor(
        string sampleName,
        const string& inputFileName,
        const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
        const bool& findRevBool
    );


    // Get the coordinates of syn on every query genome with a thread pool.
    map<string, unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > > find_qry_syn_coors(
        const vector<string>& inputFiles,
        const vector<string>& inputTitles,
        const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
        uint32_t threads
    );


    // Write every interval, and the gaps between them, with the query coordinates of each sample (0 0: not syntenic).
    int save_result(
        const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
        const map<string, unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > >& sampleChrStartSynQryLocMap,
        const string& outputFileName
    );
}
