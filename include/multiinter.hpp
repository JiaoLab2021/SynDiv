#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "save.hpp"
#include "GzChunkReader.hpp"

using namespace std;

namespace MULTIINTER
{
    // Load the SYNAL intervals of every syri.out file.
    map<string, map<string, vector<pair<uint32_t, uint32_t> > > > load_syn_intervals(
        const vector<string> & inputFiles,
        const vector<string> & inputTitles
    );


    // Read the merged SYNAL intervals of one syri.out file.
    pair<string, map<string, vector<pair<uint32_t, uint32_t> > > > read_syn_intervals(
        const string & inputFileName
    );


    // Split each chromosome into intervals with one set of syntenic samples (inclusive, no shared bases).
    pair<map<string, map<uint32_t, vector<tuple<uint32_t, vector<string> > > > >, map<uint32_t, string> > find_shared_intervals(
        const map<string, map<string, vector<pair<uint32_t, uint32_t> > > > & chrLineSynVecMap
    );


    // The next interval from the current part of each sample: its start, its end before the next change, and its samples.
    tuple<uint32_t, uint32_t, vector<string> > loc_find(
        const vector<pair<uint32_t, uint32_t > > & synVec,
        const map<uint32_t, string> & idxLineMap
    );


    // Write the intervals: chromosome, start, end, number of samples, their names and one 0/1 column per sample.
    int save_result(
        const map<string, map<uint32_t, vector<tuple<uint32_t, vector<string> > > > > & outChrStartEndLineVecMap,
        map<uint32_t, string> idxLineMap,
        const string & outputName
    );

}
