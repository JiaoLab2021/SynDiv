#include "../include/multiinter.hpp"

#include <istream>
#include <iterator>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../include/logger.hpp"
#include "../include/strip_split_join.hpp"

using namespace std;

// Load the SYNAL intervals of every syri.out file.
map<string, map<string, vector<pair<uint32_t, uint32_t> > > > MULTIINTER::load_syn_intervals(
    const vector<string> & inputFiles,
    const vector<string> & inputTitles
)
{
    map<string, map<string, vector<pair<uint32_t, uint32_t> > > > chrLineSynVecMap;  // map<chromosome, map<lineName, vector<pair<refStart, refEnd>>>>

    for (size_t i = 0; i < inputFiles.size(); i++) {
        string lineName;
        map<string, vector<pair<uint32_t, uint32_t> > > chrSynVecMap;
        tie(lineName, chrSynVecMap) = read_syn_intervals(inputFiles[i]);

        // Reassign inputTitles if they exist
        if (!inputTitles.empty()) {
            lineName = inputTitles[i];
        }

        for(auto it2 : chrSynVecMap) {
            string chromosome = it2.first;
            chrLineSynVecMap[chromosome][lineName] = it2.second;
        }
    }

    return chrLineSynVecMap;
}


// Read the merged SYNAL intervals of one syri.out file.
pair<string, map<string, vector<pair<uint32_t, uint32_t> > > > MULTIINTER::read_syn_intervals(
    const string & inputFileName
)
{
    // The sample name: the file name without .syri.out[.gz]
    string lineName = inputFileName;

    vector<string> inputFileNameVecTmp = split(inputFileName, "/");  // Path splitting
    lineName = inputFileNameVecTmp.back();  // The last one

    string prefix;
    if (lineName.find(".syri.out.gz") != string::npos) {
        prefix = ".syri.out.gz";
    } else if (lineName.find(".syri.out.GZ") != string::npos) {
        prefix = ".syri.out.GZ";
    } else {
        prefix = ".syri.out";
    }

    auto iter1 = lineName.find(prefix);
    if(iter1 != string::npos) {
        lineName.replace(lineName.begin() + iter1, lineName.begin() + iter1 + prefix.size(), "");
    }


    map<string, vector<pair<uint32_t, uint32_t> > > chrSynVecMap;  // map<chromosome, vector<pair<refStart, refEnd>>>

    // open file
    GzChunkReader GzChunkReaderClass(inputFileName);

    // Coordinates of the previous collinearity
    string preChromosome;
    uint32_t PreRefStart = 0;
    uint32_t PreRefEnd = 0;

    // read line
    string line;

    while (GzChunkReaderClass.read_line(line))
    {
        // Only SYNAL records (column 11)
        if (line.find("SYNAL") == string::npos) {
            continue;
        }

        // Split
        std::istringstream iss(line);
        vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());
        if (lineVec.size() < 11 || lineVec[10] != "SYNAL") {
            continue;
        }

        string chromosome = lineVec[0];
        uint32_t refStart = stoul(lineVec[1]);
        uint32_t refEnd = stoul(lineVec[2]);

        if(preChromosome != chromosome && preChromosome.size() > 0) {  // If you change chromosomes/Skip the first chromosome. Zero clearing
            chrSynVecMap[preChromosome].push_back(make_pair(PreRefStart, PreRefEnd));
            PreRefStart = refStart;
            PreRefEnd = refEnd;
        } else {
            if(PreRefStart == 0) {  // First syn on chromosome 1
                PreRefStart = refStart;
                PreRefEnd = refEnd;
            } else if(refStart <= PreRefEnd) {  // The previous one contains the interval
                if(refEnd > PreRefEnd) {  // Part contains
                    PreRefStart = PreRefStart;
                    PreRefEnd = refEnd;
                } else {  // Fully included
                    PreRefStart = PreRefStart;
                    PreRefEnd = PreRefEnd;
                }
            } else {  // No overlap
                chrSynVecMap[preChromosome].push_back(make_pair(PreRefStart, PreRefEnd));
                PreRefStart = refStart;
                PreRefEnd = refEnd;
            }
        }

        preChromosome = chromosome;
    }

    // Last coordinate added
    if (!preChromosome.empty()) {
        chrSynVecMap[preChromosome].push_back(make_pair(PreRefStart, PreRefEnd));
    } else {
        warning_stream() << "'" << inputFileName << "' has no SYNAL record.\n";
    }

    return make_pair(lineName, chrSynVecMap);
}


// Split each chromosome into intervals with one set of syntenic samples (inclusive, no shared bases).
pair<map<string, map<uint32_t, vector<tuple<uint32_t, vector<string> > > > >, map<uint32_t, string> > MULTIINTER::find_shared_intervals(
    const map<string, map<string, vector<pair<uint32_t, uint32_t> > > > & chrLineSynVecMap
)
{
    map<string, map<uint32_t, vector<tuple<uint32_t, vector<string> > > > > outChrStartEndLineVecMap;  // map<chr, map<refStart, vector<tuple<refEnd, vector<lineName>>>>>

    // ------ Every sample with SYNAL records, in name order: the columns of the output ------
    set<string> roster;
    for (const auto& [chromosome, lineSynVecMap] : chrLineSynVecMap) {
        for (const auto& [lineName, lineSynVec] : lineSynVecMap) roster.insert(lineName);
    }
    map<uint32_t, string> idxLineMap;
    for (const string& lineName : roster) idxLineMap.emplace(idxLineMap.size(), lineName);

    for (const auto& [chromosome, lineSynVecMap] : chrLineSynVecMap) {  // map<chromosome, map<lineName, vector<pair<refStart, refEnd>>>>
        // ------ The samples of this chromosome: their intervals, the index of the current one and its unused part ------
        map<uint32_t, string> chrIdxLineMap;  // index and name of the samples on this chromosome, in the order of synVec
        map<string, tuple<const vector<pair<uint32_t, uint32_t> >*, uint32_t, pair<uint32_t, uint32_t> > > LineSynVecIdxSynMap;
        for (const auto& [lineName, lineSynVec] : lineSynVecMap) {
            if (lineSynVec.empty()) continue;
            LineSynVecIdxSynMap.emplace(lineName, make_tuple(&lineSynVec, 0, lineSynVec[0]));
            chrIdxLineMap.emplace(chrIdxLineMap.size(), lineName);
        }

        vector<pair<uint32_t, uint32_t> > synVec;  // the unused part of the current interval of each sample, (0, 0) when done
        for (const auto& [lineName, lineState] : LineSynVecIdxSynMap) {
            synVec.push_back(get<2>(lineState));
            debug_stream() << chromosome << " " << lineName << ":" << get<2>(lineState).first << "-" << get<2>(lineState).second << '\n';
        }

        const uint32_t lineNum = chrIdxLineMap.size();  // the sweep ends when every sample is done
        uint32_t endNum = 0;

        // ------ Sweep: write the next interval, then move every sample past it ------
        while (endNum < lineNum) {
            endNum = 0;

            uint32_t outRefStart = 0;
            uint32_t outRefEnd = 0;
            vector<string> outLineVec;
            tie(outRefStart, outRefEnd, outLineVec) = loc_find(synVec, chrIdxLineMap);
            if (DEBUG_ENABLED) {
                debug_stream() << chromosome << " " << outRefStart << "-" << outRefEnd << " " << join(outLineVec, ",") << '\n';
            }
            outChrStartEndLineVecMap[chromosome][outRefStart].push_back(make_tuple(outRefEnd, outLineVec));

            synVec.clear();
            for (auto& [lineName, lineState] : LineSynVecIdxSynMap) {
                const vector<pair<uint32_t, uint32_t> >& lineSynVec = *get<0>(lineState);
                uint32_t& lineSynIdx = get<1>(lineState);
                pair<uint32_t, uint32_t>& lineSynLoc = get<2>(lineState);

                if (lineSynLoc.first > outRefEnd) {  // not reached yet
                } else if (outRefEnd >= lineSynLoc.second) {  // used up: go to the next interval
                    lineSynIdx++;
                    if (lineSynIdx >= lineSynVec.size()) {
                        lineSynLoc = make_pair(0, 0);
                        endNum++;
                    } else {
                        lineSynLoc = lineSynVec[lineSynIdx];
                    }
                } else {  // partly used: the rest starts after the written interval
                    lineSynLoc.first = outRefEnd + 1;
                }
                synVec.push_back(lineSynLoc);
                debug_stream() << chromosome << " " << lineName << ":" << lineSynLoc.first << "-" << lineSynLoc.second << " endNum:" << endNum << '\n';
            }
        }
    }

    return make_pair(outChrStartEndLineVecMap, idxLineMap);
}


// The next interval from the current part of each sample: its start, its end before the next change, and its samples.
tuple<uint32_t, uint32_t, vector<string> > MULTIINTER::loc_find(
    const vector<pair<uint32_t, uint32_t > > & synVec,
    const map<uint32_t, string> & idxLineMap
) {
    // Collinear interval
    uint32_t outStart = UINT32_MAX;
    uint32_t outEnd = UINT32_MAX;

    vector<string> lineNameVec;  // the samples of the interval


    for(auto it1 : synVec) {  // Find the lowest collinear coordinates, which must be in the starting coordinates
        if(it1.first == 0 && it1.second == 0) continue;  // If both are 0, the line loop is complete

        outStart = min(outStart, it1.first);  // The lowest value in all collinearity must be in the starting coordinates
    }

    for(auto it1 : synVec) {  // Find the collinearity second smallest coordinates
        if(it1.first == 0 && it1.second == 0) continue;  // If both are 0, the line loop is complete

        if (it1.first != outStart) {  // A later start ends the segment just before it
            outEnd = min(outEnd, it1.first - 1);
        }
        outEnd = min(outEnd, it1.second);
    }


    uint32_t lineIdx = 0;
    for(auto it1 : synVec) {  // the samples whose current part starts at outStart
        if(it1.first == 0 && it1.second == 0) {  // If both are 0, the line loop is complete
            lineIdx++;
            continue;
        }

        if(it1.first == outStart) {  // the samples that cover [outStart, outEnd]
            string lineName;
            auto iter = idxLineMap.find(lineIdx);
            if(iter != idxLineMap.end()) {
                lineName = iter->second;
            } else {
                throw runtime_error("keyError: " + to_string(lineIdx) + " not in idxLineMap.");
            }
            lineNameVec.push_back(lineName);
        }
        lineIdx++;
    }

    return make_tuple(outStart, outEnd, lineNameVec);
}


// Write the intervals: chromosome, start, end, number of samples, their names and one 0/1 column per sample.
int MULTIINTER::save_result(
    const map<string, map<uint32_t, vector<tuple<uint32_t, vector<string> > > > > & outChrStartEndLineVecMap,
    map<uint32_t, string> idxLineMap,
    const string & outputName
)
{
    SAVE SAVEClass(outputName);

    stringstream outStream; // Use stringstream instead of string concatenation
    static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // The cache size is 10mb

    // Add lineName to the list
    vector<string> lineNameVec;
    for(auto it : idxLineMap) {
        lineNameVec.push_back(it.second);
    }

    // save result
    for(auto it1 : outChrStartEndLineVecMap) {  // map<chr, map<refStart, vector<tuple<refEnd, vector<lineName> > > > >
        for(auto it2 : it1.second) {  // map<refStart, vector<tuple<refEnd, vector<lineName> > > >
            for(auto it3 : it2.second) {  // vector<tuple<refEnd, vector<lineName> > >
                const vector<string>& members = get<1>(it3);  // in name order, like lineNameVec
                if (members.empty()) {
                    continue;
                }
                outStream << it1.first << "\t" << to_string(it2.first) << "\t" + to_string(get<0>(it3)) << "\t" << to_string(members.size()) << "\t";

                // Output (Column 5 and beyond): the member names, then one 0/1 column per sample
                vector<string> lineNameVecTmp;
                vector<int> boolVecTmp;
                size_t idxTmp = 0;
                for (const string& lineName : lineNameVec) {
                    if (idxTmp < members.size() && lineName == members[idxTmp]) {
                        lineNameVecTmp.push_back(lineName);
                        boolVecTmp.push_back(1);
                        idxTmp++;
                    } else {
                        boolVecTmp.push_back(0);
                    }
                }

                outStream << join(lineNameVecTmp, ",") << "\t" + join(boolVecTmp, "\t") << "\n";

                if (outStream.tellp() >= CACHE_SIZE) {  // The cache size is 10mb
                    string outTxt = outStream.str();
                    SAVEClass.save(outTxt);
                    // Clearing a stringstream
                    outStream.str(string());
                    outStream.clear();
                }
            }
        }
    }

    if (outStream.tellp() > 0) {  // Write for the last time
        string outTxt = outStream.str();
        SAVEClass.save(outTxt);
        // Clearing a stringstream
        outStream.str(string());
        outStream.clear();
    }
    SAVEClass.close();

    return 0;
}