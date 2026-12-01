#include "../include/no_syn.hpp"

#include <cstdlib>

#include "../include/logger.hpp"
#include "../include/save.hpp"

using namespace std;

// Find the query regions of each sample outside its syntenic intervals, anchored at the reference start of each run.
void NOSYN::NOSYNCOOR::find_no_syn_coor(
    LENGTH & lengthClass
)
{
    // Traverse syntenic coordinates
    for (auto iter1 = coorChrLociSampleLociMap.begin(); iter1 != coorChrLociSampleLociMap.end(); iter1++) {  // map<refChr, map<refStart, map<sample, tuple(start, end)> > >
        string chrTmp = iter1->first;  //chromosome

        // The number of non-synteny determines whether the coordinates of the reference genome need to be changed to prevent repeated addition of coordinates.
        uint32_t preNoSynNum = 0;

        uint32_t refStart = 0;  // Start of reference genome

        // Used to determine whether the non-synteny coordinates of the sample in a small area have been found
        unordered_map<string, bool> sampleNoSynFindBoolMap;  // map<sample, bool>   true->found it   false->did not find

        // Initialize whether the non-synteny coordinates of each sample are found
        for (auto iter1 : sampleNameVec) {  // map<sample, bool>
            if (iter1 == "reference") {
                continue;
            }

            sampleNoSynFindBoolMap[iter1] = false;
        }


        for (auto iter2 = iter1->second.begin(); iter2 != iter1->second.end(); iter2++) {  // map<refStart, map<sample, tuple(start, end)> >
            uint32_t refStartTmp;  // Start of reference genome

            // The starting and ending positions of the node
            auto findIter1 = iter2->second.find("reference");
            if (findIter1 != iter2->second.end()) {
                refStartTmp = get<0>(findIter1->second);
            } else {
                throw runtime_error("'reference' not present in 'coorChrLociSampleLociMap' -> " + to_string(iter2->first));
            }

            // The number of non-synteny determines whether the coordinates of the reference genome need to be changed to prevent repeated addition of coordinates.
            uint32_t noSynNum = 0;

            // If the previous nodes are all synteny, update the coordinates of the reference genome
            if (preNoSynNum  == 0) {
                refStart = refStartTmp;
            }

            for (auto iter3 = iter2->second.begin(); iter3 != iter2->second.end(); iter3++) {  // map<sample, tuple(start, end)>
                string sampleTmp = iter3->first;  // sample name
                uint32_t StartTmp = get<0>(iter3->second);  // start
                uint32_t EndTmp = get<1>(iter3->second);  // end

                // Direct skipping of reference genome
                if (sampleTmp == "reference") {
                    continue;
                }

                // Recorded as non-synteny
                if (StartTmp == 0 || EndTmp == 0) {
                    // Add 1 to the number of non-synteny
                    noSynNum++;

                    // Find non-synteny locations
                    // Initialize the dictionary first
                    auto& startSampleLociVecMap = chrStartSampleLociVecMap.emplace(chrTmp, map<uint32_t, map<string, vector<tuple<uint32_t, uint32_t> > > >()).first->second;  // map<string, map<uint32_t, map<string, vector<tuple<uint32_t, uint32_t> > > > >
                    auto& sampleLociVecMap = startSampleLociVecMap.emplace(refStart, map<string, vector<tuple<uint32_t, uint32_t> > >()).first->second;  // map<uint32_t, map<string, vector<tuple<uint32_t, uint32_t> > > >

                    // If the sample coordinates are found, skip
                    if (sampleNoSynFindBoolMap[sampleTmp]) {  // map<sample, findBool>
                        continue;
                    }

                    // Temporary coordinates
                    uint32_t noSynStartTmp = 1;
                    uint32_t noSynEndTmp = 1;

                    auto startIter = iter2;  // start iter

                    if (iter2 == iter1->second.begin()) {  // If it is the first node
                        noSynStartTmp = 1;
                    } else {
                        startIter = iter2;
                        startIter--;  // Move up one position

                        // If the previous node is still 0 and is not the first node, continue to move forward.
                        while (startIter != iter1->second.begin() && get<1>(startIter->second[sampleTmp]) == 0) {
                            startIter--;  // Move up one position
                        }

                        // Assign the previous coordinate
                        if (get<1>(startIter->second[sampleTmp]) != 0) {
                            noSynStartTmp = get<1>(startIter->second[sampleTmp]) + 1;
                        }
                    }

                    auto endIter = iter2;  // end iter
                    endIter++;  // Move down one position

                    // If the next node is still 0 and is not the last node, continue to move backward.
                    while (endIter != iter1->second.end() && get<0>(endIter->second[sampleTmp]) == 0) {
                        endIter++;  // Move down one position
                    }

                    // If it is the last node, it is the length of the chromosome
                    if (endIter == iter1->second.end()) {
                        // chromosome length
                        noSynEndTmp = lengthClass.get_length(sampleTmp, chrTmp);
                    } else {
                        // Starting coordinate of next node -1
                        noSynEndTmp = get<0>(endIter->second[sampleTmp]) - 1;
                    }

                    // start must be less than end
                    if (noSynStartTmp < noSynEndTmp) {
                        // initialize dictionary
                        auto& tupVec = sampleLociVecMap.emplace(sampleTmp, vector<tuple<uint32_t, uint32_t> >()).first->second;  // map<string, vector<tuple<uint32_t, uint32_t> > >

                        // If the length becomes shorter instead of longer, it means the coordinates are wrong and need to be corrected.
                        int64_t noSynLenTmp = static_cast<int64_t>(noSynEndTmp) - static_cast<int64_t>(noSynStartTmp);
                        // start
                        if (noSynLenTmp > 10000 && startIter != iter1->second.begin()) {
                            for (size_t i = 0; i < 20; i++) {
                                startIter--;

                                if (
                                    get<1>(startIter->second[sampleTmp]) != 0 &&
                                    std::abs(static_cast<int64_t>(noSynEndTmp) - static_cast<int64_t>(get<1>(startIter->second[sampleTmp]))) - noSynLenTmp < -1000
                                ) {
                                    noSynStartTmp = get<1>(startIter->second[sampleTmp]) + 1;
                                    noSynLenTmp = std::abs(static_cast<int64_t>(noSynEndTmp) - static_cast<int64_t>(noSynStartTmp));
                                    break;
                                }

                                if (startIter == iter1->second.begin()) break;
                            }
                        }

                        // end
                        if (noSynLenTmp > 10000 && endIter != iter1->second.end()) {
                            for (size_t i = 0; i < 20; i++) {
                                endIter++;
                                if (endIter == iter1->second.end()) break;

                                if (
                                    get<0>(endIter->second[sampleTmp]) != 0 &&
                                    std::abs(static_cast<int64_t>(get<0>(endIter->second[sampleTmp])) - static_cast<int64_t>(noSynStartTmp)) - noSynLenTmp < -1000
                                ) {
                                    noSynEndTmp = get<0>(endIter->second[sampleTmp]) - 1;
                                    break;
                                }
                            }
                        }

                        tupVec.push_back(make_tuple(min(noSynStartTmp, noSynEndTmp), max(noSynStartTmp, noSynEndTmp)));  // Record non-collinear coordinates

                        sampleNoSynFindBoolMap[sampleTmp] = true;  // Record that the sample was found
                    }
                } else {
                    // Determine whether it is the last node
                    auto iter2Tmp = iter2;  // Temporary node
                    iter2Tmp++;  // Move down one position

                    // If it is the first node, the query before its start (if any) is non-syntenic
                    if (iter2 == iter1->second.begin() && StartTmp > 1) {
                        // initialize dictionary
                        auto& sampleLociVecMap = chrStartSampleLociVecMap[chrTmp][refStart];
                        if (sampleLociVecMap.find(sampleTmp) == sampleLociVecMap.end()) {
                            sampleLociVecMap[sampleTmp];
                        }
                        sampleLociVecMap[sampleTmp].push_back(make_tuple(1, StartTmp - 1));
                    }
                    if (iter2Tmp == iter1->second.end()) {  // If it is the last node, determine whether it reaches the end of the chromosome
                        // chromosome length
                        uint32_t noSynEndTmp = lengthClass.get_length(sampleTmp, chrTmp);
                        if (EndTmp < noSynEndTmp) {
                            // initialize dictionary
                            auto& sampleLociVecMap = chrStartSampleLociVecMap[chrTmp][refStart];
                            if (sampleLociVecMap.find(sampleTmp) == sampleLociVecMap.end()) {
                                sampleLociVecMap[sampleTmp];
                            }
                            sampleLociVecMap[sampleTmp].push_back(make_tuple(EndTmp + 1, noSynEndTmp));
                        }
                    }

                    // Update The sample was not found
                    sampleNoSynFindBoolMap[sampleTmp] = false;
                }
            }
            // Update the number of non-synteny
            preNoSynNum = noSynNum;
        }
    }


    // saving the result
    stringstream outStream;  // Use stringstream instead of string concatenation
    static const streamoff CACHE_SIZE = 1024 * 1024 * 10;  // Cache size is 10mb

    // Convert result to string
    for (const auto& [chr, startSampleLociVecMap] : chrStartSampleLociVecMap) {  // map<chr, map<refStart, map<sample, vector<tuple<start, end> > > > >
        for (const auto& [refStart, sampleLociVecMap] : startSampleLociVecMap) {  // map<refStart, map<sample, vector<tuple<start, end> > > >
            if (sampleLociVecMap.empty()) continue;

            outStream << chr << "\t" << to_string(refStart);

            for (const auto& [sample, lociVec] : sampleLociVecMap) {  // map<sample, vector<tuple<start, end> > >
                outStream << "\t" << sample << ":";

                for (size_t i = 0; i < lociVec.size(); ++i) {
                    if (i > 0) outStream << ";";

                    outStream << to_string(get<0>(lociVec[i])) << "-" << to_string(get<1>(lociVec[i]));
                }
                outStream << "\t";
            }
            outStream << "\n";
        }

        if (outStream.tellp() >= CACHE_SIZE)  // Cache size is 10mb
        {
            outTxt += outStream.str();
            // Clear stringstream
            outStream.str(string());
            outStream.clear();
        }
    }

    if (outStream.tellp() > 0) {  // Write for the last time
        outTxt += outStream.str();
        // Clear stringstream
        outStream.str(string());
        outStream.clear();
    }
}


// Write the non-syntenic coordinates.
void NOSYN::NOSYNCOOR::save_result(const string & outputFileName)
{
    SAVE SaveClass(outputFileName);
    SaveClass.save(outTxt);
    SaveClass.close();
}
