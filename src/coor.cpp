#include "../include/coor.hpp"

#include <algorithm>
#include <cstdlib>
#include <future>
#include <iterator>
#include <malloc.h>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "../include/GzChunkReader.hpp"
#include "../include/ThreadPool.hpp"
#include "../include/logger.hpp"
#include "../include/save.hpp"
#include "../include/strip_split_join.hpp"

using namespace std;

constexpr int thresholdLength = 1000;  // Collinear coordinates ref and qry length ratio threshold

// Get the coordinates of syn on every query genome with a thread pool.
map<string, unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > > COOR::find_qry_syn_coors(
    const vector<string>& inputFiles,
    const vector<string>& inputTitles,
    const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
    uint32_t threads
)
{
    map<string, unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > > sampleChrStartSynQryLocMap;
    ThreadPool pool(threads);

    // ------ One task per sample, collected in input order ------
    vector<future<COOR::synAllStructure> > chrStartSynQryLocMapVec;
    for (size_t i = 0; i < inputFiles.size(); i++) {
        const string sampleName = inputTitles.empty() ? "" : inputTitles[i];
        chrStartSynQryLocMapVec.push_back(pool.submit(COOR::get_syn_coor, sampleName, inputFiles[i], ref(synLocSampleVecMap), false));
    }

    uint64_t reverseSkipped = 0;
    uint64_t chromosomeSkipped = 0;
    for (auto& future : chrStartSynQryLocMapVec) {
        COOR::synAllStructure synAllStructureTmp = future.get();
        reverseSkipped += synAllStructureTmp.reverseSkipped;
        chromosomeSkipped += synAllStructureTmp.chromosomeSkipped;
        sampleChrStartSynQryLocMap[move(synAllStructureTmp.sampleName)] = move(synAllStructureTmp.chrStartSynQryLocMap);
    }
    if (reverseSkipped > 0) log_stream() << "  - Reverse alignments not used: " << format_count(reverseSkipped) << '\n';
    if (chromosomeSkipped > 0) log_stream() << "  - Alignments between different chromosomes not used: " << format_count(chromosomeSkipped) << '\n';
    chrStartSynQryLocMapVec.clear();
    malloc_trim(0);    // 0 is for heap memory

    return sampleChrStartSynQryLocMap;
}


// Parse '+1 278 - 1703' of a '-- BEGIN alignment' line into strand, start and end.
tuple<string, uint32_t, uint32_t> COOR::get_alignment_loc(string informationTmp)
{
    // Get alignment direction, start and end information
    istringstream iss(informationTmp);  // +1 278 - 1703
    string strandTmp;
    uint32_t startTmp = 0;
    uint32_t endTmp = 0;
    char sep;

    iss >> strandTmp >> startTmp >> sep >> endTmp;

    // For reverse alignment, switch the start and end coordinates
    if (strandTmp == "-1") {
        swap(startTmp, endTmp);
    }

    return make_tuple(strandTmp, startTmp, endTmp);
}


// The query coordinate of a reference position in one alignment row (0 when the row does not contain it).
uint32_t COOR::find_qry_syn(
    const uint32_t & synLoc,
    uint32_t refStart,
    uint32_t refEnd,
    const string & refSeq,
    const string & AliQryStrand,
    uint32_t qryStart,
    uint32_t qryEnd,
    const string & qrySeq
)
{
    uint32_t qrySynLoc = 0;

    if (refStart <= synLoc && synLoc <= refEnd)  // If you include collinear coordinates
    {
        uint32_t iIdx = 0;  // Record the location corresponding to synStart

        // Subtract 1 from the coordinates
        if (refStart > 0) {
            --refStart;
        }

        for (size_t i = 0; i < refSeq.size(); ++i)  // Cyclic ref sequence
        {
            if (refSeq[i] != '.')
            {
                ++refStart;  // ref coordinate increment
            }

            if (refStart == synLoc)  // Find the index of syn coordinates
            {
                iIdx = i;
                break;  // Exit the loop when the coordinates are found
            }
        }

        if (AliQryStrand == "+1")  // qry is for forward comparison
        {
            // Subtract 1 from the coordinates
            if (qryStart > 0) {
                --qryStart;
            }

            for (size_t i = 0; i < qrySeq.size(); ++i)
            {
                if (qrySeq[i] != '.')
                {
                    ++qryStart;  // ref coordinate increment
                }

                if (i == iIdx)  // Loop to this position and exit
                {
                    break;  // Exit the loop when the coordinates are found
                }
            }
            qrySynLoc = qryStart;
        }
        else  // qry is the reverse comparison
        {
            ++qryEnd;  // Add 1 to the coordinates
            for (size_t i = 0; i < qrySeq.size(); ++i)
            {
                if (qrySeq[i] != '.')
                {
                    // qry coordinate decrement
                    if (qryEnd > 0) {
                        --qryEnd;
                    }
                }

                if (i == iIdx)  // Loop to this position and exit
                {
                    break;
                }
            }
            qrySynLoc = qryEnd;
        }
    }

    return qrySynLoc;
}


// Record the query start and end of the current interval found in an alignment row, and move to the next interval when done.
uint32_t COOR::syn_all_loc_push(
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
)
{
    whileBool = false;

    if (qrySynStartTmp != 0) {
        if (qrySynStart > 0) {  // Having previously found qrySynStart, select the sequence closest to preQrySynStart
            if (std::abs(static_cast<int64_t>(qrySynStart) - static_cast<int64_t>(synStart)) > std::abs(static_cast<int64_t>(qrySynStartTmp) - static_cast<int64_t>(synStart)))
            {
                qrySynStart = qrySynStartTmp;
            } else if (DEBUG_ENABLED) {
                debug_stream() << "skip_start:" << qrySynStartTmp << endl;
            }
        }
        else  // If you don't find it, assign it
        {
            qrySynStart = qrySynStartTmp;
        }

        aliRowStartNum = aliRowEndNum;  // Reset aliRowStartNum and jump to aliRowEndNum to find the end coordinates
    }
    if (qrySynEndTmp != 0 && qrySynStart != 0)  // The beginning must be found first
    {
        // Start and end from the same alignment block when it holds both (overlapping blocks): its coordinates belong together
        if (blockQrySynStart != 0) {
            qrySynStart = blockQrySynStart;
        }

        if (qrySynEnd > 0)  // Having previously found qrySynEnd, select the sequence closest to preQrySynEnd
        {
            if (std::abs(static_cast<int64_t>(qrySynEnd) - static_cast<int64_t>(synEnd)) > std::abs(static_cast<int64_t>(qrySynEndTmp) - static_cast<int64_t>(synEnd)))
            {
                qrySynEnd = qrySynEndTmp;
            }
            else if (DEBUG_ENABLED)
            {
                debug_stream() << "skip_end:" << qrySynEndTmp << endl;
            }
        }
        else  // If you don't find it, assign it
        {
            qrySynEnd = qrySynEndTmp;
        }

        // Keep the query interval if the longer of the two lengths is less than thresholdLength times the shorter.
        // Lengths count both ends (the intervals are inclusive): an interval inside a deletion of the query maps to one query base.
        uint64_t refSynLen = static_cast<uint64_t>((synEnd > synStart) ? synEnd - synStart : synStart - synEnd) + 1;
        uint64_t qrySynLen = static_cast<uint64_t>((qrySynEnd > qrySynStart) ? qrySynEnd - qrySynStart : qrySynStart - qrySynEnd) + 1;
        if (qrySynEnd > 0 && max(refSynLen, qrySynLen) < thresholdLength * min(refSynLen, qrySynLen)) {
            chrStartSynQryLocMap.chrStartSynQryLocMap[refChr][synStart] = make_tuple(
                min(qrySynStart, qrySynEnd),
                max(qrySynStart, qrySynEnd)
            );
        }
    }

    // debug
    if (qrySynStartTmp != 0 || qrySynEndTmp != 0) {
        if (DEBUG_ENABLED) {
            debug_stream() << "ref:" << refChr << "-" << refStart << "-" << refEnd << "\t" <<
                "qry:" << qryStart << "-" << qryEnd << "\t" <<
                "refSyn:" << synStart << "-" << synEnd << "\t" <<
                "qrySyn:" << qrySynStart << "-" << qrySynEnd << "\t" <<
                "synOut:" << qrySynStartTmp << "-" << qrySynEndTmp << endl;
        }
    }

    return 0;
}


// Move to the next interval of the chromosome that contains the sample.
int COOR::renew_syn_loc(
    const string& sampleName,
    const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
    const string& synChr,
    uint32_t& synIdx,
    uint32_t& synStart,
    uint32_t& synEnd,
    uint32_t& qrySynStart,
    uint32_t& qrySynEnd,
    bool& whileBool
)
{
    map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >::const_iterator findIter = synLocSampleVecMap.find(synChr);  //  Look for chromosomes in a collinear map
    if (findIter != synLocSampleVecMap.end()) {  // Got it.
        auto& synLocSampleVec = findIter->second;  // vector<tuple<uint32_t, uint32_t, vector<string> > >

        if (synIdx < synLocSampleVec.size()) {
            // If the collinearity does not have a corresponding sample name, proceed to the next coordinate
            while (find(get<2>(synLocSampleVec[synIdx]).begin(), get<2>(synLocSampleVec[synIdx]).end(), sampleName) == get<2>(synLocSampleVec[synIdx]).end()) {
                synIdx++;  // Update coordinate
                // If you cross the line, zero the coordinates and exit the function
                if (synIdx >= synLocSampleVec.size()) {
                    synIdx = 0;
                    synStart = 0;
                    synEnd = 0;
                    qrySynStart = 0;
                    qrySynEnd = 0;
                    whileBool = false;

                    return 0;
                }
            }

            synStart = get<0>(synLocSampleVec[synIdx]);
            synEnd = get<1>(synLocSampleVec[synIdx]);
            synIdx++;  // Update coordinate
            qrySynStart = 0;
            qrySynEnd = 0;
            whileBool = true;
        } else {
            synIdx = 0;
            synStart = 0;
            synEnd = 0;
            qrySynStart = 0;
            qrySynEnd = 0;
            whileBool = false;
        }
    }

    return 0;
}


// Read the intervals written by multiinter: map<chr, vector<tuple<start, end, samples> > >.
map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > > COOR::load_shared_intervals(const string & inputFileName)
{
    // Save collinear coordinates
    map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > > synLocSampleVecMap;  // map<chr, vector<tuple<refStart, refEnd, vector<sample> > > >

    // open syntenic coordinations file
    GzChunkReader GzChunkReaderClass(inputFileName);

    // read line
    string line;
    while (GzChunkReaderClass.read_line(line)) {
        // Skip empty line
        if (line.empty()) {
            continue;
        }

        // split
        std::istringstream iss(line);
        vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

        synLocSampleVecMap[lineVec[0]].push_back(make_tuple(stoul(lineVec[1]), stoul(lineVec[2]), split(lineVec[4], ",")));  // Store the coordinates of collinearity on the ref and the sample name for that site
    }

    return synLocSampleVecMap;
}


// The query start and end of every interval in one sample, from its show-aligns file.
COOR::synAllStructure COOR::get_syn_coor(
    string sampleName,
    const string& inputFileName,
    const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
    const bool& findRevBool
)
{
    // Obtain the coordinates of collinearity on qry
    // map<chr, map<synStart, tuple<qrySynStart, qrySynEnd> > >
    synAllStructure chrStartSynQryLocMap;

    // If no sample name is submitted, extract according to the file
    if (sampleName.empty()) {
        vector<string> inputFileNameVecTmp = split(inputFileName, "/");  // Path splitting
        sampleName = inputFileNameVecTmp.back();

        std::regex reg1;
        if (sampleName.size() >= 3 && sampleName.compare(sampleName.size() - 3, 3, ".gz") == 0) {
            reg1 = std::regex(".aligns.gz");
        } else if (sampleName.size() >= 3 && sampleName.compare(sampleName.size() - 3, 3, ".GZ") == 0) {
            reg1 = std::regex(".aligns.GZ");
        } else {
            reg1 = std::regex(".aligns");
        }

        sampleName = regex_replace(sampleName, reg1, "");  // 'An-1.aligns' Delete '.aligns'
    }

    // Record sample name
    chrStartSynQryLocMap.sampleName = sampleName;

    // First initialize the sylLocVecOutMap
    for (const auto& [chromosome, locationSampleVec] : synLocSampleVecMap) {  // map<chr, vector<tuple<refStart, refEnd, vector<sample> > > >
        for (const auto& [synStart, synEnd, sampleVec] : locationSampleVec) {  // vector<tuple<refStart, refEnd, vector<sample> > >
            chrStartSynQryLocMap.chrStartSynQryLocMap[chromosome].emplace(synStart, make_tuple(0, 0));
        }
    }

    // Temporary syn coordinates
    string synChr = "";
    uint32_t synIdx = 0;  // Used to extract collinear coordinates
    uint32_t synStart = 0;
    uint32_t synEnd = 0;
    // Stores the coordinates of syn on qry
    uint32_t qrySynStart;
    uint32_t qrySynEnd;

    // Temporary chromosome numbers and coordinates
    string refChr = "";
    string qryChr = "";
    // Information on alignmenmt
    string AliRefStrand = "";
    string AliQryStrand = "";
    uint32_t aliRefStart = 0;
    uint32_t aliRefEnd = 0;
    // Boolean value (false) used to determine whether to loop the alignment
    bool aliBool = false;
    // The coordinates used to record the syn are in the line of this alignment
    int32_t aliRowStartNum = 0;
    int32_t aliRowEndNum = INT32_MAX;

    // Line-specific information
    uint32_t refStart = 0;
    uint32_t refEnd = 0;
    string refSeq = "";
    uint32_t qryStart = 0;
    uint32_t qryEnd = 0;
    string qrySeq = "";

    // Constructed temporary bool value, not used, only submitted as a parameter
    bool whileBoolTmp = true;

    // The alignment block being read, and the query start of an interval found in a block
    uint64_t blockIdx = 0;
    uint64_t startBlockIdx = UINT64_MAX;
    uint32_t startBlockSyn = 0;  // synStart of that interval
    uint32_t startBlockQry = 0;

    // open aligns file
    GzChunkReader GzChunkReaderClass(inputFileName);

    // Record loop index. even ->ref odd ->qry
    int64_t forIdx = -1;

    // read line
    string line;

    while (GzChunkReaderClass.read_line(line)) {
        // Skip empty line
        if (line.empty()) {
            continue;
        }

        if (
            line == "\n" ||
            line[0] == ' ' ||
            line[0] == '=' ||
            line.find("--   END alignment ") != string::npos
        ) {  // ' /=/\n/END' alignment is skipped
            continue;
        } else {  // Get the soon-Aligns coordinates
            if (line.find("-- Alignments between") != string::npos) {  // New comparison chromosome    -- Alignments between chr1 and chr1
                // split
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                refChr = lineVec[3];  // Temporary value of the ref chromosome
                qryChr = lineVec[5];  // Temporary value of the qry chromosome

                // Collinear information update
                synChr = refChr;
                synIdx = 0;
                synStart = 0;
                synEnd = 0;
                renew_syn_loc(
                    sampleName,
                    synLocSampleVecMap,
                    synChr,
                    synIdx,
                    synStart,
                    synEnd,
                    qrySynStart,
                    qrySynEnd,
                    whileBoolTmp
                );

                // Reset coordinate
                AliRefStrand = "";
                AliQryStrand = "";

                // Empty string
                line.clear();
                string().swap(line);
                continue;
            } else if (line.find("-- BEGIN alignment ") != string::npos) {  // New alignment coordinates    -- BEGIN alignment [ +1 1078 - 68996 | +1 1 - 67961 ]
                line = strip(line.erase(0, 21), '\n');  // Delete '-- BEGIN alignment [' contains 21 characters
                line = line.erase(line.size()-2, 2);  // Remove ']' a total of 2 characters, position in the last two

                vector<string> lineVec = split(line, " | ");  // Partition '+1 278-1703-1 2148-751 '

                // Get alignment direction, start and end information  ref
                string AliRefStrandTmp;
                uint32_t aliRefStartTmp;
                uint32_t aliRefEndTmp;
                tie(AliRefStrandTmp, aliRefStartTmp, aliRefEndTmp) = get_alignment_loc(
                    lineVec[0]
                );

                // Get alignment direction, start and end information  qry
                string AliQryStrandTmp;
                uint32_t aliQryStartTmp;
                uint32_t aliQryEndTmp;
                tie(AliQryStrandTmp, aliQryStartTmp, aliQryEndTmp) = get_alignment_loc(
                    lineVec[1]
                );

                // Reset the index of the sequence
                forIdx = -1;
                blockIdx++;

                // Skip this read before the coordinates are collinear.
                if (aliRefEndTmp < synStart) {
                    aliBool = false;
                }
                // Determines whether to skip the reverse complementary sequence and skip this read.
                else if (!findRevBool && (AliRefStrandTmp == "-1" || AliQryStrandTmp == "-1")) {
                    chrStartSynQryLocMap.reverseSkipped++;
                    debug_stream() << "Reverse alignment skipped: " << synChr << " " << line << '\n';
                    aliBool = false;
                } else if (refChr != qryChr) {
                    // ref and qry have different chromosomes, skip this read.
                    chrStartSynQryLocMap.chromosomeSkipped++;
                    debug_stream() << "Alignment between different chromosomes skipped: " << refChr << " != " << qryChr << '\n';
                    aliBool = false;
                } else {
                    // Reset coordinate
                    AliRefStrand = AliRefStrandTmp;
                    aliRefStart = aliRefStartTmp;
                    aliRefEnd = aliRefEndTmp;
                    AliQryStrand = AliQryStrandTmp;
                    aliBool = true;

                    // Calculate the approximate line where syn is located,
                    aliRowStartNum = ((static_cast<int32_t>(synStart) - static_cast<int32_t>(aliRefStart))/49)*2-10;
                    aliRowEndNum = ((static_cast<int32_t>(synEnd) - static_cast<int32_t>(aliRefStart))/49)*2-10;
                }
            } else if (isdigit(line[0]) != 0 && aliBool && synEnd > 0) {
                // Only loops that start with a number and contain syn
                // If the map is done, again skip it, and when it's done it means 'synEnd==0'.
                forIdx++;  // The number of rows is even ref odd qry

                // If the line is smaller than the threshold, skip
                if (forIdx < aliRowStartNum) {
                    continue;
                }

                // Split string
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                if (( forIdx & 1 ) == 0) {  // even
                    // Reset coordinates (this)
                    refSeq = lineVec[1];
                    // Temporary ref sequence
                    string refSeqTmp = refSeq;
                    //Remove '.' to calculate length
                    refSeqTmp.erase(remove(refSeqTmp.begin(), refSeqTmp.end(), '.'), refSeqTmp.end());
                    if (AliRefStrand == "+1") {  // Forward alignment
                        refStart = stoul(lineVec[0]);
                        refEnd = refStart + refSeqTmp.size() - 1;
                    } else {  // Reverse alignment
                        refEnd = stoul(lineVec[0]);
                        refStart = refEnd - refSeqTmp.size() + 1;
                    }
                } else {  // odd
                    // Reset coordinates (this)
                    qrySeq = lineVec[1];
                    // Temporary ref sequence
                    string qrySeqTmp = qrySeq;
                    // Remove '.' to calculate length
                    qrySeqTmp.erase(remove(qrySeqTmp.begin(), qrySeqTmp.end(), '.'), qrySeqTmp.end());
                    if (AliQryStrand == "+1") {  // Forward alignment
                        qryStart = stoul(lineVec[0]);
                        qryEnd = qryStart + qrySeqTmp.size() - 1;
                    } else {  // Reverse alignment
                        qryEnd = stoul(lineVec[0]);
                        qryStart = qryEnd - qrySeqTmp.size() + 1;
                    }

                    // If the colinear interval is before that interval, update the colinear coordinates, but to prevent an endless loop, so when 'synEnd==0' means that the dictionary has been traversed, skip
                    while (synEnd > 0 && synEnd < refStart) {
                        renew_syn_loc(
                            sampleName,
                            synLocSampleVecMap,
                            synChr,
                            synIdx,
                            synStart,
                            synEnd,
                            qrySynStart,
                            qrySynEnd,
                            whileBoolTmp
                        );

                        // Calculate the approximate line where syn is located,
                        aliRowStartNum = ((static_cast<int32_t>(synStart) - static_cast<int32_t>(aliRefStart))/49)*2-10;
                        aliRowEndNum = ((static_cast<int32_t>(synEnd) - static_cast<int32_t>(aliRefStart))/49)*2-10;

                        // Check whether syn is included in the comparison. Skip the lines that do not contain SYN
                        if (aliRefEnd < synStart) {  // Skip this read before the coordinates are collinear
                            aliBool = false;
                        }
                    }

                    // Determines whether to enter the while loop
                    bool whileBool = true;

                    // Record the query coordinates of the interval
                    while (
                        ((refStart <= synStart && synStart <= refEnd) ||
                        (refStart <= synEnd && synEnd <= refEnd)) &&
                        whileBool
                    ) {
                        uint32_t qrySynStartTmp = find_qry_syn(
                            synStart,
                            refStart,
                            refEnd,
                            refSeq,
                            AliQryStrand,
                            qryStart,
                            qryEnd,
                            qrySeq
                        );

                        uint32_t qrySynEndTmp = find_qry_syn(
                            synEnd,
                            refStart,
                            refEnd,
                            refSeq,
                            AliQryStrand,
                            qryStart,
                            qryEnd,
                            qrySeq
                        );

                        if (qrySynStartTmp != 0) {
                            startBlockIdx = blockIdx;
                            startBlockSyn = synStart;
                            startBlockQry = qrySynStartTmp;
                        }
                        const uint32_t blockQrySynStart = (startBlockIdx == blockIdx && startBlockSyn == synStart) ? startBlockQry : 0;

                        // See if you find it. If you find it, add it to the total hash table
                        syn_all_loc_push(
                            chrStartSynQryLocMap,
                            refChr,
                            qrySynStartTmp,
                            qrySynEndTmp,
                            blockQrySynStart,
                            refStart,
                            refEnd,
                            qryStart,
                            qryEnd,
                            synStart,
                            synEnd,
                            qrySynStart,
                            qrySynEnd,
                            whileBool,
                            aliRowStartNum,
                            aliRowEndNum
                        );

                        // If both coordinates are found, or if synEnd has been reached, update the syn coordinates
                        if (
                            (qrySynStart > 0 && qrySynEnd > 0) ||
                            (refStart <= synEnd && synEnd <= refEnd) ||
                            synEnd < refStart
                        ) {
                            renew_syn_loc(
                                sampleName,
                                synLocSampleVecMap,
                                synChr,
                                synIdx,
                                synStart,
                                synEnd,
                                qrySynStart,
                                qrySynEnd,
                                whileBool
                            );
                            // Check whether syn is included in the comparison. Skip the lines that do not contain SYN
                            if (aliRefEnd < synStart) {  // Before the coordinates are collinear, skip this read.
                                aliBool = false;
                            }
                            // Calculate the approximate line where syn is located,
                            aliRowStartNum = ((static_cast<int32_t>(synStart) - static_cast<int32_t>(aliRefStart))/49)*2-10;
                            aliRowEndNum = ((static_cast<int32_t>(synEnd) - static_cast<int32_t>(aliRefStart))/49)*2-10;
                        }
                    }
                }
            }
        }
    }

    return chrStartSynQryLocMap;
}


// Write every interval, and the gaps between them, with the query coordinates of each sample (0 0: not syntenic).
int COOR::save_result(
    const map<string, vector<tuple<uint32_t, uint32_t, vector<string> > > >& synLocSampleVecMap,
    const map<string, unordered_map<string, unordered_map<uint32_t, tuple<uint32_t, uint32_t> > > >& sampleChrStartSynQryLocMap,
    const string& outputFileName
) {
    SAVE SAVEClass(outputFileName);

    stringstream outStream; // Use stringstream instead of string concatenation
    static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // The cache size is 10mb

    // save result
    for (const auto& [chromosome, locationSampleVec] : synLocSampleVecMap) {  // map<chr, vector<tuple<refStart, refEnd, vector<sample> > > >
        // Record the last collinear coordinate to prevent collinearity between intervals
        uint64_t preSynEnd = 0;

        for (const auto& [synStart, synEnd, sampleVec] : locationSampleVec) {  // vector<tuple<refStart, refEnd, vector<sample> > >
            // Otherwise, check whether there is an interval
            if(preSynEnd != 0 && synStart > preSynEnd + 1) {
                outStream << chromosome << '\t' << preSynEnd + 1 << '\t' << synStart - 1;

                for (const auto& it3 : sampleChrStartSynQryLocMap) {  // map<sampleName, map<chr, map<synStart, tuple<qrySynStart, qrySynEnd> > > >
                    outStream << '\t' << it3.first << '\t' << 0 << '\t' << 0;
                }
                outStream << '\n';
            }

            preSynEnd = synEnd;  // Record the coordinates of the previous collinearity

            // Information about the current node
            outStream << chromosome << '\t' << synStart << '\t' << synEnd;
            for (const auto& it3 : sampleChrStartSynQryLocMap) {  // map<sampleName, map<chr, map<synStart, tuple<qrySynStart, qrySynEnd> > > >
                const auto& chrStartSynQryLoc = it3.second.at(chromosome).at(synStart);
                outStream << '\t' << it3.first << '\t' << get<0>(chrStartSynQryLoc) << '\t' << get<1>(chrStartSynQryLoc);
            }
            outStream << '\n';

            if (outStream.tellp() >= CACHE_SIZE) {  // The cache size is 10mb
                string outTxt = outStream.str();
                SAVEClass.save(outTxt);
                // Clearing a stringstream
                outStream.str(string());
                outStream.clear();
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