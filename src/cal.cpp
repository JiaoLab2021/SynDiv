#include "../include/cal.hpp"

#include <algorithm>
#include <atomic>
#include <future>
#include <malloc.h>
#include <regex>
#include <zlib.h>

#include "../include/ThreadPool.hpp"
#include "../include/kseq.h"
#include "../include/logger.hpp"
#include "../include/progress_tracker.hpp"
#include "../include/save.hpp"
#include "../include/strip_split_join.hpp"

using namespace std;

namespace CALNAME {
    KSEQ_INIT(gzFile, gzread)
}

namespace {
// The outputs of cal in the log: the main table and its ".ins" companion.
string describe_outputs(const string & outputFileName) {
    return outputFileName.empty() ? "to stdout" : "to '" + outputFileName + "' and '" + outputFileName + ".ins'";
}
}

// Read the inputs of cal: the .aligns file of each sample, the insertions of no_syn and the pair files of no_syn_alignment.
tuple<map<string, string>, unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > >, map<string, map<string, string> > > CALNAME::load_cal_inputs(
    const vector<string> & alignsTitles,
    const vector<string> & alignsVec,
    const string & noSynFileName,
    const string & syriConfigFileName
) {
    // ------ Aligns ------
    map<string, string> alignsMap;  // map<sampleName, alignsPath>

    uint32_t indexTmp = 0;  // Index of record title
    std::regex reg1("\\.aligns(\\.gz|\\.GZ)?$", std::regex_constants::icase);

    for (const auto& alignsPathTmp : alignsVec) {
        string alignsTitleTmp;

        // If it contains title
        if (!alignsTitles.empty()) {
            alignsTitleTmp = alignsTitles[indexTmp];
        } else {
            size_t lastSlashPos = alignsPathTmp.find_last_of("/");
            alignsTitleTmp = alignsPathTmp.substr(lastSlashPos + 1);
            alignsTitleTmp = regex_replace(alignsTitleTmp, reg1, "");
        }

        // Assignment
        alignsMap[alignsTitleTmp] = alignsPathTmp;

        indexTmp++;  // Index iteration
    }

    // ------ SynDiv_c no_syn ------
    unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > > insChrStartSampleLociTupMap;  // map<chr, map<start, map<sample, tuple<start, length> > > >

    // open file
    GzChunkReader GzChunkReaderClassForSynDiv_c(noSynFileName);

    // read line
    string line;
    while (GzChunkReaderClassForSynDiv_c.read_line(line)) {
        // Skip empty lines
        if (line.empty()) continue;

        // split
        std::istringstream iss(line);
        vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

        string chromosome = lineVec[0];
        uint32_t refStart = isdigit(lineVec[1][0]) ? stoul(lineVec[1]) : 0;

        if (refStart == 0) continue;

        auto& sampleLociTupMap = insChrStartSampleLociTupMap[chromosome][refStart];

        for (uint32_t i = 2; i < lineVec.size(); i++) {
            vector<string> sampleNameLociVec = split(lineVec[i], ":");
            if (sampleNameLociVec.size() < 2) continue;  // Skip
            string& sampleName = sampleNameLociVec[0];
            vector<string> regions = split(sampleNameLociVec[1], ";");

            uint32_t minStart = UINT32_MAX;
            uint32_t sampleLen = 0;

            for (const auto& region : regions) {
                vector<string> lociVec = split(region, "-");
                if (lociVec.size() < 2) continue;  // Skip malformed regions
                uint32_t qryStart = isdigit(lociVec[0][0]) ? stoul(lociVec[0]) : 0;
                uint32_t qryEnd = isdigit(lociVec[1][0]) ? stoul(lociVec[1]) : 0;

                if (qryStart < minStart) minStart = qryStart;
                sampleLen += qryEnd - qryStart + 1;
            }

            sampleLociTupMap[sampleName] = make_tuple(minStart, sampleLen);
        }
    }

    // ------ SynDiv_p ------
    map<string, map<string, string>> sampleSampleSyriMap;  // map<sample1, map<sample2, syriOutPath> >

    // open file
    GzChunkReader GzChunkReaderClassForSynDiv_p(syriConfigFileName);

    // read line
    line.clear();
    while (GzChunkReaderClassForSynDiv_p.read_line(line)) {
        // Skip empty lines
        if (line.empty()) {
            continue;
        }

        // split
        std::istringstream iss(line);
        vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

        // Check if listed is 3
        if (lineVec.size() != 3) {
            throw runtime_error("'" + syriConfigFileName + "' does not have three columns.");
        }

        // Sample and route information
        const string& sample1 = lineVec[0];
        const string& sample2 = lineVec[1];
        const string& syriPath = lineVec[2];

        sampleSampleSyriMap[sample1][sample2] = syriPath;
    }

    return make_tuple(alignsMap, insChrStartSampleLociTupMap, sampleSampleSyriMap);
}


// Parse '+1 278 - 1703' of a '-- BEGIN alignment' line into strand, start and end.
tuple<string, uint32_t, uint32_t> CALNAME::COORTRANS::get_alignment_loc(string infoTmp) {
    static const std::regex pat(R"(([+-])1\s+(\d+)\s*-\s*(\d+))");
    std::smatch m;
    if (!std::regex_search(infoTmp, m, pat) || m.size() != 4) {
        throw runtime_error("cannot parse alignment location: \"" + infoTmp + "\".");
    }
    std::string strand = m[1].str();                // "+" or "-"
    uint32_t a = (uint32_t)std::stoul(m[2].str());  // start
    uint32_t b = (uint32_t)std::stoul(m[3].str());  // end
    if (strand == "+") return {strand, a, b};
    else               return {strand, b, a};
}

// Read the next line of the .aligns file: a chromosome header, an alignment block or one alignment row.
int CALNAME::COORTRANS::next_loci() {
    if (!endBool) {
        // read line
        string line;
        if (GzChunkReaderClass_->read_line(line)) {
            // Skip empty lines
            if (line.empty()) {
                return 0;
            }

            // new chromosome pair
            if (line.find("-- Alignments between") != string::npos) {  // New aligned chromosomes    -- Alignments between chr1 and chr1
                // split string
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());

                string refChr = lineVec[3];  // Temporary value for ref chromosome
                string qryChr = lineVec[5];  // Temporary value for qry chromosome

                if (refChr != qryChr) {
                    debug_stream() << "Alignment between different chromosomes skipped: " << refChr << " != " << qryChr << '\n';
                    chrBool = false;  // Record chromosome does not meet regulations
                } else {
                    chrBool = true;  // Record chromosome compliance
                }

                // A section between different chromosomes belongs to no chromosome (its alignments are skipped)
                const string sectionChr = (refChr == qryChr) ? refChr : "";
                if (sectionChr != chr) {
                    clear_alignment();  // the block and row of the previous section no longer apply
                }

                // A chromosome whose sections are not next to each other: only the first group is read (warned once per run)
                if (!sectionChr.empty() && sectionChr != lastChr_ && seenChrs_.count(sectionChr)) {
                    static std::atomic<bool> warned{false};
                    if (!warned.exchange(true)) {
                        warning_stream() << "'" << aliFileName_ << "' has " << sectionChr << " in sections that are not next to each other; only the first group of sections is used.\n";
                    }
                }

                // alignment chromosome information update
                chr = sectionChr;
                if (!chr.empty()) {
                    seenChrs_.insert(chr);
                    lastChr_ = chr;
                }
            } else if (line.find("-- BEGIN alignment ") != string::npos && chrBool && findChrBool) {  // New aligned chromosomes   -- BEGIN alignment [ +1 1078 - 68996 | +1 1 - 67961 ], Chromosomes must conform to regulations
                line = strip(line.erase(0, 21), '\n');  // Delete '-- BEGIN alignment [ ' 21 characters in total
                line = line.erase(line.size()-2, 2);  //Delete ' ]', a total of 2 characters, located in the last two characters

                vector<string> lineVec = split(line, " | ");  // split '+1 278 - 1703 | -1 2148 - 751'

                // Get information about alignment direction, start and end, ref
                tie(aliRefStrand, aliRefStart, aliRefEnd) = get_alignment_loc(
                    lineVec[0]
                );

                // Get information about alignment direction, start and end, qry
                tie(aliQryStrand, aliQryStart, aliQryEnd) = get_alignment_loc(
                    lineVec[1]
                );
            } else if (isdigit(line[0]) != 0 && chrBool && findChrBool && aliBool) {
                // Loop only on lines starting with a number and containing syn
                // The chromosome must comply with the regulations, and the start and end of the comparison must comply with the regulations.
                // ------ Ref ------
                // split
                std::istringstream iss(line);
                vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());
                if (lineVec.size() < 2) {
                    throw runtime_error("'" + aliFileName_ + "': incomplete alignment row -> " + line);
                }

                // Reset coordinates (this)
                refSeq = lineVec[1];
                // Calculate length without '.'
                uint32_t refSeqLen = std::count_if(refSeq.begin(), refSeq.end(), [](char c){ return c != '.'; });
                if (aliRefStrand == "+") {  // forward comparison
                    refStart = stoul(lineVec[0]);
                    refEnd = refStart + refSeqLen - 1;
                    refLoci = refStart - 1;  // Refresh coordinates
                } else {  // reverse comparison
                    refEnd = stoul(lineVec[0]);
                    refStart = refEnd - refSeqLen + 1;
                    refLoci = refEnd + 1;  // Refresh coordinates
                }

                // ------ Qry ------
                // Read next line
                if (!GzChunkReaderClass_->read_line(line)) {
                    throw runtime_error("'" + aliFileName_ + "': the file ends inside an alignment.");
                }

                // split
                std::istringstream iss1(line);
                vector<string> infoVecTmp(std::istream_iterator<std::string>{iss1}, std::istream_iterator<std::string>());
                lineVec.assign(infoVecTmp.begin(), infoVecTmp.end());
                if (lineVec.size() < 2) {
                    throw runtime_error("'" + aliFileName_ + "': incomplete alignment row -> " + line);
                }

                // Refresh coordinates (this)
                qrySeq = lineVec[1];
                // Calculate length without '.'
                uint32_t qrySeqLen = std::count_if(qrySeq.begin(), qrySeq.end(), [](char c){ return c != '.'; });
                if (aliQryStrand == "+") {  // forward comparison
                    qryStart = stoul(lineVec[0]);
                    qryEnd = qryStart + qrySeqLen - 1;
                    qryLoci = qryStart - 1;  // Refresh coordinates
                } else {  // reverse comparison
                    qryEnd = stoul(lineVec[0]);
                    qryStart = qryEnd - qrySeqLen + 1;
                    qryLoci = qryEnd + 1;  // Refresh coordinates
                }

                // ------ Refresh coordinates ------
                idxTmp = -1;
            }
        } else {  // File traversal completed
            chr.clear();
            clear_alignment();
            fileChrs_ = seenChrs_;  // every pass starts at the beginning of the file
            allSeen_ = true;
            endBool = true;  // Record whether the file has been traversed
        }
    }

    return 0;
}

// Forget the alignment block and row of the previous section.
void CALNAME::COORTRANS::clear_alignment() {
    aliRefStrand.clear();
    aliRefStart = 0;
    aliRefEnd = 0;
    aliQryStrand.clear();
    aliQryStart = 0;
    aliQryEnd = 0;
    refStart = 0;
    refSeq.clear();
    refEnd = 0;
    qryStart = 0;
    qrySeq.clear();
    qryEnd = 0;
    refLoci = 0;
    idxTmp = -1;
    qryLoci = 0;
}

// Move to the section of a chromosome; a section that lies behind is reached by reading the file again.
void CALNAME::COORTRANS::seek_chromosome(const string & chr_) {
    if (chr == chr_ || (allSeen_ && !fileChrs_.count(chr_))) {  // already there, or the file has no section for chr_
        return;
    }
    if (seenChrs_.count(chr_)) {  // passed in this pass: start again from the beginning of the file
        GzChunkReaderClass_ = std::make_unique<GzChunkReader>(aliFileName_, bufferSize_);
        endBool = false;
        chr.clear();
        clear_alignment();
        seenChrs_.clear();
        lastChr_.clear();
    }

    findChrBool = false;  // skip the alignments of other chromosomes
    while (chr != chr_ && !endBool) {
        next_loci();
    }
    findChrBool = true;
}

// The query coordinate of a reference position (0: not aligned); a deletion column gives the previous query base.
uint32_t CALNAME::COORTRANS::find_loci(
    const string & chr_,
    uint32_t refLoci_
) {
    // Move to the section of chr_ when the chromosome changes
    if (chr_ != reqChr_) {
        reqChr_ = chr_;
        seek_chromosome(chr_);
    }
    if (endBool || chr != chr_) {
        return 0;
    }

    // Determine whether the alignment termination is less than 'refLoci_' (only within the section of chr_)
    while (aliRefEnd < refLoci_ && !endBool && chr == chr_) {
        aliBool = false;  // Recording does not require align
        next_loci();  // next line
    }
    aliBool = true;  // The record needs to be aligned
    if (endBool || chr != chr_) {
        return 0;
    }

    // The file pointer points to the desired line
    while (refEnd < refLoci_ && !endBool && chr == chr_) {
        next_loci();  // next line
    }
    if (endBool || chr != chr_) {
        return 0;
    }

    // Find the desired row
    if (refStart <= refLoci_ && refLoci_ <= refEnd && refLoci < refLoci_) {
        for (size_t idx = idxTmp + 1; idx < refSeq.length(); idx++) {
            // ref
            if (refSeq[idx] != '.') {
                if (aliRefStrand == "+") {  // forward
                    refLoci++;
                } else {  // reverse
                    refLoci--;
                }
            }

            // qry
            if (qrySeq[idx] != '.') {
                if (aliQryStrand == "+") {  // forward
                    qryLoci++;
                } else {  // reverse
                    qryLoci--;
                }
            }

            idxTmp = idx;  // refresh index

            // Determine whether it is the coordinates you are looking for
            if (refLoci == refLoci_) {
                break;  // Break out of loop
            }
        }
    } else if (refStart <= refLoci_ && refLoci_ <= refEnd && refLoci == refLoci_) {
        return qryLoci;  // Return coordinates
    } else {  // did not find
        return 0;
    }

    return qryLoci;
}


// Load the SYNAL blocks of a *.syn.out file.
CALNAME::SYRIOUT::SYRIOUT(const string & fileName) {
    GzChunkReader GzChunkReaderClass(fileName);
    string line;
    while (GzChunkReaderClass.read_line(line)) {
        // Skip empty lines or lines without SYNAL
        if (line.empty() || line.find("SYNAL") == string::npos) {
            continue;
        }

        std::istringstream iss(line);
        vector<string> lineVec(std::istream_iterator<std::string>{iss}, std::istream_iterator<std::string>());
        if (lineVec.size() != 12) {
            throw runtime_error("'" + fileName + "': expected 12 columns -> " + line);
        }
        if (lineVec[10] != "SYNAL") {
            continue;
        }

        uint32_t start = stoul(lineVec[1]);
        uint32_t end = stoul(lineVec[2]);
        if (start > end) std::swap(start, end);
        chrBlockVecMap_[lineVec[0]].emplace_back(start, end);
    }

    // ------ Sort by start and keep the running maximum of the ends ------
    for (auto& [chromosome, blockVec] : chrBlockVecMap_) {
        stable_sort(blockVec.begin(), blockVec.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        auto& maxEndVec = chrMaxEndVecMap_[chromosome];
        uint32_t maxEnd = 0;
        for (const auto& block : blockVec) {
            maxEnd = max(maxEnd, block.second);
            maxEndVec.push_back(maxEnd);
        }
    }
}

// Find the first block (by start) that contains a position.
int CALNAME::SYRIOUT::find_loci(
    const string & chr_,
    uint32_t refLoci_
) {
    const auto findIter = chrBlockVecMap_.find(chr_);
    if (findIter == chrBlockVecMap_.end()) {
        return 0;
    }
    const auto& blockVec = findIter->second;
    const auto& maxEndVec = chrMaxEndVecMap_.at(chr_);

    // Blocks [0, startEnd) start at or before refLoci_; the first of them that ends at or after it contains it
    const size_t startEnd = upper_bound(blockVec.begin(), blockVec.end(), refLoci_, [](uint32_t loci, const auto& block) { return loci < block.first; }) - blockVec.begin();
    const size_t idx = lower_bound(maxEndVec.begin(), maxEndVec.begin() + startEnd, refLoci_) - maxEndVec.begin();
    if (idx == startEnd) {
        return 0;
    }

    chr = chr_;
    refStart = blockVec[idx].first;
    refEnd = blockVec[idx].second;
    return 1;
}


// Read the chromosome lengths of a FASTA, and optionally their order.
map<string, uint32_t> CALNAME::read_fasta_lengths(
    const string & referenceFileName,
    vector<string> * refChrOrder
)
{

    map<string, uint32_t> refLenMap;  // Reference Genome Length Information

    // input file stream
    gzFile gzfp = gzopen(referenceFileName.c_str(), "rb");

    // open file
    if(!gzfp) {
        throw runtime_error("'" + referenceFileName + "': cannot open (if the file exists, raise 'ulimit -n').");
    } else {
        kseq_t *ks;
        ks = kseq_init(gzfp);

        int status;
        while ((status = kseq_read(ks)) >= 0) {
            if (refChrOrder != nullptr && refLenMap.find(ks->name.s) == refLenMap.end()) refChrOrder->push_back(ks->name.s);
            refLenMap[ks->name.s] = ks->seq.l;
        }

        // free memory, close file
        kseq_destroy(ks);
        gzclose(gzfp);
        if (status < -1) throw runtime_error("'" + referenceFileName + "': damaged FASTA.");
    }

    return refLenMap;
}


// ------ Calculate syntenic diversity ------

// Count, for one sample, the syntenic pairs it forms with every later sample at each reference position (change points only).
CALNAME::CALSTRUCTURE CALNAME::calculate_run(
    const string sampleName,
    const map<string, uint32_t> & refLenMap,
    const vector<string> & refChrOrder,
    const SYNCOOR & SynCoorTmp,
    const map<string, map<string, string> > & sampleSampleSyriMap,
    const map<string, string> & alignsMap,
    const unordered_map<string, unordered_map<uint32_t, unordered_map<string, tuple<uint32_t, uint32_t> > > > & insChrStartSampleLociTupMap,
    size_t bufferSize
) {
    // save result
    CALSTRUCTURE CALSTRUCTURETMP;

    // Sample name
    CALSTRUCTURETMP.sampleName = sampleName;

    // The number of sample
    const uint32_t sampleNum = SynCoorTmp.sampleNameVec.size();

    // ------ Find the index of sampleName ------
    // Find the next index after sampleName
    vector<string>::const_iterator findResult = find(SynCoorTmp.sampleNameVec.begin(), SynCoorTmp.sampleNameVec.end(), sampleName);
    int idxTmp = distance(SynCoorTmp.sampleNameVec.begin(), findResult) + 1;

    // If it is the last sample, just skip it
    if (static_cast<uint32_t>(idxTmp) > sampleNum - 1) {
        return CALSTRUCTURETMP;
    }

    // ------ Syntenic Coordinate ------
    // The map of the collinear coordinate class
    map<string, SYRIOUT> SyriOutMap;  // map<sampleName, SYRIOUT>

    if (sampleName != "reference") {  // It is not necessary to compare the reference genome with others. If it is at the end, skip it
        // Find the sample iterator
        map<string, map<string, string> >::const_iterator findIter1 = sampleSampleSyriMap.find(sampleName);
        if (findIter1 == sampleSampleSyriMap.end()) {  // Warn if no syri.out file for this sample is submitted
            debug_stream() << "'" << sampleName << "' is not in --syri_outs.\n";
        }

        // Judging from the post-index sample
        for (size_t i = idxTmp; i < sampleNum; i++) {
            string sampleName2 = SynCoorTmp.sampleNameVec[i];

            if (sampleName2 == "reference") {  // Reference genome without syri.out
                continue;
            }

            // Due to too few coordinates or other reasons, there is no alignment result for this sample, and an empty class is constructed
            if (findIter1 == sampleSampleSyriMap.end()) {
                // SYRIOUT
                SyriOutMap[sampleName2] = SYRIOUT();
                continue;
            }

            // Find the iterator of sample2
            map<string, string>::const_iterator findIter2 = findIter1->second.find(sampleName2);

            if (findIter2 == findIter1->second.end()) {  // Warn if no syri.out file for this sample is submitted
                debug_stream() << "The pair '" << sampleName << "' and '" << sampleName2 << "' is not in --syri_outs.\n";

                // Due to too few coordinates or other reasons, there is no alignment result for this sample, and an empty class is constructed
                SyriOutMap[sampleName2] = SYRIOUT();  // SYRIOUT
                continue;
            }
            string syriOutPath = findIter2->second;

            // SYRIOUT
            SyriOutMap[sampleName2] = SYRIOUT(syriOutPath);
        }
    }

    // ------ Coordinate transformation ------
    // Coordinate conversion class map
    map<string, COORTRANS> CoorTransMap;  // map<sampleName, COORTRANS>

    // Judging from the post-index sample
    for (size_t i = idxTmp - 1; i < sampleNum; i++) {

        string sampleName2 = SynCoorTmp.sampleNameVec[i];

        if (sampleName2 == "reference") {  // The reference genome has no .aligns
            continue;
        }

        // Find the aligns path
        map<string, string>::const_iterator findIter1 = alignsMap.find(sampleName2);
        if (findIter1 == alignsMap.end()) {  // If the aligns file corresponding to the sample is not submitted, an error will be reported
            throw runtime_error("'" + sampleName2 + "' has no --aligns file.");
        }

        // Temporary structure
        CoorTransMap[sampleName2] = COORTRANS(findIter1->second, bufferSize);
    }

    // ------ Calculate syntenic diversity ------
    // Every chromosome of 'coor' must be in the reference genome
    for (const auto& [chrTmp, lociSampleLociMap] : SynCoorTmp.coorChrLociSampleLociMap) {
        if (refLenMap.find(chrTmp) == refLenMap.end()) {
            throw runtime_error("the reference genome does not include '" + chrTmp + "'.");
        }
    }

    // Whether sampleName and sampleName2 are syntenic at a position where neither is in a row with the reference:
    // both unaligned, or both aligned and the base of sampleName lies in a SYNAL block of the pair
    auto unaligned_pair_syntenic = [&](const string & chrTmp, const string & sampleName2, uint32_t refLoci, map<uint32_t, string> & sampleSynOutMapTmp) {
        uint32_t lociA = CoorTransMap[sampleName].find_loci(chrTmp, refLoci);  // The coordinates of the reference genome go to sampleName
        uint32_t lociB = CoorTransMap[sampleName2].find_loci(chrTmp, refLoci);  // The coordinates of the reference genome go to sampleName2
        const bool syntenic = (lociA == 0 && lociB == 0) || (lociA != 0 && lociB != 0 && SyriOutMap[sampleName2].find_loci(chrTmp, lociA) > 0);
        if (syntenic && DEBUG_ENABLED) {
            sampleSynOutMapTmp[refLoci] += sampleName2 + ":" + to_string(lociA) + "-" + to_string(lociB) + ";";
            debug_stream() << chrTmp << " " << sampleName << " " << sampleName2 << " " << refLoci << " lociA:" << lociA << " lociB:" << lociB << " syn:true" << endl;
        }
        return syntenic;
    };

    // Traverse the chromosomes in the order of the reference genome, which is the order of the .aligns sections
    for (const string& chrTmp : refChrOrder) {
        const uint32_t refLen = refLenMap.at(chrTmp);  // chromosome length
        const auto coorIter = SynCoorTmp.coorChrLociSampleLociMap.find(chrTmp);

        // Coordinates of insertion
        const auto insChrIter = insChrStartSampleLociTupMap.find(chrTmp);
        const auto* insStartSampleLociTupMap = (insChrIter != insChrStartSampleLociTupMap.end()) ? &insChrIter->second : nullptr;

        // initialize dictionary
        auto& sampleSynOutMap = CALSTRUCTURETMP.sampleSynOutMap[chrTmp];  // synteny + insertion
        auto& refStartAveSynMap = CALSTRUCTURETMP.sampleSynOutInsMap[chrTmp];  // insertion
        auto& sampleSynOutMapTmp =  CALSTRUCTURETMP.sampleSynOutMapTmp[chrTmp];  // debug

        // record last coordinate
        uint32_t refEndTmp = 0;

        // Record the collinearity score of the last refLoci, if it is the same, it will not be stored. Reduce memory consumption
        uint32_t preSynNum = 0;

        // Score a position outside the rows (before the first row, between rows, after the last row)
        auto count_uncovered = [&](uint32_t refLoci) {
            uint32_t synNumTmp = 0;  // Collinearity Quantity, Temporary
            if (sampleName != "reference") {  // the reference is syntenic with nobody outside the rows
                for (uint32_t i = idxTmp; i < sampleNum; i++) {
                    if (unaligned_pair_syntenic(chrTmp, SynCoorTmp.sampleNameVec[i], refLoci, sampleSynOutMapTmp)) synNumTmp++;
                }
            }
            if (synNumTmp != preSynNum) {
                sampleSynOutMap[refLoci] = synNumTmp;
                preSynNum = synNumTmp;
            }
        };

        // ------ Rows of 'coor' ------
        if (coorIter != SynCoorTmp.coorChrLociSampleLociMap.end()) {
            for(const auto& [refStart, SampleLociMap] : coorIter->second) {  // map<refStart, map<sample, tuple(start, end)> >
                // start and end of the line
                uint32_t refEnd = get<1>(SampleLociMap.at("reference"));

                // If there is a distance from the previous coordinate
                if (static_cast<uint32_t>(refStart) - refEndTmp > 1) {
                    for (uint32_t refLoci = refEndTmp + 1; refLoci < static_cast<uint32_t>(refStart); refLoci++) {
                        count_uncovered(refLoci);
                    }
                } else if (sampleName != "reference" && insStartSampleLociTupMap != nullptr) {  // Note: Insertions do not have corresponding coordinates on the reference genome, hence they are stored in sampleSynOutInsMap.
                    const auto insStartIter = insStartSampleLociTupMap->find(refStart);
                    if (insStartIter != insStartSampleLociTupMap->end()) {
                        const auto insLociMapFindIter = insStartIter->second.find(sampleName);
                        if (insLociMapFindIter != insStartIter->second.end()) {  // The sample is inserted at this site
                            uint32_t sampleStart = get<0>(insLociMapFindIter->second);  // Start of the synteny gap
                            uint32_t sampleLen = get<1>(insLociMapFindIter->second);  // Length of the synteny gap

                            uint64_t synNumInsTmp = 0;  // Amount of synteny

                            for (uint32_t i = idxTmp; i < sampleNum; i++) {
                                const string& sampleName2 = SynCoorTmp.sampleNameVec[i];

                                if (SyriOutMap[sampleName2].find_loci(chrTmp, sampleStart) <= 0) continue;  // If there is no synteny, skip;

                                auto [sampleSynChr, sampleSynStart, sampleSynEnd] = SyriOutMap[sampleName2].get_alignment_loc();

                                synNumInsTmp += sampleSynEnd - sampleSynStart + 1;  // Amount of synteny
                            }

                            // Avoid division by zero and cache the number of samples
                            uint32_t validSampleCount = sampleNum - idxTmp;
                            if (validSampleCount > 0) {
                                float value = synNumInsTmp / static_cast<float>(static_cast<uint64_t>(sampleLen) * validSampleCount);
                                refStartAveSynMap[refStart] = (value > 1.0f) ? 1.0f : value;
                            }
                        }
                    }
                }

                // Calculate the score of the alignmentes area
                for (uint32_t refLoci = refStart; refLoci < refEnd + 1; refLoci++) {
                    uint32_t synNumTmp = 0;  // Amount of collinearity, temporary

                    for (uint32_t i = idxTmp; i < sampleNum; i++) {
                        const string& sampleName2 = SynCoorTmp.sampleNameVec[i];

                        // If there are coordinates in 'coor.txt', it means collinearity, record it directly
                        const bool synA = get<0>(SampleLociMap.at(sampleName)) > 0;
                        const bool synB = get<0>(SampleLociMap.at(sampleName2)) > 0;
                        if (synA && synB) {  // both syntenic
                            synNumTmp++;  // recorded as syn

                            // debug
                            if (DEBUG_ENABLED) {
                                sampleSynOutMapTmp[refLoci] += sampleName2 + ";";
                                debug_stream() << chrTmp << " " << sampleName << " " << sampleName2 << " " << refLoci << " syn:true" << endl;
                            }
                        } else if (!synA && !synB && sampleName != "reference" && unaligned_pair_syntenic(chrTmp, sampleName2, refLoci, sampleSynOutMapTmp)) {  // no syntenic
                            synNumTmp++;  // recorded as syn
                        }
                    }

                    // If it is different from the previous synNum, add
                    if (synNumTmp != preSynNum) {
                        sampleSynOutMap[refLoci] = synNumTmp;
                        preSynNum = synNumTmp;
                    }
                }

                // Update coordinates
                refEndTmp = refEnd;
            }
        }

        // ------ The rest of the chromosome after the last row (the whole chromosome without rows) ------
        for (uint32_t refLoci = refEndTmp + 1; refLoci <= refLen; refLoci++) {
            count_uncovered(refLoci);
        }
    }

    return CALSTRUCTURETMP;
}


// ------ Memory-saving mode ------

// Add the counts of one sample to the per-base totals, and its insertion scores to theirs.
int CALNAME::merge(
    const CALSTRUCTURE& calOutStr,
    const map<string, uint32_t> & refLenMap,
    map<string, vector<uint32_t> >& chrSynNumVecMap,
    map<string, map<uint32_t, float> > & chrLociAveSynNumInsMap
) {

    // ------ Positions on the reference ------
    for(const auto& [chromosome, chrLen] : refLenMap) {  // map<string, length>
        // Save the final result map<chr, vector<synNum> >
        auto& SynNumVec = chrSynNumVecMap[chromosome];

        // If it is merged for the first time, first initialize the length of SynNumVec to the length of the chromosome.
        if (SynNumVec.empty()) {
            SynNumVec = vector<uint32_t>(chrLen, 0);
        }

        // Iterator corresponding to chromosome
        map<string, map<uint32_t, uint32_t> >::const_iterator iter0 = calOutStr.sampleSynOutMap.find(chromosome);
        map<string, map<uint32_t, string> >::const_iterator iter3 = calOutStr.sampleSynOutMapTmp.find(chromosome);

        // A chromosome without change points adds nothing
        if (iter0 == calOutStr.sampleSynOutMap.end() || iter0->second.empty()) {
            continue;
        }

        // Temporary iterator that records the scores of the current and next positions
        map<uint32_t, uint32_t>::const_iterator iter1 = iter0->second.begin();
        map<uint32_t, uint32_t>::const_iterator iter2 = std::next(iter1);

        // Record the synNum of the previous node
        uint32_t preSynNumTmp = 0;

        // Circular chromosome length, each position added separately
        for (uint32_t refLoci = 1; refLoci < chrLen + 1; refLoci++) {
            // Determine whether the current position points to the first iterator
            if (iter0 != calOutStr.sampleSynOutMap.end() && refLoci == iter1->first) {  // If so, assign the number corresponding to the iterator
                preSynNumTmp = iter1->second;
            } else if (iter0 != calOutStr.sampleSynOutMap.end() && iter2 != iter0->second.end() && refLoci == iter2->first) {  // Go to the next node and update the iterator
                iter1++;  // update iterator
                iter2++;  // update iterator

                preSynNumTmp = iter1->second;  // Update coordinates
            }

            // site frequency overlay
            SynNumVec[refLoci - 1] += preSynNumTmp;

            // debug
            if (DEBUG_ENABLED) {
                if (preSynNumTmp > 0) {
                    debug_stream() << chromosome << " " << refLoci << " " << calOutStr.sampleName << " " << preSynNumTmp << " " << iter3->second.at(refLoci) << endl;
                }
            }
        }
    }

    // ------ Insertions ------
    for (auto& refStartAveSynMapIter : calOutStr.sampleSynOutInsMap) {  // map<chr, map<refLoci, synNumAve> >
        for (auto & StartAveSynIter : refStartAveSynMapIter.second) {  // map<refLoci, synNumAve>
            auto& LociAveSynNumInsMap = chrLociAveSynNumInsMap[refStartAveSynMapIter.first];
            auto findIter = LociAveSynNumInsMap.find(StartAveSynIter.first);
            if (findIter == LociAveSynNumInsMap.end()) {
                LociAveSynNumInsMap[StartAveSynIter.first] = StartAveSynIter.second;
            } else {
                findIter->second += StartAveSynIter.second;
            }
        }
    }

    return 0;
}


// Compute and write syntenic diversity, merging samples as their tasks finish (low memory).
int CALNAME::calculate(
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
) {
    // final result
    map<string, vector<uint32_t> > chrSynNumVecMap;  // map<chr, vector<synNum> >
    map<string, map<uint32_t, float> > chrLociAveSynNumInsMap;  // map<refChr, map<refStart, aveSynSum> >

    // ------ Calculate syntenic diversity ------
    // process pool
    ThreadPool pool(threads);
    const size_t MAX_THREADS_NUM = threads * 2;  // The most stored element in a multi-threaded vector, write out when it is greater than

    // Save the results of multiple threads
    /*
        map<string, map<uint32_t, uint32_t> > sampleSynOutMap;  // map<chr, map<refLoci, synNum> >
        map<string, map<uint32_t, string> > sampleSynOutMapTmp;  // map<chr, map<refLoci, sampleName> >  name2:pos1-pos2;name3:pos1-pos3
    */
    vector<future<CALSTRUCTURE> > calOutStrFutureVec;
    ProgressTracker progress(SynCoorTmp.sampleNameVec.size() - 1);  // one task per sample but the last

    // sample name
    for (const auto& iter1 : SynCoorTmp.sampleNameVec) {  // vector<sampleName>
        string sampleNameTmp = iter1;

        // last sample skipped
        if (sampleNameTmp == SynCoorTmp.sampleNameVec.back()) continue;

        // Submit and save results in multiple threads
        calOutStrFutureVec.push_back(
            pool.submit(
                calculate_run,
                sampleNameTmp,
                ref(refLenMap),
                ref(refChrOrder),
                ref(SynCoorTmp),
                ref(sampleSampleSyriMap),
                ref(alignsMap),
                ref(insChrStartSampleLociTupMap),
                bufferSize
            )
        );

        // If the length of calOutStrVecTmp is greater than the threshold, write it first and then submit the task
        if (calOutStrFutureVec.size() >= MAX_THREADS_NUM) {
            // Traversing the results returned by multiple threads
            for (auto&& calOutStrFuture : calOutStrFutureVec) {  // vector<future<CALSTRUCTURE> >
                CALSTRUCTURE calOutStr = calOutStrFuture.get();  // future<CALSTRUCTURE>
                // merged result
                merge(calOutStr, refLenMap, chrSynNumVecMap, chrLociAveSynNumInsMap);
                progress.hit();
            }

            calOutStrFutureVec.clear();
            vector<future<CALSTRUCTURE> >().swap(calOutStrFutureVec);

            malloc_trim(0); // 0 is for heap memory
        }
    }

    // The last combined results
    if (calOutStrFutureVec.size() > 0) {
        // Traversing the results returned by multiple threads
        for (auto&& calOutStrFuture : calOutStrFutureVec) {  // vector<future<CALSTRUCTURE> >
            CALSTRUCTURE calOutStr = calOutStrFuture.get();  // future<CALSTRUCTURE>
            // merged result
            merge(calOutStr, refLenMap, chrSynNumVecMap, chrLociAveSynNumInsMap);
            progress.hit();
        }
        calOutStrFutureVec.clear();
        vector<future<CALSTRUCTURE> >().swap(calOutStrFutureVec);

        malloc_trim(0); // 0 is for heap memory
    }

    progress.finish();

    // ------ Save the result (positions on the reference) ------
    stage_stream() << "Writing the results " << describe_outputs(outputFileName) << " ...\n";

    SAVE SAVEClass(outputFileName);

    stringstream outStream;  // Use stringstream instead of string concatenation
    static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // Cache size is 10mb
    outStream << "#CHROM\tPOS\tAll_States\tSyntenic_States\tSyntenic_Diversity\n";

    for (const auto& [chromosome, SynNumVec] : chrSynNumVecMap) {  // map<chr, vector<synNum> >
        uint32_t loci = 1;
        for (const auto& synNum : SynNumVec) {  // vector<synNum>
            outStream << chromosome << "\t" << loci << "\t" << allSynNum << "\t" << synNum << "\t" << 1.0 - synNum/(double)allSynNum << "\n";

            if (outStream.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                string outTxt = outStream.str();
                SAVEClass.save(outTxt);
                // empty stringstream
                outStream.str(string());
                outStream.clear();
            }
            ++loci;
        }

        if (outStream.tellp() > 0) {  // write one last time
            string outTxt = outStream.str();
            SAVEClass.save(outTxt);
            // empty stringstream
            outStream.str(string());
            outStream.clear();
        }
    }

    SAVEClass.close();

    // ------ Save the result (insertion) ------
    string outputFileNameIns = outputFileName;
    if (!outputFileNameIns.empty()) outputFileNameIns += ".ins";
    SAVE SAVEInsClass(outputFileNameIns);
    // total number of samples
    const uint32_t sampleNum = SynCoorTmp.sampleNameVec.size();
    // Score
    outStream << "#Insertion\n#CHROM\tPOS\tSyntenic_Diversity\n";
    for (auto LociAveSynNumInsMapIter : chrLociAveSynNumInsMap) {  // map<refChr, map<refStart, aveSynSum> >
        for (auto AveSynNumInsMapIter : LociAveSynNumInsMapIter.second) {  // map<refStart, aveSynSum>
            outStream << LociAveSynNumInsMapIter.first << "\t" << AveSynNumInsMapIter.first << "\t" << 1.0 - AveSynNumInsMapIter.second/(float)sampleNum << "\n";

            if (outStream.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                string outTxt = outStream.str();
                SAVEInsClass.save(outTxt);
                // empty stringstream
                outStream.str(string());
                outStream.clear();
            }
        }
    }

    if (outStream.tellp() > 0) {  // write one last time
        string outTxt = outStream.str();
        SAVEInsClass.save(outTxt);
        // empty stringstream
        outStream.str(string());
        outStream.clear();
    }
    SAVEInsClass.close();

    // Close the thread pool
    pool.stop();

    return 0;
}


// ------ Quick mode ------

// The per-base totals and insertion scores of one chromosome from the results of all samples.
tuple<string, vector<uint32_t>, map<uint32_t, float> > CALNAME::merge_fast(
    string chromosome,
    uint32_t chrLen,
    const vector<CALSTRUCTURE> & CALSTRUCTUREVec
) {
    // save result
    vector<uint32_t> synOutVecTmp(chrLen, 0);  //  vector<synNum>

    map<uint32_t, float> LociAveSynNumInsMap;  // Save the final result map<refStart, synNumAve> (insertion)

    // ------ Positions on the reference ------
    for (const auto& CALSTRUCTURETmp : CALSTRUCTUREVec) {  // vector<CALSTRUCTURE>
        // Iterator corresponding to chromosome
        map<string, map<uint32_t, uint32_t> >::const_iterator iter0 = CALSTRUCTURETmp.sampleSynOutMap.find(chromosome);
        map<string, map<uint32_t, string> >::const_iterator iter3 = CALSTRUCTURETmp.sampleSynOutMapTmp.find(chromosome);

        // A chromosome without change points adds nothing
        if (iter0 == CALSTRUCTURETmp.sampleSynOutMap.end() || iter0->second.empty()) {
            continue;
        }

        // Temporary iterator that records the scores of the current and next positions
        map<uint32_t, uint32_t>::const_iterator iter1 = iter0->second.begin();
        map<uint32_t, uint32_t>::const_iterator iter2 = std::next(iter1);

        // Record the synNum of the previous node
        uint32_t preSynNumTmp = 0;

        // Circular chromosome length, each position added separately
        for (uint32_t refLoci = 1; refLoci < chrLen + 1; refLoci++) {
            // Determine whether the current position points to the first iterator
            if (iter0 != CALSTRUCTURETmp.sampleSynOutMap.end() && refLoci == iter1->first) {  // If so, assign the number corresponding to the iterator
                preSynNumTmp = iter1->second;
            } else if (iter0 != CALSTRUCTURETmp.sampleSynOutMap.end() && iter2 != iter0->second.end() && refLoci == iter2->first) {  // Go to the next node and update the iterator
                iter1++;  // update iterator
                iter2++;  // update iterator

                preSynNumTmp = iter1->second;  // Update coordinates
            }

            // site frequency overlay
            synOutVecTmp[refLoci - 1] += preSynNumTmp;

            // debug
            if (DEBUG_ENABLED) {
                if (preSynNumTmp > 0)
                {
                    debug_stream() << chromosome << " " << refLoci << " " << CALSTRUCTURETmp.sampleName << " " << preSynNumTmp << " " << iter3->second.at(refLoci) << endl;
                }
            }
        }
    }

    // ------ Insertions ------
    for (const auto& calOutStr : CALSTRUCTUREVec) {  // vector<calOutStr>, in sample order
        const auto insIter = calOutStr.sampleSynOutInsMap.find(chromosome);  // map<chr, map<refLoci, synNumAve> >
        if (insIter == calOutStr.sampleSynOutInsMap.end()) continue;
        for (const auto& StartAveSynIter : insIter->second) {  // map<refLoci, synNumAve>
            auto findIter = LociAveSynNumInsMap.find(StartAveSynIter.first);
            if (findIter == LociAveSynNumInsMap.end()) {
                LociAveSynNumInsMap[StartAveSynIter.first] = StartAveSynIter.second;
            } else {
                findIter->second += StartAveSynIter.second;
            }
        }
    }

    return make_tuple(chromosome, move(synOutVecTmp), move(LociAveSynNumInsMap));
}


// Compute and write syntenic diversity, keeping all samples and merging chromosomes in parallel (fast mode).
int CALNAME::calculate_fast(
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
) {
    // ------ Calculate syntenic diversity ------
    // Results of the sample tasks, used by the merge tasks: declared before the pool so the workers finish first
    vector<CALSTRUCTURE> CALSTRUCTUREVecTmp;

    // thread pool
    ThreadPool pool(threads);

    // Save multi-threaded results
    /*
        map<string, map<uint32_t, uint32_t> > sampleSynOutMap;  // map<chr, map<refLoci, synNum> >
        map<string, map<uint32_t, string> > sampleSynOutMapTmp;  // map<chr, map<refLoci, sampleName> >  name2:pos1-pos2;name3:pos1-pos3
    */
    vector<future<CALSTRUCTURE> > calOutStrVecTmp;

    // sample name
    for (const auto& iter1 : SynCoorTmp.sampleNameVec) {  // vector<sampleName>
        string sampleNameTmp = iter1;

        // last sample skipped
        if (sampleNameTmp == SynCoorTmp.sampleNameVec[SynCoorTmp.sampleNameVec.size() - 1]) {
            continue;
        }

        // Submit and save results through multiple threads
        calOutStrVecTmp.push_back(
            pool.submit(
                calculate_run,
                sampleNameTmp,
                ref(refLenMap),
                ref(refChrOrder),
                ref(SynCoorTmp),
                ref(sampleSampleSyriMap),
                ref(alignsMap),
                ref(insChrStartSampleLociTupMap),
                bufferSize
            )
        );
    }

    // Multi-threaded result saving
    ProgressTracker progress(calOutStrVecTmp.size());
    for (size_t i = 0; i < calOutStrVecTmp.size(); i++) {
        CALSTRUCTUREVecTmp.push_back(calOutStrVecTmp[i].get());
        progress.hit();
    }
    progress.finish();
    calOutStrVecTmp.clear();
    vector<future<CALSTRUCTURE> >().swap(calOutStrVecTmp);
    malloc_trim(0);    // 0 is for heap memory


    // ------ Merge the result ------
    stage_stream() << "Merging the samples and writing the results " << describe_outputs(outputFileName) << " ...\n";
    vector<future<tuple<string, vector<uint32_t>, map<uint32_t, float> > > > mergeOutVec;
    for (const auto& iter1 : refLenMap) {  // map<chromosome, length>
        string chromosome = iter1.first;
        uint32_t chrLen = iter1.second;

        // Submit and save results through multiple threads
        mergeOutVec.push_back(
            pool.submit(
                merge_fast,
                chromosome,
                chrLen,
                ref(CALSTRUCTUREVecTmp)
            )
        );
    }


    // ------ Save the result ------
    string outputFileNameIns = outputFileName;
    if (!outputFileNameIns.empty()) outputFileNameIns += ".ins";

    SAVE SAVEClass(outputFileName);
    SAVE SAVEInsClass(outputFileNameIns);

    stringstream outStream; // Use stringstream instead of string concatenation
    stringstream outStreamIns; // Use stringstream instead of string concatenation
    static const streamoff CACHE_SIZE = 1024 * 1024 * 10; // Cache size is 10mb
    // total number of samples
    const uint32_t sampleNum = SynCoorTmp.sampleNameVec.size();
    outStream << "#CHROM\tPOS\tAll_States\tSyntenic_States\tSyntenic_Diversity\n";
    outStreamIns << "#Insertion\n#CHROM\tPOS\tSyntenic_Diversity\n";

    for (size_t i = 0; i < mergeOutVec.size(); ++i) {  // vector<future<tuple<string, vector<uint32_t> > > >
        auto [chromosome, calOutVec, LociAveSynNumInsMap] = mergeOutVec[i].get();  // Get multi-threaded results

        // ------ Positions on the reference ------
        uint32_t loci = 1;
        for (const auto& calOut : calOutVec) {  // // vector<uint32_t>
            outStream << chromosome << "\t" << loci << "\t" << allSynNum << "\t" << calOut << "\t" << 1.0 - calOut/(double)allSynNum << "\n";

            if (outStream.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                string outTxt = outStream.str();
                SAVEClass.save(outTxt);
                // Clear stringstream
                outStream.str(string());
                outStream.clear();
            }
            ++loci;
        }

        if (outStream.tellp() > 0) {  // Write for the last time
            string outTxt = outStream.str();
            SAVEClass.save(outTxt);
            // Clear stringstream
            outStream.str(string());
            outStream.clear();
        }

        // insertion
        for (auto AveSynNumInsMapIter : LociAveSynNumInsMap) {  // map<refStart, aveSynSum> (insertion)
            outStreamIns << chromosome << "\t" << AveSynNumInsMapIter.first << "\t" << 1.0 - AveSynNumInsMapIter.second/(float)sampleNum << "\n";

            if (outStreamIns.tellp() >= CACHE_SIZE) {  // Cache size is 10mb
                string outTxt = outStreamIns.str();
                SAVEInsClass.save(outTxt);
                // empty stringstream
                outStreamIns.str(string());
                outStreamIns.clear();
            }
        }

        if (outStreamIns.tellp() > 0) {  // write one last time
            string outTxt = outStreamIns.str();
            SAVEInsClass.save(outTxt);
            // empty stringstream
            outStreamIns.str(string());
            outStreamIns.clear();
        }
    }

    SAVEClass.close();
    SAVEInsClass.close();

    // Close thread pool
    pool.stop();

    return 0;
}