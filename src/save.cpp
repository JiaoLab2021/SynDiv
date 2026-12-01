#include "../include/save.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>

#include "../include/strip_split_join.hpp"

using namespace std;

// Open the output file; an empty name means stdout.
SAVE::SAVE(const string & outputFileName) : outputFileName_(outputFileName)
{
    gz_ = outputFileName_.find(".gz") != string::npos || outputFileName_.find(".GZ") != string::npos;
    if (gz_) {
        gzfpO = gzopen(outputFileName_.c_str(), "wb");
        if (!gzfpO) throw runtime_error("'" + outputFileName_ + "': cannot open for writing (if the directory exists, raise 'ulimit -n').");
    } else if (!outputFileName_.empty()) {
        fpO.open(outputFileName_, ios::out);
        if (!fpO) throw runtime_error("'" + outputFileName_ + "': cannot open for writing (if the directory exists, raise 'ulimit -n').");
    }
}

// Close quietly when close() was not called (an error is already on its way).
SAVE::~SAVE()
{
    if (gzfpO) gzclose(gzfpO);
}

// Write one chunk: newlines at both ends are dropped and one is added; an empty chunk writes nothing.
int SAVE::save(string & outTxt)
{
    outTxt = strip(outTxt, '\n');
    if (outTxt.empty()) {
        return 0;
    }

    outTxt += '\n';
    if (gz_) {
        for (size_t pos = 0; pos < outTxt.size();) {
            const unsigned length = static_cast<unsigned>(min<size_t>(outTxt.size() - pos, 1u << 30));
            if (gzwrite(gzfpO, outTxt.data() + pos, length) != static_cast<int>(length)) {
                throw runtime_error("'" + outputFileName_ + "': write failed.");
            }
            pos += length;
        }
    } else if (!outputFileName_.empty()) {
        fpO << outTxt;
        if (!fpO) throw runtime_error("'" + outputFileName_ + "': write failed.");
    } else {
        cout << outTxt;
        if (!cout) throw runtime_error("stdout: write failed.");
    }

    return 0;
}

// Finish the file; throws when it cannot be written completely.
void SAVE::close()
{
    if (gz_) {
        const int status = gzclose(gzfpO);
        gzfpO = nullptr;
        if (status != Z_OK) throw runtime_error("'" + outputFileName_ + "': write failed.");
    } else if (!outputFileName_.empty()) {
        fpO.close();
        if (!fpO) throw runtime_error("'" + outputFileName_ + "': write failed.");
    } else {
        cout.flush();
        if (!cout) throw runtime_error("stdout: write failed.");
    }
}
