#pragma once
#include <fstream>
#include <string>
#include <zlib.h>

using namespace std;

// Write text chunks to a file (gzip when the name contains ".gz"), or to stdout when the name is empty.
class SAVE
{
private:
    string outputFileName_;
    bool gz_ = false;

    ofstream fpO;
    gzFile gzfpO = nullptr;
public:
    explicit SAVE(const string & outputFileName);
    ~SAVE();

    SAVE(const SAVE&) = delete;
    SAVE& operator=(const SAVE&) = delete;

    // Write one chunk: newlines at both ends are dropped and one is added; an empty chunk writes nothing.
    int save(string & outTxt);

    // Finish the file; throws when it cannot be written completely.
    void close();
};
