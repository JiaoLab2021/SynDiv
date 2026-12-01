#include "../include/strip_split_join.hpp"

using namespace std;

// Remove the character ch from both ends of str.
string strip(const string & str, char ch)
{
    const size_t first = str.find_first_not_of(ch);
    if (first == string::npos) return "";
    return str.substr(first, str.find_last_not_of(ch) + 1 - first);
}

// Split str at every delim (empty fields are kept).
vector<string> split(const string & str, const string & delim)
{
    vector<string> res;
    if (str.empty()) return res;

    const string strs = str + delim;  // the delimiter at the end closes the last field
    const size_t size = strs.size();
    for (size_t i = 0; i < size; ++i) {
        const size_t pos = strs.find(delim, i);
        if (pos < size) {
            res.push_back(strs.substr(i, pos - i));
            i = pos + delim.size() - 1;
        }
    }
    return res;
}

// Join numbers with delim between them.
string join(const vector<int> & val, const string & delim)
{
    string str;
    for (size_t i = 0; i < val.size(); ++i) {
        if (i > 0) str += delim;
        str += to_string(val[i]);
    }
    return str;
}

// Join strings with delim between them.
string join(const vector<string> & val, const string & delim)
{
    string str;
    for (size_t i = 0; i < val.size(); ++i) {
        if (i > 0) str += delim;
        str += val[i];
    }
    return str;
}
