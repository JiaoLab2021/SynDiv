#pragma once
#include <string>
#include <vector>

using namespace std;

// Remove the character ch from both ends of str.
string strip(const string & str, char ch=' ');

// Split str at every delim (empty fields are kept).
vector<string> split(const string & str, const string & delim);

// Join numbers with delim between them.
string join(const vector<int> & val, const string & delim);

// Join strings with delim between them.
string join(const vector<string> & val, const string & delim);
