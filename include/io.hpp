#pragma once

#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "options.hpp"
#include "synteny.hpp"
#include "syndiv.hpp"

struct Fasta;
struct Spool;
struct SegWriter;
struct SegReader;
struct TextOut;

struct Deleter {
    void operator()(Fasta* p) const;
    void operator()(Spool* p) const;
    void operator()(SegWriter* p) const;
    void operator()(SegReader* p) const;
    void operator()(TextOut* p) const;
};

template <class T> using Handle = std::unique_ptr<T, Deleter>;

void commit_files(const std::vector<std::string>& path);
std::string result_path(const CalOpt& opt, const std::string& ext);
std::vector<std::string> result_header(const CalOpt& opt, const Ref& ref);

Ref read_ref(const CalOpt& opt);
std::vector<std::string> read_ref_ivals(const CalOpt& opt, const std::string& name, const std::vector<Ival>& iv);
struct BedRegions {
    std::vector<std::vector<Ival>> whole, skip;
};
BedRegions read_regions(const CalOpt& opt, const Ref& ref);
std::vector<Sample> read_samples(const CalOpt& opt);
Groups read_groups(const CalOpt& opt, const std::vector<Sample>& smp);

Handle<Fasta> open_fasta(const Sample& smp);
std::vector<RefSeq> list_seqs(Fasta& fa);
void fetch_seq(Fasta& fa, const std::string& name, int64_t beg, int64_t end, bool rev, std::string& seq);

void write_paf(const Sample& smp, const std::string& sig, const std::vector<std::string_view>& paf);
bool paf_ready(const Sample& smp, const std::string& sig);
bool read_blocks(const CalOpt& opt, const Sample& smp, Fasta& fa, const Ref& ref, int tid, Blocks& bl, std::string& qname, int64_t& qlen);

enum { SP_BASE, SP_JREC, SP_DOM, SP_INS, SP_GRP, SP_GRPS, SP_SYN, SP_SOP };
Handle<Spool> open_spool(const CalOpt& opt, int tid, int n_smp);
uint64_t spool_put(Spool& sp, int kind, int s, const void* data, uint64_t len);
uint64_t spool_read(Spool& sp, int kind, int s, uint64_t off, void* data, uint64_t len);
void spool_flush(Spool& sp, int kind, int s);

struct Seg {
    std::string chrom;
    int64_t len, p0, p1;
    int region;
    std::vector<int64_t> pairs, syn;
};

inline int64_t c2(int64_t n) { return n * (n - 1) / 2; }
inline int64_t c2_inv(int64_t p) { return std::llround((1 + std::sqrt(1 + 8.0 * static_cast<double>(p))) / 2); }

Handle<SegWriter> seg_open(const CalOpt& opt, const Ref& ref, const std::vector<Sample>& smp, const Groups& grp, const std::vector<std::string>& rh);
void seg_begin(SegWriter& w, const RefSeq& r);
void seg_push(SegWriter& w, int64_t p0, int64_t p1, const int64_t* pairs, const int64_t* syn, int region);
void seg_end(SegWriter& w);
void write_ins(SegWriter& w, const std::string& chrom, const std::vector<Sample>& smp, const std::vector<Query>& qry, const std::vector<InsRow>& row);
void seg_close(Handle<SegWriter> w);
Handle<SegReader> seg_read_open(const std::string& path);
bool seg_read(SegReader& r, Seg& g);

Handle<TextOut> open_text(const std::string& path, const std::vector<std::string>& header, int n_threads);
void write_text(TextOut& o, const std::string& line);
void close_text(Handle<TextOut> o);
