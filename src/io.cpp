#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "htslib/bgzf.h"
#include "htslib/faidx.h"
#include "htslib/kstring.h"
#include "htslib/tbx.h"
#include "minimap.h"

#include "ProgramMetadata.hpp"
#include "ThreadPool.hpp"
#include "io.hpp"
#include "logger.hpp"

static const char *FAI_DIR = "00-fai/", *PAF_DIR = "01-paf/", *RESULT_DIR = "02-result/";
static const uint64_t SP_BLOCK = 1 << 20, SP_BUF = 1 << 14;
static const size_t MAX_GENOMES = 92682;

struct Fasta {
    faidx_t* fai;
    std::string name;
};

struct Spool {
    struct Stream {
        std::mutex mu;
        uint64_t len = 0, done = 0;
        std::vector<uint64_t> blk;
        std::vector<char> buf;
    };
    int fd, n;
    std::string path;
    std::atomic<uint64_t> end{0};
    std::unique_ptr<Stream[]> st;
};

struct TextOut {
    BGZF* fp;
    std::string path;
    int n_threads;
};

struct SegWriter {
    Handle<TextOut> out, ins;
    std::string chrom, line;
    int64_t beg = 0, end = 0;
    int n = 1, region = RG_BASE;
    std::vector<int64_t> pairs, syn;
};

struct SegReader {
    BGZF* fp;
    std::string path;
    kstring_t line = KS_INITIALIZE;
    int64_t lineno = 0;
    std::vector<std::string> name;
    std::vector<int64_t> len;
    std::unordered_map<std::string, int> id;
    int n = 0, cur = -1, rcol = -1;
    int64_t end = 0;
    std::vector<int64_t> pairs;
    std::vector<char*> f;
};

static const char* REGION_NAME[] = {"base", "whole", "skip"};

void Deleter::operator()(Fasta* p) const {
    fai_destroy(p->fai);
    delete p;
}

void Deleter::operator()(Spool* p) const {
    close(p->fd);
    delete p;
}

void Deleter::operator()(SegWriter* p) const { delete p; }

void Deleter::operator()(SegReader* p) const {
    bgzf_close(p->fp);
    ks_free(&p->line);
    delete p;
}

void Deleter::operator()(TextOut* p) const {
    if (p->fp) {
        bgzf_close(p->fp);
        unlink((p->path + ".tmp").c_str());
    }
    delete p;
}

static void make_dir(const char* dir) {
    if (mkdir(dir, 0755) != 0 && errno != EEXIST) {
        error_stream() << "cannot create directory " << dir << ": " << std::strerror(errno) << '\n';
        std::exit(1);
    }
}

void commit_files(const std::vector<std::string>& path) {
    unlink(path.back().c_str());
    for (const std::string& p : path) {
        const std::string tmp = p + ".tmp";
        const int fd = open(tmp.c_str(), O_RDONLY);
        if (fd < 0 || fsync(fd) != 0 || close(fd) != 0 || rename(tmp.c_str(), p.c_str()) != 0) {
            error_stream() << "cannot write " << p << ": " << std::strerror(errno) << '\n';
            std::exit(1);
        }
    }
}

// Split [p,e) at its first n tabs; rest: the text after the n-th tab, or null.
static int split_tabs(char* p, char* e, int n, char** f, char** rest) {
    int k = 0;
    for (; k < n && p <= e; ++k) {
        char* q = static_cast<char*>(std::memchr(p, '\t', e - p));
        f[k] = p, p = (q ? q : e) + 1;
        *(q ? q : e) = '\0';
    }
    *rest = p <= e ? p : nullptr;
    return k;
}

static bool parse_i64(const char* s, int64_t& x) {
    const std::from_chars_result r = std::from_chars(s, s + std::strlen(s), x);
    return r.ec == std::errc() && *r.ptr == '\0';
}

static void index_text(const std::string& path, const tbx_conf_t& conf, int n_threads) {
    if (tbx_index_build3((path + ".tmp").c_str(), (path + ".csi.tmp").c_str(), 14, n_threads, &conf) != 0) {
        error_stream() << "cannot build the CSI index of " << path << '\n';
        std::exit(1);
    }
}

std::string result_path(const CalOpt& opt, const std::string& ext) { return RESULT_DIR + opt.win.prefix + ext; }

std::vector<std::string> result_header(const CalOpt& opt, const Ref& ref) {
    std::vector<std::string> head = {"##SynDiv", std::string("##Version: ") + program::version, "##Command: " + opt.win.command};
    for (const RefSeq& r : ref.seq) head.push_back("##contig\t" + r.name + '\t' + std::to_string(r.len));
    return head;
}

static std::string paf_path(const Sample& smp) { return PAF_DIR + smp.name + ".paf.gz"; }

Ref read_ref(const CalOpt& opt) {
    stage_stream() << "Reading the reference ...\n";
    BGZF* fp = bgzf_open(opt.reference.c_str(), "r");
    if (!fp) {
        error_stream() << "cannot open the reference " << opt.reference << '\n';
        std::exit(1);
    }
    Ref ref;
    std::vector<char> buf(1 << 20);
    enum { LINE_START, NAME, HEADER, SEQ } state = LINE_START;
    ssize_t n;
    while ((n = bgzf_read(fp, buf.data(), buf.size())) > 0) {
        for (const char *p = buf.data(), *e = p + n; p < e;) {
            if (state == LINE_START) {
                if (*p == '>') {
                    ref.seq.push_back({"", 0, {}});
                    state = NAME, ++p;
                    continue;
                }
                state = SEQ;
            }
            if (state == NAME) {
                for (; p < e && !std::isspace(static_cast<unsigned char>(*p)); ++p) ref.seq.back().name += *p;
                if (p < e) state = *p == '\n' ? LINE_START : HEADER, ++p;
            } else {
                const char* q = static_cast<const char*>(std::memchr(p, '\n', e - p));
                const char* t = q ? q : e;
                if (state == SEQ && p < t) {
                    if (ref.seq.empty()) {
                        error_stream() << opt.reference << " is not a FASTA file\n";
                        std::exit(1);
                    }
                    RefSeq& r = ref.seq.back();
                    for (const char* c = p; c < t; ++c) {
                        if (*c == '\r') continue;
                        if (!std::strchr("ACGTacgt", *c)) {
                            if (!r.gap.empty() && r.gap.back().p1 == r.len) ++r.gap.back().p1;
                            else r.gap.push_back({r.len, r.len + 1});
                        }
                        ++r.len;
                    }
                }
                p = q ? q + 1 : e;
                if (q) state = LINE_START;
            }
        }
    }
    if (n < 0 || bgzf_close(fp) != 0) {
        error_stream() << "cannot read the reference " << opt.reference << '\n';
        std::exit(1);
    }
    if (ref.seq.empty()) {
        error_stream() << opt.reference << " has no sequence\n";
        std::exit(1);
    }
    int64_t total = 0;
    std::unordered_set<std::string> seen;
    for (size_t i = 0; i < ref.seq.size(); ++i) {
        const RefSeq& r = ref.seq[i];
        const char* err = nullptr;
        if (r.name.empty()) err = "has no name";
        else if (r.name[0] == '#') err = "starts with '#', which marks the header lines of the results; rename it";
        else if (r.len >= INT32_MAX) err = "is not shorter than 2^31-1 bp, the limit of minimap2";
        else if (!seen.insert(r.name).second) err = "has the name of an earlier sequence";
        if (err) {
            error_stream() << opt.reference << ": sequence " << i + 1 << " '" << r.name << "' " << err << '\n';
            std::exit(1);
        }
        total += r.len;
    }
    if (total == 0) {
        error_stream() << opt.reference << " has no bases\n";
        std::exit(1);
    }
    log_stream() << "  - Sequences: " << format_count(ref.seq.size()) << '\n';
    log_stream() << "  - Length: " << format_count(total) << " bp\n";
    return ref;
}

std::vector<std::string> read_ref_ivals(const CalOpt& opt, const std::string& name, const std::vector<Ival>& iv) {
    std::vector<std::string> out(iv.size());
    if (iv.empty()) return out;
    BGZF* fp = bgzf_open(opt.reference.c_str(), "r");
    if (!fp) {
        error_stream() << "cannot open the reference " << opt.reference << '\n';
        std::exit(1);
    }
    kstring_t s = {0, 0, nullptr};
    bool in = false;
    int64_t pos = 0;
    size_t k = 0;
    while (k < iv.size() && bgzf_getline(fp, '\n', &s) >= 0) {
        if (s.l > 0 && s.s[0] == '>') {
            if (in) break;
            size_t e = 1;
            while (e < s.l && !std::isspace(static_cast<unsigned char>(s.s[e]))) ++e;
            in = name.compare(0, std::string::npos, s.s + 1, e - 1) == 0;
            continue;
        }
        for (size_t i = 0; in && i < s.l && k < iv.size(); ++i) {
            if (s.s[i] == '\r') continue;
            if (pos >= iv[k].p0) out[k] += s.s[i];
            if (++pos == iv[k].p1) ++k;
        }
    }
    std::free(s.s);
    if (bgzf_close(fp) != 0 || k < iv.size()) {
        error_stream() << "cannot read " << name << " of the reference " << opt.reference << " again\n";
        std::exit(1);
    }
    return out;
}

// One BED file, merged per sequence; track and browser lines skipped unless they are coordinate rows.
static std::vector<std::vector<Ival>> read_bed(const std::string& path, const Ref& ref) {
    std::unordered_map<std::string, int> id;
    for (size_t t = 0; t < ref.seq.size(); ++t) id.emplace(ref.seq[t].name, static_cast<int>(t));
    std::vector<std::vector<Ival>> iv(ref.seq.size());
    BGZF* fp = bgzf_open(path.c_str(), "r");
    if (!fp) {
        error_stream() << "cannot open " << path << '\n';
        std::exit(1);
    }
    kstring_t line = KS_INITIALIZE;
    int ret;
    for (int64_t ln = 1; (ret = bgzf_getline(fp, '\n', &line)) >= 0; ++ln) {
        std::istringstream in(std::string(line.s, line.l));
        std::string name, a, b;
        if (!(in >> name) || name[0] == '#') continue;
        in >> a >> b;
        int64_t p0 = 0, p1 = 0;
        const bool coord = parse_i64(a.c_str(), p0) && parse_i64(b.c_str(), p1);
        if (!coord && (name == "track" || name == "browser")) continue;
        auto it = id.find(name);
        std::string err;
        if (!coord) err = "needs CHROM, START and END";
        else if (it == id.end()) err = name + " is not a reference sequence";
        else if (p0 < 0 || p0 >= p1 || p1 > ref.seq[it->second].len) err = "needs 0 <= START < END <= " + std::to_string(ref.seq[it->second].len) + " (the length of " + name + ")";
        if (!err.empty()) {
            error_stream() << path << ':' << ln << ": " << err << '\n';
            std::exit(1);
        }
        iv[it->second].push_back({p0, p1});
    }
    if (ret < -1) {
        error_stream() << "cannot read " << path << '\n';
        std::exit(1);
    }
    ks_free(&line);
    bgzf_close(fp);
    for (auto& v : iv) {
        std::sort(v.begin(), v.end(), [](const Ival& x, const Ival& y) { return x.p0 < y.p0; });
        size_t m = 0;
        for (const Ival& x : v) {
            if (m > 0 && x.p0 <= v[m - 1].p1) v[m - 1].p1 = std::max(v[m - 1].p1, x.p1);
            else v[m++] = x;
        }
        v.resize(m);
    }
    return iv;
}

BedRegions read_regions(const CalOpt& opt, const Ref& ref) {
    BedRegions bed;
    bed.whole.resize(ref.seq.size()), bed.skip.resize(ref.seq.size());
    if (!opt.whole.empty()) bed.whole = read_bed(opt.whole, ref);
    if (!opt.skip.empty()) bed.skip = read_bed(opt.skip, ref);
    for (size_t t = 0; t < ref.seq.size(); ++t) {
        size_t k = 0;
        for (const Ival& c : bed.whole[t]) {
            while (k < bed.skip[t].size() && bed.skip[t][k].p1 < c.p0) ++k;
            if (k < bed.skip[t].size() && bed.skip[t][k].p0 <= c.p1) {
                error_stream() << "the --whole region " << ref.seq[t].name << ':' << c.p0 << '-' << c.p1 << " overlaps or touches the --skip region " << ref.seq[t].name << ':'
                               << bed.skip[t][k].p0 << '-' << bed.skip[t][k].p1 << '\n';
                std::exit(1);
            }
        }
    }
    return bed;
}

static std::string sample_name(const std::string& path) {
    std::string s = path.substr(path.find_last_of('/') + 1);
    auto cut = [&](const char* x) {
        const size_t n = std::strlen(x);
        if (s.size() > n && s.compare(s.size() - n, n, x) == 0) {
            s.resize(s.size() - n);
            return true;
        }
        return false;
    };
    cut(".gz");
    if (!cut(".fa") && !cut(".fasta")) cut(".fna");
    return s;
}

// Build 00-fai/<sample>.fai (and .gzi), or reuse it with --resume; true if built now.
static bool load_genome(const Sample& smp, bool resume) {
    BGZF* fp = bgzf_open(smp.path.c_str(), "r");
    if (!fp) {
        error_stream() << "cannot open " << smp.path << '\n';
        std::exit(1);
    }
    const int comp = bgzf_compression(fp);
    int c;
    while ((c = bgzf_getc(fp)) >= 0 && std::isspace(c)) {}
    bgzf_close(fp);
    if (c != '>' || comp == 1) {
        error_stream() << smp.path << (c != '>' ? " is not a FASTA file" : " is compressed with gzip; recompress it with bgzip or decompress it") << '\n';
        std::exit(1);
    }
    const std::string fai_path = FAI_DIR + smp.name + ".fai", gzi_path = FAI_DIR + smp.name + ".gzi", src_path = FAI_DIR + smp.name + ".src";
    struct stat sb;
    char* abs = realpath(smp.path.c_str(), nullptr);
    std::string src = abs ? abs : smp.path;
    std::free(abs);
    if (stat(smp.path.c_str(), &sb) == 0) src += '\t' + std::to_string(sb.st_size) + '\t' + std::to_string(sb.st_mtim.tv_sec) + '.' + std::to_string(sb.st_mtim.tv_nsec);
    std::string old;
    if (FILE* f = resume ? std::fopen(src_path.c_str(), "r") : nullptr) {
        char buf[4096];
        while (std::fgets(buf, sizeof(buf), f)) old += buf;
        std::fclose(f);
    }
    const bool built = !(resume && old == src + '\n' && access(fai_path.c_str(), F_OK) == 0 && (comp != 2 || access(gzi_path.c_str(), F_OK) == 0));
    if (built) {
        unlink(src_path.c_str());
        if (fai_build3(smp.path.c_str(), (fai_path + ".tmp").c_str(), (gzi_path + ".tmp").c_str()) != 0) {
            error_stream() << "cannot index " << smp.path << '\n';
            std::exit(1);
        }
        FILE* f = std::fopen((src_path + ".tmp").c_str(), "w");
        if (!f || std::fprintf(f, "%s\n", src.c_str()) < 0 || std::fclose(f) != 0) {
            error_stream() << "cannot write " << src_path << ".tmp\n";
            std::exit(1);
        }
        if (comp == 2) commit_files({gzi_path, fai_path, src_path});
        else commit_files({fai_path, src_path});
    }
    faidx_t* fai = fai_load3(smp.path.c_str(), fai_path.c_str(), gzi_path.c_str(), 0);
    if (!fai) {
        error_stream() << "cannot load the index of " << smp.path << '\n';
        std::exit(1);
    }
    for (int k = 0; k < faidx_nseq(fai); ++k) {
        const char* name = faidx_iseq(fai, k);
        if (faidx_seq_len64(fai, name) >= INT32_MAX) {
            error_stream() << smp.path << ": " << name << " is not shorter than 2^31-1 bp, the limit of minimap2\n";
            std::exit(1);
        }
    }
    fai_destroy(fai);
    return built;
}

std::vector<Sample> read_samples(const CalOpt& opt) {
    stage_stream() << "Reading the genomes ...\n";
    std::vector<Sample> smp;
    kstring_t line = KS_INITIALIZE;
    for (const std::string& g : opt.genomes) {
        BGZF* fp = bgzf_open(g.c_str(), "r");
        if (!fp) {
            error_stream() << "cannot open " << g << '\n';
            std::exit(1);
        }
        const size_t n0 = smp.size();
        int ret;
        while ((ret = bgzf_getline(fp, '\n', &line)) >= 0) {
            while (line.l > 0 && std::isspace(static_cast<unsigned char>(line.s[line.l - 1]))) --line.l;
            if (line.l == 0) continue;
            if (line.s[0] == '>' && smp.size() == n0) {
                smp.push_back({sample_name(g), g});
                break;
            }
            smp.push_back({sample_name(std::string(line.s, line.l)), std::string(line.s, line.l)});
        }
        if (ret < -1) {
            error_stream() << "cannot read " << g << '\n';
            std::exit(1);
        }
        bgzf_close(fp);
        if (smp.size() == n0) {
            error_stream() << g << " is empty\n";
            std::exit(1);
        }
    }
    ks_free(&line);
    if (smp.empty()) {
        error_stream() << "-g lists no genome\n";
        std::exit(1);
    }
    if (smp.size() + 1 > MAX_GENOMES) {
        error_stream() << format_count(smp.size() + 1) << " genomes with the reference; at most " << format_count(MAX_GENOMES) << " are supported\n";
        std::exit(1);
    }
    std::unordered_map<std::string, size_t> seen;
    for (size_t i = 0; i < smp.size(); ++i) {
        const std::string& name = smp[i].name;
        const bool bad = name[0] == '#' || std::any_of(name.begin(), name.end(), [](char c) { return std::isspace(static_cast<unsigned char>(c)) || c == ',' || c == ':'; });
        auto it = seen.emplace(name, i);
        if (name.empty() || bad || !it.second) {
            error_stream() << "the sample name '" << name << "' of " << smp[i].path
                           << (name.empty() ? " is empty" : bad ? " starts with '#' or has whitespace, ',' or ':'; rename the file" : " is also the name of " + smp[it.first->second].path) << '\n';
            std::exit(1);
        }
    }
    if (!opt.resume) {
        for (const Sample& s : smp) unlink((FAI_DIR + s.name + ".src").c_str()), unlink((FAI_DIR + s.name + ".fai").c_str()), unlink((paf_path(s) + ".csi").c_str());
        unlink(result_path(opt, ".cal.bed.gz.csi").c_str());
    }
    make_dir(FAI_DIR);
    std::vector<uint8_t> built(smp.size());
    ThreadPool pool(opt.threads);
    pool.parallel_for(smp.size(), [&](size_t i) { built[i] = load_genome(smp[i], opt.resume); });
    const size_t n_built = std::count(built.begin(), built.end(), 1);
    log_stream() << "  - Genomes: " << format_count(smp.size()) << '\n';
    if (n_built < smp.size()) log_stream() << "  - Skipped: " << format_count(smp.size() - n_built) << " FASTA index" << (smp.size() - n_built == 1 ? "" : "es") << " already built\n";
    return smp;
}

Groups read_groups(const CalOpt& opt, const std::vector<Sample>& smp) {
    Groups grp;
    grp.of.assign(smp.size(), -1);
    if (opt.groups.empty()) return grp;
    stage_stream() << "Reading the groups ...\n";
    std::unordered_map<std::string, int> sid, gid;
    for (size_t i = 0; i < smp.size(); ++i) sid.emplace(smp[i].name, static_cast<int>(i));
    BGZF* fp = bgzf_open(opt.groups.c_str(), "r");
    if (!fp) {
        error_stream() << "cannot open the group file " << opt.groups << '\n';
        std::exit(1);
    }
    kstring_t line = KS_INITIALIZE;
    std::vector<int> size;
    int ret;
    for (int64_t ln = 1; (ret = bgzf_getline(fp, '\n', &line)) >= 0; ++ln) {
        if (line.l > 0 && line.s[line.l - 1] == '\r') line.s[--line.l] = '\0';
        if (line.l == 0 || line.s[0] == '#') continue;
        const char* tab = std::strchr(line.s, '\t');
        const std::string sample(line.s, tab ? tab - line.s : line.l), group(tab ? tab + 1 : "");
        auto it = sid.find(sample);
        std::string err;
        if (!tab || group.empty() || std::any_of(group.begin(), group.end(), [](char c) { return std::isspace(static_cast<unsigned char>(c)); }))
            err = "needs two tab-separated columns: sample, group (without spaces)";
        else if (it == sid.end())
            err = "unknown sample '" + sample + "'; sample names are the -g file names without .gz and the FASTA suffix";
        else if (grp.of[it->second] >= 0)
            err = "sample " + sample + " is listed twice";
        else if (group.find(',') != std::string::npos)
            err = "the group name " + group + " has ','; rename the group";
        if (!err.empty()) {
            error_stream() << opt.groups << ':' << ln << ": " << err << '\n';
            std::exit(1);
        }
        auto g = gid.emplace(group, static_cast<int>(grp.name.size()));
        if (g.second) grp.name.push_back(group), size.push_back(0);
        grp.of[it->second] = g.first->second;
        ++size[g.first->second];
    }
    if (ret < -1) {
        error_stream() << "cannot read " << opt.groups << '\n';
        std::exit(1);
    }
    ks_free(&line);
    bgzf_close(fp);
    if (grp.name.size() < 2) {
        error_stream() << opt.groups << " needs at least 2 groups\n";
        std::exit(1);
    }
    // Column names must be unique across cal.bed.gz and fst.bed.gz
    std::unordered_set<std::string> col = {"Pairs", "Syntenic_Pairs", "Syntenic_Diversity", "Grouped_Pairs", "Grouped_Syntenic_Pairs", "Grouped_Syntenic_Diversity", "Syntenic_Fst"};
    for (size_t g = 0; g < grp.name.size(); ++g) {
        if (size[g] < 2) {
            error_stream() << opt.groups << ": group " << grp.name[g] << " needs at least 2 samples\n";
            std::exit(1);
        }
        for (const char* x : {"_Pairs", "_Syntenic_Pairs", "_Syntenic_Diversity"})
            if (!col.insert(grp.name[g] + x).second) {
                error_stream() << opt.groups << ": group " << grp.name[g] << " gives the column name " << grp.name[g] + x << " twice in the results; rename the group\n";
                std::exit(1);
            }
    }
    std::vector<std::vector<std::string>> rows;
    for (size_t g = 0; g < grp.name.size(); ++g) rows.push_back({grp.name[g], format_count(size[g])});
    log_lines(format_table({"Group", "Samples"}, rows, "cc", "ln"));
    return grp;
}

Handle<Fasta> open_fasta(const Sample& smp) {
    const std::string stem = FAI_DIR + smp.name;
    faidx_t* fai = fai_load3(smp.path.c_str(), (stem + ".fai").c_str(), (stem + ".gzi").c_str(), 0);
    if (!fai) {
        error_stream() << "cannot open " << smp.path << " with its index " << stem << ".fai\n";
        std::exit(1);
    }
    return Handle<Fasta>(new Fasta{fai, smp.name});
}

std::vector<RefSeq> list_seqs(Fasta& fa) {
    std::vector<RefSeq> seq(faidx_nseq(fa.fai));
    for (size_t k = 0; k < seq.size(); ++k) {
        const char* name = faidx_iseq(fa.fai, static_cast<int>(k));
        seq[k] = {name, faidx_seq_len64(fa.fai, name), {}};
    }
    return seq;
}

void fetch_seq(Fasta& fa, const std::string& name, int64_t beg, int64_t end, bool rev, std::string& seq) {
    static const struct Table {
        char fw[256], rc[256];
        Table() {
            std::memset(fw, 'N', 256), std::memset(rc, 'N', 256);
            const char* b = "ACGTUacgtu";
            const char* f = "ACGTTACGTT";
            const char* r = "TGCAATGCAA";
            for (int i = 0; i < 10; ++i) fw[static_cast<uint8_t>(b[i])] = f[i], rc[static_cast<uint8_t>(b[i])] = r[i];
        }
    } t;
    const int64_t len = faidx_seq_len64(fa.fai, name.c_str());
    if (len < 0 || beg < 0 || beg > end || end > len) {
        error_stream() << fa.name << ": cannot fetch [" << beg << ',' << end << ") of " << name << " (" << len << " bp)\n";
        std::exit(1);
    }
    seq.clear();
    if (beg == end) return;
    hts_pos_t n = 0;
    char* s = faidx_fetch_seq64(fa.fai, name.c_str(), rev ? len - end : beg, (rev ? len - beg : end) - 1, &n);
    if (!s || n != end - beg) {
        error_stream() << fa.name << ": cannot read [" << beg << ',' << end << ") of " << name << '\n';
        std::exit(1);
    }
    seq.resize(n);
    if (rev)
        for (int64_t i = 0; i < n; ++i) seq[i] = t.rc[static_cast<uint8_t>(s[n - 1 - i])];
    else
        for (int64_t i = 0; i < n; ++i) seq[i] = t.fw[static_cast<uint8_t>(s[i])];
    std::free(s);
}

bool paf_ready(const Sample& smp, const std::string& sig) {
    const std::string gz = paf_path(smp);
    if (access((gz + ".csi").c_str(), F_OK) != 0) return false;
    BGZF* fp = bgzf_open(gz.c_str(), "r");
    kstring_t line = KS_INITIALIZE;
    const bool same = fp && bgzf_getline(fp, '\n', &line) >= 0 && sig == std::string_view(line.s, line.l);
    ks_free(&line);
    if (fp) bgzf_close(fp);
    return same;
}

void write_paf(const Sample& smp, const std::string& sig, const std::vector<std::string_view>& paf) {
    const std::string gz = paf_path(smp);
    make_dir(PAF_DIR);
    BGZF* fp = bgzf_open((gz + ".tmp").c_str(), "w");
    bool ok = fp && bgzf_write(fp, sig.data(), sig.size()) >= 0 && bgzf_write(fp, "\n", 1) >= 0;
    for (size_t tid = 0; ok && tid < paf.size(); ++tid) ok = paf[tid].empty() || bgzf_write(fp, paf[tid].data(), paf[tid].size()) >= 0;
    if (!fp || bgzf_close(fp) != 0 || !ok) {
        error_stream() << "cannot write " << gz << ".tmp\n";
        std::exit(1);
    }
    index_text(gz, {TBX_GENERIC | TBX_UCSC, 6, 8, 9, 0, 1}, 1);
    commit_files({gz, gz + ".csi"});
}

bool read_blocks(const CalOpt& opt, const Sample& smp, Fasta& fa, const Ref& ref, int tid, Blocks& bl, std::string& qname, int64_t& qlen) {
    bl.b.clear(), bl.ops.clear(), qname.clear(), qlen = 0;
    const std::string gz = paf_path(smp);
    const std::string& name = ref.seq[tid].name;
    BGZF* fp = bgzf_open(gz.c_str(), "r");
    tbx_t* tbx = fp ? tbx_index_load2(gz.c_str(), (gz + ".csi").c_str()) : nullptr;
    const int id = tbx ? tbx_name2id(tbx, name.c_str()) : -1;
    hts_itr_t* itr = id >= 0 ? tbx_itr_queryi(tbx, id, 0, HTS_POS_MAX) : nullptr;
    if (!tbx || (id >= 0 && !itr)) {
        error_stream() << "cannot read " << gz << " with its index " << gz << ".csi\n";
        std::exit(1);
    }
    kstring_t line = KS_INITIALIZE;
    std::vector<uint32_t> cg;
    int ret = -1;
    int32_t i = 0;
    for (; itr && (ret = tbx_bgzf_itr_next(fp, tbx, itr, &line)) >= 0; ++i) {
        char *f[12], *rest;
        int64_t ql = 0, qs = 0, qe = 0, tl = 0, ts = 0, te = 0;
        int64_t* x[6] = {&ql, &qs, &qe, &tl, &ts, &te};
        const int col[6] = {1, 2, 3, 6, 7, 8};
        bool good = split_tabs(line.s, line.s + line.l, 12, f, &rest) == 12 && rest;
        for (int k = 0; good && k < 6; ++k) good = parse_i64(f[col[k]], *x[k]);
        if (good && i == 0) qname = f[0], qlen = ql;
        good = good && qname == f[0] && name == f[5] && ql == qlen && tl == ref.seq[tid].len && (f[4][0] == '+' || f[4][0] == '-')
               && 0 <= qs && qs < qe && qe <= ql && 0 <= ts && ts < te && te <= tl;
        const char* c = good ? std::strstr(rest, "cg:Z:") : nullptr;
        int64_t qspan = 0, tspan = 0;
        cg.clear();
        for (c = c ? c + 5 : nullptr; c && *c && *c != '\t'; ++c) {
            uint64_t n = 0;
            for (; *c >= '0' && *c <= '9' && n < (1u << 28); ++c) n = n * 10 + (*c - '0');
            const int k = *c == '=' ? MM_CIGAR_EQ_MATCH : *c == 'X' ? MM_CIGAR_X_MISMATCH : *c == 'I' ? MM_CIGAR_INS : *c == 'D' ? MM_CIGAR_DEL : -1;
            if (k < 0 && n > 0 && n < (1u << 28) && std::isalpha(static_cast<unsigned char>(*c))) {
                error_stream() << gz << ": record " << i + 1 << " of " << qname << " on " << name << " has the CIGAR operation '" << *c << "'; only =/X/I/D are read\n";
                std::exit(1);
            }
            if (k < 0 || n == 0 || n >= (1u << 28)) {
                c = nullptr;
                break;
            }
            cg.push_back(static_cast<uint32_t>(n << 4 | k));
            if (k != MM_CIGAR_DEL) qspan += n;
            if (k != MM_CIGAR_INS) tspan += n;
        }
        if (!c || cg.empty() || qspan != qe - qs || tspan != te - ts) {
            error_stream() << gz << ": record " << i + 1 << " on " << name << " is malformed\n";
            std::exit(1);
        }
        const Hit h = {ts, te, qs, qe, f[4][0] == '-', i};
        split_alignment(h, cg.data(), static_cast<uint32_t>(cg.size()), opt.min_iden, bl);
    }
    if (ret < -1) {
        error_stream() << "cannot read " << gz << '\n';
        std::exit(1);
    }
    ks_free(&line);
    if (itr) tbx_itr_destroy(itr);
    tbx_destroy(tbx);
    bgzf_close(fp);
    if (i > 0 && faidx_seq_len64(fa.fai, qname.c_str()) != qlen) {
        error_stream() << gz << " does not match " << smp.path << "; rerun without --resume\n";
        std::exit(1);
    }
    return i > 0;
}

Handle<Spool> open_spool(const CalOpt& opt, int tid, int n_smp) {
    Handle<Spool> sp(new Spool);
    sp->path = result_path(opt, ".spool." + std::to_string(tid));
    sp->fd = open(sp->path.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
    if (sp->fd < 0) {
        error_stream() << "cannot create " << sp->path << ": " << std::strerror(errno) << '\n';
        std::exit(1);
    }
    unlink(sp->path.c_str());
    sp->n = n_smp;
    sp->st.reset(new Spool::Stream[(SP_SOP + 1) * n_smp]);
    return sp;
}

static void write_stream(Spool& sp, Spool::Stream& st, const char* p, uint64_t n) {
    while (n > 0) {
        const uint64_t b = st.done / SP_BLOCK, o = st.done % SP_BLOCK, m = std::min(n, SP_BLOCK - o);
        if (b == st.blk.size()) st.blk.push_back(sp.end.fetch_add(SP_BLOCK));
        for (uint64_t k = 0; k < m;) {
            const ssize_t r = pwrite(sp.fd, p + k, m - k, st.blk[b] + o + k);
            if (r < 0 && errno == EINTR) continue;
            if (r <= 0) {
                error_stream() << "cannot write " << sp.path << ": " << std::strerror(errno) << '\n';
                std::exit(1);
            }
            k += r;
        }
        p += m, n -= m, st.done += m;
    }
}

uint64_t spool_put(Spool& sp, int kind, int s, const void* data, uint64_t len) {
    Spool::Stream& st = sp.st[kind * sp.n + s];
    const char* p = static_cast<const char*>(data);
    std::lock_guard<std::mutex> lock(st.mu);
    const uint64_t off = st.len;
    if (len == 0) return off;
    st.len += len;
    if (st.buf.size() + len < SP_BUF) {
        if (st.buf.capacity() == 0) st.buf.reserve(SP_BUF);
        st.buf.insert(st.buf.end(), p, p + len);
        return off;
    }
    write_stream(sp, st, st.buf.data(), st.buf.size());
    st.buf.clear();
    write_stream(sp, st, p, len);
    return off;
}

void spool_flush(Spool& sp, int kind, int s) {
    Spool::Stream& st = sp.st[kind * sp.n + s];
    std::lock_guard<std::mutex> lock(st.mu);
    write_stream(sp, st, st.buf.data(), st.buf.size());
    std::vector<char>().swap(st.buf);
}

uint64_t spool_read(Spool& sp, int kind, int s, uint64_t off, void* data, uint64_t len) {
    Spool::Stream& st = sp.st[kind * sp.n + s];
    char* p = static_cast<char*>(data);
    std::vector<uint64_t> blk;
    uint64_t n, disk;
    {
        std::lock_guard<std::mutex> lock(st.mu);
        if (off >= st.len) return 0;
        n = std::min(len, st.len - off);
        disk = off < st.done ? std::min(n, st.done - off) : 0;
        if (n > disk) std::memcpy(p + disk, st.buf.data() + (off + disk - st.done), n - disk);
        if (disk > 0) blk.assign(st.blk.begin() + off / SP_BLOCK, st.blk.begin() + (off + disk - 1) / SP_BLOCK + 1);
    }
    for (uint64_t k = 0; k < disk;) {
        const uint64_t pos = off + k, o = pos % SP_BLOCK, m = std::min(disk - k, SP_BLOCK - o);
        const ssize_t r = pread(sp.fd, p + k, m, blk[pos / SP_BLOCK - off / SP_BLOCK] + o);
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) {
            error_stream() << "cannot read " << sp.path << ": " << std::strerror(errno) << '\n';
            std::exit(1);
        }
        k += r;
    }
    return n;
}

static std::string shell_word(const std::string& s) {
    if (!s.empty() && s.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-+.,/:=@%") == std::string::npos) return s;
    std::string q = "'";
    for (char c : s) q += c == '\'' ? std::string("'\\''") : std::string(1, c);
    return q + "'";
}

// ##Options: the options that affect the results, but those in ##Whole_BED, ##Skip_BED and ##Whole.
static std::string options_line(const CalOpt& opt, const std::vector<Sample>& smp) {
    char mf[32], mi[32];
    std::snprintf(mf, sizeof(mf), "%.17g", opt.min_freq);
    std::snprintf(mi, sizeof(mi), "%.17g", opt.min_iden);
    std::string s = "##Options: -r " + shell_word(opt.reference) + " -g";
    for (const Sample& x : smp) s += ' ' + shell_word(x.path);
    if (!opt.groups.empty()) s += " --groups " + shell_word(opt.groups);
    if (opt.k >= 0) s += " -k " + std::to_string(opt.k);
    if (opt.w >= 0) s += " -w " + std::to_string(opt.w);
    s += " -x " + opt.preset;
    if (opt.zdrop >= 0) s += " -z " + std::to_string(opt.zdrop);
    s += std::string(" --min_freq ") + mf + " --max_occ " + std::to_string(opt.max_occ);
    if (opt.ins) s += " --ins";
    return s + " --min_iden " + mi + " --max_tests " + std::to_string(opt.max_tests) + " --max_pairs " + std::to_string(opt.max_pairs) + " --win_flank " + std::to_string(opt.win_flank);
}

static bool reuse_results(const CalOpt& opt, const std::string& path, const std::vector<std::string>& head) {
    BGZF* fp = bgzf_open(path.c_str(), "r");
    kstring_t line = KS_INITIALIZE;
    std::vector<std::string> old, now;
    while (fp && bgzf_getline(fp, '\n', &line) >= 0 && line.l > 0 && line.s[0] == '#') {
        const std::string h(line.s, line.l);
        if (h.compare(0, 11, "##Command: ") != 0) old.push_back(h);
    }
    ks_free(&line);
    if (fp) bgzf_close(fp);
    for (const std::string& h : head)
        if (h.compare(0, 11, "##Command: ") != 0) now.push_back(h);
    const std::string ins = result_path(opt, ".ins.bed.gz");
    const bool have_ins = !opt.ins || (access(ins.c_str(), F_OK) == 0 && access((ins + ".csi").c_str(), F_OK) == 0);
    if (have_ins && old == now) {
        log_stream() << "  - Skipped: cal.bed.gz" << (opt.ins ? " and ins.bed.gz" : "") << " already computed\n";
        return true;
    }
    log_stream() << "  - Recomputing: " << (have_ins ? "the version, options or samples differ from the earlier run" : "no ins.bed.gz from the earlier run") << '\n';
    return false;
}

Handle<SegWriter> seg_open(const CalOpt& opt, const Ref& ref, const std::vector<Sample>& smp, const Groups& grp, const std::vector<std::string>& rh) {
    const std::string path = result_path(opt, ".cal.bed.gz"), ins = result_path(opt, ".ins.bed.gz");
    std::vector<std::string> head = result_header(opt, ref), ih = head;
    std::string cols = "#CHROM\tSTART\tEND\tPairs\tSyntenic_Pairs\tSyntenic_Diversity", samples = "##Samples: ";
    head.insert(head.end(), {"##START, END: segment on the reference, 0-based, END excluded", "##Pairs: pairs among the reference and the genomes present on CHROM; in a whole row, those placed there",
                             "##Syntenic_Pairs: pairs syntenic to each other here", "##Syntenic_Diversity: 1 - Syntenic_Pairs / Pairs; NA if Pairs is 0"});
    if (!grp.name.empty()) {
        head.push_back("##Grouped_Pairs, Grouped_Syntenic_Pairs: the same among the samples of the groups with 2+ genomes present, without the reference");
        cols += "\tGrouped_Pairs\tGrouped_Syntenic_Pairs";
    }
    for (const std::string& g : grp.name) {
        head.push_back("##" + g + "_Pairs, " + g + "_Syntenic_Pairs: the same within group " + g);
        cols += '\t' + g + "_Pairs\t" + g + "_Syntenic_Pairs";
    }
    head.push_back("##Region: base: the syntenic state of each base; whole: the sequences between the flanking syntenic blocks compared as a whole; skip: left out, all pairs 0");
    head.insert(head.end(), rh.begin(), rh.end());
    head.push_back(options_line(opt, smp));
    for (size_t s = 0; s < smp.size(); ++s) samples += (s ? "," : "") + smp[s].name + (grp.of[s] >= 0 ? ':' + grp.name[grp.of[s]] : "");
    head.push_back(samples);
    head.push_back(cols + "\tRegion");
    if (opt.resume && access((path + ".csi").c_str(), F_OK) == 0) {
        stage_stream() << "Checking the earlier results ...\n";
        if (reuse_results(opt, path, head)) return nullptr;
    }
    for (const char* ext : {".cal.bed.gz.csi", ".ins.bed.gz.csi", ".ins.bed.gz", ".win.bed.gz.csi", ".win.bed.gz", ".fst.bed.gz.csi", ".fst.bed.gz", ".html"}) unlink(result_path(opt, ext).c_str());
    make_dir(RESULT_DIR);
    Handle<SegWriter> w(new SegWriter);
    w->n = grp.name.empty() ? 1 : static_cast<int>(grp.name.size()) + 2;
    w->out = open_text(path, head, opt.threads);
    if (!opt.ins) return w;
    ih.insert(ih.end(), {"##START, END: reference gap between the syntenic blocks around the insertion, 0-based, END excluded; if empty, the base before it",
                         "##Length: inserted bases of this row: bases of the Owner's runs over 100 bp that no reference base lifts to, except those an earlier row carries",
                         "##Carriers: genomes carrying any of these bases, Owner included",
                         "##Pairs: Length x pairs of the genomes present, the reference included",
                         "##Syntenic_Pairs: pairs agreeing on whether they carry a base, summed over the bases",
                         "##Syntenic_Diversity: 1 - Syntenic_Pairs / Pairs",
                         "##Owner: sample whose sequence represents the insertion",
                         "##Owner_Seq: the Owner's sequence matched to CHROM",
                         "##Owner_Start, Owner_End: from the first to the last inserted base on Owner_Seq, 0-based, END excluded",
                         "##Owner_Strand: - if Owner_Seq is reverse complemented to match the reference",
                         "#CHROM\tSTART\tEND\tLength\tCarriers\tPairs\tSyntenic_Pairs\tSyntenic_Diversity\tOwner\tOwner_Seq\tOwner_Start\tOwner_End\tOwner_Strand"});
    w->ins = open_text(ins, ih, opt.threads);
    return w;
}

void seg_begin(SegWriter& w, const RefSeq& r) { w.chrom = r.name, w.beg = w.end = 0; }

static void write_seg(SegWriter& w) {
    std::string& s = w.line;
    s = w.chrom + '\t' + std::to_string(w.beg) + '\t' + std::to_string(w.end) + '\t' + std::to_string(w.pairs[0]) + '\t' + std::to_string(w.syn[0]) + '\t'
        + (w.pairs[0] > 0 ? format_float(static_cast<double>(w.pairs[0] - w.syn[0]) / static_cast<double>(w.pairs[0])) : "NA");
    for (size_t i = 1; i < w.pairs.size(); ++i) s += '\t' + std::to_string(w.pairs[i]) + '\t' + std::to_string(w.syn[i]);
    write_text(*w.out, s + '\t' + REGION_NAME[w.region]);
}

void seg_push(SegWriter& w, int64_t p0, int64_t p1, const int64_t* pairs, const int64_t* syn, int region) {
    if (p0 == p1) return;
    if (w.end > w.beg && region == w.region && std::equal(syn, syn + w.n, w.syn.begin()) && std::equal(pairs, pairs + w.n, w.pairs.begin())) {
        w.end = p1;
    } else {
        if (w.end > w.beg) write_seg(w);
        w.beg = p0, w.end = p1, w.region = region;
        w.pairs.assign(pairs, pairs + w.n), w.syn.assign(syn, syn + w.n);
    }
}

void seg_end(SegWriter& w) {
    if (w.end > w.beg) write_seg(w);
}

void write_ins(SegWriter& w, const std::string& chrom, const std::vector<Sample>& smp, const std::vector<Query>& qry, const std::vector<InsRow>& row) {
    for (const InsRow& r : row) {
        const Query& q = qry[r.s];
        write_text(*w.ins, chrom + '\t' + std::to_string(r.x) + '\t' + std::to_string(r.y) + '\t' + std::to_string(r.len) + '\t' + std::to_string(r.carriers) + '\t'
                               + std::to_string(r.pairs) + '\t' + std::to_string(r.syn) + '\t' + format_float(static_cast<double>(r.pairs - r.syn) / static_cast<double>(r.pairs)) + '\t'
                               + smp[r.s].name + '\t' + q.name + '\t'
                               + std::to_string(q.flip ? q.len - r.o1 : r.o0) + '\t' + std::to_string(q.flip ? q.len - r.o0 : r.o1) + (q.flip ? "\t-" : "\t+"));
    }
}

static void finish_text(TextOut& o) {
    const int ret = bgzf_close(o.fp);
    o.fp = nullptr;
    if (ret != 0) {
        error_stream() << "cannot write " << o.path << ".tmp\n";
        std::exit(1);
    }
    index_text(o.path, {TBX_UCSC, 1, 2, 3, '#', 0}, o.n_threads);
}

void seg_close(Handle<SegWriter> w) {
    std::vector<std::string> path;
    for (TextOut* o : {w->ins.get(), w->out.get()})
        if (o) finish_text(*o), path.push_back(o->path), path.push_back(o->path + ".csi");
    commit_files(path);
}

Handle<SegReader> seg_read_open(const std::string& path) {
    Handle<SegReader> r(new SegReader);
    r->path = path;
    r->fp = bgzf_open(path.c_str(), "r");
    if (!r->fp) {
        error_stream() << "cannot open " << path << '\n';
        std::exit(1);
    }
    std::string err = "the header has no column line";
    while (bgzf_getline(r->fp, '\n', &r->line) >= 0) {
        const std::string s(r->line.s, r->line.l);
        const size_t t = s.find('\t', 9);
        int64_t len = -1;
        if (++r->lineno == 1) {
            if (s != "##SynDiv") {
                err = "not a SynDiv segment file: the first line is not ##SynDiv";
                break;
            }
        } else if (s.compare(0, 9, "##contig\t") == 0) {
            if (t == std::string::npos || !parse_i64(s.c_str() + t + 1, len) || len < 0) {
                err = "a ##contig line needs a name and a length";
                break;
            }
            if (!r->id.emplace(s.substr(9, t - 9), static_cast<int>(r->name.size())).second) {
                err = s.substr(9, t - 9) + " is listed twice";
                break;
            }
            r->name.push_back(s.substr(9, t - 9)), r->len.push_back(len);
        } else if (s.compare(0, 2, "##") == 0) {
        } else if (s.compare(0, 7, "#CHROM\t") == 0) {
            int ncol = 0;
            for (size_t a = 0; a <= s.size(); ++ncol) {
                const size_t b = std::min(s.find('\t', a), s.size());
                if (s.compare(a, b - a, "Region") == 0) r->rcol = ncol;
                a = b + 1;
            }
            if (r->rcol >= 0) --ncol;
            if (ncol >= 6 && (ncol - 6) % 2 == 0 && r->rcol != 0) {
                r->n = 1 + (ncol - 6) / 2;
                return r;
            }
            err = "the column line needs 6 columns plus pairs of group columns, and Region";
            break;
        } else {
            err = "unexpected header line";
            break;
        }
    }
    error_stream() << path << ':' << r->lineno << ": " << err << '\n';
    std::exit(1);
}

bool seg_read(SegReader& r, Seg& g) {
    const int ret = bgzf_getline(r.fp, '\n', &r.line);
    std::string err;
    int c = static_cast<int>(r.name.size());
    if (ret < -1) {
        err = "cannot read the file";
    } else if (ret >= 0) {
        ++r.lineno;
        const int nf = 4 + 2 * r.n + (r.rcol >= 0);
        r.f.resize(nf);
        char* rest;
        const bool full = split_tabs(r.line.s, r.line.s + r.line.l, nf, r.f.data(), &rest) == nf && !rest;
        const auto fld = [&](int i) { return r.f[r.rcol >= 0 && i >= r.rcol ? i + 1 : i]; };
        auto it = full ? r.id.find(fld(0)) : r.id.end();
        g.pairs.resize(r.n), g.syn.resize(r.n);
        bool num = full && parse_i64(fld(1), g.p0) && parse_i64(fld(2), g.p1);
        for (int i = 0; num && i < r.n; ++i) {
            const int j = i == 0 ? 3 : 4 + 2 * i;
            num = parse_i64(fld(j), g.pairs[i]) && parse_i64(fld(j + 1), g.syn[i]) && 0 <= g.syn[i] && g.syn[i] <= g.pairs[i];
        }
        g.region = RG_BASE;
        if (full && r.rcol >= 0) {
            g.region = -1;
            for (int k = 0; k < 3; ++k)
                if (std::strcmp(r.f[r.rcol], REGION_NAME[k]) == 0) g.region = k;
        }
        if (!full)
            err = "needs " + std::to_string(nf) + " columns";
        else if (it == r.id.end())
            err = std::string(fld(0)) + " is not in the header";
        else if (!num)
            err = "bad numbers: each value must be from 0 to its pairs";
        else if (g.region < 0)
            err = "the Region must be base, whole or skip";
        else if ((c = it->second) < r.cur)
            err = r.name[c] + " is not in one block in the header order";
    }
    if (err.empty() && c != r.cur) {
        if (r.cur >= 0 && r.end != r.len[r.cur]) err = r.name[r.cur] + " ends at " + std::to_string(r.end) + ", expected " + std::to_string(r.len[r.cur]);
        for (int k = r.cur + 1; k < c && err.empty(); ++k)
            if (r.len[k] > 0) err = r.name[k] + " is not covered";
        if (err.empty() && c < static_cast<int>(r.name.size())) r.cur = c, r.end = 0, r.pairs.clear();
    }
    if (err.empty() && ret >= 0) {
        if (g.p0 != r.end)
            err = r.name[c] + " starts at " + std::to_string(g.p0) + ", expected " + std::to_string(r.end);
        else if (g.p0 >= g.p1 || g.p1 > r.len[c])
            err = "[" + std::to_string(g.p0) + "," + std::to_string(g.p1) + ") is empty or beyond the " + std::to_string(r.len[c]) + " bp of " + r.name[c];
        else if (g.region == RG_BASE && !r.pairs.empty() && g.pairs != r.pairs)
            err = "the pairs of the base rows change within " + r.name[c];
    }
    if (!err.empty()) {
        error_stream() << r.path << ':' << r.lineno << ": " << err << '\n';
        std::exit(1);
    }
    if (ret < 0) return false;
    if (g.region == RG_BASE && r.pairs.empty()) r.pairs = g.pairs;
    r.end = g.p1;
    g.chrom = r.name[c], g.len = r.len[c];
    return true;
}

Handle<TextOut> open_text(const std::string& path, const std::vector<std::string>& header, int n_threads) {
    Handle<TextOut> o(new TextOut);
    o->path = path, o->n_threads = n_threads;
    o->fp = bgzf_open((path + ".tmp").c_str(), "w");
    if (!o->fp) {
        error_stream() << "cannot create " << path << ".tmp\n";
        std::exit(1);
    }
    for (const std::string& h : header) write_text(*o, h);
    return o;
}

void write_text(TextOut& o, const std::string& line) {
    if (bgzf_write(o.fp, line.data(), line.size()) < 0 || bgzf_write(o.fp, "\n", 1) < 0) {
        error_stream() << "cannot write " << o.path << ".tmp\n";
        std::exit(1);
    }
}

void close_text(Handle<TextOut> o) {
    finish_text(*o);
    commit_files({o->path, o->path + ".csi"});
}
