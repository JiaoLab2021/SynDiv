#include <algorithm>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <future>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "minimap.h"
#include "mmpriv.h"

#include "ThreadPool.hpp"
#include "io.hpp"
#include "logger.hpp"
#include "map.hpp"
#include "progress_tracker.hpp"

struct Target {
    mm_idx_t* mi = nullptr;
    mm_mapopt_t mo;
    ~Target() {
        if (mi) mm_idx_destroy(mi);
    }
};

struct Gate {
    std::mutex mu;
    std::condition_variable cv;
    int64_t busy = 0;
};
static Gate& gate = *new Gate;

static int64_t enter_gate(const CalOpt& opt, int64_t len) {
    const int64_t need = std::min(len, opt.batch);
    std::unique_lock<std::mutex> lock(gate.mu);
    gate.cv.wait(lock, [&] { return gate.busy == 0 || gate.busy + need <= opt.batch; });
    gate.busy += need;
    return need;
}

static void leave_gate(int64_t need) {
    {
        std::lock_guard<std::mutex> lock(gate.mu);
        gate.busy -= need;
    }
    gate.cv.notify_all();
}

static void set_map_opt(const CalOpt& opt, mm_idxopt_t* io, mm_mapopt_t* mo) {
    mm_set_opt(0, io, mo);
    mm_set_opt(opt.preset.c_str(), io, mo);
    if (opt.k > 0) io->k = static_cast<short>(opt.k);
    if (opt.w > 0) io->w = static_cast<short>(opt.w);
    if (opt.zdrop >= 0) mo->zdrop = mo->zdrop_inv = opt.zdrop;
    mo->mid_occ_frac = static_cast<float>(opt.min_freq);
    mo->min_mid_occ = std::min(mo->min_mid_occ, opt.max_occ - 1);
    mo->max_mid_occ = opt.max_occ;
    mo->mid_occ = 0;
    mo->flag |= MM_F_CIGAR | MM_F_EQX | MM_F_NO_HASH_NAME;
    if (mm_check_opt(io, mo) < 0) {
        error_stream() << "minimap2 rejects -x " << opt.preset << " -k " << io->k << " -w " << io->w << '\n';
        std::exit(1);
    }
}

// Primary hits of seq, sorted, with CIGARs checked; the caller frees them.
static mm_reg1_t* map_query(const mm_idx_t* mi, const mm_mapopt_t* mo, const std::string& seq, const char* smp, const char* name, int& n) {
    mm_tbuf_t* tb = mm_tbuf_init();
    int n_reg = 0;
    mm_reg1_t* r = mm_map(mi, static_cast<int>(seq.size()), seq.data(), &n_reg, tb, mo, name);
    mm_tbuf_destroy(tb);
    n = 0;
    for (int i = 0; i < n_reg; ++i) {
        if (r[i].id == r[i].parent) r[n++] = r[i];
        else std::free(r[i].p);
    }
    std::stable_sort(r, r + n, [](const mm_reg1_t& x, const mm_reg1_t& y) {
        if (x.rid != y.rid) return x.rid < y.rid;
        if (x.rs != y.rs) return x.rs < y.rs;
        if (x.re != y.re) return x.re < y.re;
        if (x.qs != y.qs) return x.qs < y.qs;
        if (x.qe != y.qe) return x.qe < y.qe;
        return x.rev < y.rev;
    });
    for (int i = 0; i < n; ++i) {
        int64_t q = 0, t = 0;
        for (uint32_t k = 0; r[i].p && k < r[i].p->n_cigar; ++k) {
            const uint32_t op = r[i].p->cigar[k] & 0xf, len = r[i].p->cigar[k] >> 4;
            if (op == MM_CIGAR_MATCH || op == MM_CIGAR_INS || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) q += len;
            if (op == MM_CIGAR_MATCH || op == MM_CIGAR_DEL || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) t += len;
        }
        if (!r[i].p || q != r[i].qe - r[i].qs || t != r[i].re - r[i].rs) {
            error_stream() << (name ? std::string(smp) + ": " + name : "a " + std::to_string(seq.size()) + " bp query on a " + std::to_string(mi->seq[0].len) + " bp target")
                           << ": the CIGAR of the hit [" << r[i].qs << ',' << r[i].qe << ") -> [" << r[i].rs << ',' << r[i].re << ") spans "
                           << q << " query and " << t << " target bases; minimap2 overflows on matches of 2^28 bp or more\n";
            std::exit(1);
        }
    }
    return r;
}

struct Pair {
    int32_t q, rid;
    int64_t bases;
    size_t beg, end;
};

struct Contig {
    std::string paf;
    std::vector<Pair> pr;
};

// PAF lines of query q and the reference bases its primary hits cover per reference sequence.
static Contig map_contig(const mm_idx_t* mi, const mm_mapopt_t* mo, const std::string& smp, int q, const std::string& name, const std::string& seq) {
    int n = 0;
    mm_reg1_t* r = map_query(mi, mo, seq, smp.c_str(), name.c_str(), n);
    const std::string head = name + '\t' + std::to_string(seq.size()) + '\t';
    Contig c;
    std::string& out = c.paf;
    int32_t cov = 0;
    for (int i = 0; i < n; ++i) {
        if (i == 0 || r[i].rid != r[i - 1].rid) c.pr.push_back({q, r[i].rid, 0, out.size(), 0}), cov = 0;
        out += head + std::to_string(r[i].qs) + '\t' + std::to_string(r[i].qe) + '\t' + "+-"[r[i].rev] + '\t' + mi->seq[r[i].rid].name + '\t';
        out += std::to_string(mi->seq[r[i].rid].len) + '\t' + std::to_string(r[i].rs) + '\t' + std::to_string(r[i].re) + '\t';
        out += std::to_string(r[i].mlen) + '\t' + std::to_string(r[i].blen) + '\t' + std::to_string(r[i].mapq) + (r[i].inv ? "\ttp:A:I\tcg:Z:" : "\ttp:A:P\tcg:Z:");
        for (uint32_t k = 0; k < r[i].p->n_cigar; ++k) {
            out += std::to_string(r[i].p->cigar[k] >> 4);
            out += MM_CIGAR_STR[r[i].p->cigar[k] & 0xf];
        }
        out += '\n';
        c.pr.back().bases += std::max(0, r[i].re - std::max(r[i].rs, cov));
        c.pr.back().end = out.size();
        cov = std::max(cov, r[i].re);
        std::free(r[i].p);
    }
    std::free(r);
    return c;
}

// Match reference and query sequences one to one, most aligned bases first, and write their PAF.
static void match_seqs(const Ref& ref, const Sample& smp, const std::string& sig, const std::vector<RefSeq>& seq, const std::vector<Contig>& res) {
    std::vector<Pair> pr;
    for (const Contig& c : res) pr.insert(pr.end(), c.pr.begin(), c.pr.end());
    std::sort(pr.begin(), pr.end(), [&](const Pair& a, const Pair& b) {
        if (a.bases != b.bases) return a.bases > b.bases;
        if (a.rid != b.rid) return a.rid < b.rid;
        return seq[a.q].name < seq[b.q].name;
    });
    std::vector<std::string_view> paf(ref.seq.size());
    std::vector<std::string> qname(ref.seq.size());
    std::vector<int64_t> bases(ref.seq.size(), 0);
    std::vector<uint8_t> used(seq.size(), 0);
    for (const Pair& p : pr) {
        if (bases[p.rid] > 0 || used[p.q]) continue;
        used[p.q] = 1, bases[p.rid] = p.bases;
        paf[p.rid] = std::string_view(res[p.q].paf).substr(p.beg, p.end - p.beg);
        qname[p.rid] = seq[p.q].name;
    }
    size_t n_match = 0;
    for (size_t t = 0; t < ref.seq.size(); ++t) {
        if (bases[t] == 0) {
            debug_stream() << smp.name << ": no query sequence matches " << ref.seq[t].name << '\n';
            continue;
        }
        ++n_match;
        if (qname[t] != ref.seq[t].name)
            debug_stream() << smp.name << ": " << ref.seq[t].name << " is matched by " << qname[t] << " (" << format_count(bases[t]) << " aligned bp)\n";
    }
    if (n_match < ref.seq.size())
        warning_stream() << smp.name << ": " << format_count(n_match) << " of " << format_count(ref.seq.size()) << " reference sequences matched\n";
    write_paf(smp, sig, paf);
}

void map_genomes(const CalOpt& opt, const Ref& ref, const std::vector<Sample>& smp) {
    mm_dbg_flag |= MM_DBG_NO_KALLOC;
    stage_stream() << "Mapping the genomes to the reference ...\n";
    mm_idxopt_t io;
    mm_mapopt_t mo;
    set_map_opt(opt, &io, &mo);
    char exact[32];
    std::snprintf(exact, sizeof(exact), "%.17g", opt.min_freq);
    const std::string mopt = " -x " + opt.preset + " -k " + std::to_string(io.k) + " -w " + std::to_string(io.w) + " -z " + std::to_string(mo.zdrop)
                             + " --min_freq " + exact + " --max_occ " + std::to_string(opt.max_occ);
    std::vector<std::string> sig(smp.size());
    std::vector<int> todo;
    for (size_t s = 0; s < smp.size(); ++s) {
        sig[s] = "#SynDiv mapping: -r " + opt.reference + " -g " + smp[s].path + mopt;
        if (!opt.resume || !paf_ready(smp[s], sig[s])) todo.push_back(static_cast<int>(s));
    }
    if (todo.size() < smp.size()) log_stream() << "  - Skipped: " << format_count(smp.size() - todo.size()) << " genome" << (smp.size() - todo.size() == 1 ? "" : "s") << " already mapped\n";
    if (todo.empty()) return;
    io.batch_size = UINT64_MAX;
    mm_idx_reader_t* rd = mm_idx_reader_open(opt.reference.c_str(), &io, 0);
    mm_idx_t* mi = rd ? mm_idx_reader_read(rd, opt.threads) : nullptr;
    bool same = mi && rd && mm_idx_reader_eof(rd) && mi->n_seq == ref.seq.size();
    for (uint32_t i = 0; same && i < mi->n_seq; ++i) same = ref.seq[i].name == mi->seq[i].name && ref.seq[i].len == mi->seq[i].len;
    if (rd) mm_idx_reader_close(rd);
    if (!same) {
        error_stream() << "cannot build a one-part minimap2 index of " << opt.reference << " with the sequences read from it\n";
        std::exit(1);
    }
    mm_mapopt_update(&mo, mi);
    struct Job {
        int s;
        size_t n_left;
        std::vector<RefSeq> seq;
        std::vector<Contig> res;
    };
    {
        std::deque<Job> job;
        std::deque<std::pair<int, std::future<Contig>>> fly;
        std::vector<int> order;
        size_t next = 0, pos = 0;
        bool warned = false;
        ProgressTracker progress(todo.size());
        ThreadPool pool(opt.threads);
        while (next < todo.size() || !job.empty()) {
            while (fly.size() < 2 * static_cast<size_t>(opt.threads) && (pos < order.size() || next < todo.size())) {
                if (pos == order.size()) {
                    Handle<Fasta> fa = open_fasta(smp[todo[next]]);
                    job.push_back({todo[next++], 0, list_seqs(*fa), {}});
                    Job& j = job.back();
                    j.n_left = j.seq.size(), j.res.resize(j.seq.size());
                    order.resize(j.seq.size()), pos = 0;
                    for (size_t q = 0; q < order.size(); ++q) order[q] = static_cast<int>(q);
                    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return j.seq[a].len > j.seq[b].len; });
                    if (!warned && !order.empty() && j.seq[order[0]].len > opt.batch)
                        warned = true, warning_stream() << smp[j.s].name << ": " << j.seq[order[0]].name << " (" << format_count(j.seq[order[0]].len)
                                                        << " bp) is longer than -K; such sequences are mapped alone\n";
                    continue;
                }
                const int s = job.back().s, q = order[pos++];
                const RefSeq& c = job.back().seq[q];
                fly.emplace_back(q, pool.submit([&, s, q, name = c.name, len = c.len] {
                    thread_local int cur = -1;
                    thread_local Handle<Fasta> fa;
                    const int64_t need = enter_gate(opt, len);
                    if (cur != s) fa = open_fasta(smp[s]), cur = s;
                    std::string seq;
                    fetch_seq(*fa, name, 0, len, false, seq);
                    Contig r = map_contig(mi, &mo, smp[s].name, q, name, seq);
                    leave_gate(need);
                    return r;
                }));
            }
            for (; !job.empty() && job.front().n_left == 0; job.pop_front()) {
                match_seqs(ref, smp[job.front().s], sig[job.front().s], job.front().seq, job.front().res);
                progress.hit();
            }
            if (fly.empty()) continue;
            job.front().res[fly.front().first] = fly.front().second.get();
            --job.front().n_left;
            fly.pop_front();
        }
    }
    mm_idx_destroy(mi);
}

std::shared_ptr<Target> index_seq(const CalOpt& opt, const std::string& seq) {
    auto t = std::make_shared<Target>();
    mm_idxopt_t io;
    set_map_opt(opt, &io, &t->mo);
    const char* s = seq.c_str();
    int b = 4;
    while (b < io.bucket_bits && (int64_t(1) << b) * 16 * (io.w + 1) < static_cast<int64_t>(seq.size())) ++b;
    t->mi = mm_idx_str(io.w, io.k, 0, b, 1, &s, nullptr);
    if (!t->mi) {
        error_stream() << "cannot index a sequence of " << seq.size() << " bp\n";
        std::exit(1);
    }
    mm_mapopt_update(&t->mo, t->mi);
    return t;
}

int64_t index_bytes(const Target& t) { return static_cast<int64_t>(t.mi->seq[0].len) * std::max(6, 120 / (t.mi->w + 1)) + 4096; }

void map_seq(const CalOpt& opt, const Target& t, const std::string& query, std::vector<Hit>& hits, std::vector<uint32_t>& cg, std::vector<uint32_t>& cg_off) {
    hits.clear(), cg.clear(), cg_off.assign(1, 0);
    const int64_t need = enter_gate(opt, static_cast<int64_t>(query.size()));
    int n = 0;
    mm_reg1_t* r = map_query(t.mi, &t.mo, query, nullptr, nullptr, n);
    leave_gate(need);
    for (int i = 0; i < n; ++i) {
        hits.push_back({r[i].rs, r[i].re, r[i].qs, r[i].qe, r[i].rev != 0, i});
        cg.insert(cg.end(), r[i].p->cigar, r[i].p->cigar + r[i].p->n_cigar);
        cg_off.push_back(static_cast<uint32_t>(cg.size()));
        std::free(r[i].p);
    }
    std::free(r);
}

void map_chains(const CalOpt& opt, const Target& t, const std::string& query, std::vector<Chain>& out) {
    out.clear();
    mm_mapopt_t mo = t.mo;
    mo.flag &= ~(MM_F_CIGAR | MM_F_EQX);
    const int64_t need = enter_gate(opt, static_cast<int64_t>(query.size()));
    mm_tbuf_t* tb = mm_tbuf_init();
    int n = 0;
    mm_reg1_t* r = mm_map(t.mi, static_cast<int>(query.size()), query.data(), &n, tb, &mo, nullptr);
    mm_tbuf_destroy(tb);
    leave_gate(need);
    for (int i = 0; i < n; ++i) {
        if (r[i].id == r[i].parent) out.push_back({r[i].rs, r[i].re, r[i].qs, r[i].qe, r[i].mlen, r[i].div, r[i].rev != 0});
        std::free(r[i].p);
    }
    std::free(r);
}

void add_sketch(const CalOpt& opt, const std::string& seq, std::vector<uint64_t>& s) {
    mm_idxopt_t io;
    mm_mapopt_t mo;
    set_map_opt(opt, &io, &mo);
    mm128_v v = {0, 0, nullptr};
    mm_sketch(nullptr, seq.data(), static_cast<int>(seq.size()), io.w, io.k, 0, 0, &v);
    for (size_t i = 0; i < v.n; ++i) s.push_back(v.a[i].x >> 8);
    std::free(v.a);
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    if (s.size() > SKETCH) s.resize(SKETCH);
}

double sketch_sim(const uint64_t* a, size_t na, const uint64_t* b, size_t nb) {
    size_t i = 0, j = 0, u = 0, both = 0;
    for (; u < SKETCH && (i < na || j < nb); ++u) {
        if (j == nb || (i < na && a[i] < b[j])) ++i;
        else if (i == na || b[j] < a[i]) ++j;
        else ++i, ++j, ++both;
    }
    return u ? static_cast<double>(both) / static_cast<double>(u) : 0.0;
}
