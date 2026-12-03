#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "ThreadPool.hpp"
#include "liftover.hpp"
#include "logger.hpp"
#include "map.hpp"
#include "minimap.h"
#include "region.hpp"

static const int64_t FLANK = 100000, MIN_SEG = 200;
static const double MAX_N = 0.5;
enum { CUT_UNKNOWN, CUT_EMPTY, CUT_CALLED };

// Count, bases and FNV-1a hash of the intervals.
static std::string sign_ivals(const Ref& ref, const std::vector<std::vector<Ival>>& iv) {
    uint64_t h = 14695981039346656037ULL;
    int64_t n = 0, bp = 0;
    const auto add = [&](const std::string& x) {
        for (unsigned char ch : x) h = (h ^ ch) * 1099511628211ULL;
        h *= 1099511628211ULL;
    };
    for (size_t t = 0; t < iv.size(); ++t)
        for (const Ival& x : iv[t]) add(ref.seq[t].name), add(std::to_string(x.p0)), add(std::to_string(x.p1)), ++n, bp += x.p1 - x.p0;
    char hex[17];
    std::snprintf(hex, sizeof(hex), "%016llx", static_cast<unsigned long long>(h));
    return format_count(n) + (n == 1 ? " interval, " : " intervals, ") + format_count(bp) + " bp, hash " + hex;
}

std::vector<std::string> region_header(const CalOpt& opt, const Ref& ref, const BedRegions& bed) {
    std::vector<std::string> h = {"##Whole_BED: " + (opt.whole.empty() ? std::string("none") : sign_ivals(ref, bed.whole)),
                                  "##Skip_BED: " + (opt.skip.empty() ? std::string("none") : sign_ivals(ref, bed.skip))};
    if (opt.whole.empty()) return h;
    char cov[32];
    std::snprintf(cov, sizeof(cov), "%.17g", opt.whole_cov);
    h.push_back("##Whole: sequences between the flanking syntenic blocks, up to max(" + format_bases(FLANK) + ", region length) away; over " + format_float(100 * MAX_N)
                + "% N left out; chains above --min_iden without base-level alignment, score min of both shares in the heaviest one-to-one chain; aligned to a representative only if among the --max_pairs most similar so far; --whole_cov " + cov);
    return h;
}

static void read_synal(Spool& sp, int s, std::vector<Block>& b, std::vector<uint32_t>& ops) {
    auto read_all = [&](int kind, auto& v) {
        using T = typename std::remove_reference<decltype(v)>::type::value_type;
        v.clear();
        std::vector<T> buf(4096);
        for (uint64_t off = 0, got; (got = spool_read(sp, kind, s, off, buf.data(), buf.size() * sizeof(T))) > 0; off += got) v.insert(v.end(), buf.begin(), buf.begin() + got / sizeof(T));
    };
    read_all(SP_SYN, b), read_all(SP_SOP, ops);
}

// Query column of the first query base at or after reference base x in forward block b.
static int64_t lift_at(const Block& b, const std::vector<uint32_t>& ops, int64_t x) {
    int64_t p = b.a0, q = b.b0;
    for (uint32_t i = b.op0; i < b.op1; ++i) {
        const int op = ops[i] & 0xf;
        const int64_t n = ops[i] >> 4;
        if (op != MM_CIGAR_INS && x < p + n) return op == MM_CIGAR_DEL ? q : q + (x - p);
        if (op != MM_CIGAR_INS) p += n;
        if (op != MM_CIGAR_DEL) q += n;
    }
    return q;
}

struct Cut {
    int64_t q0 = -1, q1 = -1;
    int st = CUT_UNKNOWN;
};

// Segment of sample s in each whole region: the query between its flanking SYNAL blocks.
static void cut_sample(const Ref& ref, int tid, const std::vector<Unit>& unit, const Sample& smp, const Query& q, int s, Spool& sp, std::vector<std::vector<Cut>>& cut) {
    const int64_t L = ref.seq[tid].len;
    std::vector<Block> b;
    std::vector<uint32_t> ops;
    read_synal(sp, s, b, ops);
    Handle<Fasta> fa;
    std::string seq;
    for (size_t u = 0; u < unit.size(); ++u) {
        if (unit[u].kind != RG_WHOLE) continue;
        const int64_t a = unit[u].p0, e = unit[u].p1, lim0 = u > 0 ? unit[u - 1].p1 : -1, lim1 = u + 1 < unit.size() ? unit[u + 1].p0 : L + 1, flank = std::max(FLANK, e - a);
        int bl = -1, br = -1;
        for (int i = 0; i < static_cast<int>(b.size()); ++i) {
            if (b[i].rev) continue;
            if (b[i].a0 < a && (bl < 0 || std::min(b[i].a1, a) > std::min(b[bl].a1, a))) bl = i;
            if (b[i].a1 > e && (br < 0 || std::max(b[i].a0, e) < std::max(b[br].a0, e))) br = i;
        }
        if (bl >= 0 && (std::min(b[bl].a1, a) <= lim0 || a - std::min(b[bl].a1, a) > flank)) bl = -1;
        if (br >= 0 && (std::max(b[br].a0, e) >= lim1 || std::max(b[br].a0, e) - e > flank)) br = -1;
        Cut& c = cut[u][s];
        if ((bl < 0 && a > 0) || (br < 0 && e < L) || (bl < 0 && br < 0)) continue;
        c.q0 = bl < 0 ? 0 : b[bl].a1 > a ? lift_at(b[bl], ops, a) : b[bl].b1;
        c.q1 = br < 0 ? q.len : b[br].a0 < e ? lift_at(b[br], ops, e) : b[br].b0;
        if (c.q1 < c.q0) {
            c.q0 = c.q1 = -1;
            continue;
        }
        int64_t nn = 0;
        if (c.q1 > c.q0 && !fa) fa = open_fasta(smp);
        for (int64_t p = c.q0; p < c.q1; p += 1 << 20) {
            fetch_seq(*fa, q.name, p, std::min(c.q1, p + (1 << 20)), q.flip, seq);
            nn += std::count(seq.begin(), seq.end(), 'N');
        }
        if (nn > MAX_N * static_cast<double>(c.q1 - c.q0)) continue;  // unknown, but still claimed
        c.st = c.q1 - c.q0 < MIN_SEG ? CUT_EMPTY : CUT_CALLED;
    }
}

struct Box {
    int64_t q0, q1, t0, t1, w;
};

// Bases on both axes of the heaviest chain of boxes increasing on both axes.
static std::pair<int64_t, int64_t> chain(std::vector<Box>& x) {
    const int n = static_cast<int>(x.size());
    if (n == 0) return {0, 0};
    std::sort(x.begin(), x.end(), [](const Box& a, const Box& b) { return a.q0 != b.q0 ? a.q0 < b.q0 : a.t0 < b.t0; });
    std::vector<int> by_q1(n);
    std::vector<int64_t> key(n);
    for (int i = 0; i < n; ++i) by_q1[i] = i, key[i] = x[i].t1;
    std::sort(by_q1.begin(), by_q1.end(), [&](int a, int b) { return x[a].q1 < x[b].q1; });
    std::sort(key.begin(), key.end());
    key.erase(std::unique(key.begin(), key.end()), key.end());
    std::vector<std::pair<int64_t, int>> fen(key.size() + 1, {0, -1});
    std::vector<int64_t> dp(n);
    std::vector<int> prev(n);
    int best = -1;
    for (int i = 0, j = 0; i < n; ++i) {
        for (; j < n && x[by_q1[j]].q1 <= x[i].q0; ++j) {
            const int k = by_q1[j];
            for (size_t r = std::lower_bound(key.begin(), key.end(), x[k].t1) - key.begin() + 1; r < fen.size(); r += r & -r)
                if (dp[k] > fen[r].first) fen[r] = {dp[k], k};
        }
        std::pair<int64_t, int> m = {0, -1};
        for (size_t r = std::upper_bound(key.begin(), key.end(), x[i].t0) - key.begin(); r > 0; r -= r & -r)
            if (fen[r].first > m.first) m = fen[r];
        dp[i] = x[i].w + m.first, prev[i] = m.second;
        if (best < 0 || dp[i] > dp[best]) best = i;
    }
    int64_t cq = 0, ct = 0;
    for (int i = best; i >= 0; i = prev[i]) cq += x[i].q1 - x[i].q0, ct += x[i].t1 - x[i].t0;
    return {cq, ct};
}

// Min of both shares in the heaviest one-to-one chain of minimap2 chains above --min_iden, on the strand with more matched bases.
static double score_pair(const CalOpt& opt, const Target& t, int64_t lt, const std::string& seq) {
    std::vector<Chain> ch;
    map_chains(opt, t, seq, ch);
    const int64_t lq = static_cast<int64_t>(seq.size());
    std::vector<Box> x[2];
    int64_t m[2] = {0, 0};
    for (const Chain& c : ch) {
        if (c.div >= 1.0 - opt.min_iden || c.a1 - c.a0 <= 100 || c.b1 - c.b0 <= 100) continue;
        m[c.rev] += c.mlen;
        x[c.rev].push_back(c.rev ? Box{lq - c.b1, lq - c.b0, c.a0, c.a1, c.mlen} : Box{c.b0, c.b1, c.a0, c.a1, c.mlen});
    }
    const std::pair<int64_t, int64_t> c = chain(x[m[1] > m[0]]);
    return std::min(static_cast<double>(c.first) / static_cast<double>(lq), static_cast<double>(c.second) / static_cast<double>(lt));
}

// Samples in todo that reach --whole_cov against seq join class cls.
static void join_class(const CalOpt& opt, Unit& u, const std::vector<Cut>& c, const std::vector<Sample>& smp, const std::vector<Query>& qry,
                       const std::string& seq, const std::string& who, const std::vector<int>& todo, int32_t cls, int64_t& n_aligned, std::vector<std::vector<std::string>>& cmp) {
    if (todo.empty()) return;
    n_aligned += static_cast<int64_t>(todo.size());
    const int64_t lt = static_cast<int64_t>(seq.size());
    const std::shared_ptr<Target> t = index_seq(opt, seq);
    std::vector<double> sc(todo.size());
    {
        ThreadPool pool(opt.threads);
        pool.parallel_for(todo.size(), [&](size_t i) {
            const int s = todo[i];
            std::string q;
            {
                Handle<Fasta> fa = open_fasta(smp[s]);
                fetch_seq(*fa, qry[s].name, c[s].q0, c[s].q1, qry[s].flip, q);
            }
            sc[i] = score_pair(opt, *t, lt, q);
        });
    }
    for (size_t i = 0; i < todo.size(); ++i) {
        cmp.push_back({smp[todo[i]].name, who, format_fixed(sc[i], 3), sc[i] >= opt.whole_cov ? "yes" : "no"});
        if (sc[i] >= opt.whole_cov) u.cls[todo[i]] = cls;
    }
}

std::vector<Unit> find_units(const CalOpt& opt, const Ref& ref, int tid, const BedRegions& bed, const std::vector<Sample>& smp, const std::vector<Query>& qry, Spool& sp, SeqStat& st) {
    const std::string& name = ref.seq[tid].name;
    const int n = static_cast<int>(smp.size());
    std::vector<int> ps;
    for (int s = 0; s < n; ++s)
        if (qry[s].present) ps.push_back(s);
    const std::vector<Ival>& whole = bed.whole[tid];
    const std::vector<Ival>& skip = bed.skip[tid];
    std::vector<Unit> unit;
    for (const Ival& x : whole) unit.push_back({x.p0, x.p1, RG_WHOLE, {}, -1, {}}), st.whole += x.p1 - x.p0;
    for (const Ival& x : skip) unit.push_back({x.p0, x.p1, RG_SKIP, {}, -1, {}}), st.skip += x.p1 - x.p0;
    std::sort(unit.begin(), unit.end(), [](const Unit& a, const Unit& b) { return a.p0 < b.p0; });
    if (unit.empty()) return unit;
    std::vector<std::vector<Cut>> cut(unit.size());
    for (size_t k = 0; k < unit.size(); ++k)
        if (unit[k].kind == RG_WHOLE) cut[k].resize(n);
    if (!whole.empty()) {
        ThreadPool pool(opt.threads);
        pool.parallel_for(ps.size(), [&](size_t i) { cut_sample(ref, tid, unit, smp[ps[i]], qry[ps[i]], ps[i], sp, cut); });
    }
    const auto ref_ok = [&](const Unit& u) {
        int64_t gap = 0;
        for (const Ival& g : ref.seq[tid].gap) gap += std::max<int64_t>(0, std::min(g.p1, u.p1) - std::max(g.p0, u.p0));
        return u.kind == RG_WHOLE && 2 * gap < u.p1 - u.p0;
    };
    std::vector<Ival> riv;
    for (const Unit& u : unit)
        if (ref_ok(u)) riv.push_back({u.p0, u.p1});
    const std::vector<std::string> rseq = read_ref_ivals(opt, name, riv);
    std::vector<std::vector<std::string>> rows;
    size_t ri = 0;
    for (size_t k = 0; k < unit.size(); ++k) {
        Unit& u = unit[k];
        if (u.kind == RG_SKIP) {
            rows.push_back({std::to_string(u.p0), std::to_string(u.p1), format_count(u.p1 - u.p0), "skip", "", "", "", "", "", ""});
            continue;
        }
        const std::vector<Cut>& c = cut[k];
        u.cls.assign(n, -1), u.seg.assign(n, {-1, -1});
        int32_t next = 0, empty = -1;
        int n_called = 0, n_empty = 0, n_reps = 0;
        int64_t n_skip = 0;
        for (int s = 0; s < n; ++s) {
            if (c[s].q0 < 0) continue;
            u.seg[s] = {c[s].q0, c[s].q1};
            n_called += c[s].st == CUT_CALLED, n_empty += c[s].st == CUT_EMPTY;
        }
        const bool r_ok = ref_ok(u), r_short = u.p1 - u.p0 < MIN_SEG;
        if (n_empty > 0 || (r_ok && r_short)) empty = next++;
        for (int s = 0; s < n; ++s)
            if (c[s].st == CUT_EMPTY) u.cls[s] = empty;
        // ------ Rounds of a representative; a sample is aligned to it only if it is among its --max_pairs most similar so far ------
        std::vector<std::vector<uint64_t>> sk(n + 1);  // n: the reference
        if (r_ok) add_sketch(opt, rseq[ri], sk[n]);
        {
            ThreadPool pool(opt.threads);
            pool.parallel_for(n, [&](size_t s) {
                if (c[s].st != CUT_CALLED) return;
                std::string seq;
                Handle<Fasta> fa = open_fasta(smp[s]);
                fetch_seq(*fa, qry[s].name, c[s].q0, c[s].q1, qry[s].flip, seq);
                add_sketch(opt, seq, sk[s]);
            });
        }
        std::vector<int> rep;
        std::vector<std::vector<std::string>> cmp, seg;
        const auto todo = [&](int r) {
            rep.push_back(r);
            std::vector<int> v;
            for (int s = r == n ? 0 : r + 1; s < n; ++s) {
                if (c[s].st != CUT_CALLED || u.cls[s] >= 0) continue;
                const auto sim = [&](int x) { return sketch_sim(sk[s].data(), sk[s].size(), sk[x].data(), sk[x].size()); };
                const double y = sim(r);
                int above = 0;
                for (size_t k = 0; k + 1 < rep.size(); ++k) above += sim(rep[k]) >= y;
                if (opt.max_pairs == 0 || above < opt.max_pairs) v.push_back(s);
                else ++n_skip;
            }
            return v;
        };
        if (r_ok && r_short) u.ref = empty, ++ri;
        else if (r_ok) u.ref = next++, join_class(opt, u, c, smp, qry, rseq[ri++], "reference", todo(n), u.ref, st.n_aligned, cmp);
        for (;; ++n_reps) {
            int r = 0;
            while (r < n && !(c[r].st == CUT_CALLED && u.cls[r] < 0)) ++r;
            if (r == n) break;
            u.cls[r] = next;
            std::string seq;
            {
                Handle<Fasta> fa = open_fasta(smp[r]);
                fetch_seq(*fa, qry[r].name, c[r].q0, c[r].q1, qry[r].flip, seq);
            }
            join_class(opt, u, c, smp, qry, seq, smp[r].name, todo(r), next++, st.n_aligned, cmp);
        }
        if (r_ok) seg.push_back({"reference", std::to_string(u.p0) + "-" + std::to_string(u.p1), format_count(u.p1 - u.p0), r_short ? "absent" : "placed", std::to_string(u.ref)});
        for (int s : ps)
            seg.push_back({smp[s].name, c[s].q0 < 0 ? "-" : std::to_string(c[s].q0) + "-" + std::to_string(c[s].q1), c[s].q0 < 0 ? "-" : format_count(c[s].q1 - c[s].q0),
                           c[s].st == CUT_CALLED ? "placed" : c[s].st == CUT_EMPTY ? "absent" : c[s].q0 < 0 ? "no flanking blocks" : "over 50% N", u.cls[s] < 0 ? "-" : std::to_string(u.cls[s])});
        debug_stream() << name << ':' << u.p0 << '-' << u.p1 << " sequences:\n";
        debug_lines(format_table({"Sample", "Sequence", "Length", "State", "Group"}, seg, "ccccc", "lrnlc"));
        debug_stream() << name << ':' << u.p0 << '-' << u.p1 << " comparisons (" << n_skip << " skipped by --max_pairs):\n";
        debug_lines(format_table({"Sample", "Representative", "Score", "Syntenic"}, cmp, "cccc", "llnc"));
        std::vector<int64_t> pairs, syn;
        unit_counts(u, Groups(), pairs, syn);
        rows.push_back({std::to_string(u.p0), std::to_string(u.p1), format_count(u.p1 - u.p0), "whole", std::to_string(n_called), std::to_string(n_empty),
                        std::to_string(static_cast<int>(ps.size()) - n_called - n_empty), u.ref >= 0 ? "yes" : "no", std::to_string(n_reps), std::to_string(next), pairs[0] ? format_float(1.0 - static_cast<double>(syn[0]) / pairs[0]) : "NA"});
    }
    log_stream() << "  - Regions on " << name << ":\n";
    log_lines(format_table({"Start", "End", "Length", "Region", "Placed", "Absent", "Unplaced", "Reference", "Representatives", "Groups", "Diversity"}, rows, "ccccccccccc", "nnnccnnnccn"));
    return unit;
}

void mask_junctions(const std::vector<Unit>& unit, int64_t L, std::vector<Junc>& jn, Spool& sp) {
    std::vector<Ival> m;
    std::vector<const Unit*> whole;
    for (const Unit& u : unit) {
        m.push_back({u.p0, u.p1});
        if (u.kind == RG_WHOLE) whole.push_back(&u);
    }
    auto hits = [&](int64_t a, int64_t b) {
        const auto it = std::partition_point(m.begin(), m.end(), [&](const Ival& x) { return x.p1 <= a; });
        return it != m.end() && it->p0 < b;
    };
    std::vector<Ival> dom;
    for (Junc& J : jn) {
        const int64_t e = J.back ? J.y : J.x, b = J.back ? J.x : J.y;
        const int64_t l = e > 0 ? e - 1 : 0, r = b < L ? b : L - 1;
        bool drop = hits(std::min(l, r), std::max(l, r) + 1);
        for (const Unit* u : whole) {
            const Ival& g = u->seg[J.s];
            drop |= g.p0 < g.p1 && J.q0 < g.p1 && g.p0 < J.q1;
        }
        if (!drop) continue;
        dom.resize(J.dom_n);
        if (J.dom_n && spool_read(sp, SP_DOM, J.s, J.dom_off, dom.data(), dom.size() * sizeof(Ival)) != dom.size() * sizeof(Ival)) {
            error_stream() << "the work file ends inside a junction record\n";
            std::exit(1);
        }
        std::vector<GrpRun> run;
        for (const Ival& d : dom) {
            GrpRun& g = run.emplace_back();
            g.p0 = d.p0, g.p1 = d.p1, g.rep = ST_LONE;
        }
        spool_put(sp, SP_GRP, J.s, run.data(), run.size() * sizeof(GrpRun));
        J.dom_n = J.ins_n = 0;
    }
}

void unit_counts(const Unit& u, const Groups& grp, std::vector<int64_t>& pairs, std::vector<int64_t>& syn) {
    const int G = static_cast<int>(grp.name.size()), na = G ? G + 2 : 1;
    pairs.assign(na, 0), syn.assign(na, 0);
    if (u.kind != RG_WHOLE) return;
    int32_t nc = u.ref + 1;
    for (int32_t c : u.cls) nc = std::max(nc, c + 1);
    std::vector<int64_t> all(nc, 0), by(static_cast<size_t>(nc) * (G + 1), 0), ng(G + 1, 0);
    if (u.ref >= 0) ++all[u.ref];
    for (size_t s = 0; s < u.cls.size(); ++s) {
        if (u.cls[s] < 0) continue;
        ++all[u.cls[s]];
        const int g = G && grp.of[s] >= 0 ? grp.of[s] : G;
        ++by[static_cast<size_t>(u.cls[s]) * (G + 1) + g], ++ng[g];
    }
    int64_t n = u.ref >= 0;
    for (int32_t c = 0; c < nc; ++c) n += all[c] - (c == u.ref), syn[0] += c2(all[c]);
    pairs[0] = c2(n);
    if (!G) return;
    int64_t nu = 0;
    for (int g = 0; g < G; ++g) {
        pairs[2 + g] = c2(ng[g]);
        if (ng[g] >= 2) nu += ng[g];
    }
    pairs[1] = c2(nu);
    for (int32_t c = 0; c < nc; ++c) {
        int64_t m = 0;
        for (int g = 0; g < G; ++g) {
            const int64_t k = by[static_cast<size_t>(c) * (G + 1) + g];
            syn[2 + g] += c2(k);
            if (ng[g] >= 2) m += k;
        }
        syn[1] += c2(m);
    }
}

void log_regions(const std::string& cal) {
    Handle<SegReader> r = seg_read_open(cal);
    Seg g;
    std::vector<std::vector<std::string>> rows;
    while (seg_read(*r, g)) {
        if (g.region == RG_BASE) continue;
        rows.push_back({g.chrom, std::to_string(g.p0), std::to_string(g.p1), format_count(g.p1 - g.p0), g.region == RG_SKIP ? "skip" : "whole",
                        g.pairs[0] ? std::to_string(c2_inv(g.pairs[0])) : "-", g.pairs[0] ? format_float(1.0 - static_cast<double>(g.syn[0]) / g.pairs[0]) : "NA"});
    }
    if (rows.empty()) return;
    log_stream() << "  - Regions of the earlier results:\n";
    log_lines(format_table({"Sequence", "Start", "End", "Length", "Region", "Genomes", "Diversity"}, rows, "ccccccc", "lnnncnn"));
}
