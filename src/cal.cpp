#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <queue>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ThreadPool.hpp"
#include "cal.hpp"
#include "group.hpp"
#include "liftover.hpp"
#include "logger.hpp"
#include "region.hpp"

static const int64_t MIN_JUNC = 200, MIN_INS = 101, FETCH_LEN = 1 << 20, READ_LEN = 1 << 14;

struct BaseRun {
    int64_t p0, p1;
    int32_t st;
};

struct Stat {
    int64_t syn = 0;
    double rv = 0.0;
    size_t n_blk = 0, n_synal = 0;
    bool matched = false;
};

template <class T> struct Stream {
    int kind, s;
    uint64_t off = 0;
    size_t i = 0, n = 0;
    std::vector<T> buf = std::vector<T>(READ_LEN / sizeof(T));
    bool next(Spool& sp, T& x) {
        if (i == n) {
            const uint64_t got = spool_read(sp, kind, s, off, buf.data(), buf.size() * sizeof(T));
            off += got, i = 0, n = got / sizeof(T);
            if (n == 0) return false;
        }
        x = buf[i++];
        return true;
    }
};

// Lift sample s onto tid: its BASE runs and junctions; keep: also its SYNAL blocks.
static Stat lift_sample(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, int s, Spool& sp, Query& qy, std::vector<Junc>& js, bool keep) {
    const int64_t L = ref.seq[tid].len;
    Stat st;
    Handle<Fasta> fa = open_fasta(smp[s]);
    Blocks bl;
    st.matched = read_blocks(opt, smp[s], *fa, ref, tid, bl, qy.name, qy.len);
    if (!st.matched) return st;
    qy.flip = orient_blocks(bl, qy.len, st.rv);
    const std::vector<int> synal = find_synal(bl.b);
    st.n_blk = bl.b.size(), st.n_synal = synal.size();
    // ------ SYN and the junctions ------
    std::vector<std::pair<int64_t, int64_t>> syn;
    std::vector<Junc> jt;
    int64_t r1 = 0, q1 = 0;
    for (size_t k = 0; k <= synal.size(); ++k) {
        const Block* b = k < synal.size() ? &bl.b[synal[k]] : nullptr;
        const int64_t r0 = b ? b->a0 : L, q0 = b ? b->b0 : qy.len;
        if (q0 - q1 >= MIN_JUNC) {
            Junc& J = jt.emplace_back();
            J.s = s, J.q0 = q1, J.q1 = q0, J.x = std::min(r1, r0), J.y = std::max(r1, r0), J.back = r1 > r0;
        }
        if (!b) break;
        if (!syn.empty() && b->a0 <= syn.back().second) syn.back().second = std::max(syn.back().second, b->a1);
        else syn.emplace_back(b->a0, b->a1);
        r1 = b->a1, q1 = b->b1;
    }
    for (const auto& v : syn) st.syn += v.second - v.first;
    if (st.syn == 0 || st.syn * 10 < L) return st;
    qy.present = true;
    if (keep) {
        std::vector<Block> sb;
        std::vector<uint32_t> so;
        for (int k : synal) {
            Block& b = sb.emplace_back(bl.b[k]);
            b.op0 = static_cast<uint32_t>(so.size());
            so.insert(so.end(), bl.ops.begin() + bl.b[k].op0, bl.ops.begin() + bl.b[k].op1);
            b.op1 = static_cast<uint32_t>(so.size());
        }
        spool_put(sp, SP_SYN, s, sb.data(), sb.size() * sizeof(Block));
        spool_put(sp, SP_SOP, s, so.data(), so.size() * sizeof(uint32_t));
        spool_flush(sp, SP_SYN, s), spool_flush(sp, SP_SOP, s);
    }
    // ------ BASE runs and the pieces lifted into junctions ------
    const std::vector<LiftSeg> lift = build_lift(bl, synal, syn);
    std::vector<BaseRun> run;
    std::vector<std::pair<size_t, LiftSeg>> in;
    for (const auto& v : syn) run.push_back({v.first, v.second, ST_SYN});
    for (const LiftSeg& g : lift) {
        const Ival im = lift_image(g, g.p0, g.p1);
        const size_t j0 = std::partition_point(jt.begin(), jt.end(), [&](const Junc& x) { return x.q1 <= im.p0; }) - jt.begin();
        size_t j1 = j0;
        while (j1 < jt.size() && jt[j1].q0 < im.p1) ++j1;
        int64_t p = g.p0;
        for (size_t t = j0; t < j1; ++t) {
            const size_t j = g.dir < 0 ? j0 + j1 - 1 - t : t;
            const int64_t a = std::max(im.p0, jt[j].q0), b = std::min(im.p1, jt[j].q1);
            LiftSeg x = g;
            if (g.dir > 0) x.p0 = g.p0 + a - g.u0, x.p1 = g.p0 + b - g.u0, x.u0 = a;
            if (g.dir < 0) x.p0 = g.p0 + g.u0 - b + 1, x.p1 = g.p0 + g.u0 - a + 1, x.u0 = b - 1;
            if (x.p0 > p) run.push_back({p, x.p0, ST_LONE});
            run.push_back({x.p0, x.p1, ST_ACT});
            in.emplace_back(j, x);
            p = x.p1;
        }
        if (p < g.p1) run.push_back({p, g.p1, ST_LONE});
    }
    std::inplace_merge(run.begin(), run.begin() + syn.size(), run.end(), [](const BaseRun& x, const BaseRun& y) { return x.p0 < y.p0; });
    std::vector<BaseRun> base;
    auto add = [&](int64_t p0, int64_t p1, int32_t state) {
        if (!base.empty() && base.back().p1 == p0 && base.back().st == state) {
            base.back().p1 = p1;
            return;
        }
        BaseRun& r = base.emplace_back();  // zeroed padding
        r.p0 = p0, r.p1 = p1, r.st = state;
    };
    int64_t p = 0;
    for (const BaseRun& r : run) {
        if (r.p0 > p) add(p, r.p0, ST_ZERO);
        add(r.p0, r.p1, r.st);
        p = r.p1;
    }
    if (p < L) add(p, L, ST_ZERO);
    spool_put(sp, SP_BASE, s, base.data(), base.size() * sizeof(BaseRun));
    // ------ Junction records: DOM, INS, JREC ------
    std::stable_sort(in.begin(), in.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    std::vector<Ival> dom, img, ins;
    std::vector<LiftSeg> seg;
    std::string seq;
    for (size_t j = 0, k = 0; j < jt.size(); ++j) {
        Junc J = jt[j];
        dom.clear(), img.clear(), ins.clear(), seg.clear();
        for (; k < in.size() && in[k].first == j; ++k) {
            const LiftSeg& x = in[k].second;
            if (!dom.empty() && dom.back().p1 == x.p0) dom.back().p1 = x.p1;
            else dom.push_back({x.p0, x.p1});
            LiftSeg& y = seg.emplace_back();  // zeroed padding
            y.p0 = x.p0, y.p1 = x.p1, y.u0 = x.u0, y.dir = x.dir;
        }
        if (opt.ins) {
            for (const LiftSeg& x : seg) {
                const Ival im = lift_image(x, x.p0, x.p1);
                img.push_back({im.p0 - J.q0, im.p1 - J.q0});
            }
            merge_ivals(img);
            img.push_back({J.q1 - J.q0, J.q1 - J.q0});
            for (size_t c = 0; c < img.size(); ++c) {
                const int64_t e = c ? img[c - 1].p1 : 0;
                if (img[c].p0 - e >= MIN_INS) ins.push_back({e, img[c].p0});
            }
        }
        if (dom.empty() && ins.empty()) continue;
        if (!dom.empty()) J.d0 = dom.front().p0, J.d1 = dom.back().p1;
        J.dom_n = static_cast<uint32_t>(dom.size()), J.ins_n = static_cast<uint32_t>(ins.size()), J.lift_n = static_cast<uint32_t>(seg.size());
        J.dom_off = spool_put(sp, SP_DOM, s, dom.data(), dom.size() * sizeof(Ival));
        J.ins_off = spool_put(sp, SP_INS, s, ins.data(), ins.size() * sizeof(Ival));
        J.jrec_off = spool_put(sp, SP_JREC, s, seg.data(), seg.size() * sizeof(LiftSeg));
        J.hash = 14695981039346656037ULL;
        for (int64_t a = J.q0; a < J.q1; a += FETCH_LEN) {
            fetch_seq(*fa, qy.name, a, std::min(a + FETCH_LEN, J.q1), qy.flip, seq);
            for (char c : seq) J.hash = (J.hash ^ static_cast<uint8_t>(c)) * 1099511628211ULL;
            spool_put(sp, SP_JREC, s, seq.data(), seq.size());
        }
        js.push_back(J);
    }
    for (int kind : {SP_BASE, SP_JREC, SP_DOM, SP_INS}) spool_flush(sp, kind, s);
    return st;
}

std::vector<Junc> lift_samples(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, Spool& sp, std::vector<Query>& qry, bool keep, SeqStat& ss) {
    const std::string& name = ref.seq[tid].name;
    const int64_t L = ref.seq[tid].len;
    const int n = static_cast<int>(smp.size());
    stage_stream() << "Computing " << name << " ...\n";
    std::vector<Stat> stat(n);
    std::vector<std::vector<Junc>> js(n);
    qry.assign(n, Query());
    {
        ThreadPool pool(opt.threads);
        pool.parallel_for(n, [&](size_t s) { stat[s] = lift_sample(opt, ref, tid, smp, static_cast<int>(s), sp, qry[s], js[s], keep); });
    }
    size_t nj = 0;
    for (const auto& v : js) nj += v.size();
    if (nj > INT32_MAX) {
        error_stream() << name << ": " << format_count(nj) << " junctions; at most " << format_count(INT32_MAX) << " per reference sequence are supported\n";
        std::exit(1);
    }
    std::vector<Junc> jn;
    jn.reserve(nj);
    int n_present = 0, n_flip = 0;
    double lo = 1.0, hi = 0.0;
    std::vector<std::vector<std::string>> rows;
    for (int s = 0; s < n; ++s) {
        const Stat& st = stat[s];
        const size_t n_junc = js[s].size();
        jn.insert(jn.end(), js[s].begin(), js[s].end());
        std::vector<Junc>().swap(js[s]);
        n_present += qry[s].present;
        if (!st.matched) {
            rows.push_back({smp[s].name, "-", "-", "-", "-", "-", "-", "-", "MISSING"});
            continue;
        }
        const double cov = L > 0 ? static_cast<double>(st.syn) / static_cast<double>(L) : 0.0;
        lo = std::min(lo, cov), hi = std::max(hi, cov);
        n_flip += qry[s].flip;
        if (st.rv >= 0.35 && st.rv <= 0.65)
            warning_stream() << smp[s].name << " on " << name << ": reverse blocks cover " << 100.0 * st.rv << "% of the aligned reference" << (qry[s].flip ? " (flipped)" : "")
                             << "; the orientation is unclear\n";
        rows.push_back({smp[s].name, qry[s].name, format_count(qry[s].len), format_count(st.n_blk), format_count(st.n_synal), format_fixed(100.0 * st.rv, 2),
                        format_fixed(100.0 * cov, 2), format_count(n_junc), !qry[s].present ? "MISSING" : qry[s].flip ? "flipped" : "present"});
    }
    debug_stream() << "Samples on " << name << ":\n";
    debug_lines(format_table({"Sample", "Sequence", "Length", "Blocks", "Syntenic blocks", "Reverse %", "SYN %", "Junctions", "State"}, rows, "ccccccccc", "llnnnnnnl"));
    ss.len = L, ss.n_present = n_present, ss.n_missing = n - n_present, ss.n_flip = n_flip, ss.lo = lo, ss.hi = hi;
    log_stream() << "  - Genomes: " << format_count(n_present) << " present, " << format_count(n - n_present) << " missing\n";
    return jn;
}

void count_states(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, const std::vector<Query>& qry, const Groups& grp, const std::vector<Unit>& unit, Spool& sp,
                  SegWriter& w, SeqStat& st) {
    const int64_t L = ref.seq[tid].len;
    const int G = static_cast<int>(grp.name.size());
    std::vector<int> ps, ng(G, 0);
    for (int s = 0; s < static_cast<int>(smp.size()); ++s) {
        if (!qry[s].present) continue;
        ps.push_back(s);
        if (grp.of[s] >= 0) ++ng[grp.of[s]];
    }
    {
        ThreadPool pool(opt.threads);
        pool.parallel_for(ps.size(), [&](size_t i) {
            spool_flush(sp, SP_GRP, ps[i]);
            std::vector<GrpRun> g(1024);
            size_t k = 0;
            while (uint64_t got = spool_read(sp, SP_GRP, ps[i], k * sizeof(GrpRun), g.data() + k, (g.size() - k) * sizeof(GrpRun)))
                if ((k += got / sizeof(GrpRun)) == g.size()) g.resize(2 * k);
            g.resize(k);
            merge_runs(g);
            spool_put(sp, SP_GRPS, ps[i], g.data(), g.size() * sizeof(GrpRun));
        });
    }
    // ------ Pairs ------
    const int na = G > 0 ? G + 2 : 1;
    std::vector<int64_t> pairs(na, 0), syn(na, 0);
    pairs[0] = c2(1 + static_cast<int64_t>(ps.size()));
    int64_t nu = 0;
    for (int g = 0; g < G; ++g) {
        pairs[2 + g] = c2(ng[g]);
        if (ng[g] >= 2) nu += ng[g];
    }
    if (G > 0) pairs[1] = c2(nu);
    // ------ Merge the labels of the samples ------
    struct Cursor {
        Stream<BaseRun> base;
        Stream<GrpRun> grp;
        BaseRun b;
        GrpRun g;
        bool has_g;
        int32_t lab;
    };
    std::unordered_map<uint64_t, int64_t> cnt;
    cnt.reserve(3 * ps.size() + 1);
    auto key = [](int k, int32_t lab) { return static_cast<uint64_t>(k) << 32 | static_cast<uint32_t>(lab); };
    cnt[key(0, ST_SYN)] = 1;
    auto relabel = [&](int s, int32_t x, int32_t y) {
        if (x == y) return;
        const int g = grp.of[s] >= 0 && ng[grp.of[s]] >= 2 ? grp.of[s] : -1, ks[3] = {0, 1, 2 + g};
        for (int t = 0; t < (g >= 0 ? 3 : 1); ++t) {
            const int k = ks[t];
            if (x != ST_LONE) {
                auto it = cnt.find(key(k, x));
                syn[k] -= --it->second;
                if (it->second == 0) cnt.erase(it);
            }
            if (y != ST_LONE) syn[k] += cnt[key(k, y)]++;
        }
    };
    auto label_at = [&](Cursor& c, int64_t p) -> int64_t {
        if (c.b.st != ST_ACT) {
            c.lab = c.b.st;
            return c.b.p1;
        }
        while (c.has_g && c.g.p1 <= p) c.has_g = c.grp.next(sp, c.g);
        if (c.has_g && c.g.p0 <= p) {
            c.lab = c.g.rep;
            return std::min(c.b.p1, c.g.p1);
        }
        c.lab = ST_LONE;
        return c.has_g ? std::min(c.b.p1, c.g.p0) : c.b.p1;
    };
    using Event = std::pair<int64_t, int>;
    std::priority_queue<Event, std::vector<Event>, std::greater<Event>> heap;
    std::vector<Cursor> cur;
    cur.reserve(ps.size());
    for (size_t i = 0; i < ps.size(); ++i) {
        cur.push_back({{SP_BASE, ps[i]}, {SP_GRPS, ps[i]}, {}, {}, false, ST_LONE});
        Cursor& c = cur.back();
        c.base.next(sp, c.b);
        c.has_g = c.grp.next(sp, c.g);
        const int64_t end = label_at(c, 0);
        relabel(ps[i], ST_LONE, c.lab);
        if (end < L) heap.push({end, static_cast<int>(i)});
    }
    // ------ Rows ------
    std::vector<std::vector<int64_t>> up(unit.size()), us(unit.size());
    const std::vector<int64_t> zero(na, 0);
    for (size_t k = 0; k < unit.size(); ++k)
        if (unit[k].kind == RG_WHOLE) unit_counts(unit[k], grp, up[k], us[k]);
    size_t m = 0;
    auto push = [&](int64_t a, int64_t b) {
        while (a < b) {
            while (m < unit.size() && unit[m].p1 <= a) ++m;
            const bool in = m < unit.size() && unit[m].p0 <= a;
            const int64_t e = std::min(b, m < unit.size() ? (in ? unit[m].p1 : unit[m].p0) : b);
            const int64_t *P = in ? (unit[m].kind == RG_WHOLE ? up[m].data() : zero.data()) : pairs.data(), *S = in ? (unit[m].kind == RG_WHOLE ? us[m].data() : zero.data()) : syn.data();
            seg_push(w, a, e, P, S, in ? unit[m].kind : RG_BASE);
            if (P[0] > 0) st.def += e - a, st.div += static_cast<double>(e - a) * static_cast<double>(P[0] - S[0]) / static_cast<double>(P[0]);
            a = e;
        }
    };
    seg_begin(w, ref.seq[tid]);
    int64_t open = 0;
    while (!heap.empty()) {
        const int64_t x = heap.top().first;
        push(open, x);
        while (!heap.empty() && heap.top().first == x) {
            const int i = heap.top().second;
            heap.pop();
            Cursor& c = cur[i];
            if (x == c.b.p1) c.base.next(sp, c.b);
            const int32_t old = c.lab;
            const int64_t end = label_at(c, x);
            relabel(ps[i], old, c.lab);
            if (end < L) heap.push({end, i});
        }
        open = x;
    }
    push(open, L);
    seg_end(w);
}

void log_summary(const Ref& ref, const std::vector<SeqStat>& st) {
    const size_t MAX_ROWS = 50;
    std::vector<std::vector<std::string>> rows;
    SeqStat o;
    size_t n_other = 0;
    auto pct = [](double x) {
        char t[16];
        std::snprintf(t, sizeof(t), "%.1f", 100 * x);
        return std::string(t);
    };
    auto row = [&](const std::string& name, const SeqStat& x, bool cov) {
        return std::vector<std::string>{name, format_count(x.len), format_count(x.n_present), format_count(x.n_missing), format_count(x.n_flip),
                                        cov && x.hi >= x.lo ? pct(x.lo) + "-" + pct(x.hi) : "", format_count(x.n_junc), format_count(x.n_aligned),
                                        format_count(x.whole), format_count(x.skip), x.def ? format_float(x.div / static_cast<double>(x.def)) : "NA"};
    };
    for (size_t t = 0; t < st.size(); ++t) {
        if (t < MAX_ROWS) {
            rows.push_back(row(ref.seq[t].name, st[t], true));
            continue;
        }
        const SeqStat& x = st[t];
        ++n_other, o.len += x.len, o.n_present += x.n_present, o.n_missing += x.n_missing, o.n_flip += x.n_flip, o.n_junc += x.n_junc, o.n_aligned += x.n_aligned;
        o.whole += x.whole, o.skip += x.skip, o.def += x.def, o.div += x.div;
    }
    if (n_other) rows.push_back(row(format_count(n_other) + " more", o, false));
    stage_stream() << "Summary of the reference sequences ...\n";
    log_lines(format_table({"Sequence", "Length", "Present", "Missing", "Flipped", "SYN %", "Junctions", "Pairs aligned", "Whole bp", "Skipped bp", "Diversity"}, rows,
                           "ccccccccccc", "lnnnnnnnnnn"));
}
