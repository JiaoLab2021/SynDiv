#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ThreadPool.hpp"
#include "group.hpp"
#include "liftover.hpp"
#include "logger.hpp"
#include "map.hpp"

static const int64_t ANCHOR_PAD = 5;
static const size_t DR_CHUNK = 1 << 16;
static const uint64_t CMP_CHUNK = 1 << 20;

struct Anchor {
    int64_t st, en, max;
    int32_t id;
};

struct Quad {
    int64_t a0, a1, b0, b1;
};

struct Key {
    uint64_t h0, l0, h1, l1;
    bool operator==(const Key& o) const { return h0 == o.h0 && l0 == o.l0 && h1 == o.h1 && l1 == o.l1; }
};

struct KeyHash {
    size_t operator()(const Key& k) const { return k.h0 ^ (k.h1 * 0x9e3779b97f4a7c15ULL) ^ (k.l0 << 24) ^ k.l1; }
};

struct Entry {
    Key key;
    std::shared_ptr<Target> idx;
    Blocks syn;
    int32_t src0 = -1, src1 = -1;
    int64_t bytes = 0;
    int pin = 1;
    bool ready = false;
    std::list<Key>::iterator lru;
};

// Byte-bounded LRU of indexes and pair blocks.
struct Cache {
    std::mutex mu;
    std::condition_variable cv;
    std::unordered_map<Key, Entry, KeyHash> map;
    std::list<Key> lru;
    int64_t bytes = 0, limit = 0;
    std::atomic<int64_t> n_over{0};
};

struct Carry {
    int32_t rep, s;
    int64_t p0, p1;
};

struct Grouping {
    const CalOpt& opt;
    const std::string& chrom;
    const std::vector<Sample>& smp;
    std::vector<Junc>& jn;
    Spool& sp;
    Cache& cache;
    const bool ins;
    std::vector<Anchor> tree;
    int root_k = -1;
    std::mutex done_mu;
    std::condition_variable done_cv;
    std::vector<uint8_t> done;
    std::mutex dr_mu;
    std::vector<std::unique_ptr<Ival[]>> dr_chunk;
    size_t dr_cap = 0, dr_used = 0;
    std::vector<const Ival*> dr;
    std::mutex carry_mu;
    std::vector<Carry> carry;
    std::atomic<int64_t> n_rep{0}, n_aligned{0}, bp_scanned{0}, n_paircap{0}, bp_testcap{0};
    Grouping(const CalOpt& o, const std::string& c, const std::vector<Sample>& s, std::vector<Junc>& j, Spool& p, Cache& h, bool i)
        : opt(o), chrom(c), smp(s), jn(j), sp(p), cache(h), ins(i) {}
};

struct Task {
    int32_t j = -1, rid = -1;
    std::string seq, rseq;
    std::shared_ptr<Target> own;
    Entry* own_e = nullptr;
};

// Implicit interval tree of cgranges.
static int index_anchors(std::vector<Anchor>& a) {
    std::sort(a.begin(), a.end(), [](const Anchor& x, const Anchor& y) { return x.st != y.st ? x.st < y.st : x.id < y.id; });
    const int64_t n = static_cast<int64_t>(a.size());
    if (n == 0) return -1;
    int64_t last_i = 0, last = 0;
    for (int64_t i = 0; i < n; i += 2) last_i = i, last = a[i].max = a[i].en;
    int k = 1;
    for (; int64_t(1) << k <= n; ++k) {
        const int64_t x = int64_t(1) << (k - 1), i0 = (x << 1) - 1, step = x << 2;
        for (int64_t i = i0; i < n; i += step) a[i].max = std::max({a[i].en, a[i - x].max, i + x < n ? a[i + x].max : last});
        last_i = last_i >> k & 1 ? last_i - x : last_i + x;
        if (last_i < n && a[last_i].max > last) last = a[last_i].max;
    }
    return k - 1;
}

static void find_anchors(const std::vector<Anchor>& a, int root_k, int64_t st, int64_t en, std::vector<int32_t>& out) {
    struct Node {
        int64_t x;
        int k, w;
    } stack[64];
    const int64_t n = static_cast<int64_t>(a.size());
    int t = 0;
    if (root_k >= 0) stack[t++] = {(int64_t(1) << root_k) - 1, root_k, 0};
    while (t > 0) {
        const Node z = stack[--t];
        if (z.k <= 3) {
            const int64_t i0 = z.x >> z.k << z.k, i1 = std::min(n, i0 + (int64_t(1) << (z.k + 1)) - 1);
            for (int64_t i = i0; i < i1 && a[i].st < en; ++i)
                if (st < a[i].en) out.push_back(a[i].id);
        } else if (z.w == 0) {
            const int64_t y = z.x - (int64_t(1) << (z.k - 1));
            stack[t++] = {z.x, z.k, 1};
            if (y >= n || a[y].max > st) stack[t++] = {y, z.k - 1, 0};
        } else if (z.x < n && a[z.x].st < en) {
            if (st < a[z.x].en) out.push_back(a[z.x].id);
            stack[t++] = {z.x + (int64_t(1) << (z.k - 1)), z.k - 1, 0};
        }
    }
}

// Intersection of a and b; with out null, only whether there is one.
static bool intersect(const Ival* a, size_t na, const Ival* b, size_t nb, std::vector<Ival>* out) {
    if (na > nb) std::swap(a, b), std::swap(na, nb);
    bool hit = false;
    const Ival* lo = b;
    for (size_t i = 0; i < na; ++i) {
        lo = std::partition_point(lo, b + nb, [&](const Ival& y) { return y.p1 <= a[i].p0; });
        for (const Ival* y = lo; y < b + nb && y->p0 < a[i].p1; ++y) {
            if (!out) return true;
            out->push_back({std::max(a[i].p0, y->p0), std::min(a[i].p1, y->p1)});
            hit = true;
        }
    }
    return hit;
}

static void subtract(std::vector<Ival>& a, const std::vector<Ival>& b) {
    std::vector<Ival> out;
    size_t k = 0;
    for (const Ival& x : a) {
        int64_t p = x.p0;
        while (k < b.size() && b[k].p1 <= p) ++k;
        for (; k < b.size() && b[k].p0 < x.p1; ++k) {
            if (b[k].p0 > p) out.push_back({p, b[k].p0});
            p = std::max(p, b[k].p1);
            if (b[k].p1 >= x.p1) break;
        }
        if (p < x.p1) out.push_back({p, x.p1});
    }
    a.swap(out);
}

static void solve_affine(int64_t a, int64_t b, int64_t v, int d, int64_t lo, int64_t hi, int64_t& s, int64_t& e) {
    if (d > 0) s = a + lo - v, e = a + hi - v;
    else if (d < 0) s = a + v - hi + 1, e = a + v - lo + 1;
    else s = lo <= v && v < hi ? a : b, e = b;
    s = std::max(s, a), e = std::min(e, b);
}

// Positions of x where one block aligns the column of the representative to that of the junction.
static void propose(const std::vector<Ival>& x, const std::vector<LiftSeg>& lr, int64_t q0r, const std::vector<LiftSeg>& lj, int64_t q0j,
                    const Blocks& bk, bool rep_t, std::vector<Ival>& out) {
    out.clear();
    if (bk.b.empty()) return;
    std::vector<Quad> blk;
    for (const Block& b : bk.b) blk.push_back(rep_t ? Quad{b.a0, b.a1, b.b0, b.b1} : Quad{b.b0, b.b1, b.a0, b.a1});
    std::sort(blk.begin(), blk.end(), [](const Quad& a, const Quad& b) { return a.a0 < b.a0; });
    std::vector<int64_t> top(blk.size());
    for (size_t i = 0; i < blk.size(); ++i) top[i] = i ? std::max(top[i - 1], blk[i].a1) : blk[i].a1;
    auto first = [](const std::vector<LiftSeg>& l, size_t from, int64_t p) {
        return static_cast<size_t>(std::partition_point(l.begin() + from, l.end(), [&](const LiftSeg& s) { return s.p1 <= p; }) - l.begin());
    };
    size_t ia = 0, ib = 0;
    for (const Ival& v : x) {
        ia = first(lr, ia, v.p0), ib = first(lj, ib, v.p0);
        for (int64_t p = v.p0; p < v.p1;) {
            while (ia < lr.size() && lr[ia].p1 <= p) ++ia;
            while (ib < lj.size() && lj[ib].p1 <= p) ++ib;
            if (ia == lr.size() || ib == lj.size()) break;
            const LiftSeg &A = lr[ia], &B = lj[ib];
            if (std::max(A.p0, B.p0) > p) {
                p = std::max(A.p0, B.p0);
                continue;
            }
            const int64_t q = std::min({v.p1, A.p1, B.p1});
            const int64_t t = A.u0 + A.dir * (p - A.p0) - q0r, u = B.u0 + B.dir * (p - B.p0) - q0j;
            const Ival ti = lift_image(A, p, q);
            const int64_t tlo = ti.p0 - q0r, thi = ti.p1 - 1 - q0r;
            size_t i = std::partition_point(blk.begin(), blk.end(), [&](const Quad& b) { return b.a0 <= thi; }) - blk.begin();
            for (; i > 0 && top[i - 1] > tlo; --i) {
                const Quad& b = blk[i - 1];
                int64_t s1, e1, s2, e2;
                solve_affine(p, q, t, A.dir, b.a0, b.a1, s1, e1);
                solve_affine(p, q, u, B.dir, b.b0, b.b1, s2, e2);
                if (std::max(s1, s2) < std::min(e1, e2)) out.push_back({std::max(s1, s2), std::min(e1, e2)});
            }
            p = q;
        }
    }
    merge_ivals(out);
}

static void map_into(const std::vector<LiftSeg>& l, const std::vector<Ival>& a, const std::vector<Ival>& b, std::vector<Ival>& out) {
    out.clear();
    for (const LiftSeg& g : l) {
        auto i = std::partition_point(a.begin(), a.end(), [&](const Ival& v) { return v.p1 <= g.p0; });
        for (; i != a.end() && i->p0 < g.p1; ++i) {
            const int64_t p = std::max(i->p0, g.p0), q = std::min(i->p1, g.p1), v = g.u0 + g.dir * (p - g.p0);
            const Ival im = lift_image(g, p, q);
            for (auto k = std::partition_point(b.begin(), b.end(), [&](const Ival& w) { return w.p1 <= im.p0; }); k != b.end() && k->p0 < im.p1; ++k) {
                int64_t s, e;
                solve_affine(p, q, v, g.dir, k->p0, k->p1, s, e);
                if (s < e) out.push_back({s, e});
            }
        }
    }
    merge_ivals(out);
}

static void read_spool(Grouping& g, int kind, int32_t i, uint64_t off, void* p, uint64_t len) {
    const Junc& J = g.jn[i];
    if (spool_read(g.sp, kind, J.s, off, p, len) != len) {
        error_stream() << "the work file of " << g.chrom << " ends inside the record of the junction [" << J.q0 << ',' << J.q1 << ") of " << g.smp[J.s].name << '\n';
        std::exit(1);
    }
}

static void load_seq(Grouping& g, int32_t i, std::string& seq) {
    const Junc& J = g.jn[i];
    seq.resize(J.q1 - J.q0);
    read_spool(g, SP_JREC, i, J.jrec_off + J.lift_n * sizeof(LiftSeg), &seq[0], seq.size());
}

static void load_lift(Grouping& g, int32_t i, int64_t p0, int64_t p1, std::vector<LiftSeg>& out) {
    const Junc& J = g.jn[i];
    auto bound = [&](uint32_t lo, bool end) {
        for (uint32_t hi = J.lift_n; lo < hi;) {
            const uint32_t m = lo + (hi - lo) / 2;
            LiftSeg s;
            read_spool(g, SP_JREC, i, J.jrec_off + m * sizeof(LiftSeg), &s, sizeof(s));
            if (end ? s.p0 < p1 : s.p1 <= p0) lo = m + 1;
            else hi = m;
        }
        return lo;
    };
    const uint32_t a = bound(0, false), b = bound(a, true);
    out.resize(b - a);
    read_spool(g, SP_JREC, i, J.jrec_off + a * sizeof(LiftSeg), out.data(), out.size() * sizeof(LiftSeg));
}

static int compare_seq(Grouping& g, int32_t a, int32_t b) {
    if (a == b) return 0;
    const Junc &A = g.jn[a], &B = g.jn[b];
    const uint64_t len = A.q1 - A.q0, oa = A.jrec_off + A.lift_n * sizeof(LiftSeg), ob = B.jrec_off + B.lift_n * sizeof(LiftSeg);
    std::string x, y;
    for (uint64_t k = 0; k < len; k += CMP_CHUNK) {
        const uint64_t m = std::min(CMP_CHUNK, len - k);
        x.resize(m), y.resize(m);
        read_spool(g, SP_JREC, a, oa + k, &x[0], m);
        read_spool(g, SP_JREC, b, ob + k, &y[0], m);
        if (int c = std::memcmp(x.data(), y.data(), m)) return c;
    }
    return 0;
}

// build: the caller creates the entry and must call ready_entry.
static Entry* pin_entry(Cache& c, const Key& k, bool& build) {
    std::unique_lock<std::mutex> lock(c.mu);
    for (;;) {
        auto it = c.map.find(k);
        if (it == c.map.end()) {
            Entry& e = c.map[k];
            e.key = k;
            build = true;
            return &e;
        }
        Entry& e = it->second;
        if (!e.ready) {
            c.cv.wait(lock);
            continue;
        }
        if (e.pin++ == 0) c.lru.erase(e.lru), c.bytes -= e.bytes;
        build = false;
        return &e;
    }
}

static void ready_entry(Cache& c, Entry* e, int64_t bytes) {
    {
        std::lock_guard<std::mutex> lock(c.mu);
        e->ready = true, e->bytes = bytes;
    }
    c.cv.notify_all();
}

static void unpin_entry(Cache& c, Entry* e) {
    std::lock_guard<std::mutex> lock(c.mu);
    if (--e->pin > 0) return;
    if (e->bytes > c.limit) {
        const Key k = e->key;
        c.map.erase(k);
        return;
    }
    c.lru.push_front(e->key), e->lru = c.lru.begin(), c.bytes += e->bytes;
    while (c.bytes > c.limit) {
        auto it = c.map.find(c.lru.back());
        c.bytes -= it->second.bytes;
        c.lru.pop_back();
        c.map.erase(it);
    }
}

static std::shared_ptr<Target> pin_index(Grouping& g, int32_t i, std::string& seq, Entry*& e) {
    const Junc& J = g.jn[i];
    bool build;
    e = pin_entry(g.cache, {J.hash, static_cast<uint64_t>(J.q1 - J.q0), 0, 0}, build);
    if (!build && compare_seq(g, i, e->src0) == 0) return e->idx;
    if (seq.empty()) load_seq(g, i, seq);
    std::shared_ptr<Target> t = index_seq(g.opt, seq);
    if (!build) {
        unpin_entry(g.cache, e), e = nullptr;
        return t;
    }
    e->idx = t, e->src0 = i;
    const int64_t bytes = index_bytes(*t);
    if (bytes > g.cache.limit) ++g.cache.n_over;
    ready_entry(g.cache, e, bytes);
    return t;
}

static void find_flanks(const std::vector<Ival>& x, const std::vector<LiftSeg>& l, int64_t q0, int64_t len, int64_t flank, std::vector<Ival>& out) {
    out.clear();
    size_t i = 0;
    for (const Ival& v : x) {
        while (i < l.size() && l[i].p1 <= v.p0) ++i;
        for (size_t k = i; k < l.size() && l[k].p0 < v.p1; ++k) {
            const Ival im = lift_image(l[k], std::max(v.p0, l[k].p0), std::min(v.p1, l[k].p1));
            out.push_back({std::max<int64_t>(0, im.p0 - q0 - flank), std::min(len, im.p1 - q0 + flank)});
        }
    }
    merge_ivals(out);
}

// SYNAL blocks of r and tk.j, the shorter mapped on the longer; true if r is the target.
static bool align_pair(Grouping& g, Task& tk, int32_t r, bool flanks, const std::vector<Ival>& xr, const std::vector<LiftSeg>& lr, const std::vector<Ival>& xj,
                       const std::vector<LiftSeg>& lj, Blocks& out) {
    const int32_t j = tk.j;
    const Junc &R = g.jn[r], &J = g.jn[j];
    const uint64_t len_r = R.q1 - R.q0, len_j = J.q1 - J.q0;
    Key k = {R.hash, len_r, J.hash, len_j};
    if (k.h1 < k.h0 || (k.h1 == k.h0 && k.l1 < k.l0)) std::swap(k.h0, k.h1), std::swap(k.l0, k.l1);
    bool build = true, rep_t = false;
    Entry* e = flanks ? nullptr : pin_entry(g.cache, k, build);
    if (!build) {
        const Junc& T = g.jn[e->src0];
        rep_t = T.hash == R.hash && T.q1 - T.q0 == R.q1 - R.q0;
        if (compare_seq(g, rep_t ? r : j, e->src0) != 0 || compare_seq(g, rep_t ? j : r, e->src1) != 0) unpin_entry(g.cache, e), e = nullptr;
    }
    Blocks syn;
    if (build || !e) {
        if (tk.rid != r) tk.rseq.clear(), tk.rid = r;
        rep_t = len_r > len_j || (len_r == len_j && compare_seq(g, r, j) <= 0);
        std::shared_ptr<Target> t;
        Entry* te = nullptr;
        if (rep_t) t = pin_index(g, r, tk.rseq, te);
        else if (tk.own) t = tk.own;
        else t = tk.own = pin_index(g, j, tk.seq, tk.own_e);
        std::string& q = rep_t ? tk.seq : tk.rseq;
        if (q.empty()) load_seq(g, rep_t ? j : r, q);
        std::vector<Ival> part(1, {0, static_cast<int64_t>(q.size())});
        if (flanks) find_flanks(rep_t ? xj : xr, rep_t ? lj : lr, rep_t ? J.q0 : R.q0, q.size(), g.opt.win_flank, part);
        std::vector<Hit> hits;
        std::vector<uint32_t> cg, cg_off;
        Blocks bl;
        int32_t rec = 0;
        for (const Ival& w : part) {
            const std::string piece = flanks ? q.substr(w.p0, w.p1 - w.p0) : std::string();
            map_seq(g.opt, *t, flanks ? piece : q, hits, cg, cg_off);
            for (size_t i = 0; i < hits.size(); ++i) {
                Hit h = hits[i];
                h.b0 += w.p0, h.b1 += w.p0, h.rec = rec++;
                split_alignment(h, cg.data() + cg_off[i], cg_off[i + 1] - cg_off[i], g.opt.min_iden, bl);
            }
            g.bp_scanned += w.p1 - w.p0;
        }
        if (te) unpin_entry(g.cache, te);
        ++g.n_aligned;
        for (int i : find_synal(bl.b)) {
            Block& b = syn.b.emplace_back(bl.b[i]);
            b.op0 = static_cast<uint32_t>(syn.ops.size());
            syn.ops.insert(syn.ops.end(), bl.ops.begin() + bl.b[i].op0, bl.ops.begin() + bl.b[i].op1);
            b.op1 = static_cast<uint32_t>(syn.ops.size());
        }
        if (e) {
            std::swap(e->syn, syn), e->src0 = rep_t ? r : j, e->src1 = rep_t ? j : r;
            ready_entry(g.cache, e, static_cast<int64_t>(sizeof(Entry) + 64 + e->syn.b.size() * sizeof(Block) + e->syn.ops.size() * sizeof(uint32_t)));
        }
    }
    if (e) {
        out = e->syn;
        unpin_entry(g.cache, e);
    } else {
        out = std::move(syn);
    }
    return rep_t;
}

static void save_rep(Grouping& g, int32_t j, const std::vector<Ival>& un) {
    {
        std::lock_guard<std::mutex> lock(g.dr_mu);
        if (g.dr_chunk.empty() || g.dr_used + un.size() > g.dr_cap) {
            g.dr_cap = std::max(DR_CHUNK, un.size()), g.dr_used = 0;
            g.dr_chunk.emplace_back(new Ival[g.dr_cap]);
        }
        Ival* p = g.dr_chunk.back().get() + g.dr_used;
        std::copy(un.begin(), un.end(), p);
        g.dr[j] = p, g.dr_used += un.size();
    }
    g.jn[j].dr_n = static_cast<uint32_t>(un.size());
    ++g.n_rep;
}

// Junction j: align it with at most --max_pairs candidates in order and write its labels.
static void resolve_junction(Grouping& g, int32_t j) {
    const Junc& J = g.jn[j];
    std::vector<int32_t> pred;
    find_anchors(g.tree, g.root_k, J.x - ANCHOR_PAD, J.y + ANCHOR_PAD + 1, pred);
    pred.erase(std::remove_if(pred.begin(), pred.end(), [&](int32_t i) { return g.jn[i].s >= J.s; }), pred.end());
    auto dist = [&](int32_t i) {
        const Junc& R = g.jn[i];
        return g.ins ? std::abs(R.x - J.x) + std::abs(R.y - J.y) + std::abs((R.q1 - R.q0) - (J.q1 - J.q0)) : int64_t(0);
    };
    std::sort(pred.begin(), pred.end(), [&](int32_t a, int32_t b) { return std::make_pair(dist(a), a) < std::make_pair(dist(b), b); });
    const auto by_p0 = [](const Ival& a, const Ival& b) { return a.p0 < b.p0; };
    // ------ lev[k]: bases that failed k tests ------
    std::vector<Ival> bases(g.ins ? J.ins_n : J.dom_n), x, xr, prop, car, un, tmp;
    read_spool(g, g.ins ? SP_INS : SP_DOM, j, g.ins ? J.ins_off : J.dom_off, bases.data(), bases.size() * sizeof(Ival));
    std::vector<std::vector<Ival>> lev(1, bases), xs;
    auto left = [&] {
        for (const auto& v : lev)
            if (!v.empty()) return true;
        return false;
    };
    std::vector<GrpRun> run;
    auto label = [&](const std::vector<Ival>& v, int32_t rep) {
        for (const Ival& i : v) {
            GrpRun& t = run.emplace_back();  // zeroed padding
            t.p0 = i.p0, t.p1 = i.p1, t.rep = rep;
        }
    };
    Task tk;
    tk.j = j;
    std::vector<LiftSeg> lj, lr, ab, ba;
    if (g.ins) lj.push_back({0, J.q1 - J.q0, J.q0, 1});
    Blocks blk;
    std::vector<Carry> carry;
    int n_al = 0;
    for (int32_t r : pred) {
        if (!left()) break;
        if (g.opt.max_pairs > 0 && n_al == g.opt.max_pairs) {
            ++g.n_paircap;
            break;
        }
        const Junc& R = g.jn[r];
        const Ival dom_r = {R.d0, R.d1};
        if (!g.ins && !intersect(&dom_r, 1, bases.data(), bases.size(), nullptr)) continue;
        {
            std::unique_lock<std::mutex> lock(g.done_mu);
            g.done_cv.wait(lock, [&] { return g.done[r] != 0; });
        }
        if (R.dr_n == 0 || (!g.ins && !intersect(g.dr[r], R.dr_n, bases.data(), bases.size(), nullptr))) continue;
        x.clear(), xs.assign(lev.size(), {});
        for (size_t k = 0; k < lev.size(); ++k) {
            if (g.ins) xs[k] = lev[k];
            else intersect(lev[k].data(), lev[k].size(), g.dr[r], R.dr_n, &xs[k]);
            x.insert(x.end(), xs[k].begin(), xs[k].end());
        }
        if (x.empty()) continue;
        std::sort(x.begin(), x.end(), by_p0);
        const bool flanks = n_al++ > 0 && g.opt.win_flank > 0;
        if (g.ins) {
            xr.assign(g.dr[r], g.dr[r] + R.dr_n);
            lr.assign(1, {0, R.q1 - R.q0, R.q0, 1});
            const bool rep_t = align_pair(g, tk, r, flanks, xr, lr, x, lj, blk);
            ab.clear(), ba.clear();
            for (const Block& b : blk.b) map_block(b, blk.ops, ab, ba);
            map_into(rep_t ? ba : ab, x, xr, prop);
            map_into(rep_t ? ab : ba, xr, prop, car);
            for (const Ival& v : car) carry.push_back({r, J.s, v.p0, v.p1});
        } else {
            if (lj.empty()) lj.resize(J.lift_n), read_spool(g, SP_JREC, j, J.jrec_off, lj.data(), J.lift_n * sizeof(LiftSeg));
            load_lift(g, r, x.front().p0, x.back().p1, lr);
            const bool rep_t = align_pair(g, tk, r, flanks, x, lr, x, lj, blk);
            propose(x, lr, R.q0, lj, J.q0, blk, rep_t, prop);
            label(prop, r);
        }
        for (size_t k = lev.size(); k-- > 0;) {
            if (xs[k].empty()) continue;
            subtract(lev[k], xs[k]);
            subtract(xs[k], prop);
            const bool spent = static_cast<int>(k) + 1 == g.opt.max_tests;
            if (!spent && k + 1 == lev.size()) lev.emplace_back();
            std::vector<Ival>& up = spent ? un : lev[k + 1];
            tmp.clear();
            std::merge(up.begin(), up.end(), xs[k].begin(), xs[k].end(), std::back_inserter(tmp), by_p0);
            up.swap(tmp);
        }
    }
    if (tk.own_e) unpin_entry(g.cache, tk.own_e);
    for (const Ival& v : un) g.bp_testcap += v.p1 - v.p0;
    for (const auto& v : lev) un.insert(un.end(), v.begin(), v.end());
    merge_ivals(un);
    if (!un.empty()) save_rep(g, j, un);
    if (g.ins) {
        std::lock_guard<std::mutex> lock(g.carry_mu);
        g.carry.insert(g.carry.end(), carry.begin(), carry.end());
    } else {
        label(un, j);
        merge_runs(run);
        spool_put(g.sp, SP_GRP, J.s, run.data(), run.size() * sizeof(GrpRun));
    }
    {
        std::lock_guard<std::mutex> lock(g.done_mu);
        g.done[j] = 1;
    }
    g.done_cv.notify_all();
}

// A row per representative of inserted bases: Syntenic_Pairs = sum C(m,2) + C(N-m,2), m carriers.
static std::vector<InsRow> count_carriers(Grouping& g, const std::vector<int32_t>& sub, int64_t nc) {
    std::sort(g.carry.begin(), g.carry.end(), [](const Carry& a, const Carry& b) { return a.rep != b.rep ? a.rep < b.rep : a.s != b.s ? a.s < b.s : a.p0 < b.p0; });
    std::vector<InsRow> row;
    std::vector<std::pair<int64_t, int>> ev;
    size_t k = 0;
    for (int32_t r : sub) {
        const Junc& R = g.jn[r];
        if (R.dr_n == 0) continue;
        const Ival* d = g.dr[r];
        const int64_t x = R.x < R.y || R.x == 0 ? R.x : R.x - 1;
        InsRow w = {x, std::max(R.y, x + 1), R.s, R.q0 + d[0].p0, R.q0 + d[R.dr_n - 1].p1, 0, 1, 0, 0};
        for (uint32_t i = 0; i < R.dr_n; ++i) w.len += d[i].p1 - d[i].p0;
        ev.clear();
        while (k < g.carry.size() && g.carry[k].rep == r) {
            const int32_t s = g.carry[k].s;
            int64_t a = g.carry[k].p0, b = g.carry[k].p1;
            for (++k; k < g.carry.size() && g.carry[k].rep == r && g.carry[k].s == s; ++k) {
                if (g.carry[k].p0 > b) ev.push_back({a, 1}), ev.push_back({b, -1}), a = g.carry[k].p0;
                b = std::max(b, g.carry[k].p1);
            }
            ev.push_back({a, 1}), ev.push_back({b, -1});
            ++w.carriers;
        }
        std::sort(ev.begin(), ev.end());
        w.pairs = w.len * c2(nc), w.syn = w.len * c2(nc - 1);
        int64_t m = 1;
        for (size_t i = 0; i < ev.size(); m += ev[i++].second)
            if (i > 0) w.syn += (ev[i].first - ev[i - 1].first) * (c2(m) + c2(nc - m) - c2(nc - 1));
        row.push_back(w);
    }
    std::stable_sort(row.begin(), row.end(), [](const InsRow& a, const InsRow& b) { return a.x != b.x ? a.x < b.x : a.y < b.y; });
    return row;
}

std::vector<InsRow> group_junctions(const CalOpt& opt, const Ref& ref, int tid, const std::vector<Sample>& smp, const std::vector<Query>& qry, std::vector<Junc>& jn, Spool& sp, SeqStat& st) {
    const std::string& name = ref.seq[tid].name;
    const size_t n = jn.size();
    int64_t nc = 1;
    for (const Query& q : qry) nc += q.present;
    Cache cache;
    cache.limit = opt.batch;
    std::vector<InsRow> row;
    for (int ins = 0; ins <= opt.ins; ++ins) {
        Grouping g(opt, name, smp, jn, sp, cache, ins);
        std::vector<int32_t> sub;
        for (size_t i = 0; i < n; ++i) {
            jn[i].dr_n = 0;
            if (!(ins ? jn[i].ins_n : jn[i].dom_n)) continue;
            sub.push_back(static_cast<int32_t>(i));
            g.tree.push_back({jn[i].x - ANCHOR_PAD, jn[i].y + ANCHOR_PAD + 1, 0, static_cast<int32_t>(i)});
        }
        g.root_k = index_anchors(g.tree);
        g.done.assign(n, 0), g.dr.assign(n, nullptr);
        {
            ThreadPool pool(opt.threads);
            pool.parallel_for(sub.size(), [&](size_t k) { resolve_junction(g, sub[k]); });
        }
        if (ins) row = count_carriers(g, sub, nc);
        if (!ins) st.n_junc = static_cast<int64_t>(sub.size());
        st.n_aligned += g.n_aligned;
        log_stream() << (ins ? "  - Insertions: " : "  - Active junctions: ") << format_count(sub.size()) << " (" << format_count(g.n_rep) << " representative"
                     << (g.n_rep == 1 ? "" : "s") << "); pairs aligned: " << format_count(g.n_aligned) << " (" << format_count(g.bp_scanned) << " bp)\n";
        debug_stream() << name << (ins ? " insertions" : "") << ": " << g.n_paircap << " junctions stopped by --max_pairs, " << g.bp_testcap << " bp left after --max_tests\n";
    }
    if (cache.n_over > 0)
        warning_stream() << name << ": index builds over the -K cache limit of " << format_bases(cache.limit) << " bytes: " << format_count(cache.n_over)
                         << "; each is rebuilt by every task using it\n";
    return row;
}

void merge_runs(std::vector<GrpRun>& run) {
    std::sort(run.begin(), run.end(), [](const GrpRun& a, const GrpRun& b) { return a.p0 < b.p0; });
    size_t m = 0;
    for (size_t i = 0; i < run.size(); ++i) {
        if (m > 0 && run[m - 1].p1 == run[i].p0 && run[m - 1].rep == run[i].rep) run[m - 1].p1 = run[i].p1;
        else run[m++] = run[i];
    }
    run.resize(m);
}
