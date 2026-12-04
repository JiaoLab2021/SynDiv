#include <algorithm>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

#include "liftover.hpp"
#include "minimap.h"

enum { LS_OUT, LS_DEL, LS_REAL, LS_SYN };

struct LiftEv {
    int64_t pos;
    int32_t r, st;
};

struct LiftCur {
    uint32_t i;
    int64_t p, k;
};

static void emit_lift(const Block& b, const std::vector<uint32_t>& ops, LiftCur& c, int64_t x, int64_t y, std::vector<LiftSeg>& out) {
    while (c.p < y) {
        int op = ops[c.i] & 0xf;
        int64_t len = ops[c.i] >> 4;
        if (op == MM_CIGAR_INS) {
            c.k += len, ++c.i;
            continue;
        }
        int64_t s = std::max(x, c.p), e = std::min(y, c.p + len);
        if (s < e) {
            int64_t q = op == MM_CIGAR_DEL ? c.k - 1 : c.k + s - c.p;
            int64_t u = b.rev ? b.b1 - 1 - q : b.b0 + q;
            int8_t dir = op == MM_CIGAR_DEL ? 0 : b.rev ? -1 : 1;
            LiftSeg* t = out.empty() ? nullptr : &out.back();
            if (t && t->p1 == s && t->dir == dir && t->u0 + dir * (t->p1 - t->p0) == u) t->p1 = e;
            else out.push_back({s, e, u, dir});
        }
        if (c.p + len > y) break;
        if (op != MM_CIGAR_DEL) c.k += len;
        c.p += len, ++c.i;
    }
}

std::vector<LiftSeg> build_lift(const Blocks& bl, const std::vector<int>& synal, const std::vector<std::pair<int64_t, int64_t>>& syn) {
    // ------ Rank the non-SYNAL blocks ------
    std::vector<uint8_t> is_synal(bl.b.size(), 0);
    for (int i : synal) is_synal[i] = 1;
    std::vector<int> id;
    for (int i = 0; i < static_cast<int>(bl.b.size()); ++i)
        if (!is_synal[i]) id.push_back(i);
    std::sort(id.begin(), id.end(), [&](int x, int y) {
        const Block &a = bl.b[x], &b = bl.b[y];
        int64_t wa = (a.a1 - a.a0 + a.b1 - a.b0) * static_cast<int64_t>(a.iden), wb = (b.a1 - b.a0 + b.b1 - b.b0) * static_cast<int64_t>(b.iden);
        return wa != wb ? wa > wb : a.rec != b.rec ? a.rec < b.rec : a.part < b.part;
    });
    // ------ Events ------
    int n = static_cast<int>(id.size());
    std::vector<LiftEv> ev;
    for (int r = 0; r < n; ++r) {
        const Block& b = bl.b[id[r]];
        int64_t p = b.a0, d0 = -1;
        ev.push_back({b.a0, r, LS_REAL});
        for (uint32_t j = b.op0; j < b.op1; ++j) {
            int op = bl.ops[j] & 0xf;
            if (op == MM_CIGAR_INS) continue;
            if (op == MM_CIGAR_DEL && d0 < 0) d0 = p;
            else if (op != MM_CIGAR_DEL && d0 >= 0) ev.push_back({d0, r, LS_DEL}), ev.push_back({p, r, LS_REAL}), d0 = -1;
            p += bl.ops[j] >> 4;
        }
        ev.push_back({b.a1, r, LS_OUT});
    }
    for (size_t i = 0; i < syn.size(); ++i)
        if (syn[i].first < syn[i].second) ev.push_back({syn[i].first, n + static_cast<int>(i), LS_SYN}), ev.push_back({syn[i].second, n + static_cast<int>(i), LS_OUT});
    std::sort(ev.begin(), ev.end(), [](const LiftEv& x, const LiftEv& y) { return x.pos < y.pos; });
    // ------ Sweep: the highest (state, -rank) wins ------
    std::vector<int32_t> st(n + syn.size(), LS_OUT);
    std::vector<LiftCur> cur(n);
    for (int r = 0; r < n; ++r) cur[r] = {bl.b[id[r]].op0, bl.b[id[r]].a0, 0};
    std::priority_queue<std::pair<int32_t, int32_t>> heap;
    std::vector<LiftSeg> out;
    for (size_t e = 0; e < ev.size();) {
        int64_t x = ev[e].pos;
        for (; e < ev.size() && ev[e].pos == x; ++e) {
            st[ev[e].r] = ev[e].st;
            if (ev[e].st != LS_OUT) heap.push({ev[e].st, -ev[e].r});
        }
        while (!heap.empty() && st[-heap.top().second] != heap.top().first) heap.pop();
        if (heap.empty() || heap.top().first == LS_SYN) continue;
        int r = -heap.top().second;
        emit_lift(bl.b[id[r]], bl.ops, cur[r], x, ev[e].pos, out);
    }
    return out;
}

void map_block(const Block& b, const std::vector<uint32_t>& ops, std::vector<LiftSeg>& ab, std::vector<LiftSeg>& ba) {
    const int8_t d = b.rev ? -1 : 1;
    int64_t p = b.a0, q = b.rev ? b.b1 - 1 : b.b0;
    for (uint32_t i = b.op0; i < b.op1; ++i) {
        const int op = ops[i] & 0xf;
        const int64_t n = ops[i] >> 4, lo = b.rev ? q - n + 1 : q;
        if (op != MM_CIGAR_INS) ab.push_back({p, p + n, op == MM_CIGAR_DEL ? q - d : q, static_cast<int8_t>(op == MM_CIGAR_DEL ? 0 : d)});
        if (op != MM_CIGAR_DEL) ba.push_back({lo, lo + n, op == MM_CIGAR_INS ? p - 1 : b.rev ? p + n - 1 : p, static_cast<int8_t>(op == MM_CIGAR_INS ? 0 : d)});
        if (op != MM_CIGAR_INS) p += n;
        if (op != MM_CIGAR_DEL) q += d * n;
    }
}

void merge_ivals(std::vector<Ival>& a) {
    std::sort(a.begin(), a.end(), [](const Ival& x, const Ival& y) { return x.p0 < y.p0; });
    size_t m = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        if (m > 0 && a[i].p0 <= a[m - 1].p1) a[m - 1].p1 = std::max(a[m - 1].p1, a[i].p1);
        else a[m++] = a[i];
    }
    a.resize(m);
}
