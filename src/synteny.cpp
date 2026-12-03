#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <tuple>
#include <utility>
#include <vector>

#include "minimap.h"
#include "synteny.hpp"

static const int64_t MAX_GAP = 1215752192;  // SyRI's 10^11 truncated to int32
static const int64_t INV_GAP = 1000000000;

struct Aln {
    int64_t as, ae, bs, be, len;
    int32_t k, in;
};

struct Inv {
    int t, par;
};

struct Wait {
    int64_t tot;
    int j, x;
};

static int32_t iden100(int64_t eq, int64_t n) {
    int e;
    double x = static_cast<double>(eq) / static_cast<double>(n) * 100.0;
    uint64_t m = static_cast<uint64_t>(std::ldexp(std::frexp(x, &e), 53)) * 100;
    int sh = 53 - e;
    if (sh > 60) return 0;
    uint64_t q = m >> sh, r = m - (q << sh), h = 1ULL << (sh - 1);
    return static_cast<int32_t>(q + (r > h || (r == h && (q & 1))));
}

void split_alignment(const Hit& h, const uint32_t* cg, uint32_t n_cg, double min_iden, Blocks& out) {
    int64_t r = h.a0, t = 0, r0 = 0, t0 = 0, r1 = 0, t1 = 0, eq = 0, n = 0, gap = 0;
    uint32_t s = 0, e = 0;
    int32_t part = 0;
    bool open = false;
    auto close = [&] {
        int64_t b0 = h.rev ? h.b1 - t1 : h.b0 + t0, b1 = h.rev ? h.b1 - t0 : h.b0 + t1;
        int32_t k = iden100(eq, n);
        if (k > std::lround(min_iden * 10000) && r1 - r0 > 100 && b1 - b0 > 100) {
            uint32_t o = static_cast<uint32_t>(out.ops.size());
            out.ops.insert(out.ops.end(), cg + s, cg + e);
            out.b.push_back({r0, r1, b0, b1, h.rec, part, k, o, static_cast<uint32_t>(out.ops.size()), h.rev});
        }
        ++part, open = false;
    };
    for (uint32_t i = 0; i < n_cg;) {
        uint32_t op = cg[i] & 0xf;
        int64_t len = cg[i] >> 4;
        if (op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) {
            if (!open) open = true, s = i, r0 = r, t0 = t, eq = n = gap = 0;
            n += gap + len, gap = 0;
            if (op == MM_CIGAR_EQ_MATCH) eq += len;
            r += len, t += len, e = ++i, r1 = r, t1 = t;
        } else {
            int64_t ni = 0, nd = 0;
            for (; i < n_cg && (cg[i] & 0xf) != MM_CIGAR_EQ_MATCH && (cg[i] & 0xf) != MM_CIGAR_X_MISMATCH; ++i)
                ((cg[i] & 0xf) == MM_CIGAR_INS ? ni : nd) += cg[i] >> 4;
            if (ni > 100 || nd > 100) {
                if (open) close();
            } else gap = ni + nd;
            r += nd, t += ni;
        }
    }
    if (open) close();
}

bool orient_blocks(Blocks& bl, int64_t qlen, double& rv) {
    std::vector<std::pair<int64_t, int64_t>> iv[2];
    int64_t cov[2] = {0, 0};
    for (const Block& b : bl.b) iv[b.rev].push_back({b.a0, b.a1});
    for (int d = 0; d < 2; ++d) {
        int64_t end = INT64_MIN;
        std::sort(iv[d].begin(), iv[d].end());
        for (auto [a0, a1] : iv[d])
            if (a1 > end) cov[d] += a1 - std::max(a0, end), end = a1;
    }
    const bool flip = cov[1] > cov[0];
    if (flip)
        for (Block& b : bl.b) {
            int64_t b0 = b.b0;
            b.b0 = qlen - b.b1, b.b1 = qlen - b0, b.rev = !b.rev;
        }
    rv = cov[0] + cov[1] > 0 ? static_cast<double>(cov[1]) / static_cast<double>(cov[0] + cov[1]) : 0.0;
    return flip;
}

static bool compat(const Aln& i, const Aln& j, int64_t gap) {
    return j.as - i.ae < gap && j.bs - i.be < gap && j.as - i.as > 50 && j.ae - i.ae > 50 && j.bs - i.bs > 50 && j.be - i.be > 50;
}

static std::vector<int> chain_syn(const std::vector<Aln>& F) {
    int A = static_cast<int>(F.size());
    std::vector<double> f(A), pm(A);
    std::vector<int> par(A, -1), path;
    for (int j = 0; j < A; ++j) {
        double best = -1.0;
        for (int i = j - 1; i >= 0 && pm[i] >= best; --i)
            if (f[i] >= best && compat(F[i], F[j], MAX_GAP)) best = f[i], par[j] = i;
        f[j] = static_cast<double>(F[j].len) * (F[j].k / 100.0) + (par[j] >= 0 ? best : 0.0);
        pm[j] = j > 0 ? std::max(pm[j - 1], f[j]) : f[j];
    }
    for (int j = static_cast<int>(std::max_element(f.begin(), f.end()) - f.begin()); j >= 0; j = par[j]) path.push_back(j);
    std::reverse(path.begin(), path.end());
    return path;
}

static std::vector<std::pair<int, int>> find_inversions(const std::vector<Aln>& R, const std::vector<Aln>& syn) {
    int V = static_cast<int>(R.size()), S = static_cast<int>(syn.size()), best = -1;
    int64_t top = INT64_MIN;
    std::vector<int64_t> sc(V), ps(S + 1, 0), key(V);
    std::vector<int> up(V), dn(V), nx(V), deg(V, 0), topo;
    std::vector<std::vector<int>> K(V);
    std::vector<char> us(V, 0), ue(V, 0);
    for (int v = 0; v < V; ++v) sc[v] = R[v].len * R[v].k, key[v] = R[v].bs;
    for (int j = 0; j < S; ++j) ps[j + 1] = ps[j] + syn[j].len * syn[j].k;
    std::sort(key.begin(), key.end());
    key.erase(std::unique(key.begin(), key.end()), key.end());
    // ------ Graph in topological order ------
    int64_t M = 0;
    for (const Aln& a : R) M = std::max(M, a.bs);
    std::vector<Aln> m(R);
    for (Aln& a : m) a.bs = M + 1 - a.bs, a.be = M + 1 - a.be;
    for (int i = 0; i < V; ++i)
        for (int j = i + 1; j < V; ++j)
            if (compat(m[i], m[j], INV_GAP) && std::none_of(K[i].begin(), K[i].end(), [&](int c) { return compat(m[c], m[j], INV_GAP); }))
                K[i].push_back(j), ++deg[j];
    std::vector<int> d(deg);
    for (int v = 0; v < V; ++v)
        if (d[v] == 0) topo.push_back(v);
    for (size_t h = 0; h < topo.size(); ++h)
        for (int t : K[topo[h]])
            if (--d[t] == 0) topo.push_back(t);
    // ------ Neighbours ------
    for (int v = 0; v < V; ++v) {
        const Aln& r = R[v];
        up[v] = static_cast<int>(std::partition_point(syn.begin(), syn.end(), [&](const Aln& s) {
            return r.as - s.as > 50 && r.ae - s.ae > 50 && r.be - s.bs > 50 && r.bs - s.be > 50; }) - syn.begin()) - 1;
        dn[v] = static_cast<int>(std::partition_point(syn.begin(), syn.end(), [&](const Aln& s) {
            return !(s.as - r.as > 50 && s.ae - r.ae > 50 && s.bs - r.be > 50 && s.be - r.bs > 50); }) - syn.begin());
        nx[v] = static_cast<int>(std::partition_point(R.begin(), R.end(), [&](const Aln& a) { return a.as + 50 <= r.ae; }) - R.begin());
    }
    auto outside = [&](int a, int b) { return dn[a] - up[a] - 1 - std::max(0, std::min(dn[a], dn[b]) - std::max(up[a], up[b]) - 1); };
    for (int i = 0; i < V; ++i) {
        if (K[i].size() != 1 || deg[K[i][0]] != 1) continue;
        int o = K[i][0];
        if (sc[i] > ps[outside(i, o)] && sc[o] > ps[outside(o, i)]) us[i] = ue[o] = 1;
    }
    // ------ Shortest paths and the best chain ------
    std::vector<int64_t> dist(V), sA(V), eA(V), sB(V), eB(V), pre(V);
    std::vector<int> pred(V), dep(V), off(V);
    std::vector<std::pair<int64_t, int>> fen(key.size() + 1, {0, 0});
    std::vector<std::deque<Wait>> pend(V);
    std::deque<Inv> c;
    for (int s = 0; s < V; ++s) {
        for (const Wait& w : pend[s])
            for (int x = w.x; x < static_cast<int>(fen.size()); x += x & -x) fen[x] = std::max(fen[x], {w.tot, -w.j});
        std::deque<Wait>().swap(pend[s]);
        off[s] = static_cast<int>(c.size());
        if (ue[s]) continue;
        int xs = static_cast<int>(std::lower_bound(key.begin(), key.end(), R[s].bs) - key.begin()) + 1;
        std::fill(dist.begin(), dist.end(), INT64_MAX);
        dist[s] = 0;
        for (int u : topo)
            if (dist[u] != INT64_MAX)
                for (int t : K[u])
                    if (dist[u] - sc[u] < dist[t]) dist[t] = dist[u] - sc[u], pred[t] = u;
        for (int t : topo) {
            if (dist[t] == INT64_MAX) continue;
            const Aln& a = R[t];
            dep[t] = 0, sA[t] = a.as, eA[t] = a.ae, sB[t] = a.be, eB[t] = a.bs, pre[t] = 0;
            if (t != s) {
                int u = pred[t];
                bool more = R[dep[u] + 1].k > R[u].k;
                int64_t eAu = eA[u], sBu = sB[u];
                if (a.as < eA[u]) {
                    if (more) eAu = a.as;
                    else sA[t] = eA[u];
                }
                if (a.bs > sB[u]) {
                    if (more) sBu = a.bs;
                    else eB[t] = sB[u];
                }
                dep[t] = dep[u] + 1;
                pre[t] = pre[u] + R[u].k * ((eAu - sA[u] + 1) + (eB[u] - sBu + 1));
            }
            if (us[t]) continue;
            int64_t rev = pre[t] + a.k * ((eA[t] - sA[t] + 1) + (eB[t] - sB[t] + 1));
            int L = std::min(up[s], up[t]), Rn = std::max(dn[s], dn[t]);
            int64_t cost = ps[Rn] - ps[L + 1], lE = L >= 0 ? syn[L].ae : 0, rE = Rn < S ? syn[Rn].as : a.ae;
            if (rE - lE <= 1000 && 2 * (rE - lE) < a.ae - R[s].as) continue;
            if (10 * rev <= 11 * cost) continue;
            std::pair<int64_t, int> b = {0, 0};
            for (int x = static_cast<int>(std::lower_bound(key.begin(), key.end(), a.be + 50) - key.begin()); x > 0; x -= x & -x)
                b = std::max(b, fen[x]);
            int j = static_cast<int>(c.size());
            int64_t tot = rev - cost + b.first;
            c.push_back({t, b.first > 0 ? -b.second : -1});
            if (tot > top) top = tot, best = j;
            if (s < nx[t] && nx[t] < V) pend[nx[t]].push_back({tot, j, xs});
        }
    }
    std::vector<std::pair<int, int>> ch;
    for (int j = best; j >= 0; j = c[j].par) {
        int s = static_cast<int>(std::upper_bound(off.begin(), off.end(), j) - off.begin()) - 1, t = c[j].t;
        ch.push_back({std::min(up[s], up[t]), std::max(dn[s], dn[t])});
    }
    return ch;
}

std::vector<int> find_synal(const std::vector<Block>& b) {
    std::vector<Aln> x(b.size()), F, R, syn;
    std::vector<int> out;
    for (size_t i = 0; i < b.size(); ++i) {
        const Block& a = b[i];
        x[i] = {a.a0 + 1, a.a1, a.rev ? a.b1 : a.b0 + 1, a.rev ? a.b0 + 1 : a.b1, (a.a1 - a.a0) + (a.b1 - a.b0), a.iden, static_cast<int32_t>(i)};
    }
    std::sort(x.begin(), x.end(), [](const Aln& p, const Aln& q) { return std::tie(p.as, p.ae, p.bs, p.be, p.in) < std::tie(q.as, q.ae, q.bs, q.be, q.in); });
    for (const Aln& a : x) (b[a.in].rev ? R : F).push_back(a);
    if (F.empty()) return out;
    for (int j : chain_syn(F)) syn.push_back(F[j]);
    std::vector<int> cut(syn.size() + 1, 0);
    if (!R.empty())
        for (auto [l, r] : find_inversions(R, syn)) ++cut[l + 1], --cut[r];
    for (int j = 0, d = 0; j < static_cast<int>(syn.size()); ++j)
        if ((d += cut[j]) == 0) out.push_back(syn[j].in);
    return out;
}
