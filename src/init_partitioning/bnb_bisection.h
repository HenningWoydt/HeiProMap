#ifndef HEIPROMAP_BNB_BISECTION_H
#define HEIPROMAP_BNB_BISECTION_H

#include <algorithm>
#include <cmath>
#include <cstring>
#include <deque>
#include <limits>
#include <memory>
#include <random>
#include <unordered_set>
#include <vector>

#include "../definitions.h"
#include "flow_network.h"

namespace HeiProMap {
    /**
     * Multi-seed branch-and-bound balanced bisection (exhaustive variant of the seed pair search).
     *
     * Finds a bisection (S, T) of a graph with w(S) <= X and w(T) <= Y that has a small cut. Disjoint seed balls are grown
     * around far-apart vertices; for every pair of balls (B_s, B_t) a breadth first search over "lock sets" starts with
     * L_s = B_s, L_t = B_t: the min cut that separates L_s from L_t is computed (Dinic); if it is not balanced, the
     * boundary vertices of the overweight side (best score first, at most beam_width) are locked to the other side and
     * the child states are searched. Locking more vertices can only increase the min cut, so states whose cut is not
     * below the best balanced cut are pruned. Cuts are deduplicated across all pairs.
     *
     * The max flow is the incremental Boykov-Kolmogorov flow of FlowNetwork: a child node (one more locked vertex) is restored
     * from the residual capacities and search trees of its parent and only augments the difference.
     *
     * The graph is given as CSR arcs (every undirected edge as two arcs, rev = index of the reverse arc).
     */
    class BnbBisection : protected FlowNetwork {
    public:
        struct Params {
            f64 ball_ratio = 0.05;     // weight of a seed ball as a fraction of the total weight
            u64 num_pairs = 6;         // number of seed ball pairs (2 * num_pairs balls)
            u64 beam_width = 4;        // boundary vertices to branch on per state
            u64 max_states = 200;      // states expanded per ball pair
            u64 patience = 0;          // stop after this many consecutive searched pairs without a better cut (0 = off)
            f64 keep_fraction = 1.0;   // only the best fraction of the ball pairs (by flow of the first solve) is searched
        };

    private:
        int n = 0;
        const int *g_first = nullptr, *g_to = nullptr;
        const s64 *g_cap = nullptr;
        const weight_t *gvw = nullptr;
        weight_t W = 0, X = 0, Y = 0;

        // memory limit of the solved root states kept from the ranking of the ball pairs
        static constexpr size_t SNAPSHOT_BUDGET_BYTES = (size_t) 96 << 20;

        std::mt19937_64 rng;
        std::vector<u64> zob_s, zob_t; // Zobrist keys

        struct Ball {
            int center;
            std::vector<int> verts;
            weight_t weight;
        };

        // residual capacities (as difference to the network without flow) and search trees of an expanded node
        struct Snapshot {
            std::vector<std::pair<size_t, s64>> diff;
            std::vector<char> lab;
            std::vector<int> par;
            s64 flow = 0;
        };

        // A search node = ball pair + chain of single-vertex locks (parent links).
        struct Node {
            int parent; // -1 for the root
            int vtx;
            bool to_t;
            weight_t w_ls, w_lt;
            u64 key;
            std::shared_ptr<const Snapshot> snap; // snapshot of the parent (null for the root)
        };

        void build(const int *rev) {
            nl = n;
            N = n;
            na = (size_t) g_first[n];
            first.initialize(N + 1);
            for (int v = 0; v <= n; ++v) { first[v] = g_first[v]; }
            arcs.initialize(na);
            base_arcs.initialize(na);
            for (size_t a = 0; a < na; ++a) { arcs[a] = {g_to[a], rev[a], g_cap[a]}; }
            std::memcpy(base_arcs.get_ptr(), arcs.get_ptr(), na * sizeof(Arc));
            vw.initialize(N);
            total_w = 0;
            for (int v = 0; v < n; ++v) { vw[v] = gvw[v]; total_w += gvw[v]; }
            label.initialize(N, 0);
            isact.initialize(N, 0);
            pa.initialize(N, -1);
            act.initialize(N + 1);
            orph.initialize(N);
            verified.initialize(N, Verified{0, 0});
            bk_time = 0;
            reset_trees();
        }

        void hop_bfs(const int src, std::vector<int> &dist) const {
            dist.assign(n, -1);
            std::vector<int> q;
            q.reserve(n);
            q.push_back(src);
            dist[src] = 0;
            for (size_t h = 0; h < q.size(); ++h) {
                const int u = q[h];
                for (int a = g_first[u]; a < g_first[u + 1]; ++a) {
                    if (dist[g_to[a]] < 0) {
                        dist[g_to[a]] = dist[u] + 1;
                        q.push_back(g_to[a]);
                    }
                }
            }
        }

        std::vector<Ball> generate_balls(const Params &p) {
            std::vector<Ball> balls;
            std::vector<char> used(n, 0);
            const weight_t target = std::max<weight_t>(1, (weight_t) (p.ball_ratio * (f64) W));
            std::vector<int> d1, d2, unused;
            for (u64 it = 0; it < p.num_pairs; ++it) {
                unused.clear();
                for (int v = 0; v < n; ++v) { if (!used[v]) { unused.push_back(v); } }
                if (unused.size() < 2) { break; }
                const int r = unused[rng() % unused.size()];
                hop_bfs(r, d1);
                int v1 = -1;
                for (const int v: unused) { if (d1[v] >= 0 && (v1 < 0 || d1[v] > d1[v1])) { v1 = v; } }
                if (v1 < 0) { v1 = unused[rng() % unused.size()]; }
                hop_bfs(v1, d2);
                int v2 = -1;
                for (const int v: unused) {
                    if (v != v1 && d2[v] >= 0 && (v2 < 0 || d2[v] > d2[v2])) { v2 = v; }
                }
                if (v2 < 0) {
                    for (const int v: unused) { if (v != v1) { v2 = v; break; } }
                }
                if (v2 < 0) { break; }

                Ball b1{v1, {v1}, gvw[v1]}, b2{v2, {v2}, gvw[v2]};
                used[v1] = used[v2] = 1;
                std::deque<int> q1{v1}, q2{v2};
                auto grow = [&](Ball &b, std::deque<int> &q) {
                    if (b.weight >= target || q.empty()) { return; }
                    const int u = q.front();
                    q.pop_front();
                    for (int a = g_first[u]; a < g_first[u + 1]; ++a) {
                        const int nb = g_to[a];
                        if (!used[nb] && b.weight < target) {
                            used[nb] = 1;
                            b.verts.push_back(nb);
                            b.weight += gvw[nb];
                            q.push_back(nb);
                        }
                    }
                };
                while ((b1.weight < target && !q1.empty()) || (b2.weight < target && !q2.empty())) {
                    grow(b1, q1);
                    grow(b2, q2);
                }
                balls.push_back(std::move(b1));
                balls.push_back(std::move(b2));
            }
            return balls;
        }

        /// branching candidates in the overweight side (not locked to it) with a neighbour on the other side
        void candidates(const bool over_is_s, const std::vector<char> &locked_over, std::vector<int> &out,
                        const size_t take) {
            std::vector<std::pair<f64, int>> sc;
            for (int u = 0; u < n; ++u) {
                const bool in_over = over_is_s ? (label[u] == 1) : (label[u] != 1);
                if (!in_over || locked_over[u]) { continue; }
                s64 cap_over = 0, cap_other = 0;
                for (int a = g_first[u]; a < g_first[u + 1]; ++a) {
                    const bool nb_over = over_is_s ? (label[g_to[a]] == 1) : (label[g_to[a]] != 1);
                    (nb_over ? cap_over : cap_other) += g_cap[a];
                }
                if (cap_other == 0) { continue; } // not on the boundary
                const f64 delta = (f64) (cap_over - cap_other);
                const f64 eps = 1e-9;
                const f64 score = delta > 0 ? (f64) gvw[u] / std::max(eps, delta) : (f64) gvw[u] / eps + std::abs(delta);
                sc.emplace_back(score, u);
            }
            const size_t cnt = std::min(take, sc.size());
            std::partial_sort(sc.begin(), sc.begin() + cnt, sc.end(),
                              [](const std::pair<f64, int> &a, const std::pair<f64, int> &b) {
                return a.first != b.first ? a.first > b.first : a.second < b.second;
            });
            out.clear();
            for (size_t i = 0; i < cnt; ++i) { out.push_back(sc[i].second); }
        }

    public:
        /**
         * Returns true and sets in_source / cost if a balanced bisection was found.
         * first/to/rev/cap: arcs (2 per undirected edge), vweights: vertex weights, X/Y: bounds of the sides.
         * upper_bound: only a balanced cut with a cost below it is searched for (false if there is none).
         */
        bool solve(const int n_, const int *first_, const int *to, const int *rev, const s64 *cap,
                   const weight_t *vweights, const weight_t x_max, const weight_t y_max, const bool symmetric,
                   const Params &p, const u64 seed, std::vector<char> &in_source, s64 &cost, u64 &n_states,
                   const s64 upper_bound = std::numeric_limits<s64>::max()) {
            n = n_;
            g_first = first_;
            g_to = to;
            g_cap = cap;
            gvw = vweights;
            X = x_max;
            Y = y_max;
            W = 0;
            weight_t wmax = 0;
            for (int v = 0; v < n; ++v) { W += gvw[v]; wmax = std::max(wmax, gvw[v]); }
            n_states = 0;
            if (n < 2 || X + Y < W || wmax > std::max(X, Y)) { return false; }

            rng.seed(seed);
            zob_s.resize(n);
            zob_t.resize(n);
            for (int v = 0; v < n; ++v) { zob_s[v] = rng(); zob_t[v] = rng(); }
            std::vector<u64> zob_cut(n);
            u64 all_cut = 0;
            for (int v = 0; v < n; ++v) { zob_cut[v] = rng(); all_cut ^= zob_cut[v]; }

            build(rev);
            std::vector<Ball> balls = generate_balls(p);
            if (balls.size() < 2) { return false; }

            // pairs sorted by the hop distance of their centers (farthest first, disconnected first)
            struct Pair { int i, j; int dist; };
            std::vector<Pair> pairs;
            std::vector<int> dist;
            for (size_t i = 0; i < balls.size(); ++i) {
                hop_bfs(balls[i].center, dist);
                for (size_t j = i + 1; j < balls.size(); ++j) {
                    const int d = dist[balls[j].center] < 0 ? std::numeric_limits<int>::max() : dist[balls[j].center];
                    pairs.push_back({(int) i, (int) j, d});
                    if (!symmetric) { pairs.push_back({(int) j, (int) i, d}); }
                }
            }
            std::stable_sort(pairs.begin(), pairs.end(), [](const Pair &a, const Pair &b) { return a.dist > b.dist; });

            // rank the pairs by the flow of their first solve (a lower bound of their cut): best first, weak ones dropped.
            // The solved state of a pair is kept (up to a memory budget) as the root of its search.
            std::vector<s64> pair_flow;
            std::vector<std::shared_ptr<const Snapshot>> pair_snap;
            {
                std::vector<std::shared_ptr<const Snapshot>> snaps(pairs.size());
                size_t budget = SNAPSHOT_BUDGET_BYTES;
                std::vector<std::pair<s64, size_t>> rank;
                for (size_t q = 0; q < pairs.size(); ++q) {
                    const Ball &bs = balls[pairs[q].i];
                    const Ball &bt = balls[pairs[q].j];
                    if (bs.weight > X || bt.weight > Y) { continue; }
                    std::memcpy(arcs.get_ptr(), base_arcs.get_ptr(), na * sizeof(Arc));
                    reset_trees();
                    for (const int v: bs.verts) { set_terminal(v, 1); }
                    for (const int v: bt.verts) { set_terminal(v, 2); }
                    bk_start();
                    const s64 f0 = bk_maxflow();
                    rank.emplace_back(f0, q);
                    if (budget > 0) {
                        auto sn = std::make_shared<Snapshot>();
                        for (size_t e = 0; e < na; ++e) {
                            if (arcs[e].cap != base_arcs[e].cap) { sn->diff.emplace_back(e, arcs[e].cap); }
                        }
                        const size_t bytes = sn->diff.size() * sizeof(sn->diff[0]) + (size_t) N * (1 + sizeof(int));
                        if (bytes <= budget) {
                            sn->lab.assign(label.get_ptr(), label.get_ptr() + N);
                            sn->par.assign(pa.get_ptr(), pa.get_ptr() + N);
                            sn->flow = f0;
                            budget -= bytes;
                            snaps[q] = std::move(sn);
                        } else {
                            budget = 0;
                        }
                    }
                }
                std::stable_sort(rank.begin(), rank.end(),
                                 [](const std::pair<s64, size_t> &a, const std::pair<s64, size_t> &b) { return a.first < b.first; });
                const size_t keep = std::max<size_t>(1, (size_t) std::ceil(p.keep_fraction * (f64) rank.size()));
                if (rank.size() > keep) { rank.resize(keep); }
                std::vector<Pair> sorted;
                for (const auto &r: rank) {
                    sorted.push_back(pairs[r.second]);
                    pair_flow.push_back(r.first);
                    pair_snap.push_back(std::move(snaps[r.second]));
                }
                pairs.swap(sorted);
            }

            bool found = false;
            s64 best_cost = upper_bound; // only cuts below a known balanced cut are of interest
            std::vector<char> best_s, cur_s(n), locked_s(n, 0), locked_t(n, 0);
            std::unordered_set<u64> cut_cache;
            std::vector<int> cand, chain;
            std::vector<Node> pool;
            u64 stale_pairs = 0; // consecutive searched pairs that did not improve the best cut

            for (size_t pi = 0; pi < pairs.size(); ++pi) {
                const Pair &pr = pairs[pi];
                const Ball &bs = balls[pr.i];
                const Ball &bt = balls[pr.j];
                if (bs.weight > X || bt.weight > Y) { continue; }
                // the first flow of a pair is a lower bound of all its cuts, and the pairs are sorted by it
                if (pair_flow[pi] >= best_cost) { break; }
                const s64 cost_before_pair = best_cost;

                for (const int v: bs.verts) { locked_s[v] = 1; }
                for (const int v: bt.verts) { locked_t[v] = 1; }
                pool.clear();
                Node root;
                root.parent = -1;
                root.vtx = -1;
                root.to_t = false;
                root.w_ls = bs.weight;
                root.w_lt = bt.weight;
                root.key = 0;
                root.snap = pair_snap[pi]; // solved state of the root (vtx = -1: no terminal to add)
                for (const int v: bs.verts) { root.key ^= zob_s[v]; }
                for (const int v: bt.verts) { root.key ^= zob_t[v]; }
                pool.push_back(std::move(root));
                std::deque<int> queue{0};
                std::unordered_set<u64> visited;
                u64 explored = 0;

                while (!queue.empty() && explored < p.max_states) {
                    const int id = queue.front();
                    queue.pop_front();
                    const Node &nd = pool[id];
                    s64 flow0 = 0;
                    if (nd.snap) { flow0 = nd.snap->flow; }
                    // child cuts are at least the cut of the parent: prune without solving
                    if (flow0 >= best_cost) { continue; }
                    if (!visited.insert(nd.key).second) { continue; }
                    ++explored;
                    ++n_states;

                    s64 cut;
                    if (!nd.snap) {
                        // root: trees from scratch
                        std::memcpy(arcs.get_ptr(), base_arcs.get_ptr(), na * sizeof(Arc));
                        reset_trees();
                        for (const int v: bs.verts) { set_terminal(v, 1); }
                        for (const int v: bt.verts) { set_terminal(v, 2); }
                        bk_start();
                        cut = bk_maxflow(best_cost);
                    } else {
                        // continue from the parent: its flow and trees, one more terminal
                        const Snapshot &sn = *nd.snap;
                        std::memcpy(arcs.get_ptr(), base_arcs.get_ptr(), na * sizeof(Arc));
                        for (const auto &d: sn.diff) { arcs[d.first].cap = d.second; }
                        std::memcpy(label.get_ptr(), sn.lab.data(), (size_t) N);
                        std::memcpy(pa.get_ptr(), sn.par.data(), (size_t) N * sizeof(int));
                        std::fill_n(isact.get_ptr(), N, 0);
                        act_h = act_t = 0;
                        orph_n = 0;
                        if (nd.vtx >= 0) {
                            if (nd.to_t) { bk_add_sink(nd.vtx); } else { bk_add_source(nd.vtx); }
                        }
                        cut = flow0 + bk_maxflow(best_cost - flow0);
                    }
                    if (cut >= best_cost) { continue; }

                    u64 h = 0;
                    weight_t w_S = 0;
                    for (int v = 0; v < n; ++v) {
                        const bool in = label[v] == 1;
                        cur_s[v] = in;
                        if (in) { h ^= zob_cut[v]; w_S += gvw[v]; }
                    }
                    if (symmetric && !cur_s[0]) { h ^= all_cut; }
                    if (!cut_cache.insert(h).second) { continue; }
                    const weight_t w_T = W - w_S;

                    if (w_S <= X && w_T <= Y) {
                        best_cost = cut;
                        best_s = cur_s;
                        found = true;
                        continue;
                    }

                    auto snap = std::make_shared<Snapshot>();
                    for (size_t e = 0; e < na; ++e) {
                        if (arcs[e].cap != base_arcs[e].cap) { snap->diff.emplace_back(e, arcs[e].cap); }
                    }
                    snap->lab.assign(label.get_ptr(), label.get_ptr() + N);
                    snap->par.assign(pa.get_ptr(), pa.get_ptr() + N);
                    snap->flow = cut;

                    const bool over_is_s = w_S > X;
                    chain.clear();
                    for (int c = id; c > 0; c = pool[c].parent) { chain.push_back(c); }
                    for (const int c: chain) { (pool[c].to_t ? locked_t : locked_s)[pool[c].vtx] = 1; }
                    candidates(over_is_s, over_is_s ? locked_s : locked_t, cand, p.beam_width);
                    if (cand.empty()) {
                        // fallback: heaviest unlocked vertex of the overweight side
                        int hv = -1;
                        for (int v = 0; v < n; ++v) {
                            const bool in_over = over_is_s ? (cur_s[v] != 0) : (cur_s[v] == 0);
                            if (in_over && !(over_is_s ? locked_s[v] : locked_t[v]) && (hv < 0 || gvw[v] > gvw[hv])) { hv = v; }
                        }
                        if (hv >= 0) { cand.push_back(hv); }
                    }
                    for (const int c: chain) { (pool[c].to_t ? locked_t : locked_s)[pool[c].vtx] = 0; }
                    for (const int u: cand) {
                        Node ch;
                        ch.parent = id;
                        ch.vtx = u;
                        ch.to_t = over_is_s;
                        ch.w_ls = pool[id].w_ls;
                        ch.w_lt = pool[id].w_lt;
                        ch.key = pool[id].key;
                        ch.snap = snap;
                        if (over_is_s) {
                            if (ch.w_lt + gvw[u] > Y) { continue; }
                            ch.w_lt += gvw[u];
                            ch.key ^= zob_t[u];
                        } else {
                            if (ch.w_ls + gvw[u] > X) { continue; }
                            ch.w_ls += gvw[u];
                            ch.key ^= zob_s[u];
                        }
                        if (visited.count(ch.key)) { continue; }
                        pool.push_back(std::move(ch));
                        queue.push_back((int) pool.size() - 1);
                    }
                }
                for (const int v: bs.verts) { locked_s[v] = 0; }
                for (const int v: bt.verts) { locked_t[v] = 0; }
                stale_pairs = best_cost < cost_before_pair ? 0 : stale_pairs + 1;
                if (p.patience > 0 && stale_pairs >= p.patience) { break; }
            }

            if (!found) { return false; }
            in_source = best_s;
            cost = best_cost;
            return true;
        }
    };
}

#endif //HEIPROMAP_BNB_BISECTION_H
