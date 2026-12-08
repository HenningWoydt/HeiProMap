/*******************************************************************************
 * MIT License
 *
 * This file is part of HeiProMap.
 *
 * Copyright (C) 2025 Henning Woydt <henning.woydt@informatik.uni-heidelberg.de>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#ifndef HEIPROMAP_GGG_MULTISECTION_H
#define HEIPROMAP_GGG_MULTISECTION_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <queue>
#include <random>
#include <utility>
#include <vector>
#include <omp.h>

#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../definitions.h"
#include "flow_bisection.h"
#include "ml_bisector.h"

namespace HeiProMap {
    /**
     * Very simple initial partitioner: multisection along the hierarchy (highest level first), every level is
     * split by recursive bisection and every bisection is greedy graph growing:
     *   - the seed is the vertex farthest (in hops) from a random vertex,
     *   - the region grows by always adding the vertex with the largest gain (edge weight into the region minus
     *     edge weight to the rest) until it reaches its target weight (never above its weight cap),
     *   - vertices that are not reachable (other components) are picked up by a new seed.
     * At the end the overloaded blocks are repaired (cheapest cut increase first).
     */
    class GggMultisectionPartitioner {
    private:
        std::vector<int> loc; // vertex -> index in the current vertex range, -1 = not in it
        std::mt19937_64 rng;
        u64 tries = 1; // greedy growing attempts per bisection (random start vertex), the smallest cut wins

        // Splits verts[0, cnt) into a first part (returned size) of weight in [min1, max1] (as far as possible) and the rest.
        size_t bisect(const CSRGraph &g, vertex_t *verts, const size_t cnt, const weight_t target1, const weight_t max1) {
            for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = (int) i; }

            std::vector<s64> wdeg(cnt, 0), conn(cnt, 0);
            for (size_t i = 0; i < cnt; ++i) {
                const vertex_t u = verts[i];
                for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                    if (loc[g.edges_v[e]] >= 0) { wdeg[i] += g.edge_w(e); }
                }
            }

            std::vector<char> best_in1;
            size_t best_n1 = 0;
            s64 best_cut = 0;
            bool best_infeasible = true, have_best = false;
            for (u64 attempt = 0; attempt < std::max<u64>(1, tries); ++attempt) {
                std::fill(conn.begin(), conn.end(), 0);
                // seed: the vertex farthest from a random one (last vertex of a BFS)
                size_t seed_idx = (size_t) (rng() % cnt);
                {
                    std::vector<char> seen(cnt, 0);
                    std::vector<size_t> queue;
                    queue.reserve(cnt);
                    queue.push_back(seed_idx);
                    seen[seed_idx] = 1;
                    for (size_t h = 0; h < queue.size(); ++h) {
                        const vertex_t u = verts[queue[h]];
                        for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                            const int j = loc[g.edges_v[e]];
                            if (j >= 0 && !seen[j]) { seen[j] = 1; queue.push_back((size_t) j); }
                        }
                    }
                    seed_idx = queue.back();
                }

                std::vector<char> in1(cnt, 0);
                using Entry = std::pair<s64, size_t>; // (gain, index)
                std::priority_queue<Entry> pq;
                auto gain = [&](const size_t i) -> s64 { return 2 * conn[i] - wdeg[i]; };
                pq.push({gain(seed_idx), seed_idx});
                size_t scan = 0, n1 = 0;
                weight_t w1 = 0;
                while (w1 < target1) {
                    if (pq.empty()) {
                        // another component: start a new region part
                        while (scan < cnt && in1[scan]) { ++scan; }
                        if (scan >= cnt) { break; }
                        pq.push({gain(scan), scan});
                    }
                    const auto [key, i] = pq.top();
                    pq.pop();
                    if (in1[i] || key != gain(i)) { continue; } // stale entry
                    const vertex_t u = verts[i];
                    const weight_t wu = g.v_weight(u);
                    if (w1 + wu > max1) {
                        // does not fit: leave it (when it was the only candidate, the scan above skips to another vertex)
                        if (pq.empty()) {
                            in1[i] = 2; // blocked, never taken
                            while (scan < cnt && in1[scan]) { ++scan; }
                            if (scan >= cnt) { break; }
                            pq.push({gain(scan), scan});
                        }
                        continue;
                    }
                    in1[i] = 1;
                    w1 += wu;
                    ++n1;
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const int j = loc[g.edges_v[e]];
                        if (j < 0 || in1[j]) { continue; }
                        conn[j] += g.edge_w(e);
                        pq.push({gain((size_t) j), (size_t) j});
                    }
                }
                // keep the attempt that reaches its target weight with the smallest cut
                s64 cut = 0;
                for (size_t i = 0; i < cnt; ++i) {
                    if (in1[i] != 1) { continue; }
                    const vertex_t u = verts[i];
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const int j = loc[g.edges_v[e]];
                        if (j >= 0 && in1[j] != 1) { cut += g.edge_w(e); }
                    }
                }
                const bool infeasible = w1 < target1;
                if (!have_best || (best_infeasible && !infeasible) || (best_infeasible == infeasible && cut < best_cut)) {
                    have_best = true; best_infeasible = infeasible; best_cut = cut; best_in1 = in1; best_n1 = n1;
                }
            }
            std::vector<char> in1 = best_in1;
            size_t n1 = best_n1;

            // stable partition: region first
            std::vector<vertex_t> rest;
            rest.reserve(cnt - n1);
            size_t pos = 0;
            for (size_t i = 0; i < cnt; ++i) {
                if (in1[i] == 1) { verts[pos++] = verts[i]; } else { rest.push_back(verts[i]); }
            }
            for (size_t i = 0; i < rest.size(); ++i) { verts[pos + i] = rest[i]; }
            for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = -1; }
            return n1;
        }

        // recursive bisection of order[b, e) into kk parts of weight <= part_max; part i = order[bounds[i], bounds[i + 1])
        void split(const CSRGraph &g, vertex_t *order, const size_t b, const size_t e, const partition_t kk,
                   const weight_t part_max, std::vector<size_t> &bounds) {
            bounds.assign(kk + 1, e);
            bounds[0] = b;
            struct Task { size_t b, e; partition_t lo, hi; };
            std::vector<Task> stack = {{b, e, 0, kk}};
            while (!stack.empty()) {
                const Task t = stack.back();
                stack.pop_back();
                const partition_t K = t.hi - t.lo;
                if (K == 1 || t.e - t.b < 2) {
                    bounds[t.lo] = t.b; // everything to the first block of the range, the others stay empty
                    for (partition_t i = t.lo + 1; i < t.hi; ++i) { bounds[i] = t.e; }
                    continue;
                }
                const partition_t mid = t.lo + (K + 1) / 2;
                weight_t total = 0;
                for (size_t x = t.b; x < t.e; ++x) { total += g.v_weight(order[x]); }
                const weight_t max1 = (weight_t) (mid - t.lo) * part_max;
                const weight_t max2 = (weight_t) (t.hi - mid) * part_max;
                weight_t target1 = (weight_t) std::llround((f64) total * (f64) (mid - t.lo) / (f64) K);
                target1 = std::max(target1, total - max2);
                target1 = std::min(target1, max1);
                const size_t n1 = bisect(g, order + t.b, t.e - t.b, target1, max1);
                bounds[t.lo] = t.b;
                bounds[mid] = t.b + n1;
                stack.push_back({t.b, t.b + n1, t.lo, mid});
                stack.push_back({t.b + n1, t.e, mid, t.hi});
            }
        }


        // IntegratedMapping / KaHIP style: recursive bisection, every bisection a multilevel run (see MlBisector).
        // Power-of-two k: one recursive bisection over all blocks (identity mapping afterwards); otherwise
        // recursive bisection along the hierarchy (perform_partitioning_inner_krec_hierarchy).
        // The bisections of the tree work on disjoint vertex ranges and run as OpenMP tasks. Every bisection draws from its
        // own generator, seeded by its position in the tree, so the result does not depend on the number of threads.
        static void partition_ml(const CSRGraph &g, PartitionManager &p_manager, const std::vector<partition_t> &hierarchy,
                                 const f64 imbalance, const u64 seed, const u64 tries,
                                 const FlowBisectionConfiguration *flow_cfg = nullptr, const u64 threads = 1) {
            std::mt19937_64 rng(seed * 0x9E3779B97F4A7C15ULL + 777); // only used by the optional flow initial bisection
            // optional: max-flow bisection (no corridor refinement) of the coarsest graph instead of BFS region growing
            FlowBisectionPartitioner flow;
            std::function<bool(const CSRGraph &, s64, s64, std::vector<char> &)> init_fn;
            if (flow_cfg != nullptr) {
                FlowBisectionConfiguration fc = *flow_cfg;
                fc.refine_rounds = 0;
                fc.ml_n = 0;
                fc.ml_bisect_n = 0;
                flow.configure(fc);
                flow.init_loc(g.n);
                const u64 ns = fc.num_seeds;
                init_fn = [&flow, &rng, ns](const CSRGraph &cs, s64 a, s64 b, std::vector<char> &side) { return flow.bisect_graph(cs, a, b, ns, rng(), side); };
            }
            const u64 T = flow_cfg != nullptr ? 1 : std::max<u64>(1, threads); // the flow partitioner is not thread safe
            partition_t k = 1;
            for (const partition_t h: hierarchy) { k *= h; }
            const bool pow2 = (k & (k - 1)) == 0;
            std::vector<partition_t> levels;
            if (pow2) { levels = {k}; } else { levels = hierarchy; }
            const size_t l = levels.size();
            std::vector<partition_t> stride(l);
            partition_t kk_all = 1;
            for (size_t j = 0; j < l; ++j) { stride[j] = kk_all; kk_all *= levels[j]; }
            const weight_t lmax = (weight_t) std::ceil((1.0 + imbalance) * (f64) g.g_weight / (f64) k);
            const double post_ml = k <= 4 ? 6.0 : 5.0, post_fm = k <= 4 ? 30.0 : 25.0;

            std::vector<vertex_t> order(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { order[u] = u; }
            std::vector<partition_t> part(g.n, 0);
            std::vector<std::vector<int>> locs(T, std::vector<int>(g.n, -1)); // one marker array per thread

            struct Item { size_t b, e, level; partition_t offset; };
            struct Task { size_t b, e; partition_t lb, ub; };

            const auto mix = [](u64 x, const u64 y) {
                x += 0x9E3779B97F4A7C15ULL + (y << 6) + (y >> 2);
                x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
                x ^= x >> 27; x *= 0x94D049BB133111EBULL;
                return x ^ (x >> 31);
            };

            // bisects the range of t and its halves recursively; the blocks of the item end up in bounds
            std::function<void(const Item &, const double, std::vector<size_t> &, const Task &, const u64)> split =
                [&](const Item &item, const double rnd_bal, std::vector<size_t> &bounds, const Task &t, const u64 depth) {
                    const partition_t kk = levels[item.level];
                    const bool multisec = item.level > 0; // group_sizes.size() > 1
                    const partition_t K = t.ub - t.lb + 1;
                    if (K == 1 || t.e - t.b < 2) {
                        bounds[t.lb] = t.b;
                        for (partition_t i = t.lb + 1; i <= t.ub; ++i) { bounds[i] = t.e; }
                        return;
                    }
                    weight_t work = 0;
                    for (size_t x = t.b; x < t.e; ++x) { work += g.v_weight(order[x]); }
                    double eps = K < 64 ? rnd_bal / 100.0 : 1.0 / 100.0;
                    bool soft = K >= 64;
                    if (kk == 2) { eps = 3.0 / 100.0; }
                    if (multisec) { eps = 0.4 / 100.0; soft = true; }
                    const s64 upper = (s64) std::ceil((1.0 + eps) * (double) work / 2.0);
                    const partition_t new_ub_lhs = (t.lb + t.ub) / 2, new_lb_rhs = new_ub_lhs + 1;
                    const double lhs_blocks = (double) (new_ub_lhs - t.lb + 1), rhs_blocks = (double) (t.ub - new_lb_rhs + 1);
                    s64 tw0 = upper, tw1 = upper;
                    bool ip = false;
                    if (K % 2 != 0) {
                        tw0 = (s64) ((1.0 + eps) * lhs_blocks / (lhs_blocks + rhs_blocks) * (double) work);
                        tw1 = (s64) ((1.0 + eps) * rhs_blocks / (lhs_blocks + rhs_blocks) * (double) work);
                        ip = true;
                    }
                    const s64 grow = (s64) std::ceil(lhs_blocks / (lhs_blocks + rhs_blocks) * (double) work);
                    std::mt19937_64 task_rng(mix(mix(mix(seed, item.offset), item.level), ((u64) t.lb << 32) | (u64) t.ub));
                    const size_t n0 = MlBisector::bisect(g, order.data() + t.b, t.e - t.b, locs[omp_get_thread_num()], upper, tw0, tw1, grow, work,
                                                         ip, soft, post_ml, post_fm, tries, task_rng, flow_cfg != nullptr ? &init_fn : nullptr,
                                                         item.level + 1 == l ? std::max<u64>(1, T >> std::min<u64>(depth, 63)) : 1);
                    const Task lhs{t.b, t.b + n0, t.lb, new_ub_lhs}, rhs{t.b + n0, t.e, new_lb_rhs, t.ub};
                    #pragma omp task if(T > 1) firstprivate(lhs) shared(bounds, item)
                    split(item, rnd_bal, bounds, lhs, depth + 1);
                    split(item, rnd_bal, bounds, rhs, depth + 1);
                };

            std::function<void(const Item &)> run_item = [&](const Item &item) {
                const partition_t kk = levels[item.level];
                std::mt19937_64 item_rng(mix(mix(seed, item.offset), item.level) ^ 0x5DEECE66DULL);
                const double rnd_bal = 1.0 + (double) (item_rng() % 1000000) / 1000000.0;
                std::vector<size_t> bounds(kk + 1, item.e);
                #pragma omp taskgroup
                {
                    split(item, rnd_bal, bounds, Task{item.b, item.e, 0, kk - 1}, 0);
                }
                for (partition_t i = 0; i < kk; ++i) {
                    const size_t pb = bounds[i], pe = (i + 1 < kk) ? bounds[i + 1] : item.e;
                    if (item.level == 0) {
                        for (size_t x = pb; x < pe; ++x) { part[order[x]] = item.offset + i; }
                    } else {
                        const Item child{pb, pe, item.level - 1, item.offset + i * stride[item.level]};
                        #pragma omp task if(T > 1) firstprivate(child)
                        run_item(child);
                    }
                }
            };

            const int saved_levels = omp_get_max_active_levels();
            omp_set_max_active_levels(std::max(saved_levels, 2)); // the large bisections match with nested parallel regions
            #pragma omp parallel num_threads(T) if(T > 1)
            #pragma omp single
            run_item(Item{0, (size_t) g.n, l - 1, 0});
            omp_set_max_active_levels(saved_levels);

            for (vertex_t u = 0; u < g.n; ++u) { p_manager.set(u, g.v_weight(u), part[u]); }
            FlowBisectionPartitioner::repair_global(g, p_manager, k, lmax);
        }

    public:
        static void partition(const CSRGraph &g, PartitionManager &p_manager, const std::vector<partition_t> &hierarchy,
                              const f64 imbalance, const u64 seed, const u64 tries = 1, const bool ml = false,
                              const FlowBisectionConfiguration *flow_cfg = nullptr, const u64 threads = 1) {
            if (ml) { partition_ml(g, p_manager, hierarchy, imbalance, seed, tries, flow_cfg, threads); return; }
            GggMultisectionPartitioner p;
            p.rng.seed(seed * 0x9E3779B97F4A7C15ULL + 12345);
            p.loc.assign(g.n, -1);
            p.tries = tries;

            const size_t l = hierarchy.size();
            std::vector<partition_t> stride(l); // PEs below one part of level j
            partition_t k = 1;
            for (size_t j = 0; j < l; ++j) { stride[j] = k; k *= hierarchy[j]; }
            const weight_t lmax = (weight_t) std::ceil((1.0 + imbalance) * (f64) g.g_weight / (f64) k);

            std::vector<vertex_t> order(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { order[u] = u; }

            struct Item { size_t b, e, level; partition_t offset; };
            std::vector<Item> stack = {{0, (size_t) g.n, l - 1, 0}};
            std::vector<size_t> bounds;
            while (!stack.empty()) {
                const Item item = stack.back();
                stack.pop_back();
                const partition_t kk = hierarchy[item.level];

                // weight cap of a part: its PEs times lmax, tightened so that the lower levels share the slack
                weight_t part_max = (weight_t) stride[item.level] * lmax;
                weight_t item_w = 0;
                for (size_t x = item.b; x < item.e; ++x) { item_w += g.v_weight(order[x]); }
                const f64 local_k = (f64) stride[item.level] * (f64) kk;
                f64 imb = ((1.0 + imbalance) * local_k * (f64) g.g_weight) / ((f64) k * (f64) std::max<weight_t>(1, item_w));
                imb = std::max(0.0, std::pow(imb, 1.0 / (f64) (item.level + 1)) - 1.0);
                part_max = std::min(part_max, (weight_t) std::ceil((1.0 + imb) * (f64) item_w / (f64) kk));

                p.split(g, order.data(), item.b, item.e, kk, part_max, bounds);
                for (partition_t i = 0; i < kk; ++i) {
                    const size_t pb = bounds[i], pe = (i + 1 < kk) ? bounds[i + 1] : item.e;
                    if (item.level == 0) {
                        for (size_t x = pb; x < pe; ++x) { p_manager.set(order[x], g.v_weight(order[x]), item.offset + i); }
                    } else {
                        stack.push_back({pb, pe, item.level - 1, item.offset + i * stride[item.level]});
                    }
                }
            }
            FlowBisectionPartitioner::repair_global(g, p_manager, k, lmax);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_GGG_MULTISECTION_H
