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

#ifndef HEIPROMAP_FLOW_BISECTION_H
#define HEIPROMAP_FLOW_BISECTION_H

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <limits>
#include <functional>
#include <memory>
#include <omp.h>
#include <random>
#include <unordered_map>
#include <vector>

#include "flow_network.h"
#include "ml_bisector.h"
#include "bnb_bisection.h"
#include "neg_cycle_refinement.h"
#include "../datastructures/partition_manager.h"

namespace HeiProMap {
    struct FlowBisectionConfiguration {
        // number of far-apart seed vertices; all pairs of seeds are tried
        u64 num_seeds = 16;       // top hierarchy level
        u64 num_seeds_mid = 2;    // levels between top and bottom
        u64 num_seeds_bottom = 2; // bottom level
        // stop a pair as soon as its flow value reaches the best feasible cut found so far (exact)
        bool prune = true;
        // both terminals are first grown (alternating BFS) to this fraction of the sub graph weight
        f64 init_fraction = 0.1;
        // A pair is dropped as soon as its flow reaches prune_factor * (best feasible cut). 1.0 is exact (a
        // pair can never end below its flow), smaller values also drop pairs that might win by a few percent.
        f64 prune_factor = 0.95;
        // Only the best keep_fraction of all (pair, orientation) jobs, ranked by the flow after their first
        // solve (a lower bound of their cut), are continued. 1.0 continues all of them.
        f64 keep_fraction = 0.5;
        // The first `bound_jobs` jobs are solved completely and the best of them is run; its cut bounds the
        // first solves of all other jobs (stopped early). 0 = solve all first solves completely.
        u64 bound_jobs = 4;
        // Large sub problems get fewer seeds: a bisection with `arcs` arcs uses at most 1 + seed_budget / arcs seeds
        // (the star around the first seed costs about one first solve per seed, and a solve scales with the arcs).
        // 0 = no limit.
        u64 seed_budget = 300000;
        // Every hierarchy level gets its own imbalance (same formula as the multisection): the upper levels are
        // tight and leave slack to the lower ones. false: every part may weigh stride * lmax (global imbalance).
        bool adaptive_imbalance = true;
        // Seed diversity: every seed is drawn uniformly from the `seed_pool` vertices that are farthest from the
        // seeds so far (1 = always the farthest one, deterministic up to the start vertex).
        u64 seed_pool = 1;
        // Flow refinement of every bisection: a corridor around the best cut is freed (the `refine_band` fraction of
        // the weight closest to the cut), everything outside is terminal, and the flow is solved again (with the
        // same balanced piercing). A better cut is accepted and the corridor tried again, otherwise the corridor is
        // widened (0.2, 0.5, 1, 2, 4 times `refine_band`); after an improvement it starts again with the narrowest. At most
        // `refine_rounds` improvements (it normally stops earlier, when no corridor improves the cut); 0 = off.
        u64 refine_rounds = 100;
        f64 refine_band = 0.1;
        // corridor refinement of bisections with at least this many vertices solves on the network in which all
        // terminals of a side are contracted into one node (only the corridor stays), 0 = off
        u64 contract_min_n = 0;
        u64 pierce_min_vertices = 1; // a piercing step adds at least this many vertices (unless the window is reached)
        // After the recursive bisection of a level: passes of flow refinement between all pairs of adjacent blocks
        // (largest shared cut first), each pair as a bisection of the union of both blocks. 0 = off.
        u64 kway_rounds = 3;
        // Bisections of fewer than `small_n` vertices are cheap: they use `small_seeds` seeds (no seed budget) and
        // continue every job (no keep_fraction, exact pruning). small_n = 0 = off.
        u64 small_n = 300;
        u64 small_seeds = 8;
        // After the whole multisection: passes of QAP aware flow refinement between all pairs of adjacent PEs (each pair
        // as a bisection of the union with the distances to all other blocks as source / sink arcs, so the min cut is
        // the exact change of the QAP). 0 = off.
        u64 qap_rounds = 1;
        // only pairs of PEs whose lowest common ancestor is one of the `qap_top_levels` highest hierarchy levels are
        // refined (the pairs with the largest distances, where a move changes the QAP the most); 0 = all pairs
        u64 qap_top_levels = 1;
        // number of corridor widths of the pair refinement (of the 5 of refine_bisection)
        u64 qap_bands = 5;
        // levels below the top: -1 = same as above, otherwise these values replace kway_rounds / small_seeds /
        // refine_rounds there (the top level decides most of the QAP, the lower levels are cheap to settle)
        // multilevel top level: the graph of the top level split is contracted (heavy edge matching) until it has at
        // most ml_n vertices, split there, and refined (repair + pairwise flow refinement) on the way back. 0 = off.
        u64 ml_n = 1000;
        // vertices in a cluster weigh at most (total weight) / (ml_cap * k')
        f64 ml_cap = 20.0;
        // the lower levels use the multilevel scheme too for items of at least this many vertices (their plain
        // recursive bisection ends in one long sequential refinement of the first, large bisection). 0 = top level only.
        u64 ml_min_n = 20000;
        // multilevel per bisection (like KaHIP / IntegratedMapping): every bisection of more than 2 * ml_bisect_n vertices
        // contracts its subgraph to about ml_bisect_n vertices, runs the flow bisection there and refines the cut with
        // the corridor refinement on every level while uncontracting. 0 = off.
        u64 ml_bisect_n = 0;
        s64 low_kway_rounds = -1, low_small_seeds = 2, low_refine_rounds = -1;
        bool small_exact = true; // small bisections: keep_fraction 1 and prune_factor 1
        // seed_budget of the top hierarchy level (its few, large bisections decide most of the QAP); 0 = no limit
        u64 top_seed_budget = 0;
        // seed pairs that do not contain the first seed: only this fraction (the farthest apart) is tried; 1 = all
        f64 pair_fraction = 1.0;
        int pair_proxy = 0; // 0 = hop distance, 1 = sum of the seed ball cuts
        // move vertices out of overloaded blocks after every k'-partition (smallest cut increase first)
        bool repair = true;
        // first max flow of every seed pair with IBFS instead of BK (identical result, currently slower)
        bool ibfs = false;
        // multi-seed branch-and-bound balanced bisection (bnb_bisection.h): 0 = off, 1 = replaces the seed pair search,
        // 2 = runs after it and keeps the smaller balanced cut
        u64 bnb_mode = 0;
        u64 bnb_patience = 0; // branch and bound: stop after this many consecutive seed pairs without a better cut
        u64 bnb_no_refine = 0; // 1 = no corridor refinement after a branch and bound bisection (mode 1)
        u64 bnb_min_n = 0; // the branch and bound only runs for bisections with at least this many vertices
        u64 bnb_max_n = 0; // ... and at most this many (0 = no limit); only small bisections gain from it
        f64 bnb_ball_ratio = 0.05;
        u64 bnb_pairs = 6;
        u64 bnb_beam = 4;
        u64 bnb_states = 200;
        f64 bnb_keep = 1.0;
        // negative cycle refinement of the final k-partition (neg_cycle_refinement.h): rounds (0 = off), max cycle length
        u64 neg_cycle_rounds = 0;
        u64 neg_cycle_len = 4;
        u64 neg_cycle_steps = 4; // vertices moved by one localized search
    };

    /**
     * Initial partitioning by flow based recursive bisection.
     *
     * Multisection (highest hierarchy level first, then the next, ...) where each level is a
     * k'-partition computed by recursive bisection of the block range into two halves. Each bisection:
     *  1. picks `num_seeds` far-apart vertices (farthest point sampling on hop distance),
     *  2. for every pair (a, b) puts a into the source set and b into the sink set and
     *     solves max-flow. While the min cut is not balanced (the side weight has to be in
     *     [W - K2*lmax, K1*lmax]), the lighter side is grown by piercing vertices next to
     *     its cut (preferring vertices that do not create an augmenting path and that increase
     *     the cut the least) and the flow is augmented incrementally,
     *  3. keeps the balanced cut with minimum weight over all pairs (or the least violated one)
     *  and recurses on both sides.
     * The min cut can only grow when terminals grow, so the first balanced cut of a pair is
     * the best one of that pair.
     *
     * The flow network and the max flow are in FlowNetwork. All work buffers are AlignedArray members that only
     * ever grow, so after the first (largest) sub problem nothing is allocated or freed anymore.
     */
    class FlowBisectionPartitioner : FlowNetwork {
        // A piercing step adds about 1/PIERCE_DIVISOR of the weight that the side still lacks to reach the window
        // (at least one average vertex). Larger steps need fewer flow computations, smaller ones overshoot less.
        static constexpr weight_t PIERCE_DIVISOR = 2;

        struct Cand {
            int far_flag; // 1 if the vertex is on the other side's region
            int neg_dist; // - hop distance to the other terminal
            s64 delta; // increase of the cut when the vertex becomes a terminal of the side
            u64 rnd;
            int v;

            // best first: vertices outside the other side's tree, then the smallest cut increase, then the
            // largest distance to the other terminal
            bool operator<(const Cand &o) const {
                if (far_flag != o.far_flag) { return far_flag < o.far_flag; }
                if (delta != o.delta) { return delta < o.delta; }
                if (neg_dist != o.neg_dist) { return neg_dist < o.neg_dist; }
                if (rnd != o.rnd) { return rnd < o.rnd; }
                return v < o.v;
            }
        };

        // one (seed pair, orientation) of a bisection
        struct Job {
            int a, b; // terminals: a -> source, b -> sink
            weight_t lo, hi; // window of the source side weight
            int ia, ib; // seed indices (rows of dist_rows)
            bool mirrored;
            s64 lower; // flow after the first solve: a lower bound on the cut of this job
        };

        struct Task {
            size_t b, e; // range in the order array
            partition_t lo, hi; // block range
        };

        struct PairResult {
            bool valid = false;
            weight_t violation = std::numeric_limits<weight_t>::max();
            s64 cut = std::numeric_limits<s64>::max();
            AlignedArray<char> in_source;

            void reset() {
                valid = false;
                violation = std::numeric_limits<weight_t>::max();
                cut = std::numeric_limits<s64>::max();
            }

            // O(1), no allocation
            void swap(PairResult &o) {
                std::swap(valid, o.valid);
                std::swap(violation, o.violation);
                std::swap(cut, o.cut);
                std::swap(in_source, o.in_source);
            }
        };

        // scratch
        AlignedArray<char> owner; // marks of grow_initial_terminals, pick_seeds and collect_candidates
        AlignedArray<int> gq_s, gq_t; // BFS queues (also used by hop_distance)
        AlignedArray<Cand> cand;
        size_t cand_n = 0;
        std::vector<int> seeds;
        AlignedArray<int> tmp_dist, dist_rows; // bisect: dist_rows = n_seeds x nl
        PairResult best_res, mir_res, scr_res;
        AlignedArray<vertex_t> scratch_order; // stable partition of a range
        std::vector<weight_t> prefix, mw;
        std::vector<size_t> blk_b, blk_e; // result of kway_partition: range of every block
        AlignedArray<int> loc;
        std::vector<int> blk_of; // refine_kway: block of a vertex, -1 outside
        std::vector<Task> task_stack;
        // snapshots of the networks after the first solve of every job of a bisection
        AlignedArray<Arc> slot_arcs;
        AlignedArray<char> slot_label;
        AlignedArray<int> slot_pa;
        std::vector<Job> jobs;
        std::vector<int> job_order;
        std::vector<s64> lam; // lam[i * ns + k]: known lower bound of the min cut of seeds i and k

        std::vector<Cand> heap;
        AlignedArray<s64> cdelta;
        AlignedArray<u64> crnd;
        char pq_side = 0, pq_other = 0;
        const int *pq_dist = nullptr;
        std::mt19937_64 rng;
        u64 pair_salt = 0;
    public:
        // helper instances for the parallel pairwise refinement of refine_kway: pair refinements run on
        // (*helpers)[helper_off + t] for t < helper_threads. nullptr / 1 thread: sequential on this instance.
        std::vector<std::unique_ptr<FlowBisectionPartitioner> > *helpers = nullptr;
        size_t helper_off = 0, helper_threads = 1;
    private:
        bool prune = true;
        f64 init_fraction = 0.1;
        f64 prune_factor = 1.0;
        f64 keep_fraction = 1.0;
        size_t bound_jobs = 0;
        size_t seed_budget = 0;
        size_t seed_pool = 1;
        size_t refine_rounds = 0;
        f64 refine_band = 0.1;
        size_t contract_min_n = 0;
        size_t pierce_min_v = 1;
        size_t kway_rounds = 0;
        size_t max_bands = 5;
        bool use_ibfs = false;
        u64 bnb_mode = 0;
        size_t bnb_min_n = 0, bnb_max_n = 0;
        bool bnb_no_refine = false;
        BnbBisection::Params bnb_params;
        BnbBisection bnb;
        u64 bnb_states_total = 0;
        bool repair = true;
        f64 pair_fraction = 1.0;
        int pair_proxy = 0; // 0 = hop distance, 1 = sum of the seed ball cuts
        size_t small_n = 0, small_seeds = 0;
        bool small_exact = true;
        // corridor refinement on the contracted network (contract_min_n)
        FlowNetwork sub_net;
        AlignedArray<int> sub_idx;
        AlignedArray<char> sub_mark;
        AlignedArray<s64> sub_capS, sub_capT;
        PairResult sub_res;
        AlignedArray<int> ref_q, ref_q2, ref_d, ref_d1, ref_d2;
        AlignedArray<char> ref_core;
        std::vector<std::pair<int, int> > far_top; // (distance, vertex), farthest first

        /// network of the vertices verts[0, cnt) (loc must be set for them) and the buffers of the partitioner
        void setup_network(const CSRGraph &g, const vertex_t *verts, const int cnt,
                           const s64 *pen_s = nullptr, const s64 *pen_t = nullptr, const s64 scale = 1) {
            build_network(g, verts, cnt, loc.get_ptr(), pen_s, pen_t, scale);
            owner.initialize(N);
            gq_s.initialize(N);
            gq_t.initialize(N);
            cand.initialize(N);
            cdelta.initialize(N);
            crnd.initialize(N);
            tmp_dist.initialize(N);
        }

        // hop distance inside the sub graph, unreachable = large; dist has nl entries
        void hop_distance(const int src, int *dist) {
            constexpr int FAR = 1 << 29;
            std::fill_n(dist, nl, FAR);
            int qh = 0, qt = 0;
            dist[src] = 0;
            gq_s[qt++] = src;
            while (qh < qt) {
                const int u = gq_s[qh++];
                for (int i = first[u]; i < first[u + 1]; ++i) {
                    const int v = arcs[i].to;
                    if (v < nl && dist[v] == FAR) {
                        dist[v] = dist[u] + 1;
                        gq_s[qt++] = v;
                    }
                }
            }
        }

        static weight_t violation(const weight_t a, const weight_t lo, const weight_t hi) {
            if (a < lo) { return lo - a; }
            if (a > hi) { return a - hi; }
            return 0;
        }

        // Initial candidates to pierce into one side: vertices next to the side's current region that are not
        // terminals yet, with their score (see Cand).
        // how much the cut grows when w (outside of the side) becomes a terminal of `side`: its edges to the rest
        // become cut edges, its edges into the side stop being cut
        s64 cut_increase(const int w, const char side) const {
            s64 d = 0;
            for (int i = first[w]; i < first[w + 1]; ++i) {
                d += label[arcs[i].to] == side ? -base_arcs[i].cap : base_arcs[i].cap;
            }
            return d;
        }

        void collect_candidates(const char side, const char other_side, const int *dist_other) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "collect_candidates");
            cand_n = 0;
            std::fill_n(owner.get_ptr(), nl, 0); // candidates already collected
            for (int v = 0; v < nl; ++v) {
                if (label[v] != side) { continue; }
                for (int i = first[v]; i < first[v + 1]; ++i) {
                    const int w = arcs[i].to;
                    if (w >= nl || label[w] == side || is_terminal(w) || owner[w]) { continue; }
                    owner[w] = 1;
                    cand[cand_n++] = Cand{label[w] == other_side ? 1 : 0, -dist_other[w], cut_increase(w, side), rng(), w};
                }
            }
            if (cand_n == 0) {
                // disconnected: any free vertex
                for (int w = 0; w < nl; ++w) {
                    if (label[w] == side || is_terminal(w)) { continue; }
                    cand[cand_n++] = Cand{label[w] == other_side ? 1 : 0, -dist_other[w], cut_increase(w, side), rng(), w};
                }
            }
            pq_side = side;
            pq_other = other_side;
            pq_dist = dist_other;
            for (size_t ci = 0; ci < cand_n; ++ci) {
                cdelta[cand[ci].v] = cand[ci].delta;
                crnd[cand[ci].v] = cand[ci].rnd;
            }
        }

        // Pierces vertices into the side until `batch` weight is added without exceeding max_side. The frontier is
        // dynamic: when a vertex joins the side, the cut increase of its neighbours changes and new vertices become
        // adjacent. Min-heap with lazy deletion (an entry is stale if its score differs from the current score).
        bool pierce(const bool source_side, const weight_t side_w, const weight_t max_side, const weight_t batch,
                    const weight_t need) {
            const char side = pq_side;
            weight_t added = 0;
            size_t count = 0;
            bool any = false;
            auto greater = [](const Cand &a, const Cand &b) { return b < a; };
            heap.assign(cand.get_ptr(), cand.get_ptr() + cand_n);
            std::make_heap(heap.begin(), heap.end(), greater);
            while (!heap.empty()) {
                std::pop_heap(heap.begin(), heap.end(), greater);
                const Cand c = heap.back();
                heap.pop_back();
                const int w = c.v;
                if (label[w] == side || is_terminal(w) || c.delta != cdelta[w]) { continue; }
                if (side_w + added + vw[w] > max_side) { continue; }
                if (source_side) {
                    bk_add_source(w);
                } else {
                    bk_add_sink(w);
                }
                added += vw[w];
                ++count;
                any = true;
                // the side reaches its window: no more vertices are needed, whatever the minimum is
                if (pierce_min_v > 1 && side_w + added >= need) { break; }
                if (added >= batch && count >= pierce_min_v) { break; }
                for (int i = first[w]; i < first[w + 1]; ++i) {
                    const int x = arcs[i].to;
                    if (label[x] == side || is_terminal(x)) { continue; }
                    if (!owner[x]) {
                        owner[x] = 1;
                        crnd[x] = rng();
                    }
                    const s64 d = cut_increase(x, side);
                    cdelta[x] = d;
                    heap.push_back(Cand{label[x] == pq_other ? 1 : 0, -pq_dist[x], d, crnd[x], x});
                    std::push_heap(heap.begin(), heap.end(), greater);
                }
            }
            return any;
        }

        // Grows the terminals from a and b by alternating BFS (lighter side first) until both reach
        // `target` weight (bounded by what the window allows) or no vertex is left to claim.
        void grow_initial_terminals(const int a, const int b, const weight_t target_s, const weight_t target_t) {
            std::fill_n(owner.get_ptr(), nl, 0);
            size_t ns = 0, nt = 0;
            gq_s[ns++] = a;
            gq_t[nt++] = b;
            size_t hs = 0, ht = 0;
            owner[a] = 1;
            owner[b] = 2;
            weight_t ws = vw[a], wt = vw[b];
            while (true) {
                const bool s_open = ws < target_s && hs < ns;
                const bool t_open = wt < target_t && ht < nt;
                if (!s_open && !t_open) { break; }
                const bool take_s = s_open && (!t_open || ws <= wt);
                AlignedArray<int> &q = take_s ? gq_s : gq_t;
                size_t &qn = take_s ? ns : nt;
                size_t &h = take_s ? hs : ht;
                const int u = q[h++];
                for (int i = first[u]; i < first[u + 1]; ++i) {
                    const int v = arcs[i].to;
                    if (v >= nl || owner[v]) { continue; }
                    if (take_s ? (ws + vw[v] > target_s) : (wt + vw[v] > target_t)) { continue; }
                    owner[v] = take_s ? 1 : 2;
                    q[qn++] = v;
                    (take_s ? ws : wt) += vw[v];
                }
            }
            for (int v = 0; v < nl; ++v) {
                if (label[v] == 0 && owner[v] != 0) { set_terminal(v, (char) owner[v]); }
            }
        }

        // Sets up the network of a job (terminals a, b pre-grown), solves the first max flow and saves the
        // network in `slot`. The flow value is a lower bound for the cut the job can end with.
        // `limit`: the first solve stops once its flow reaches it (the job is pruned then: lower >= limit)
        void prepare_job(Job &j, const int slot, const s64 limit = INF) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "prepare_job");
            std::memcpy(arcs.get_ptr(), base_arcs.get_ptr(), na * sizeof(Arc));
            reset_trees();
            set_terminal(j.a, 1);
            set_terminal(j.b, 2);
            if (init_fraction > 0.0) {
                const weight_t target = (weight_t) (init_fraction * (f64) total_w);
                grow_initial_terminals(j.a, j.b, std::min(target, j.hi), std::min(target, total_w - j.lo));
            }
            if (use_ibfs) {
                j.lower = ibfs_maxflow(limit);
            } else {
                bk_start();
                flow_tag = "flow_first";
                j.lower = bk_maxflow(limit);
            }
            if (j.lower >= limit) { return; }
            std::memcpy(slot_label.get_ptr() + (size_t) slot * N, label.get_ptr(), N);
            std::memcpy(slot_pa.get_ptr() + (size_t) slot * N, pa.get_ptr(), N * sizeof(int));
            std::memcpy(slot_arcs.get_ptr() + (size_t) slot * na, arcs.get_ptr(), na * sizeof(Arc));
        }

        // snapshot of the mirrored job (b, a) from the state of the solved job (a, b) that is still in the
        // working arrays
        void make_mirror_snapshot(const Job &j, Job &jm, const int slot) {
            jm.lower = j.lower;
            Arc *da = slot_arcs.get_ptr() + (size_t) slot * na;
            for (size_t e = 0; e < na; ++e) {
                da[e].to = arcs[e].to;
                da[e].rev = arcs[e].rev;
                da[e].cap = arcs[arcs[e].rev].cap;
            }
            char *dl = slot_label.get_ptr() + (size_t) slot * N;
            for (int v = 0; v < N; ++v) { dl[v] = label[v] ? (char) (3 - label[v]) : 0; }
            std::memcpy(slot_pa.get_ptr() + (size_t) slot * N, pa.get_ptr(), N * sizeof(int));
        }

        // Continues a job from its snapshot: pierce the lighter side until the cut is balanced.
        // The result is merged into `best` (scr_res is used as scratch).
        void run_job(const Job &j, const int slot, const int *dist_a, const int *dist_b, PairResult &best,
                     const s64 cut_bound = INF) {
            const int a = j.a, b = j.b;
            rng.seed(pair_salt ^ ((u64) a * 1000003ULL + (u64) b * 7919ULL + 17));
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "run_pair");
            std::memcpy(arcs.get_ptr(), slot_arcs.get_ptr() + (size_t) slot * na, na * sizeof(Arc));
            std::memcpy(label.get_ptr(), slot_label.get_ptr() + (size_t) slot * N, N);
            std::memcpy(pa.get_ptr(), slot_pa.get_ptr() + (size_t) slot * N, N * sizeof(int));
            std::fill_n(isact.get_ptr(), N, 0);
            act_h = act_t = 0;
            orph_n = 0;
            continue_job(j.lo, j.hi, j.lower, dist_a, dist_b, best, cut_bound);
        }

        // Continues from a solved max flow (value flow0, trees and residual network in the working arrays): pierces
        // the lighter side until the cut is balanced; the result is merged into `best`.
        void continue_job(const weight_t lo, const weight_t hi, const s64 flow0, const int *dist_a, const int *dist_b,
                          PairResult &best, const s64 cut_bound) {
            const weight_t avg_w = std::max<weight_t>(1, total_w / std::max(1, nl));
            s64 flow = flow0;
            PairResult &cur = scr_res;
            cur.reset();

            for (int iter = 0; iter < nl + 2; ++iter) {
                flow_tag = "flow_pierce";
                flow += bk_maxflow(cut_bound - flow);
                // the cut never shrinks when terminals grow: this pair cannot beat a known feasible cut
                if (flow >= cut_bound) { return; }

                weight_t w_rs = 0, w_ct = 0;
                for (int v = 0; v < nl; ++v) {
                    if (label[v] == 1) { w_rs += vw[v]; }
                    if (label[v] == 2) { w_ct += vw[v]; }
                }
                const weight_t a1 = w_rs; // source closest cut
                const weight_t a2 = total_w - w_ct; // sink closest cut
                const weight_t v1 = violation(a1, lo, hi);
                const weight_t v2 = violation(a2, lo, hi);
                const weight_t v = std::min(v1, v2);

                if (!cur.valid || v < cur.violation) {
                    cur.valid = true;
                    cur.violation = v;
                    cur.cut = flow;
                    cur.in_source.initialize(nl);
                    if (v1 <= v2) {
                        for (int x = 0; x < nl; ++x) { cur.in_source[x] = label[x] == 1; }
                    } else {
                        for (int x = 0; x < nl; ++x) { cur.in_source[x] = label[x] != 2; }
                    }
                }
                if (v == 0) { break; }

                // decide which side to grow
                bool grow_source;
                if (a1 > hi) {
                    grow_source = false; // source region alone is too heavy
                } else if (a2 < lo) {
                    grow_source = true; // sink region alone is too heavy
                } else {
                    grow_source = w_rs <= w_ct;
                }

                bool done = false;
                for (int attempt = 0; attempt < 2 && !done; ++attempt) {
                    if (grow_source) {
                        const weight_t deficit = std::max<weight_t>(1, lo - w_rs);
                        collect_candidates(1, 2, dist_b);
                        done = pierce(true, w_rs, hi, std::max(avg_w, deficit / PIERCE_DIVISOR), lo);
                    } else {
                        const weight_t deficit = std::max<weight_t>(1, (total_w - hi) - w_ct);
                        collect_candidates(2, 1, dist_a);
                        done = pierce(false, w_ct, total_w - lo, std::max(avg_w, deficit / PIERCE_DIVISOR), total_w - hi);
                    }
                    grow_source = !grow_source;
                }
                if (!done) { break; }
            }

            if (cur.valid) { merge(best, cur); }
        }

        // keeps the better of the two results in best (less violation, then smaller cut)
        static void merge(PairResult &best, PairResult &cur) {
            const bool better = !best.valid
                                || cur.violation < best.violation
                                || (cur.violation == best.violation && cur.cut < best.cut);
            if (better) { best.swap(cur); }
        }

        s64 bound(const PairResult &best) const {
            return (prune && best.valid && best.violation == 0) ? (s64) ((f64) best.cut * prune_factor) : INF;
        }

        // Continues a prepared job and merges its cut into best_res. Jobs whose first flow already reaches the
        // prune bound are dropped.
        void run_slot(const int slot) {
            const Job &job = jobs[slot];
            const s64 cb = bound(best_res);
            if (job.lower >= cb) { return; } // cannot beat the best feasible cut
            const int *da = dist_rows.get_ptr() + (size_t) job.ia * (size_t) nl;
            const int *db = dist_rows.get_ptr() + (size_t) job.ib * (size_t) nl;
            if (!job.mirrored) {
                run_job(job, slot, da, db, best_res, cb);
                return;
            }
            mir_res.reset();
            run_job(job, slot, da, db, mir_res, cb);
            if (mir_res.valid) {
                for (int x = 0; x < nl; ++x) { mir_res.in_source[x] = !mir_res.in_source[x]; }
                merge(best_res, mir_res);
            }
        }

        // a random one of the seed_pool vertices (not yet a seed) with the largest distance d; -1 if none is left
        int pick_far(const int *d) {
            far_top.clear();
            for (int v = 0; v < nl; ++v) {
                if (owner[v]) { continue; }
                if (far_top.size() == seed_pool && d[v] <= far_top.back().first) { continue; }
                auto it = far_top.begin();
                while (it != far_top.end() && it->first >= d[v]) { ++it; }
                far_top.insert(it, {d[v], v});
                if (far_top.size() > seed_pool) { far_top.pop_back(); }
            }
            if (far_top.empty()) { return -1; }
            return far_top.size() == 1 ? far_top[0].second : far_top[rng() % far_top.size()].second;
        }

        /// farthest point sampling on the hop distance; fills seeds and dist_rows, returns the number of seeds
        int pick_seeds(const u64 num_seeds) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "seed_selection");
            const int n_seeds = (int) std::min<u64>(std::max<u64>(2, num_seeds), (u64) nl);
            seeds.resize(n_seeds);
            dist_rows.initialize((size_t) n_seeds * (size_t) nl);
            int ns = 0;
            hop_distance((int) (rng() % (u64) nl), tmp_dist.get_ptr());
            std::fill_n(owner.get_ptr(), nl, 0);
            int s0 = pick_far(tmp_dist.get_ptr());
            // tmp_dist now holds the distance to the nearest seed, owner marks the seeds
            std::fill_n(tmp_dist.get_ptr(), nl, std::numeric_limits<int>::max());
            int next = s0;
            while (ns < n_seeds) {
                int *row = dist_rows.get_ptr() + (size_t) ns * (size_t) nl;
                seeds[ns++] = next;
                owner[next] = 1;
                hop_distance(next, row);
                for (int v = 0; v < nl; ++v) { tmp_dist[v] = std::min(tmp_dist[v], row[v]); }
                const int arg = pick_far(tmp_dist.get_ptr());
                if (arg < 0) { break; }
                next = arg;
            }
            return ns;
        }

        // cut of the BFS ball of weight init_fraction * total_w around v (proxy for how cheap it is to separate v)
        s64 ball_cut(const int v0) {
            const weight_t target = std::max<weight_t>(1, (weight_t) (init_fraction * (f64) total_w));
            std::vector<char> in(nl, 0);
            std::vector<int> q;
            q.push_back(v0);
            in[v0] = 1;
            weight_t w = 0;
            for (size_t h = 0; h < q.size() && w < target; ++h) {
                const int u = q[h];
                w += vw[u];
                for (int i = first[u]; i < first[u + 1]; ++i) {
                    const int x = arcs[i].to;
                    if (x < nl && !in[x]) { in[x] = 1; q.push_back(x); }
                }
            }
            // vertices queued but beyond the target weight are not part of the ball
            const size_t ball_n = [&]() { weight_t a = 0; size_t c = 0; while (c < q.size() && a < target) { a += vw[q[c]]; ++c; } return c; }();
            for (size_t h = ball_n; h < q.size(); ++h) { in[q[h]] = 0; }
            s64 cut = 0;
            for (size_t h = 0; h < ball_n; ++h) {
                const int u = q[h];
                for (int i = first[u]; i < first[u + 1]; ++i) { if (arcs[i].to < nl && !in[arcs[i].to]) { cut += base_arcs[i].cap; } }
            }
            return cut;
        }

        /// all jobs: every seed pair, and the other orientation if the sides differ (seeds[j] must end up in the
        /// first part: source side weight window mirrored). Allocates the snapshot slots.
        size_t make_jobs(const weight_t lo, const weight_t hi, const bool symmetric, const int ns) {
            const size_t max_jobs = (size_t) ns * (size_t) (ns - 1);
            jobs.resize(max_jobs);
            job_order.resize(max_jobs);
            size_t nj = 0;
            // pairs without the first seed: only the pair_fraction best ones, ranked by a cheap proxy of their cut:
            // pair_proxy 0: hop distance (farther is better); 1: sum of the cuts of the BFS balls around both seeds
            std::vector<s64> pscore;
            s64 thr = 0;
            bool has_thr = false;
            auto score = [&](const int i, const int j) -> s64 {
                if (pair_proxy == 0) { return -(s64) dist_rows[(size_t) i * (size_t) nl + (size_t) seeds[j]]; }
                return pscore[i] + pscore[j];
            };
            if (pair_fraction < 1.0 && ns > 2) {
                if (pair_proxy != 0) { pscore.resize(ns); for (int i = 0; i < ns; ++i) { pscore[i] = ball_cut(seeds[i]); } }
                std::vector<s64> ds;
                for (int i = 1; i < ns; ++i) {
                    for (int j = i + 1; j < ns; ++j) { ds.push_back(score(i, j)); }
                }
                std::sort(ds.begin(), ds.end());
                const size_t keep_pairs = std::max<size_t>(1, (size_t) std::ceil(pair_fraction * (f64) ds.size()));
                thr = ds[std::min(keep_pairs, ds.size()) - 1];
                has_thr = true;
            }
            for (int i = 0; i < ns; ++i) {
                for (int j = i + 1; j < ns; ++j) {
                    if (i > 0 && has_thr && score(i, j) > thr) { continue; }
                    jobs[nj++] = Job{seeds[i], seeds[j], lo, hi, i, j, false, 0};
                    if (!symmetric) { jobs[nj++] = Job{seeds[j], seeds[i], total_w - hi, total_w - lo, j, i, true, 0}; }
                }
            }
            slot_arcs.initialize(nj * na);
            slot_label.initialize(nj * (size_t) N);
            slot_pa.initialize(nj * (size_t) N);
            return nj;
        }

        // index in job_order[0, m) of the job with the smallest lower bound
        size_t best_ranked(const size_t m) const {
            size_t b = 0;
            for (size_t x = 1; x < m; ++x) { if (jobs[job_order[x]].lower < jobs[job_order[b]].lower) { b = x; } }
            return b;
        }

        /**
         * Solves the first max flow of the jobs; job_order[0, m) are the jobs that still have to be ranked.
         *  - The jobs of the star around seed 0 (all pairs with seed 0) are solved completely, the best of them is
         *    run at once (returned in ran_slot): its cut bounds all later first solves, which stop as soon as their
         *    flow reaches the prune bound.
         *  - Transitivity of min cuts: lambda(i,k) >= min(lambda(i,j), lambda(j,k)) for disjoint terminal sets. A
         *    pair whose bound already reaches the prune bound is not solved at all (it would be dropped anyway).
         *  - The mirrored job of a pair has the same pre-grown balls (if the ball fits both windows), and the
         *    reversed flow of a max flow is a max flow with source and sink swapped: its snapshot is derived from
         *    the first one (residual capacities exchanged with the reverse arcs, tree labels swapped, the parent
         *    arcs stay valid).
         */
        size_t prepare_jobs(const size_t nj, const int ns, const bool symmetric, const bool can_mirror,
                            int &ran_slot) {
            const size_t star = bound_jobs > 0 ? (size_t) (ns - 1) * (symmetric ? 1 : 2) : 0;
            const bool pair_sym = symmetric || can_mirror;
            lam.assign((size_t) ns * (size_t) ns, (s64) -1);
            auto lam_at = [&](const int i, const int k) -> s64 & { return lam[(size_t) i * ns + k]; };

            size_t m = 0;
            ran_slot = -1;
            for (size_t q = 0; q < nj; ++q) {
                const bool bounded = star > 0 && q >= star;
                if (star > 0 && q == star) {
                    ran_slot = job_order[best_ranked(m)];
                    run_slot(ran_slot);
                }
                Job &job = jobs[q];
                const s64 lim = bounded ? bound(best_res) : INF;
                if (bounded && pair_sym && lim != INF) {
                    s64 lb = -1;
                    for (int x = 0; x < ns; ++x) {
                        const s64 u = lam_at(job.ia, x), w = lam_at(x, job.ib);
                        if (u >= 0 && w >= 0) { lb = std::max(lb, std::min(u, w)); }
                    }
                    if (lb >= lim) {
                        job.lower = lb;
                        lam_at(job.ia, job.ib) = lam_at(job.ib, job.ia) = lb;
                        job_order[m++] = (int) q;
                        if (can_mirror && !job.mirrored && q + 1 < nj) {
                            jobs[q + 1].lower = lb;
                            job_order[m++] = (int) (q + 1);
                            ++q;
                        }
                        continue;
                    }
                }
                prepare_job(job, (int) q, lim);
                if (pair_sym) { lam_at(job.ia, job.ib) = lam_at(job.ib, job.ia) = job.lower; }
                job_order[m++] = (int) q;
                if (can_mirror && !job.mirrored && q + 1 < nj) {
                    if (job.lower < lim) {
                        make_mirror_snapshot(job, jobs[q + 1], (int) q + 1);
                    } else {
                        jobs[q + 1].lower = job.lower;
                    }
                    job_order[m++] = (int) (q + 1);
                    ++q;
                }
            }
            if (star > 0 && ran_slot < 0) { // fewer jobs than the star
                ran_slot = job_order[best_ranked(m)];
                run_slot(ran_slot);
            }
            if (ran_slot >= 0) { // already run: leave it out of the ranking
                for (size_t x = 0; x < m; ++x) { if (job_order[x] == ran_slot) { job_order[x] = job_order[--m]; break; } }
            }
            return m;
        }

        // hop distance from the vertices with mark[v] == m (several sources); order (optional) gets the visit order
        void multi_hop_distance(const char *mark, const char m, int *dist, int *order) {
            constexpr int FAR = 1 << 29;
            std::fill_n(dist, nl, FAR);
            int qh = 0, qt = 0;
            for (int v = 0; v < nl; ++v) { if (mark[v] == m) { dist[v] = 0; order[qt++] = v; } }
            while (qh < qt) {
                const int u = order[qh++];
                for (int i = first[u]; i < first[u + 1]; ++i) {
                    const int v = arcs[i].to;
                    if (v < nl && dist[v] == FAR) {
                        dist[v] = dist[u] + 1;
                        order[qt++] = v;
                    }
                }
            }
        }

        // One round of the corridor refinement on the contracted network: side[v] = 1 / 2 are the terminals of the source
        // / sink side, 0 the free corridor. All source terminals (and the outside node nl) become one node S, all sink
        // terminals one node T; parallel arcs are merged, so the network has only the corridor and two more nodes.
        // The max flow, the piercing and the result are the same as on the full network (the terminals are roots of
        // their search trees anyway). Returns 0: the flow reaches `before` (no better cut), 1: solved but the balanced
        // cut found is not better, 2: best_res improved. Needs ref_d (distance to the cut) of the full network.
        int refine_contracted(const char *side, const weight_t lo, const weight_t hi, const s64 before) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "refine_contracted");
            const int n_full = nl;
            sub_idx.initialize(n_full);
            int c = 0;
            for (int v = 0; v < n_full; ++v) { sub_idx[v] = side[v] == 0 ? c++ : -1; }
            const int S = c, T = c + 1, ns = c + 2;
            FlowNetwork &sn = sub_net;
            sn.nl = ns;
            sn.N = ns;
            sn.total_w = total_w;
            sn.vw.initialize(ns);
            sn.deg_buf.initialize(ns);
            sn.pos_buf.initialize(ns);
            sn.first.initialize(ns + 1);
            sub_capS.initialize(ns);
            sub_capT.initialize(ns);
            weight_t ws = 0, wt = 0;
            size_t cntS = 0, cntT = 0;
            for (int v = 0; v < n_full; ++v) {
                if (side[v] == 1) { ws += vw[v]; continue; }
                if (side[v] == 2) { wt += vw[v]; continue; }
                const int u = sub_idx[v];
                sn.vw[u] = vw[v];
                s64 cs = 0, ct = 0;
                int d = 0;
                for (int i = first[v]; i < first[v + 1]; ++i) {
                    const int q = base_arcs[i].to;
                    const s64 cap = base_arcs[i].cap;
                    if (q >= n_full) {
                        if (q == n_full) { cs += cap; } else { ct += cap; }
                    } else if (side[q] == 0) {
                        ++d;
                    } else if (side[q] == 1) {
                        cs += cap;
                    } else {
                        ct += cap;
                    }
                }
                sub_capS[u] = cs;
                sub_capT[u] = ct;
                cntS += cs > 0;
                cntT += ct > 0;
                sn.deg_buf[u] = d + (cs > 0) + (ct > 0);
            }
            sn.vw[S] = ws;
            sn.vw[T] = wt;
            // weight of the arcs between the two terminal sets (they are a flow of S -> T by themselves)
            s64 X = 0;
            for (int v = 0; v < n_full; ++v) {
                if (side[v] == 0 || ref_d[v] != 0) { continue; }
                for (int i = first[v]; i < first[v + 1]; ++i) {
                    const int q = base_arcs[i].to;
                    if (q < n_full && side[v] == 1 && side[q] == 2) { X += base_arcs[i].cap; }
                }
            }
            if (N > n_full) {
                for (int i = first[n_full]; i < first[n_full + 1]; ++i) { if (side[base_arcs[i].to] == 2) { X += base_arcs[i].cap; } }
                for (int i = first[n_full + 1]; i < first[n_full + 2]; ++i) { if (side[base_arcs[i].to] == 1) { X += base_arcs[i].cap; } }
            }
            sn.deg_buf[S] = (int) cntS + (X > 0);
            sn.deg_buf[T] = (int) cntT + (X > 0);
            sn.first[0] = 0;
            for (int i = 0; i < ns; ++i) { sn.first[i + 1] = sn.first[i] + sn.deg_buf[i]; }
            sn.na = (size_t) sn.first[ns];
            sn.arcs.initialize(sn.na);
            sn.base_arcs.initialize(sn.na);
            for (int i = 0; i < ns; ++i) { sn.pos_buf[i] = sn.first[i]; }
            for (int v = 0; v < n_full; ++v) {
                if (side[v] != 0) { continue; }
                const int u = sub_idx[v];
                for (int i = first[v]; i < first[v + 1]; ++i) {
                    const int q = base_arcs[i].to;
                    if (q >= n_full || side[q] != 0) { continue; }
                    const int w = sub_idx[q];
                    if (w < u) { continue; } // each undirected edge once
                    const s64 cap = base_arcs[i].cap;
                    const int a = sn.pos_buf[u]++, b = sn.pos_buf[w]++;
                    sn.arcs[a] = {w, b, cap};
                    sn.arcs[b] = {u, a, cap};
                }
                if (sub_capS[u] > 0) {
                    const int a = sn.pos_buf[u]++, b = sn.pos_buf[S]++;
                    sn.arcs[a] = {S, b, sub_capS[u]};
                    sn.arcs[b] = {u, a, sub_capS[u]};
                }
                if (sub_capT[u] > 0) {
                    const int a = sn.pos_buf[u]++, b = sn.pos_buf[T]++;
                    sn.arcs[a] = {T, b, sub_capT[u]};
                    sn.arcs[b] = {u, a, sub_capT[u]};
                }
            }
            if (X > 0) {
                const int a = sn.pos_buf[S]++, b = sn.pos_buf[T]++;
                sn.arcs[a] = {T, b, X};
                sn.arcs[b] = {S, a, X};
            }
            std::memcpy(sn.base_arcs.get_ptr(), sn.arcs.get_ptr(), sn.na * sizeof(Arc));
            sn.label.initialize(ns, 0);
            sn.isact.initialize(ns, 0);
            sn.pa.initialize(ns, -1);
            sn.act.initialize(ns + 1);
            sn.orph.initialize(ns);
            sn.verified.initialize(ns, Verified{0, 0});
            sn.bk_time = 0;

            swap_state(sn); // this = contracted network
            reset_trees();
            set_terminal(S, 1);
            set_terminal(T, 2);
            bk_activate(S);
            bk_activate(T);
            flow_tag = "flow_corr_contr";
            const s64 flow = bk_maxflow(before);
            if (flow >= before) {
                swap_state(sn);
                return 0;
            }
            sub_mark.initialize(ns, 0);
            sub_mark[S] = 1;
            sub_mark[T] = 2;
            multi_hop_distance(sub_mark.get_ptr(), 1, ref_d1.get_ptr(), ref_q2.get_ptr());
            multi_hop_distance(sub_mark.get_ptr(), 2, ref_d2.get_ptr(), ref_q2.get_ptr());
            sub_res.reset();
            continue_job(lo, hi, flow, ref_d1.get_ptr(), ref_d2.get_ptr(), sub_res, before);
            swap_state(sn);
            if (!(sub_res.valid && sub_res.violation == 0 && sub_res.cut < before)) { return 1; }
            best_res.in_source.initialize(nl);
            for (int v = 0; v < nl; ++v) {
                best_res.in_source[v] = side[v] == 1 ? 1 : (side[v] == 2 ? 0 : sub_res.in_source[sub_idx[v]]);
            }
            best_res.valid = true;
            best_res.violation = 0;
            best_res.cut = sub_res.cut;
            return 2;
        }

        // Flow refinement of best_res (feasible): free a corridor around the cut, make the rest of both sides
        // terminal and solve again. See FlowBisectionConfiguration::refine_rounds.
        void refine_bisection(const weight_t lo, const weight_t hi) {
            if (refine_rounds == 0 || !best_res.valid || best_res.violation != 0 || best_res.cut <= 0 || nl < 4) { return; }
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "refine_bisection");
            ref_q.initialize(N);
            ref_q2.initialize(N);
            ref_d.initialize(N);
            ref_d1.initialize(N);
            ref_d2.initialize(N);
            ref_core.initialize(N);
            AlignedArray<char> &side = ref_core; // 1 source side, 2 sink side (before the corridor is cut out)
            // corridor widths: tried from narrow to wide; after an improvement start again with the narrowest one
            static constexpr f64 BAND_FACTORS[] = {0.2, 0.5, 1.0, 2.0, 4.0};
            const size_t N_BANDS = std::min<size_t>(max_bands, sizeof(BAND_FACTORS) / sizeof(BAND_FACTORS[0]));
            size_t band_idx = 0;
            f64 f = refine_band * BAND_FACTORS[0];
            size_t improvements = 0;
            auto next_band = [&]() { f = ++band_idx < N_BANDS ? refine_band * BAND_FACTORS[band_idx] : 2.0; };
            // ref_q holds the vertices ordered by their distance to the cut (BFS from the boundary). It only depends on
            // best_res, so it is reused by the next widths until the cut improves.
            bool order_valid = false;
            int order_n = 0;
            while (improvements < refine_rounds && f < 0.95 && best_res.cut > 0) {
                for (int v = 0; v < nl; ++v) { side[v] = best_res.in_source[v] ? 1 : 2; }
                if (!order_valid) {
                    // boundary vertices: sources of the BFS that orders the vertices by distance to the cut
                    int qt = 0;
                    for (int v = 0; v < nl; ++v) {
                        for (int i = first[v]; i < first[v + 1]; ++i) {
                            if (arcs[i].to < nl && side[arcs[i].to] != side[v]) { ref_q[qt++] = v; break; }
                        }
                    }
                    if (qt == 0) { return; }
                    std::fill_n(ref_d.get_ptr(), nl, 1 << 29);
                    for (int x = 0; x < qt; ++x) { ref_d[ref_q[x]] = 0; }
                    for (int qh = 0; qh < qt; ++qh) {
                        const int u = ref_q[qh];
                        for (int i = first[u]; i < first[u + 1]; ++i) {
                            const int v = arcs[i].to;
                            if (v < nl && ref_d[v] == (1 << 29)) { ref_d[v] = ref_d[u] + 1; ref_q[qt++] = v; }
                        }
                    }
                    order_n = qt;
                    order_valid = true;
                }
                // corridor = the closest vertices up to f * total weight; terminals = the rest of each side
                const f64 corridor_w = f * (f64) total_w;
                weight_t acc = 0;
                for (int x = 0; x < order_n && (f64) acc < corridor_w; ++x) {
                    acc += vw[ref_q[x]];
                    side[ref_q[x]] = 0;
                }
                int n1 = 0, n2 = 0;
                for (int v = 0; v < nl; ++v) { n1 += side[v] == 1; n2 += side[v] == 2; }
                if (n1 == 0 || n2 == 0) { next_band(); continue; }

                if (contract_min_n > 0 && (size_t) nl >= contract_min_n) {
                    const s64 before_c = best_res.cut;
                    rng.seed(pair_salt ^ (0x9E3779B97F4A7C15ULL * (improvements + 1)));
                    if (refine_contracted(side.get_ptr(), lo, hi, before_c) == 2) {
                        ++improvements;
                        band_idx = 0;
                        f = refine_band * BAND_FACTORS[0];
                        order_valid = false;
                    } else {
                        next_band();
                    }
                    continue;
                }

                std::memcpy(arcs.get_ptr(), base_arcs.get_ptr(), na * sizeof(Arc));
                reset_trees();
                for (int v = 0; v < nl; ++v) { if (side[v]) { set_terminal(v, side[v]); } }
                if (N > nl) { set_terminal(nl, 1); set_terminal(nl + 1, 2); }
                bk_start();
                const s64 before = best_res.cut;
                flow_tag = "flow_corr_full";
                const s64 flow = bk_maxflow(before);
                if (flow >= before) { next_band(); continue; }
                // only needed to guide the piercing of an improving attempt
                multi_hop_distance(side.get_ptr(), 1, ref_d1.get_ptr(), ref_q2.get_ptr());
                multi_hop_distance(side.get_ptr(), 2, ref_d2.get_ptr(), ref_q2.get_ptr());
                rng.seed(pair_salt ^ (0x9E3779B97F4A7C15ULL * (improvements + 1)));
                continue_job(lo, hi, flow, ref_d1.get_ptr(), ref_d2.get_ptr(), best_res, before);
                if (best_res.valid && best_res.violation == 0 && best_res.cut < before) {
                    ++improvements;
                    band_idx = 0;
                    f = refine_band * BAND_FACTORS[0];
                    order_valid = false;
                } else {
                    next_band();
                }
            }
        }

        // splits the sub problem; afterwards best_res.in_source[v] = 1 if local vertex v belongs to the first part
        /// multi-seed branch and bound on the network of this item; on success best_res holds the bisection
        bool bisect_bnb(const weight_t lo, const weight_t hi, const bool symmetric, const s64 upper_bound = INF) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "bnb");
            std::vector<int> a_to(na), a_rev(na), a_first(nl + 1);
            std::vector<s64> a_cap(na);
            for (int v = 0; v <= nl; ++v) { a_first[v] = first[v]; }
            for (size_t i = 0; i < na; ++i) {
                a_to[i] = base_arcs[i].to;
                a_rev[i] = base_arcs[i].rev;
                a_cap[i] = base_arcs[i].cap;
            }
            std::vector<char> in_s;
            s64 cost = 0;
            u64 states = 0;
            const bool ok = bnb.solve(nl, a_first.data(), a_to.data(), a_rev.data(), a_cap.data(), vw.get_ptr(),
                                      hi, total_w - lo, symmetric, bnb_params, rng(), in_s, cost, states, upper_bound);
            bnb_states_total += states;
            if (!ok) { return false; }
            best_res.in_source.initialize(nl);
            for (int v = 0; v < nl; ++v) { best_res.in_source[v] = in_s[v]; }
            best_res.valid = true;
            best_res.violation = 0;
            best_res.cut = cost;
            return true;
        }

        void bisect(const weight_t lo, const weight_t hi, const bool symmetric, const u64 num_seeds) {
            best_res.reset();
            best_res.in_source.initialize(nl);
            std::fill_n(best_res.in_source.get_ptr(), nl, 1);
            if (nl < 2) { return; }

            const bool use_bnb = bnb_mode != 0 && (size_t) nl >= bnb_min_n && (bnb_max_n == 0 || (size_t) nl <= bnb_max_n);
            if (bnb_mode == 1 && use_bnb && bisect_bnb(lo, hi, symmetric)) {
                if (!bnb_no_refine) { refine_bisection(lo, hi); }
                return;
            }

            u64 seeds_cap = num_seeds;
            const bool small = small_n > 0 && (size_t) nl < small_n;
            const f64 keep_saved = keep_fraction, pf_saved = prune_factor;
            if (small) {
                seeds_cap = std::max<u64>(num_seeds, small_seeds);
                if (small_exact) {
                    keep_fraction = 1.0;
                    prune_factor = 1.0;
                }
            } else if (seed_budget > 0) {
                seeds_cap = std::min<u64>(num_seeds, std::max<u64>(2, 1 + seed_budget / std::max<size_t>(1, na)));
            }
            const int ns = pick_seeds(seeds_cap);
            pair_salt = rng();
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "all_pairs");

            const size_t nj = make_jobs(lo, hi, symmetric, ns);
            const weight_t ball = (weight_t) (init_fraction * (f64) total_w);
            const bool can_mirror = !symmetric && ball <= std::min(hi, total_w - lo);
            int ran_slot = -1;
            const size_t m = prepare_jobs(nj, ns, symmetric, can_mirror, ran_slot);

            // most promising (smallest lower bound) first: finds a good feasible cut early, which then prunes the
            // remaining jobs. Only the best keep_fraction of all jobs is continued.
            std::stable_sort(job_order.begin(), job_order.begin() + m,
                             [&](const int x, const int y) { return jobs[x].lower < jobs[y].lower; });
            const size_t run_jobs = std::max<size_t>(1, (size_t) std::ceil((double) nj * keep_fraction));
            const size_t to_run = ran_slot >= 0 ? (run_jobs > 1 ? run_jobs - 1 : 0) : run_jobs;
            for (size_t r = 0; r < std::min(to_run, m); ++r) { run_slot(job_order[r]); }

            keep_fraction = keep_saved;
            prune_factor = pf_saved;
            if (bnb_mode == 2 && use_bnb) {
                PairResult std_res;
                std_res.swap(best_res);
                best_res.reset();
                const s64 ub = (std_res.valid && std_res.violation == 0) ? std_res.cut : INF;
                if (bisect_bnb(lo, hi, symmetric, ub)) {
                    if (!(std_res.valid && std_res.violation == 0 && std_res.cut <= best_res.cut)) {
                        // the branch and bound cut is smaller (or the seed pair search found no balanced cut)
                    } else {
                        best_res.swap(std_res);
                    }
                } else {
                    best_res.swap(std_res);
                }
            }
            refine_bisection(lo, hi);

            // the number of random draws inside the pairs depends on pruning: restore a fixed stream
            rng.seed(pair_salt + 1);

        }

        // Multilevel bisection of verts[0, cnt): contract the induced subgraph (heavy edge matching) to about ml_bisect_n
        // vertices, bisect the coarsest graph with the flow bisection, refine with the corridor refinement on every level
        // while uncontracting. On success best_res.in_source[i] refers to verts[i]; returns false (nothing done) when no
        // contraction was possible or the coarsest bisection was not balanced.
        bool bisect_ml(const CSRGraph &g, const vertex_t *verts, const size_t cnt, const weight_t max1, const weight_t max2,
                       const u64 num_seeds, const u64 task_seed) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "bisect_ml");
            std::vector<std::unique_ptr<CSRGraph>> lv;
            std::vector<std::vector<vertex_t>> maps;
            HeiProMap::ScopedTimer t_ind("partition", "FlowBisection", "mlb_induced");
            lv.push_back(induced(g, verts, cnt));
            t_ind.stop();
            const weight_t work = lv[0]->g_weight;
            const weight_t cap = std::max<weight_t>(1, (weight_t) (1.5 * (f64) work / 200.0));
            HeiProMap::ScopedTimer t_co("partition", "FlowBisection", "mlb_coarsen");
            while ((u64) lv.back()->n > saved_cfg.ml_bisect_n) {
                std::vector<vertex_t> mp;
                auto cg = MlBisector::coarsen_gpa(*lv.back(), cap, mp, rng);
                if ((f64) cg->n > 0.91 * (f64) lv.back()->n) { break; }
                maps.push_back(std::move(mp));
                lv.push_back(std::move(cg));
            }
            t_co.stop();
            if (lv.size() == 1) { return false; }
            const weight_t lo_w = std::max<weight_t>(0, work - max2);
            std::vector<vertex_t> ident;
            auto setup_level = [&](const CSRGraph &gr) {
                ident.resize(gr.n);
                for (vertex_t v = 0; v < gr.n; ++v) { ident[v] = v; loc[v] = (int) v; }
                setup_network(gr, ident.data(), (int) gr.n);
                for (vertex_t v = 0; v < gr.n; ++v) { loc[v] = -1; }
            };
            setup_level(*lv.back());
            rng.seed(task_seed);
            bisect(lo_w, max1, max1 == max2, num_seeds);
            if (!(best_res.valid && best_res.violation == 0)) { return false; }
            std::vector<char> side(lv.back()->n);
            for (vertex_t v = 0; v < lv.back()->n; ++v) { side[v] = best_res.in_source[v]; }
            for (size_t l = lv.size() - 1; l-- > 0;) {
                HeiProMap::ScopedTimer t_pr("partition", "FlowBisection", "mlb_project");
                const CSRGraph &fg = *lv[l];
                std::vector<char> fine(fg.n);
                for (vertex_t v = 0; v < fg.n; ++v) { fine[v] = side[maps[l][v]]; }
                s64 cut2 = 0;
                for (vertex_t v = 0; v < fg.n; ++v) {
                    for (size_t i = fg.neighborhoods[v]; i < fg.neighborhoods[v + 1]; ++i) {
                        if (fine[v] != fine[fg.edges_v[i]]) { cut2 += fg.edge_w(i); }
                    }
                }
                t_pr.stop();
                HeiProMap::ScopedTimer t_su("partition", "FlowBisection", "mlb_setup");
                setup_level(fg);
                t_su.stop();
                best_res.reset();
                best_res.in_source.initialize(nl);
                for (vertex_t v = 0; v < fg.n; ++v) { best_res.in_source[v] = fine[v]; }
                best_res.valid = true;
                best_res.violation = 0;
                best_res.cut = cut2 / 2;
                rng.seed(task_seed + 0x9E3779B97F4A7C15ULL * (l + 1));
                refine_bisection(lo_w, max1);
                side.assign(fg.n, 0);
                for (vertex_t v = 0; v < fg.n; ++v) { side[v] = best_res.in_source[v]; }
            }
            return true;
        }

        // Bisects the range of a task of kway_partition on this instance (the network of the range is built here):
        // afterwards order[task.b, task.e) holds the vertices of the first part, then the rest; returns the size of the
        // first part. pref = prefix sums of the block weight limits; the random stream is seeded with task_seed.
        size_t bisect_range(const CSRGraph &g, vertex_t *order, const Task &task, const weight_t *pref, const u64 num_seeds,
                            const u64 task_seed) {
            const partition_t K = task.hi - task.lo;
            const size_t cnt = task.e - task.b;
            const partition_t mid = task.lo + (K + 1) / 2;
            const weight_t max1 = pref[mid] - pref[task.lo];
            const weight_t max2 = pref[task.hi] - pref[mid];

            vertex_t *verts = order + task.b;
            bool done = false;
            if (saved_cfg.ml_bisect_n > 0 && cnt > 2 * saved_cfg.ml_bisect_n) { done = bisect_ml(g, verts, cnt, max1, max2, num_seeds, task_seed); }
            if (!done) {
                for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = (int) i; }
                setup_network(g, verts, (int) cnt);
                for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = -1; }

                const weight_t lo_w = std::max<weight_t>(0, total_w - max2);
                rng.seed(task_seed);
                bisect(lo_w, max1, max1 == max2, num_seeds);
            }

            // stable partition of the range: first part to the front
            if (scratch_order.size() < cnt) { scratch_order.initialize(cnt); }
            size_t n1 = 0, n2 = 0;
            for (size_t i = 0; i < cnt; ++i) {
                if (best_res.in_source[i]) { verts[n1++] = verts[i]; } else { scratch_order[n2++] = verts[i]; }
            }
            std::memcpy(verts + n1, scratch_order.get_ptr(), n2 * sizeof(vertex_t));
            return n1;
        }

        // the per item values that split_item overrides (a helper instance works for the item of its leader)
        void adopt_item_params(const FlowBisectionPartitioner &o) {
            seed_budget = o.seed_budget;
            small_seeds = o.small_seeds;
            refine_rounds = o.refine_rounds;
            refine_band = o.refine_band;
            contract_min_n = o.contract_min_n;
            pierce_min_v = o.pierce_min_v;
            max_bands = o.max_bands;
        }

        // ranges of at least this many vertices run their bisection tree as parallel tasks
        static constexpr size_t PAR_TREE_MIN_N = 20000;
        // ... or whose tree has at least this many blocks (many bisections, also on a small graph)
        static constexpr partition_t PAR_TREE_MIN_K = 16;

        /**
         * Computes a k'-partition of the vertices order[begin, end) (induced subgraph of g) by recursive
         * flow based bisection, in place: afterwards block i owns order[blk_b[i], blk_e[i]) (the blocks
         * appear in increasing order). Block i may weigh at most max_weights[i]. `loc` is -1 outside
         * of this function. With helper threads the bisections of the tree run as parallel tasks (after the first
         * bisection its two halves are independent); every bisection is seeded from its block range, so the result
         * does not depend on the schedule.
         */
        void kway_partition(const CSRGraph &g, vertex_t *order, const size_t begin, const size_t end,
                            const partition_t k_prime, const weight_t *max_weights,
                            const u64 num_seeds) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "kway_partition");
            blk_b.assign(k_prime, begin);
            blk_e.assign(k_prime, begin);
            prefix.resize(k_prime + 1);
            prefix[0] = 0;
            for (partition_t i = 0; i < k_prime; ++i) { prefix[i + 1] = prefix[i] + max_weights[i]; }
            scratch_order.initialize(end - begin);

            const u64 base_seed = rng();
            auto task_seed = [&](const Task &t) -> u64 {
                return base_seed ^ (0x9E3779B97F4A7C15ULL * ((u64) t.lo + 1)) ^ (0xC2B2AE3D27D4EB4FULL * ((u64) t.hi + 1));
            };

            if (helpers && helper_threads > 1 && k_prime > 2 && (end - begin >= PAR_TREE_MIN_N || k_prime >= PAR_TREE_MIN_K)) {
                std::function<void(Task)> run = [&](const Task tk) {
                    const partition_t K = tk.hi - tk.lo;
                    if (K == 1 || tk.e - tk.b < 2) {
                        // fewer vertices than needed: everything goes to the first block of the range
                        blk_b[tk.lo] = tk.b;
                        blk_e[tk.lo] = tk.e;
                        return;
                    }
                    FlowBisectionPartitioner &w = *(*helpers)[helper_off + (size_t) omp_get_thread_num()];
                    w.adopt_item_params(*this);
                    const size_t n1 = w.bisect_range(g, order, tk, prefix.data(), num_seeds, task_seed(tk));
                    const partition_t mid = tk.lo + (K + 1) / 2;
                    const Task c1{tk.b, tk.b + n1, tk.lo, mid}, c2{tk.b + n1, tk.e, mid, tk.hi};
                    #pragma omp task firstprivate(c1)
                    run(c1);
                    #pragma omp task firstprivate(c2)
                    run(c2);
                };
                #pragma omp parallel num_threads(helper_threads)
                {
                    #pragma omp single
                    run(Task{begin, end, 0, k_prime});
                }
            } else {
                task_stack.clear();
                task_stack.push_back({begin, end, 0, k_prime});
                while (!task_stack.empty()) {
                    const Task task = task_stack.back();
                    task_stack.pop_back();
                    const partition_t K = task.hi - task.lo;
                    if (K == 1 || task.e - task.b < 2) {
                        // fewer vertices than needed: everything goes to the first block of the range
                        blk_b[task.lo] = task.b;
                        blk_e[task.lo] = task.e;
                        continue;
                    }
                    const partition_t mid = task.lo + (K + 1) / 2;
                    const size_t n1 = bisect_range(g, order, task, prefix.data(), num_seeds, task_seed(task));
                    task_stack.push_back({task.b, task.b + n1, task.lo, mid});
                    task_stack.push_back({task.b + n1, task.e, mid, task.hi});
                }
            }
            // the random stream of this instance after the tree must not depend on where the bisections ran
            rng.seed(base_seed ^ 0xD1B54A32D192ED03ULL);
            if (repair && k_prime > 1) { repair_kway(g, order, begin, end, k_prime, max_weights); }
            if (kway_rounds > 0 && k_prime > 2) { refine_kway(g, order, begin, end, k_prime, max_weights); }
        }

        // Repairs overloaded blocks of the finished k'-partition (a bisection could not hit its weight window):
        // repeatedly moves the vertex with the smallest cut increase from an overloaded block to a neighbouring block
        // where it fits (or at least lowers the overload). Returns true if anything moved.
        bool repair_kway(const CSRGraph &g, vertex_t *order, const size_t begin, const size_t end,
                         const partition_t k_prime, const weight_t *max_weights) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "repair_kway");
            std::vector<weight_t> bw(k_prime, 0);
            bool any_over = false;
            for (partition_t b = 0; b < k_prime; ++b) {
                for (size_t x = blk_b[b]; x < blk_e[b]; ++x) { bw[b] += g.v_weight(order[x]); }
                any_over |= bw[b] > max_weights[b];
            }
            if (!any_over) { return false; }
            if (blk_of.size() < (size_t) g.n) { blk_of.assign(g.n, -1); }
            for (partition_t b = 0; b < k_prime; ++b) {
                for (size_t x = blk_b[b]; x < blk_e[b]; ++x) { blk_of[order[x]] = (int) b; }
            }
            std::vector<s64> conn(k_prime, 0);
            std::vector<partition_t> touched;
            bool moved_any = false;
            while (true) {
                // most overloaded block
                partition_t ob = k_prime;
                weight_t worst = 0;
                for (partition_t b = 0; b < k_prime; ++b) {
                    if (bw[b] - max_weights[b] > worst) { worst = bw[b] - max_weights[b]; ob = b; }
                }
                if (ob == k_prime) { break; }
                // best move out of ob: (fits, cut increase, larger weight)
                vertex_t best_u = 0;
                int best_c = -1;
                bool best_fits = false;
                s64 best_delta = 0;
                weight_t best_w = 0;
                for (size_t x = begin; x < end; ++x) {
                    const vertex_t u = order[x];
                    if (blk_of[u] != (int) ob) { continue; }
                    const weight_t wu = g.v_weight(u);
                    touched.clear();
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const int c = blk_of[g.edges_v[e]];
                        if (c < 0) { continue; }
                        if (conn[c] == 0) { touched.push_back((partition_t) c); }
                        conn[c] += g.edge_w(e);
                    }
                    for (const partition_t c: touched) {
                        if (c != ob) {
                            const weight_t after = bw[c] + wu;
                            const bool fits = after <= max_weights[c];
                            // otherwise it must at least lower the overload of the pair
                            const bool helps = std::max<weight_t>(0, after - max_weights[c]) < std::max<weight_t>(0, bw[ob] - max_weights[ob]) && wu <= bw[ob] - max_weights[ob] + (max_weights[c] - std::min(bw[c], max_weights[c]));
                            if (fits || helps) {
                                const s64 delta = conn[ob] - conn[c];
                                if (best_c < 0 || (fits && !best_fits) || (fits == best_fits && (delta < best_delta || (delta == best_delta && wu > best_w)))) {
                                    best_u = u; best_c = (int) c; best_fits = fits; best_delta = delta; best_w = wu;
                                }
                            }
                        }
                    }
                    for (const partition_t c: touched) { conn[c] = 0; }
                }
                if (best_c < 0) { break; }
                bw[ob] -= best_w;
                bw[best_c] += best_w;
                blk_of[best_u] = best_c;
                moved_any = true;
                // the order array is rebuilt at the end; keep the scan consistent by tracking blk_of only
            }
            if (moved_any) {
                std::vector<size_t> pos(k_prime + 1, 0);
                for (size_t x = begin; x < end; ++x) { ++pos[blk_of[order[x]] + 1]; }
                for (partition_t b = 0; b < k_prime; ++b) { pos[b + 1] += pos[b]; }
                scratch_order.initialize(end - begin);
                std::vector<size_t> fill(pos.begin(), pos.end() - 1);
                for (size_t x = begin; x < end; ++x) { const vertex_t u = order[x]; scratch_order[fill[blk_of[u]]++] = u; }
                for (size_t x = begin; x < end; ++x) { order[x] = scratch_order[x - begin]; }
                for (partition_t b = 0; b < k_prime; ++b) { blk_b[b] = begin + pos[b]; blk_e[b] = begin + pos[b + 1]; }
            }
            for (size_t x = begin; x < end; ++x) { blk_of[order[x]] = -1; }
            return moved_any;
        }

        // Refines the pair of blocks (ma, mb) as a bisection of their union (the edges to other blocks are cut either
        // way). Returns true if the cut of the union decreased; the new sides are then in best_res.in_source (indexed
        // like verts = ma followed by mb). The random stream of this instance is not changed.
        bool refine_pair(const CSRGraph &g, const std::vector<vertex_t> &ma, const std::vector<vertex_t> &mb,
                         std::vector<vertex_t> &verts, const weight_t max_a, const weight_t max_b, const u64 salt) {
            const std::mt19937_64 saved_rng = rng;
            verts.clear();
            verts.insert(verts.end(), ma.begin(), ma.end());
            verts.insert(verts.end(), mb.begin(), mb.end());
            const int cnt = (int) verts.size();
            bool ok = false;
            if (cnt >= 4) {
                for (int i = 0; i < cnt; ++i) { loc[verts[i]] = i; }
                setup_network(g, verts.data(), cnt);
                for (int i = 0; i < cnt; ++i) { loc[verts[i]] = -1; }
                best_res.reset();
                best_res.in_source.initialize(nl);
                weight_t w1 = 0;
                s64 cut = 0;
                for (int v = 0; v < nl; ++v) { best_res.in_source[v] = v < (int) ma.size() ? 1 : 0; }
                for (int v = 0; v < nl; ++v) {
                    if (best_res.in_source[v]) { w1 += vw[v]; }
                    for (int i = first[v]; i < first[v + 1]; ++i) {
                        if (arcs[i].to < nl && best_res.in_source[arcs[i].to] != best_res.in_source[v] && best_res.in_source[v]) {
                            cut += base_arcs[i].cap;
                        }
                    }
                }
                const weight_t lo_w = std::max<weight_t>(0, total_w - max_b);
                const weight_t hi_w = max_a;
                if (!(w1 < lo_w || w1 > hi_w || cut <= 0)) {
                    best_res.valid = true;
                    best_res.violation = 0;
                    best_res.cut = cut;
                    pair_salt = salt;
                    refine_bisection(lo_w, hi_w);
                    ok = best_res.valid && best_res.violation == 0 && best_res.cut < cut;
                }
            }
            rng = saved_rng;
            return ok;
        }

        // Pairwise flow refinement of the finished k'-partition (blocks = ranges blk_b/blk_e of order). Every pair of
        // adjacent blocks is refined as a bisection of its union (the edges to other blocks are cut either way). The
        // pairs (largest shared cut first) are scheduled in batches of block-disjoint pairs; the pairs of a batch are
        // independent and run in parallel on the helper instances. A pair is only refined again if one of its blocks
        // changed since its last refinement. The result does not depend on the number of threads.
        void refine_kway(const CSRGraph &g, vertex_t *order, const size_t begin, const size_t end,
                         const partition_t k_prime, const weight_t *max_weights) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "refine_kway");
            if (blk_of.size() < (size_t) g.n) { blk_of.assign(g.n, -1); }
            for (partition_t b = 0; b < k_prime; ++b) {
                for (size_t x = blk_b[b]; x < blk_e[b]; ++x) { blk_of[order[x]] = (int) b; }
            }
            std::vector<std::vector<vertex_t> > members(k_prime);
            for (partition_t b = 0; b < k_prime; ++b) { members[b].assign(order + blk_b[b], order + blk_e[b]); }
            std::vector<weight_t> shared;
            std::vector<vertex_t> verts;
            std::vector<u64> ver(k_prime, 1), seen((size_t) k_prime * k_prime, 0);
            bool changed_any = false;

            // refines one pair on the instance w; true if the pair improved (members and blk_of are updated)
            auto process = [&](FlowBisectionPartitioner &w, const std::pair<int, int> &pr, std::vector<vertex_t> &vbuf, const u64 round_salt) -> bool {
                const int a = pr.first, b = pr.second;
                if (&w != this) {
                    w.refine_rounds = refine_rounds;
                    w.refine_band = refine_band;
                    w.contract_min_n = contract_min_n;
                    w.pierce_min_v = pierce_min_v;
                    w.max_bands = max_bands;
                }
                const u64 salt = round_salt ^ ((u64) a * 0x9E3779B97F4A7C15ULL) ^ ((u64) b * 0xC2B2AE3D27D4EB4FULL);
                if (!w.refine_pair(g, members[a], members[b], vbuf, max_weights[a], max_weights[b], salt)) { return false; }
                members[a].clear();
                members[b].clear();
                const int nv = (int) vbuf.size();
                for (int v = 0; v < nv; ++v) {
                    const int blk = w.best_res.in_source[v] ? a : b;
                    members[blk].push_back(vbuf[v]);
                    blk_of[vbuf[v]] = blk;
                }
                ++ver[a];
                ++ver[b];
                return true;
            };

            for (size_t round = 0; round < kway_rounds; ++round) {
                shared.assign((size_t) k_prime * k_prime, 0);
                for (size_t x = begin; x < end; ++x) {
                    const vertex_t u = order[x];
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const vertex_t v = g.edges_v[e];
                        const int bu = blk_of[u], bv = blk_of[v];
                        if (bv >= 0 && bu < bv) { shared[(size_t) bu * k_prime + bv] += g.edge_w(e); }
                    }
                }
                std::vector<std::pair<weight_t, std::pair<int, int> > > pairs;
                for (partition_t a = 0; a < k_prime; ++a) {
                    for (partition_t b = a + 1; b < k_prime; ++b) {
                        if (shared[(size_t) a * k_prime + b] > 0) { pairs.push_back({shared[(size_t) a * k_prime + b], {(int) a, (int) b}}); }
                    }
                }
                std::sort(pairs.begin(), pairs.end(), [](const auto &x, const auto &y) { return x.first > y.first; });
                const u64 round_salt = rng();
                bool improved = false;
                std::vector<char> used(k_prime, 0);
                std::vector<std::pair<int, int> > todo, batch, rest;
                todo.reserve(pairs.size());
                for (const auto &pr: pairs) { todo.push_back(pr.second); }
                while (!todo.empty()) {
                    std::fill(used.begin(), used.end(), 0);
                    batch.clear();
                    rest.clear();
                    for (const auto &pr: todo) {
                        const int a = pr.first, b = pr.second;
                        const u64 stamp = ver[a] * 1000003ULL + ver[b];
                        if (seen[(size_t) a * k_prime + b] == stamp) { continue; }
                        if (used[a] || used[b]) { rest.push_back(pr); continue; }
                        used[a] = used[b] = 1;
                        seen[(size_t) a * k_prime + b] = stamp;
                        batch.push_back(pr);
                    }
                    const size_t nt = helpers ? std::min<size_t>(helper_threads, batch.size()) : 1;
                    if (nt <= 1) {
                        for (const auto &pr: batch) {
                            if (process(*this, pr, verts, round_salt)) { improved = changed_any = true; }
                        }
                    } else {
                        bool any = false;
                        #pragma omp parallel num_threads(nt)
                        {
                            FlowBisectionPartitioner &w = *(*helpers)[helper_off + (size_t) omp_get_thread_num()];
                            std::vector<vertex_t> vbuf;
                            bool local = false;
                            #pragma omp for schedule(dynamic, 1) nowait
                            for (size_t bi = 0; bi < batch.size(); ++bi) {
                                if (process(w, batch[bi], vbuf, round_salt)) { local = true; }
                            }
                            if (local) {
                                #pragma omp critical(hpm_flow_kway_improved)
                                any = true;
                            }
                        }
                        if (any) { improved = changed_any = true; }
                    }
                    todo.swap(rest);
                }
                if (!improved) { break; }
            }
            if (changed_any) {
                size_t pos = begin;
                for (partition_t b = 0; b < k_prime; ++b) {
                    blk_b[b] = pos;
                    for (const vertex_t u: members[b]) { order[pos++] = u; }
                    blk_e[b] = pos;
                }
            }
            for (partition_t b = 0; b < k_prime; ++b) { for (const vertex_t u: members[b]) { blk_of[u] = -1; } }
        }

        // QAP aware pairwise flow refinement of the finished partition of the whole graph into k PEs (see
        // FlowBisectionConfiguration::qap_rounds). Pairs of adjacent PEs, largest shared cost first; a pair is
        // refined again only if one of its blocks changed. Moves are applied to p_manager.
        u64 qap_top_levels = 0, qap_bands = 5;
        void refine_qap(const CSRGraph &g, PartitionManager &pm, const std::vector<partition_t> &hierarchy,
                        const std::vector<weight_t> &distance, const weight_t lmax, const u64 rounds) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "refine_qap");
            const size_t L = hierarchy.size();
            std::vector<partition_t> stride(L + 1);
            stride[0] = 1;
            for (size_t j = 0; j < L; ++j) { stride[j + 1] = stride[j] * hierarchy[j]; }
            const partition_t k = stride[L];
            // grp[l][x]: the level l + 1 ancestor of PE x. The distance of two PEs is distance[l] of the lowest common level
            std::vector<std::vector<partition_t> > grp(L, std::vector<partition_t>(k));
            for (size_t l = 0; l < L; ++l) { for (partition_t x = 0; x < k; ++x) { grp[l][x] = x / stride[l + 1]; } }
            auto level = [&](const partition_t x, const partition_t y) -> size_t {
                for (size_t l = 0; l < L; ++l) { if (grp[l][x] == grp[l][y]) { return l; } }
                return L - 1;
            };
            auto dist = [&](const partition_t x, const partition_t y) -> s64 { return (s64) distance[level(x, y)]; };
            const size_t min_level = qap_top_levels > 0 && qap_top_levels < L ? L - qap_top_levels : 0;
            max_bands = qap_bands;
            std::vector<int> part(g.n);
            std::vector<std::vector<vertex_t> > members(k);
            for (vertex_t u = 0; u < g.n; ++u) { part[u] = (int) pm[u]; members[part[u]].push_back(u); }
            std::unordered_map<u64, s64> shared;
            std::vector<s64> pen_s, pen_t;
            std::vector<vertex_t> verts;
            std::vector<u64> ver(k, 1);
            std::unordered_map<u64, u64> seen;
            for (u64 round = 0; round < rounds; ++round) {
                shared.clear();
                for (vertex_t u = 0; u < g.n; ++u) {
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const int bu = part[u], bv = part[g.edges_v[e]];
                        if (bu < bv && level(bu, bv) >= min_level) { shared[(u64) bu * k + bv] += (s64) g.edge_w(e) * dist(bu, bv); }
                    }
                }
                std::vector<std::pair<s64, std::pair<int, int> > > pairs;
                for (const auto &kv: shared) { pairs.push_back({kv.second, {(int) (kv.first / k), (int) (kv.first % k)}}); }
                std::sort(pairs.begin(), pairs.end(), [](const auto &x, const auto &y) { return x.first != y.first ? x.first > y.first : x.second < y.second; });
                bool improved = false;
                for (const auto &pr: pairs) {
                    const int a = pr.second.first, b = pr.second.second;
                    const u64 stamp = ver[a] * 1000003ULL + ver[b];
                    u64 &sn = seen[(u64) a * k + b];
                    if (sn == stamp) { continue; }
                    sn = stamp;
                    verts.clear();
                    verts.insert(verts.end(), members[a].begin(), members[a].end());
                    verts.insert(verts.end(), members[b].begin(), members[b].end());
                    const int cnt = (int) verts.size();
                    if (cnt < 4) { continue; }
                    // arcs to S* (paid if the vertex ends in b) and T* (paid if it ends in a): the distances to all other
                    // blocks; the common part min(l, r) is paid either way and dropped
                    pen_s.assign(cnt, 0);
                    pen_t.assign(cnt, 0);
                    for (int v = 0; v < cnt; ++v) {
                        const vertex_t u = verts[v];
                        s64 l = 0, r = 0;
                        for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                            const int c = part[g.edges_v[e]];
                            if (c == a || c == b) { continue; }
                            const s64 w = g.edge_w(e);
                            l += w * dist(a, c);
                            r += w * dist(b, c);
                        }
                        const s64 m = std::min(l, r);
                        pen_t[v] = l - m;
                        pen_s[v] = r - m;
                    }
                    for (int i = 0; i < cnt; ++i) { loc[verts[i]] = i; }
                    setup_network(g, verts.data(), cnt, pen_s.data(), pen_t.data(), dist(a, b));
                    for (int i = 0; i < cnt; ++i) { loc[verts[i]] = -1; }
                    best_res.reset();
                    best_res.in_source.initialize(nl);
                    weight_t w1 = 0;
                    s64 cut = 0;
                    const int na_ = (int) members[a].size();
                    for (int v = 0; v < nl; ++v) {
                        const bool src = v < na_;
                        best_res.in_source[v] = src;
                        if (src) { w1 += vw[v]; cut += pen_t[v]; } else { cut += pen_s[v]; }
                        for (int i = first[v]; i < first[v + 1]; ++i) {
                            if (src && arcs[i].to < nl && arcs[i].to >= na_) { cut += base_arcs[i].cap; }
                        }
                    }
                    const weight_t lo_w = std::max<weight_t>(0, total_w - lmax);
                    const weight_t hi_w = lmax;
                    if (w1 < lo_w || w1 > hi_w || cut <= 0) { continue; }
                    best_res.valid = true;
                    best_res.violation = 0;
                    best_res.cut = cut;
                    pair_salt = rng();
                    refine_bisection(lo_w, hi_w);
                    if (!(best_res.valid && best_res.violation == 0 && best_res.cut < cut)) { continue; }
                    improved = true;
                    ++ver[a];
                    ++ver[b];
                    members[a].clear();
                    members[b].clear();
                    for (int v = 0; v < nl; ++v) {
                        const int blk = best_res.in_source[v] ? a : b;
                        const vertex_t u = verts[v];
                        if (part[u] != blk) { pm.move(u, g.v_weight(u), (partition_t) part[u], (partition_t) blk); }
                        part[u] = blk;
                        members[blk].push_back(u);
                    }
                }
                if (!improved) { break; }
            }
            max_bands = 5;
        }

        // ------------------------------------------------------------------------------ multilevel top level
        static std::unique_ptr<CSRGraph> induced(const CSRGraph &g, const vertex_t *verts, const size_t cnt) {
            std::vector<vertex_t> idx(g.n, (vertex_t) -1);
            for (size_t x = 0; x < cnt; ++x) { idx[verts[x]] = (vertex_t) x; }
            vertex_t mm = 0;
            weight_t ww = 0;
            for (size_t x = 0; x < cnt; ++x) {
                const vertex_t u = verts[x];
                ww += g.v_weight(u);
                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) { mm += idx[g.edges_v[i]] != (vertex_t) -1; }
            }
            auto sg = std::make_unique<CSRGraph>((vertex_t) cnt, mm, ww);
            size_t pos = 0;
            for (size_t v = 0; v < cnt; ++v) {
                const vertex_t u = verts[v];
                sg->v_weights[v] = g.v_weight(u);
                sg->neighborhoods[v] = pos;
                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                    const vertex_t w = idx[g.edges_v[i]];
                    if (w == (vertex_t) -1) { continue; }
                    sg->edges_v[pos] = w;
                    sg->edges_w[pos] = g.edge_w(i);
                    ++pos;
                }
            }
            sg->neighborhoods[cnt] = pos;
            return sg;
        }

        // heavy edge matching (rating w / (w(u) w(v))) with a cluster weight cap; map[v] = coarse vertex
        std::unique_ptr<CSRGraph> coarsen(const CSRGraph &f, const weight_t cap, std::vector<vertex_t> &map) {
            const vertex_t n = f.n;
            std::vector<vertex_t> perm(n);
            for (vertex_t v = 0; v < n; ++v) { perm[v] = v; }
            std::shuffle(perm.begin(), perm.end(), rng);
            map.assign(n, (vertex_t) -1);
            vertex_t cn = 0;
            for (const vertex_t u : perm) {
                if (map[u] != (vertex_t) -1) { continue; }
                vertex_t best = (vertex_t) -1;
                f64 br = -1.0;
                for (size_t i = f.neighborhoods[u]; i < f.neighborhoods[u + 1]; ++i) {
                    const vertex_t v = f.edges_v[i];
                    if (v == u || map[v] != (vertex_t) -1 || f.v_weight(u) + f.v_weight(v) > cap) { continue; }
                    const f64 r = (f64) f.edge_w(i) / ((f64) f.v_weight(u) * (f64) f.v_weight(v));
                    if (r > br) { br = r; best = v; }
                }
                map[u] = cn;
                if (best != (vertex_t) -1) { map[best] = cn; }
                ++cn;
            }
            std::vector<std::vector<vertex_t>> members(cn);
            for (vertex_t v = 0; v < n; ++v) { members[map[v]].push_back(v); }
            std::vector<vertex_t> mark(cn, (vertex_t) -1), slot(cn, 0);
            std::vector<std::vector<std::pair<vertex_t, weight_t>>> adj(cn);
            vertex_t marcs = 0;
            for (vertex_t c = 0; c < cn; ++c) {
                for (const vertex_t v : members[c]) {
                    for (size_t i = f.neighborhoods[v]; i < f.neighborhoods[v + 1]; ++i) {
                        const vertex_t d = map[f.edges_v[i]];
                        if (d == c) { continue; }
                        if (mark[d] != c) { mark[d] = c; slot[d] = (vertex_t) adj[c].size(); adj[c].push_back({d, 0}); }
                        adj[c][slot[d]].second += f.edge_w(i);
                    }
                }
                marcs += (vertex_t) adj[c].size();
            }
            auto cg = std::make_unique<CSRGraph>(cn, marcs, f.g_weight);
            size_t pos = 0;
            for (vertex_t c = 0; c < cn; ++c) {
                weight_t w = 0;
                for (const vertex_t v : members[c]) { w += f.v_weight(v); }
                cg->v_weights[c] = w;
                cg->neighborhoods[c] = pos;
                for (const auto &pr : adj[c]) { cg->edges_v[pos] = pr.first; cg->edges_w[pos] = pr.second; ++pos; }
            }
            cg->neighborhoods[cn] = pos;
            return cg;
        }

        // k'-partition of order[b, e) by multilevel: contract, split the coarsest graph, refine while uncontracting
        void multilevel_kway(const CSRGraph &g, vertex_t *order, const size_t b, const size_t e, const partition_t kk,
                             const weight_t *mw, const u64 ns) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "multilevel");
            const size_t cnt = e - b;
            std::vector<std::unique_ptr<CSRGraph>> lv;
            std::vector<std::vector<vertex_t>> maps;
            HeiProMap::ScopedTimer ml_build_timer("partition", "FlowBisection", "ml_build");
            lv.push_back(induced(g, order + b, cnt));
            const weight_t cap = std::max<weight_t>(1, (weight_t) ((f64) lv[0]->g_weight / (saved_cfg.ml_cap * (f64) kk)));
            while ((u64) lv.back()->n > saved_cfg.ml_n) {
                std::vector<vertex_t> mp;
                auto cg = coarsen(*lv.back(), cap, mp);
                if ((f64) cg->n > 0.92 * (f64) lv.back()->n) { break; }
                maps.push_back(std::move(mp));
                lv.push_back(std::move(cg));
            }
            ml_build_timer.stop();
            // partition of the coarsest graph
            std::vector<int> part;
            auto run = [&](const CSRGraph &gr, std::vector<int> *init, const bool full) {
                FlowBisectionPartitioner q;
                q.configure(saved_cfg);
                q.seed_budget = seed_budget;
                q.rng = rng;
                q.helpers = helpers;
                q.helper_off = helper_off;
                q.helper_threads = helper_threads;
                q.init_loc(gr.n);
                std::vector<vertex_t> ord(gr.n);
                for (vertex_t v = 0; v < gr.n; ++v) { ord[v] = v; }
                if (full) {
                    q.kway_partition(gr, ord.data(), 0, gr.n, kk, mw, ns);
                } else {
                    std::vector<size_t> c(kk + 1, 0);
                    for (vertex_t v = 0; v < gr.n; ++v) { ++c[(*init)[v] + 1]; }
                    for (partition_t i = 0; i < kk; ++i) { c[i + 1] += c[i]; }
                    q.blk_b.assign(kk, 0);
                    q.blk_e.assign(kk, 0);
                    for (partition_t i = 0; i < kk; ++i) { q.blk_b[i] = c[i]; q.blk_e[i] = c[i + 1]; }
                    std::vector<size_t> cur(c.begin(), c.end() - 1);
                    for (vertex_t v = 0; v < gr.n; ++v) { ord[cur[(*init)[v]]++] = v; }
                    if (q.repair) { q.repair_kway(gr, ord.data(), 0, gr.n, kk, mw); }
                    if (q.kway_rounds > 0 && kk > 1) { q.refine_kway(gr, ord.data(), 0, gr.n, kk, mw); }
                }
                part.assign(gr.n, 0);
                for (partition_t i = 0; i < kk; ++i) { for (size_t x = q.blk_b[i]; x < q.blk_e[i]; ++x) { part[ord[x]] = (int) i; } }
                if (&gr == lv[0].get()) {
                    blk_b.assign(kk, 0);
                    blk_e.assign(kk, 0);
                    for (partition_t i = 0; i < kk; ++i) { blk_b[i] = b + q.blk_b[i]; blk_e[i] = b + q.blk_e[i]; }
                    std::vector<vertex_t> old(order + b, order + e);
                    for (size_t x = 0; x < cnt; ++x) { order[b + x] = old[ord[x]]; }
                }
            };
            run(*lv.back(), nullptr, true);
            for (size_t l = lv.size() - 1; l-- > 0;) {
                std::vector<int> fine(lv[l]->n);
                for (vertex_t v = 0; v < lv[l]->n; ++v) { fine[v] = part[maps[l][v]]; }
                run(*lv[l], &fine, false);
            }
            if (lv.size() == 1) { return; } // nothing contracted: run() above already wrote the result
        }

    public:
        FlowBisectionConfiguration saved_cfg;

        /// copies the parameters of the configuration (the partitioner is reusable and not thread safe)
        void configure(const FlowBisectionConfiguration &config) {
            prune = config.prune;
            init_fraction = config.init_fraction;
            prune_factor = config.prune_factor;
            keep_fraction = config.keep_fraction;
            bound_jobs = (size_t) config.bound_jobs;
            seed_budget = (size_t) config.seed_budget;
            seed_pool = (size_t) std::max<u64>(1, config.seed_pool);
            refine_rounds = (size_t) config.refine_rounds;
            refine_band = config.refine_band;
            contract_min_n = (size_t) config.contract_min_n;
            pierce_min_v = (size_t) std::max<u64>(1, config.pierce_min_vertices);
            kway_rounds = (size_t) config.kway_rounds;
            pair_fraction = config.pair_fraction;
            pair_proxy = config.pair_proxy;
            repair = config.repair;
            qap_top_levels = config.qap_top_levels;
            qap_bands = config.qap_bands;
            use_ibfs = config.ibfs;
            bnb_mode = config.bnb_mode;
            bnb_min_n = (size_t) config.bnb_min_n;
            bnb_no_refine = config.bnb_no_refine != 0;
            bnb_params.patience = config.bnb_patience;
            bnb_max_n = (size_t) config.bnb_max_n;
            bnb_params.ball_ratio = config.bnb_ball_ratio;
            bnb_params.num_pairs = config.bnb_pairs;
            bnb_params.beam_width = config.bnb_beam;
            bnb_params.max_states = config.bnb_states;
            bnb_params.keep_fraction = config.bnb_keep;
            small_n = (size_t) config.small_n;
            small_exact = config.small_exact;
            small_seeds = (size_t) config.small_seeds;
            saved_cfg = config;
        }

        /// deterministic random stream of a part
        void reseed(const u64 seed, const u64 part) {
            rng.seed((seed + 1) * 0x9E3779B97F4A7C15ULL ^ (part + 1) * 0xC2B2AE3D27D4EB4FULL);
        }

        /// loc must have g.n entries (all -1)
        void init_loc(const vertex_t n) { loc.initialize(n, -1); }

        /// Bisects all vertices of a stand-alone graph (used for the coarsest graph of a multilevel bisection): side[v] = 0
        /// for the first part (weight <= tw0), 1 for the rest (weight <= tw1). false if no balanced cut was found.
        /// init_loc(cs.n) must have been called.
        bool bisect_graph(const CSRGraph &cs, const s64 tw0, const s64 tw1, const u64 num_seeds, const u64 seed,
                          std::vector<char> &side) {
            const size_t cnt = cs.n;
            if (cnt < 2) { return false; }
            std::vector<vertex_t> ord(cnt);
            for (size_t i = 0; i < cnt; ++i) { ord[i] = (vertex_t) i; }
            const std::vector<weight_t> pref = {0, (weight_t) tw0, (weight_t) (tw0 + tw1)};
            const Task t{0, cnt, 0, 2};
            bisect_range(cs, ord.data(), t, pref.data(), num_seeds, seed);
            if (!(best_res.valid && best_res.violation == 0)) { return false; }
            side.assign(cnt, 1);
            for (size_t i = 0; i < cnt; ++i) { side[i] = best_res.in_source[i] ? 0 : 1; }
            return true;
        }

        /// result of the last split_item: block i owns order[block_begin(i), block_end(i))
        size_t block_begin(const partition_t i) const { return blk_b[i]; }
        size_t block_end(const partition_t i) const { return blk_e[i]; }

        /**
         * Splits the vertices order[b, e) (one part of hierarchy level `level`) into hierarchy[level] parts, each
         * of which may weigh at most (#PEs below it) * lmax (or less with the adaptive imbalance). `stride[j]` is
         * the number of PEs below one part of level j, k the total number of PEs.
         */
        void split_item(const CSRGraph &g, vertex_t *order, const size_t b, const size_t e, const size_t level,
                        const std::vector<partition_t> &hierarchy, const partition_t *stride, const partition_t k,
                        const weight_t lmax, const f64 imbalance, const FlowBisectionConfiguration &config,
                        const u64 top_budget) {
            const partition_t kk = hierarchy[level];
            weight_t part_max = (weight_t) stride[level] * lmax;
            if (config.adaptive_imbalance) {
                // imbalance of this item such that the remaining (level + 1) levels can share the global slack
                weight_t item_w = 0;
                for (size_t x = b; x < e; ++x) { item_w += g.v_weight(order[x]); }
                const f64 local_k = (f64) stride[level] * (f64) kk; // PEs below this item
                f64 imb = ((1.0 + imbalance) * local_k * (f64) g.g_weight) / ((f64) k * (f64) std::max<weight_t>(1, item_w));
                imb = std::max(0.0, std::pow(imb, 1.0 / (f64) (level + 1)) - 1.0);
                const weight_t adaptive = (weight_t) std::ceil((1.0 + imb) * (f64) item_w / (f64) kk);
                part_max = std::min(part_max, adaptive);
            }
            mw.assign(kk, part_max);
            const size_t top = hierarchy.size() - 1;
            const u64 ns = level == top ? config.num_seeds : (level == 0 ? config.num_seeds_bottom : config.num_seeds_mid);
            seed_budget = (size_t) (level == top ? top_budget : config.seed_budget);
            const size_t kr = kway_rounds, ss = small_seeds, rr = refine_rounds;
            if (level != top) {
                if (config.low_kway_rounds >= 0) { kway_rounds = (size_t) config.low_kway_rounds; }
                if (config.low_small_seeds >= 0) { small_seeds = (size_t) config.low_small_seeds; }
                if (config.low_refine_rounds >= 0) { refine_rounds = (size_t) config.low_refine_rounds; }
            }
            if (config.ml_n > 0 && (level == top || (config.ml_min_n > 0 && (e - b) >= config.ml_min_n)) && (e - b) > 2 * config.ml_n) { multilevel_kway(g, order, b, e, kk, mw.data(), ns); }
            else { kway_partition(g, order, b, e, kk, mw.data(), ns); }
            kway_rounds = kr;
            small_seeds = ss;
            refine_rounds = rr;
        }

        // Final balance repair on the whole k-partition: moves vertices out of blocks heavier than lmax (smallest cut
        // increase first, target must stay within lmax, or at least be lighter than the source after the move).
        static void repair_global(const CSRGraph &g, PartitionManager &pm, const partition_t k, const weight_t lmax) {
            HEIPROMAP_PROFILE_SCOPE("partition", "FlowBisection", "repair_global");
            std::vector<weight_t> bw(k, 0);
            std::vector<std::vector<vertex_t> > members(k);
            for (vertex_t u = 0; u < g.n; ++u) { bw[pm[u]] += g.v_weight(u); members[pm[u]].push_back(u); }
            std::vector<s64> conn(k, 0);
            std::vector<partition_t> touched;
            for (int pass = 0; pass < 4; ++pass) {
                bool any = false;
                for (partition_t ob = 0; ob < k; ++ob) {
                    while (bw[ob] > lmax) {
                        vertex_t bu = 0; int bc = -1; bool bfits = false; s64 bd = 0; weight_t bwu = 0;
                        for (const vertex_t u: members[ob]) {
                            if ((partition_t) pm[u] != ob) { continue; }
                            const weight_t wu = g.v_weight(u);
                            touched.clear();
                            for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                                const partition_t c = pm[g.edges_v[e]];
                                if (conn[c] == 0) { touched.push_back(c); }
                                conn[c] += g.edge_w(e);
                            }
                            for (const partition_t c: touched) {
                                if (c == ob) { continue; }
                                const bool fits = bw[c] + wu <= lmax;
                                const bool helps = bw[c] + wu < bw[ob];
                                if (!fits && !helps) { continue; }
                                const s64 d = conn[ob] - conn[c];
                                if (bc < 0 || (fits && !bfits) || (fits == bfits && (d < bd || (d == bd && wu > bwu)))) {
                                    bu = u; bc = (int) c; bfits = fits; bd = d; bwu = wu;
                                }
                            }
                            for (const partition_t c: touched) { conn[c] = 0; }
                        }
                        if (bc < 0) { break; }
                        pm.move(bu, bwu, ob, (partition_t) bc);
                        bw[ob] -= bwu; bw[bc] += bwu;
                        members[bc].push_back(bu);
                        any = true;
                    }
                }
                if (!any) { break; }
            }
        }

        /**
         * Multisection driven by flow based recursive bisection: split along the highest hierarchy
         * level first, then the next one, down to the lowest. Every part of a level may weigh at most
         * (#PEs below it) * lmax.
         */
        static void partition(const CSRGraph &g,
                              PartitionManager &p_manager,
                              const std::vector<partition_t> &hierarchy,
                              const std::vector<weight_t> &distance,
                              const f64 imbalance,
                              const FlowBisectionConfiguration &config,
                              const u64 seed,
                              const u64 threads = 1) {
            const u64 T = std::max<u64>(1, threads);
            const size_t l = hierarchy.size();
            std::vector<partition_t> stride(l); // PEs below one part of level j
            partition_t k = 1;
            for (size_t j = 0; j < l; ++j) {
                stride[j] = k;
                k *= hierarchy[j];
            }
            const weight_t lmax = (weight_t) std::ceil((1.0 + imbalance) * (f64) g.g_weight / (f64) k);

            // one partitioner per thread for the items (mains) and one per thread for the pair refinements (helpers)
            std::vector<std::unique_ptr<FlowBisectionPartitioner> > mains(T), helpers(T);
            for (u64 t = 0; t < T; ++t) {
                for (auto *v: {&mains, &helpers}) {
                    (*v)[t] = std::make_unique<FlowBisectionPartitioner>();
                    (*v)[t]->configure(config);
                    (*v)[t]->init_loc(g.n);
                }
            }
            AlignedArray<vertex_t> order;
            order.initialize(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { order[u] = u; }

            struct Item {
                size_t b, e; // range in order
                partition_t offset;
            };
            // top-down, level by level (the items of a level are independent). A level with at least T items: the items
            // are distributed over the threads, every item runs sequentially. Fewer items: the threads are divided over
            // the items, every k-way call uses its threads for the pairwise refinement.
            std::vector<Item> cur = {{0, (size_t) g.n, 0}};
            for (size_t level = l; level-- > 0;) {
                const size_t m = cur.size();
                const partition_t kk = hierarchy[level];
                std::vector<std::vector<std::pair<size_t, size_t> > > parts(m);
                auto process = [&](const size_t i, const size_t off, const size_t t) {
                    FlowBisectionPartitioner &w = *mains[off];
                    w.helpers = &helpers;
                    w.helper_off = off;
                    w.helper_threads = t;
                    w.reseed(seed, ((u64) level << 32) ^ (u64) cur[i].offset); // the result does not depend on the schedule
                    w.split_item(g, order.get_ptr(), cur[i].b, cur[i].e, level, hierarchy, stride.data(), k, lmax,
                                 imbalance, config, config.top_seed_budget);
                    parts[i].resize(kk);
                    for (partition_t c = 0; c < kk; ++c) { parts[i][c] = {w.blk_b[c], w.blk_e[c]}; }
                };
                if (m >= T) {
                    #pragma omp parallel for num_threads(T) schedule(dynamic, 1) if (T > 1)
                    for (size_t i = 0; i < m; ++i) { process(i, (size_t) omp_get_thread_num(), 1); }
                } else if (m == 1) {
                    process(0, 0, T);
                } else {
                    const int saved_levels = omp_get_max_active_levels();
                    omp_set_max_active_levels(2);
                    #pragma omp parallel for num_threads(m) schedule(static, 1)
                    for (size_t i = 0; i < m; ++i) {
                        const size_t base = T / m, rem = T % m;
                        process(i, i * base + std::min(i, rem), base + (i < rem ? 1 : 0));
                    }
                    omp_set_max_active_levels(saved_levels);
                }
                std::vector<Item> next;
                for (size_t i = 0; i < m; ++i) {
                    for (partition_t c = 0; c < kk; ++c) {
                        if (level == 0) {
                            for (size_t x = parts[i][c].first; x < parts[i][c].second; ++x) {
                                const vertex_t u = order[x];
                                p_manager.set(u, g.v_weight(u), cur[i].offset + c);
                            }
                        } else {
                            next.push_back({parts[i][c].first, parts[i][c].second, cur[i].offset + c * stride[level]});
                        }
                    }
                }
                cur.swap(next);
            }
            repair_global(g, p_manager, k, lmax);
            if (config.neg_cycle_rounds > 0) {
                NegativeCycleRefinement::run(g, p_manager, hierarchy, distance, lmax, config.neg_cycle_rounds, config.neg_cycle_len, config.neg_cycle_steps);
            }
            if (config.qap_rounds > 0) {
                mains[0]->reseed(seed, ~(u64) 0);
                mains[0]->refine_qap(g, p_manager, hierarchy, distance, lmax, config.qap_rounds);
            }
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_FLOW_BISECTION_H
