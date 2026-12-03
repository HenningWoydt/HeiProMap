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

// Chain refinement (Waver). Combines messages by moving a sender group into a block that has no room for it. The
// message refinement only moves a group into a block with room left, and the blocks are nearly always full. Here the move is
// made anyway and the block may exceed its upper limit for a moment; it then passes load on by moving one of its own sender
// groups to another block, and so on, along a chain. The chain is kept if every block is within its limits again and the
// message cost went down in total, otherwise all its moves are undone. With `partial`, an overloaded block that has no
// whole group to give away gives up just enough weight. Options: --chain-refinement, --chain-depth, --chain-rounds,
// --chain-round-gain, --chain-partial.

#ifndef HEIPROMAP_WAVER_CHAIN_REFINEMENT_H
#define HEIPROMAP_WAVER_CHAIN_REFINEMENT_H

#include <algorithm>
#include <iostream>
#include <string>
#include <utility>
#include <memory>
#include <vector>
#include <omp.h>

#include <malloc.h>
#include "../definitions.h"
#include "../utility/profiler.h"
#include "../utility/memory_pool.h"
#include "waver_group_moves.h"

namespace HeiProMap {
    // Hyperparameters of the chain refinement.
    class WaverChainRefinementConfiguration {
    public:
        explicit WaverChainRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_depth = 3;        // moves in one chain
        u64 max_rounds = 3;       // rounds over all quotient edges; stops earlier once a round commits no chain
        f64 min_round_gain = 0.0; // stop when a round gains less than this share of the gain of the first round (0: off)
        f64 min_gain = 1e-6;      // a chain must improve the cost by more than this
        bool partial = false;     // an overloaded block may also give up only part of a sender group
        f64 gain_cutoff_fraction = 0.0; // share of the speculated gain left uncommitted (0: replay all; clashes are retried)
        u64 threads = 1;
        bool retry_conflicts = true; // search clashing chains again, serially, in the same round
        bool finest_topology = false; // run chain refinement only on the finest topology level (depth == 0)
        bool verbose = false;     // print the statistics of every round
    };

    // Chain refinement: combines messages by moving a sender group into a block that has no room for it.
    class WaverChainRefinement {
        using Base = WaverGroupMoves;
        using graph_t = Base::graph_t;
        using p_manager_t = Base::p_manager_t;
        using bv_manager_t = Base::bv_manager_t;
        using Candidate = Base::Candidate;
        using Move = Base::Move;

        struct SpecMove {
            std::vector<vertex_t> group;
            partition_t from = NO_ID;
            partition_t to = NO_ID;
            weight_t weight_to_own = 0;
            u32 e_off = 0;
            u32 e_len = 0;
        };

        struct SpecChain {
            std::vector<SpecMove> moves;
            f64 gain = 0.0;
            partition_t a = NO_ID, b = NO_ID;
            int tid = -1;
        };

        struct BlockRoom {
            weight_t self = 0;
            weight_t max1 = 0;
            weight_t max2 = 0;
            partition_t id1 = NO_ID;
        };

        struct DeltaMove {
            vertex_t u;
            weight_t w;
            partition_t from;
            partition_t to;
        };

        template<typename DistanceOracleT>
        class ChainEngine : public Base::Engine<DistanceOracleT> {
            using E = Base::Engine<DistanceOracleT>;
            using E::g; using E::pm; using E::blocks_by_degree; using E::quotient; using E::k; using E::epoch; using E::locked; using E::target_deltas;
            using E::weight_for; using E::collect_group; using E::measure; using E::targets_of; using E::deltas;
            using E::apply; using E::eject; using E::finish; using E::alpha_end; using E::beta_end;
            const WaverChainRefinementConfiguration &cfg;

        public:
            std::vector<partition_t> outer_targets;
            std::vector<partition_t> spec_targets;
            Candidate spec_first;
            std::vector<Move> spec_chain;

            ChainEngine(graph_t &t_g, p_manager_t &t_pm, bv_manager_t &t_bv, const DistanceOracleT &t_oracle,
                        const WaverChainRefinementConfiguration &t_cfg,
                        const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                        MemoryPool *t_pool = nullptr)
                : E(t_g, t_pm, t_bv, t_oracle, t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, t_pool), cfg(t_cfg) {}

            void run() {
                f64 first_gain = 0.0;
                std::vector<partition_t> targets;
                for (u64 round = 0; round < cfg.max_rounds; ++round) {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "round");
                    const std::vector<partition_t> order = blocks_by_degree();
                    u64 attempts = 0, committed = 0, rolled_back = 0;
                    f64 gain = 0.0;
                    for (const partition_t a: order) {
                        targets.clear();
                        for (const auto &he: quotient.neighbors(a)) { targets.push_back(he.target); }
                        for (const partition_t b: targets) {
                            if (quotient.weight(a, b) == 0) { continue; }
                            f64 chain_gain = 0.0;
                            const int result = try_chain(a, b, chain_gain);
                            if (result == 0) { continue; }
                            ++attempts;
                            if (result > 0) {
                                ++committed;
                                ++epoch;
                                gain += chain_gain;
                            } else {
                                ++rolled_back;
                            }
                        }
                    }
                    if (cfg.verbose) {
                        std::cout << "[chain] round " << round << ": " << attempts << " chains tried, " << committed
                                  << " kept, " << rolled_back << " undone, gain " << gain << std::endl;
                    }
                    if (committed == 0) { break; }
                    if (round == 0) { first_gain = gain; }
                    if (cfg.min_round_gain > 0.0 && gain < cfg.min_round_gain * first_gain) { break; }
                }
            }

            bool can_resolve(const partition_t a, const partition_t c, const weight_t group_weight) {
                const weight_t over = pm.bweights[c] + group_weight - pm.get_lmax(c);
                if (over <= 0) { return true; }
                if (cfg.max_depth < 2) { return false; }
                if (cfg.max_depth > 2) { return true; }
                const auto room = [&](const partition_t t) {
                    const weight_t w = t == a ? pm.bweights[a] - group_weight : pm.bweights[t];
                    return pm.get_lmax(t) - w;
                };
                for (const auto &he: quotient.neighbors(c)) {
                    const partition_t e = he.target;
                    if (e != c && room(e) >= over) { return true; }
                    for (const auto &hn: quotient.neighbors(e)) {
                        if (hn.target != c && room(hn.target) >= over) { return true; }
                    }
                }
                return false;
            }

            int try_chain(const partition_t a, const partition_t b, f64 &total) {
                const weight_t group_weight = weight_for(a, b);
                if (group_weight == 0 || pm.bweights[a] - group_weight < pm.get_lmin(a)) { return 0; }
                Candidate first;
                collect_group(a, b, first.group);
                if (first.group.empty()) { return 0; }
                measure(a, first);

                std::vector<partition_t> targets;
                targets_of(a, b, targets);
                partition_t best_c = NO_ID;
                f64 best_delta = cfg.min_gain;
                deltas(a, targets, first, target_deltas);
                for (size_t t = 0; t < targets.size(); ++t) {
                    if (target_deltas[t] > best_delta) {
                        best_delta = target_deltas[t];
                        best_c = targets[t];
                    }
                }
                if (best_c == NO_ID) { return 0; }
                if (!can_resolve(a, best_c, first.weight)) { return 0; }

                std::vector<Move> chain;
                total = best_delta;
                apply(first, a, best_c);
                for (const vertex_t u: first.group) { locked[u] = 1; }
                chain.push_back(Move{first.group, a, best_c});

                partition_t cur = best_c;
                bool resolved = pm.bweights[cur] <= pm.get_lmax(cur);
                for (u64 depth = 1; !resolved && depth < cfg.max_depth; ++depth) {
                    const bool last = depth + 1 == cfg.max_depth;
                    if (!eject(cur, last, chain, total, cur, cfg.partial)) { break; }
                    resolved = pm.bweights[cur] <= pm.get_lmax(cur);
                }

                return finish(chain, resolved, total, cfg.min_gain);
            }

            auto &get_quotient() { return quotient; }

            // Evaluates the chain from a towards b like try_chain, but always leaves the state untouched.
            // Returns true and fills `out` if the chain would be kept.
            bool speculate_chain(const partition_t a, const partition_t b, SpecChain &out) {
                const weight_t group_weight = weight_for(a, b);
                if (group_weight == 0 || pm.bweights[a] - group_weight < pm.get_lmin(a)) { return false; }
                collect_group(a, b, spec_first.group);
                if (spec_first.group.empty()) { return false; }
                measure(a, spec_first);
                targets_of(a, b, spec_targets);
                partition_t best_c = NO_ID;
                f64 best_delta = cfg.min_gain;
                deltas(a, spec_targets, spec_first, target_deltas);
                for (size_t t = 0; t < spec_targets.size(); ++t) {
                    if (target_deltas[t] > best_delta) { best_delta = target_deltas[t]; best_c = spec_targets[t]; }
                }
                if (best_c == NO_ID || !can_resolve(a, best_c, spec_first.weight)) { return false; }
                spec_chain.clear();
                f64 total = best_delta;
                apply(spec_first, a, best_c);
                for (const vertex_t u: spec_first.group) { locked[u] = 1; }
                spec_chain.push_back(Move{spec_first.group, a, best_c});
                partition_t cur = best_c;
                bool resolved = pm.bweights[cur] <= pm.get_lmax(cur);
                for (u64 depth = 1; !resolved && depth < cfg.max_depth; ++depth) {
                    const bool last = depth + 1 == cfg.max_depth;
                    if (!eject(cur, last, spec_chain, total, cur, cfg.partial)) { break; }
                    resolved = pm.bweights[cur] <= pm.get_lmax(cur);
                }
                const bool keep = resolved && total > cfg.min_gain;
                if (keep) {
                    out.moves.clear();
                    for (const Move &m : spec_chain) {
                        out.moves.push_back(SpecMove{m.group, m.from, m.to, 0, 0, 0});
                    }
                    out.gain = total; out.a = a; out.b = b; out.tid = -1;
                }
                finish(spec_chain, false, total, cfg.min_gain); // unlocks and undoes everything
                return keep;
            }

            // Re-applies a speculative chain on this (primary) engine; keeps it only if still valid and profitable.
            // diagnostics: [reason][touched_before]; reason 0 kept, 1 vertex moved, 2 lmin, 3 capacity, 4 gain too low
            u64 diag[5][2] = {{0,0},{0,0},{0,0},{0,0},{0,0}};
            std::vector<char> touched_blocks;
            Candidate replay_cand;
            std::vector<Move> replay_chain;
            void reset_touched() { touched_blocks.assign(k, 0); }

            // Thread-safe fast commit for a conflict-free SpecMove (caller guarantees disjoint {from, to} U ext)
            void apply_committed_move(const SpecMove &m, const std::pair<partition_t, weight_t> *e_ptr) {
                for (const vertex_t u : m.group) {
                    this->bv.move(g, pm, u, m.from, m.to);
                    pm.move_serial(u, g.v_weight(u), m.from, m.to);
                }
                quotient.apply_group_move(m.from, m.to, e_ptr, m.e_len, m.weight_to_own);
            }

            bool is_touched(const SpecChain &sc) const {
                for (const SpecMove &m: sc.moves) {
                    if (touched_blocks[m.from] || touched_blocks[m.to]) { return true; }
                }
                return false;
            }

            // Fast two-pointer exact delta using quotient.neighbors_const + reciprocal grid_xy
            partition_t ce_grid_W = 1;
            u64 ce_inv_W = 0;
            inline void ce_grid_xy(const partition_t id, partition_t &x, partition_t &y) const {
                if (__builtin_expect(ce_grid_W >= 2 && id < (partition_t{1} << 32), 1)) {
                    y = static_cast<partition_t>((static_cast<__uint128_t>(id) * ce_inv_W) >> 64);
                    x = id - y * ce_grid_W;
                } else {
                    y = id / ce_grid_W;
                    x = id - y * ce_grid_W;
                }
            }

            f64 fast_delta(const partition_t A, const partition_t C, Candidate &cand) const {
                if (cand.ext.size() > 1) {
                    std::sort(cand.ext.begin(), cand.ext.end(),
                              [](const auto &x, const auto &y) { return x.first < y.first; });
                }
                partition_t ax, ay, cx, cy;
                ce_grid_xy(A, ax, ay);
                ce_grid_xy(C, cx, cy);
                auto gdist = [](const partition_t x1, const partition_t y1, const partition_t x2, const partition_t y2) -> f64 {
                    return static_cast<f64>((x1 > x2 ? x1 - x2 : x2 - x1) + (y1 > y2 ? y1 - y2 : y2 - y1));
                };
                const auto &row_A = quotient.neighbors_const(A);
                const auto &row_C = quotient.neighbors_const(C);
                const size_t ra_sz = row_A.size(), rc_sz = row_C.size();
                size_t ra_i = 0, rc_i = 0;
                f64 d = 0.0;
                bool pair_A_C_removed = false;
                bool c_in_ext = false;
                for (const auto &[D, w] : cand.ext) {
                    partition_t dx, dy;
                    ce_grid_xy(D, dx, dy);
                    const f64 h_ad = gdist(ax, ay, dx, dy);
                    while (ra_i < ra_sz && row_A[ra_i].target < D) { ++ra_i; }
                    const weight_t w_A_D = (ra_i < ra_sz && row_A[ra_i].target == D) ? row_A[ra_i].weight : 0;
                    if (w_A_D > 0 && w_A_D == w) {
                        d += alpha_end + this->alpha_link * h_ad;
                        if (D == C) { pair_A_C_removed = true; }
                    }
                    if (D == C) {
                        c_in_ext = true;
                        d += (beta_end + this->beta_link * h_ad) * static_cast<f64>(w);
                    } else {
                        while (rc_i < rc_sz && row_C[rc_i].target < D) { ++rc_i; }
                        const f64 h_cd = gdist(cx, cy, dx, dy);
                        if (rc_i >= rc_sz || row_C[rc_i].target != D) {
                            d -= alpha_end + this->alpha_link * h_cd;
                        }
                        d += this->beta_link * static_cast<f64>(w) * (h_ad - h_cd);
                    }
                }
                if (cand.weight_to_own > 0) {
                    const f64 h_ca = gdist(cx, cy, ax, ay);
                    const f64 w = static_cast<f64>(cand.weight_to_own);
                    const bool has_C_A = c_in_ext ? true : (quotient.weight_const(C, A) > 0);
                    if (!has_C_A || pair_A_C_removed) { d -= alpha_end + this->alpha_link * h_ca; }
                    d -= (beta_end + this->beta_link * h_ca) * w;
                }
                return d;
            }

            void init_fast_grid() {
                ce_grid_W = this->oracle.current_W();
                if (ce_grid_W >= 2) {
                    ce_inv_W = static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(ce_grid_W) - 1) /
                                                static_cast<__uint128_t>(ce_grid_W));
                }
            }

            bool replay(const SpecChain &sc, f64 &total, std::vector<DeltaMove> *out_moves = nullptr) {
                if (is_touched(sc)) {
                    ++diag[1][1];
                    return false;
                }
                total = 0.0;
                bool ok = true;
                int reason = 0;
                int tb = 0;
                const size_t nm = sc.moves.size();
                size_t applied_cnt = 0;
                for (size_t mi = 0; mi < nm; ++mi) {
                    const SpecMove &m = sc.moves[mi];
                    for (const vertex_t u: m.group) { if (pm.partition[u] != m.from) { ok = false; reason = 1; break; } }
                    if (!ok) { break; }
                    replay_cand.group.assign(m.group.begin(), m.group.end());
                    measure(m.from, replay_cand);
                    if (pm.bweights[m.from] - replay_cand.weight < pm.get_lmin(m.from)) { ok = false; reason = 2; break; }
                    total += fast_delta(m.from, m.to, replay_cand);
                    if (mi + 1 == nm) {
                        // On the final move, check gain and lmax BEFORE calling apply() to avoid apply+undo on rejects!
                        if (pm.bweights[m.to] + replay_cand.weight > pm.get_lmax(m.to) ||
                            pm.bweights[m.from] - replay_cand.weight > pm.get_lmax(m.from)) {
                            ok = false; reason = 3; break;
                        }
                        if (total <= cfg.min_gain) { reason = 4; break; }
                        bool bounds_ok = true;
                        for (size_t pi = 0; pi < applied_cnt; ++pi) {
                            const SpecMove &pmv = sc.moves[pi];
                            const weight_t bw_t = pm.bweights[pmv.to] + (pmv.to == m.to ? replay_cand.weight : 0)
                                                                      - (pmv.to == m.from ? replay_cand.weight : 0);
                            const weight_t bw_f = pm.bweights[pmv.from] + (pmv.from == m.to ? replay_cand.weight : 0)
                                                                        - (pmv.from == m.from ? replay_cand.weight : 0);
                            if (bw_t > pm.get_lmax(pmv.to) || bw_f > pm.get_lmax(pmv.from)) {
                                bounds_ok = false; break;
                            }
                        }
                        if (!bounds_ok) { ok = false; reason = 3; break; }
                    }
                    apply(replay_cand, m.from, m.to);
                    ++applied_cnt;
                }
                const bool keep = ok && (applied_cnt == nm) && total > cfg.min_gain;
                if (ok && !keep && reason == 0) { reason = 4; }
                ++diag[reason][tb];
                if (keep) {
                    ++epoch;
                    for (size_t i = 0; i < applied_cnt; ++i) {
                        const SpecMove &m = sc.moves[i];
                        touched_blocks[m.from] = touched_blocks[m.to] = 1;
                        if (out_moves) {
                            for (const vertex_t u: m.group) {
                                out_moves->push_back(DeltaMove{u, g.v_weight(u), m.from, m.to});
                            }
                        }
                    }
                    return true;
                }
                // Undo applied moves in reverse order without copying Move vectors
                for (size_t i = applied_cnt; i-- > 0;) {
                    const SpecMove &m = sc.moves[i];
                    replay_cand.group.assign(m.group.begin(), m.group.end());
                    measure(m.to, replay_cand);
                    apply(replay_cand, m.to, m.from);
                }
                return false;
            }
        };

        // Lightweight thread-local read-only + tiny overlay worker for parallel chain speculation.
        // Eliminates n_threads full copies of PartitionManager, QuotientRows, in_group(g.n), and locked(g.n),
        // saving ~16 GB on L4 (~13.5 GB on crmhl-level-c) and all redundant quotient builds / memcpys.
        template<typename DistanceOracleT>
        class SpecWorker {
            using QuotientRows = Base::Quotient;
            using FlatView = typename QuotientRows::FlatView;
            using Entry = QuotientRows::Entry;

            const graph_t &g;
            const p_manager_t &base_pm;
            const bv_manager_t &bv;
            const bv_manager_t::FlatView *flat_bv;
            const FlatView &base_q;
            const std::vector<BlockRoom> *base_room;
            const DistanceOracleT &oracle;
            const WaverChainRefinementConfiguration &cfg;
            const f64 alpha_end, beta_end, alpha_link, beta_link;
            const bool can_prune_ub;

            // Tiny per-chain overlays (max ~30 vertices, ~6 blocks, ~10 rows) -> O(1) clear/undo, zero malloc/free
            std::vector<std::pair<vertex_t, partition_t> > moved_v;
            std::vector<std::pair<partition_t, weight_t> > delta_bw;
            std::vector<std::pair<partition_t, std::vector<Entry> > > mod_rows;
            size_t n_mod_rows = 0;
            // Source blocks that had vertices moved out of them in the current speculative chain
            // (almost always 1 block at depth 1 -> skips linear scan of moved_v on 95%+ of part_of/is_locked calls)
            partition_t moved_from[8];
            size_t n_moved_from = 0;

            inline bool has_moved_from(const partition_t b) const {
                if (__builtin_expect(n_moved_from == 0, 1)) { return false; }
                if (b == moved_from[0]) { return true; }
                for (size_t i = 1; i < n_moved_from; ++i) {
                    if (b == moved_from[i]) { return true; }
                }
                return false;
            }

            // Fast reciprocal for grid division (same as GridDistanceOracle)
            partition_t grid_W = 1;
            u64 grid_inv_W = 0;

            inline void grid_xy(const partition_t id, partition_t &x, partition_t &y) const {
                if (__builtin_expect(grid_W >= 2 && id < (partition_t{1} << 32), 1)) {
                    y = static_cast<partition_t>((static_cast<__uint128_t>(id) * grid_inv_W) >> 64);
                    x = id - y * grid_W;
                } else {
                    y = id / grid_W;
                    x = id - y * grid_W;
                }
            }

            // Reusable scratch vectors (zero per-call heap allocations)
            Candidate spec_first;
            std::vector<partition_t> spec_targets;
            std::vector<f64> target_deltas;
            std::vector<SpecMove> spec_chain;
            std::vector<std::pair<partition_t, weight_t> > tmp_chain_exts;
            std::vector<std::pair<partition_t, weight_t> > *ext_arena = nullptr;
            int worker_tid = -1;
            std::vector<char> vanishes;
            std::vector<partition_t> ext_x, ext_y;

            // Single-pass outer block L1-cache summary scratch (slot-indexed into row_a, zero std::sort)
            std::vector<partition_t> outer_nbrs;
            std::vector<std::vector<u32> > outer_idx_groups;
            std::vector<weight_t> outer_weights;
            std::vector<vertex_t> bnd_verts;
            std::vector<vertex_t> ej_bnd_verts;
            std::vector<std::pair<vertex_t, u32> > bnd_sorted;
            std::vector<weight_t> bnd_own_total;
            std::vector<u32> bnd_ext_off;
            std::vector<std::pair<u32, weight_t> > bnd_ext_data;
            std::vector<weight_t> slot_w;
            Candidate top_cand[2];

            // Reusable eject() scratch (supports depth up to max_depth without reallocating)
            std::vector<partition_t> ej_nbrs;
            std::vector<std::vector<vertex_t> > ej_groups;
            std::vector<weight_t> ej_weights;
            Candidate ej_best, ej_cand;
            std::vector<partition_t> ej_targets;
            std::vector<f64> ej_deltas;

            inline partition_t part_of(const vertex_t u) const {
                const partition_t bp = base_pm[u];
                if (__builtin_expect(n_moved_from > 0, 0) && has_moved_from(bp)) {
                    for (size_t i = moved_v.size(); i-- > 0;) {
                        if (moved_v[i].first == u) { return moved_v[i].second; }
                    }
                }
                return bp;
            }

            inline bool is_locked(const vertex_t u) const {
                if (__builtin_expect(n_moved_from > 0, 0)) {
                    for (const auto &p : moved_v) {
                        if (p.first == u) { return true; }
                    }
                }
                return false;
            }

            inline weight_t bweight(const partition_t x) const {
                weight_t w = base_pm.bweights[x];
                if (__builtin_expect(!delta_bw.empty(), 0)) {
                    for (const auto &p : delta_bw) {
                        if (p.first == x) { w += p.second; break; }
                    }
                }
                return w;
            }

            inline void add_bweight(const partition_t x, const weight_t d) {
                for (auto &p : delta_bw) {
                    if (p.first == x) { p.second += d; return; }
                }
                delta_bw.emplace_back(x, d);
            }

            struct RowSpan {
                const Entry *ptr;
                size_t len;
                inline const Entry *begin() const { return ptr; }
                inline const Entry *end() const { return ptr + len; }
                inline size_t size() const { return len; }
                inline const Entry &operator[](const size_t i) const { return ptr[i]; }
            };

            inline RowSpan q_neighbors(const partition_t x) const {
                if (__builtin_expect(n_mod_rows > 0, 0)) {
                    for (size_t i = 0; i < n_mod_rows; ++i) {
                        if (mod_rows[i].first == x) {
                            return RowSpan{mod_rows[i].second.data(), mod_rows[i].second.size()};
                        }
                    }
                }
                return RowSpan{base_q.row_begin(x), base_q.row_size(x)};
            }

            inline weight_t q_weight(const partition_t x, const partition_t y) const {
                const RowSpan row = q_neighbors(x);
                const Entry *it = std::lower_bound(row.begin(), row.end(), y,
                                                   [](const Entry &e, const partition_t t) { return e.target < t; });
                return it != row.end() && it->target == y ? it->weight : 0;
            }

            std::vector<Entry> &q_mut_row(const partition_t x) {
                for (size_t i = 0; i < n_mod_rows; ++i) {
                    if (mod_rows[i].first == x) { return mod_rows[i].second; }
                }
                if (n_mod_rows == mod_rows.size()) {
                    mod_rows.emplace_back();
                }
                auto &slot = mod_rows[n_mod_rows++];
                slot.first = x;
                slot.second.assign(base_q.row_begin(x), base_q.row_end(x));
                return slot.second;
            }

            void q_add(const partition_t x, const partition_t y, const weight_t delta) {
                if (delta == 0) { return; }
                auto &row = q_mut_row(x);
                auto it = std::lower_bound(row.begin(), row.end(), y,
                                           [](const Entry &e, const partition_t t) { return e.target < t; });
                if (it != row.end() && it->target == y) {
                    it->weight += delta;
                    if (it->weight == 0) { row.erase(it); }
                } else {
                    row.insert(it, Entry{y, delta});
                }
            }

            void q_apply_group_move(const partition_t a, const partition_t c,
                                    const std::vector<std::pair<partition_t, weight_t> > &ext,
                                    const weight_t to_a) {
                for (const auto &[d, dw] : ext) {
                    if (d == c) {
                        q_add(a, c, -dw);
                        q_add(c, a, -dw);
                    } else {
                        q_add(a, d, -dw);
                        q_add(d, a, -dw);
                        q_add(c, d, +dw);
                        q_add(d, c, +dw);
                    }
                }
                if (to_a > 0) {
                    q_add(a, c, +to_a);
                    q_add(c, a, +to_a);
                }
            }

            void spec_apply(const Candidate &c, const partition_t from, const partition_t to) {
                for (const vertex_t u : c.group) {
                    moved_v.emplace_back(u, to);
                }
                if (!has_moved_from(from) && n_moved_from < 8) {
                    moved_from[n_moved_from++] = from;
                }
                add_bweight(from, -c.weight);
                add_bweight(to, +c.weight);
                q_apply_group_move(from, to, c.ext, c.weight_to_own);
            }

            inline void spec_reset() {
                moved_v.clear();
                delta_bw.clear();
                n_mod_rows = 0;
                n_moved_from = 0;
            }

            // Collect sender groups ONLY for the pre-filtered sorted `nbrs` list in ONE pass over bv(x) with prefetching.
            void collect_groups_for_nbrs(const partition_t x,
                                         const std::vector<partition_t> &nbrs,
                                         std::vector<std::vector<vertex_t> > &groups,
                                         std::vector<weight_t> &weights) {
                const size_t nn = nbrs.size();
                if (groups.size() < nn) { groups.resize(nn); }
                for (size_t i = 0; i < nn; ++i) { groups[i].clear(); }
                weights.assign(nn, 0);
                if (nn == 0) { return; }

                const bool check_lock = has_moved_from(x);
                const vertex_t *bptr = nullptr;
                size_t nb = 0;
                if (flat_bv && !check_lock) {
                    bptr = flat_bv->begin(x);
                    nb = flat_bv->size(x);
                } else {
                    ej_bnd_verts.clear();
                    if (flat_bv) {
                        const vertex_t *fp = flat_bv->begin(x);
                        const size_t fn = flat_bv->size(x);
                        for (size_t i = 0; i < fn; ++i) {
                            if (!is_locked(fp[i])) { ej_bnd_verts.push_back(fp[i]); }
                        }
                    } else {
                        for (const vertex_t u : bv.boundary(x)) {
                            if (check_lock && is_locked(u)) { continue; }
                            ej_bnd_verts.push_back(u);
                        }
                    }
                    bptr = ej_bnd_verts.data();
                    nb = ej_bnd_verts.size();
                }
                for (size_t bi = 0; bi < nb; ++bi) {
                    if (bi + 6 < nb) { __builtin_prefetch(&g.neighborhoods[bptr[bi + 6]]); }
                    if (bi + 3 < nb) { __builtin_prefetch(&g.edges_v[g.neighborhoods[bptr[bi + 3]]]); }
                    if (bi + 1 < nb) {
                        const vertex_t pu = bptr[bi + 1];
                        for (size_t pj = g.neighborhoods[pu]; pj < g.neighborhoods[pu + 1]; ++pj) {
                            __builtin_prefetch(&base_pm[g.edges_v[pj]]);
                        }
                    }
                    const vertex_t u = bptr[bi];
                    const weight_t uw = g.v_weight(u);
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t d = part_of(g.edges_v[j]);
                        if (d == x) { continue; }
                        size_t slot = nn;
                        if (nn <= 16) {
                            for (size_t s = 0; s < nn; ++s) {
                                if (nbrs[s] == d) { slot = s; break; }
                            }
                        } else {
                            const auto it = std::lower_bound(nbrs.begin(), nbrs.end(), d);
                            if (it != nbrs.end() && *it == d) {
                                slot = static_cast<size_t>(it - nbrs.begin());
                            }
                        }
                        if (slot < nn) {
                            auto &grp = groups[slot];
                            if (grp.empty() || grp.back() != u) {
                                grp.push_back(u);
                                weights[slot] += uw;
                            }
                        }
                    }
                }
            }

            // Collect all sender groups S_{x, e} and their weights in ONE pass over bv(x).
            void collect_all_groups(const partition_t x,
                                    std::vector<partition_t> &nbrs,
                                    std::vector<std::vector<vertex_t> > &groups,
                                    std::vector<weight_t> &weights) {
                const auto &row = q_neighbors(x);
                const size_t nn = row.size();
                nbrs.resize(nn);
                for (size_t i = 0; i < nn; ++i) { nbrs[i] = row[i].target; }
                collect_groups_for_nbrs(x, nbrs, groups, weights);
            }

            void collect_group(const partition_t x, const partition_t e, std::vector<vertex_t> &out) const {
                out.clear();
                for (const vertex_t u : bv.boundary(x)) {
                    if (is_locked(u)) { continue; }
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (part_of(g.edges_v[j]) == e) {
                            out.push_back(u);
                            break;
                        }
                    }
                }
            }

            // Measures group weight, weight_to_own, and produces c.ext sorted by block ID.
            void measure(const partition_t x, Candidate &c) const {
                c.weight = 0;
                c.weight_to_own = 0;
                if (g.uniform_v_weights) {
                    c.weight = static_cast<weight_t>(c.group.size());
                } else {
                    for (const vertex_t u : c.group) { c.weight += g.v_weight(u); }
                }
                const size_t gsz = c.group.size();
                c.ext.clear();
                if (gsz == 1) {
                    const vertex_t u = c.group[0];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t d = part_of(g.edges_v[j]);
                        const weight_t w = g.edge_w(j);
                        if (d == x) {
                            c.weight_to_own += w;
                            continue;
                        }
                        if (!c.ext.empty() && c.ext.back().first == d) {
                            c.ext.back().second += w;
                        } else {
                            c.ext.emplace_back(d, w);
                        }
                    }
                } else {
                    const bool use_bsearch = gsz > 16;
                    if (use_bsearch) { std::sort(c.group.begin(), c.group.end()); }
                    auto in_grp = [&](const vertex_t v) {
                        if (use_bsearch) { return std::binary_search(c.group.begin(), c.group.end(), v); }
                        for (const vertex_t gv : c.group) { if (gv == v) { return true; } }
                        return false;
                    };
                    for (const vertex_t u : c.group) {
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const vertex_t v = g.edges_v[j];
                            const partition_t d = part_of(v);
                            const weight_t w = g.edge_w(j);
                            if (d == x) {
                                if (!in_grp(v)) { c.weight_to_own += w; }
                                continue;
                            }
                            if (!c.ext.empty() && c.ext.back().first == d) {
                                c.ext.back().second += w;
                            } else {
                                c.ext.emplace_back(d, w);
                            }
                        }
                    }
                }
                if (c.ext.size() > 1) {
                    std::sort(c.ext.begin(), c.ext.end(),
                              [](const auto &a, const auto &b) { return a.first < b.first; });
                    size_t wr = 0;
                    for (size_t rd = 1; rd < c.ext.size(); ++rd) {
                        if (c.ext[rd].first == c.ext[wr].first) {
                            c.ext[wr].second += c.ext[rd].second;
                        } else {
                            c.ext[++wr] = c.ext[rd];
                        }
                    }
                    c.ext.resize(wr + 1);
                }
            }

            void targets_of(const partition_t x, const partition_t e, std::vector<partition_t> &out) const {
                out.clear();
                out.push_back(e);
                for (const auto &he : q_neighbors(e)) {
                    if (he.target != x) { out.push_back(he.target); }
                }
            }

            // Assumes c.ext is already sorted by block ID (guaranteed by measure()).
            // When min_threshold > -1e299 and cost params are non-negative, prunes targets that cannot beat min_threshold.
            void deltas(const partition_t from, const std::vector<partition_t> &targets, const Candidate &c,
                        std::vector<f64> &out, const f64 min_threshold = -1e300) {
                const auto &ext_sorted = c.ext;
                const size_t ne = ext_sorted.size();
                const auto dist = [](const partition_t xp, const partition_t yp, const partition_t xq, const partition_t yq) {
                    return static_cast<f64>((xp > xq ? xp - xq : xq - xp) + (yp > yq ? yp - yq : yq - yp));
                };
                partition_t from_x, from_y;
                grid_xy(from, from_x, from_y);
                ext_x.resize(ne);
                ext_y.resize(ne);
                f64 removed = 0.0, beta_from = 0.0;
                weight_t max_ext_w = 0;
                vanishes.assign(ne, 0);
                {
                    const auto &row_from = q_neighbors(from);
                    size_t rf_j = 0;
                    const size_t rf_sz = row_from.size();
                    for (size_t i = 0; i < ne; ++i) {
                        const auto &[d, w] = ext_sorted[i];
                        if (w > max_ext_w) { max_ext_w = w; }
                        grid_xy(d, ext_x[i], ext_y[i]);
                        const f64 dist_a = dist(from_x, from_y, ext_x[i], ext_y[i]);
                        while (rf_j < rf_sz && row_from[rf_j].target < d) { ++rf_j; }
                        const weight_t w_a_d = (rf_j < rf_sz && row_from[rf_j].target == d) ? row_from[rf_j].weight : 0;
                        if (w_a_d > 0 && w_a_d == w) {
                            vanishes[i] = 1;
                            removed += alpha_end + alpha_link * dist_a;
                        }
                        beta_from += beta_link * static_cast<f64>(w) * dist_a;
                    }
                }
                out.resize(targets.size());
                const bool prune = can_prune_ub && (min_threshold > -1e299);
                if (prune) {
                    const f64 ub = removed + beta_from + beta_end * static_cast<f64>(max_ext_w)
                                   - (c.weight_to_own > 0 ? (beta_end + beta_link) * static_cast<f64>(c.weight_to_own) : 0.0);
                    if (ub <= min_threshold) {
                        std::fill(out.begin(), out.end(), -1e300);
                        return;
                    }
                }
                for (size_t t = 0; t < targets.size(); ++t) {
                    const partition_t to = targets[t];
                    partition_t to_x, to_y;
                    grid_xy(to, to_x, to_y);
                    f64 delta = removed + beta_from;
                    const f64 dist_ca = (c.weight_to_own > 0) ? dist(to_x, to_y, from_x, from_y) : 0.0;
                    if (c.weight_to_own > 0) {
                        const f64 w = static_cast<f64>(c.weight_to_own);
                        delta -= beta_end * w + beta_link * w * dist_ca;
                        if (prune && delta + beta_end * static_cast<f64>(max_ext_w) <= min_threshold) {
                            out[t] = -1e300;
                            continue;
                        }
                    }
                    const auto &row = q_neighbors(to);
                    bool pair_removed = false;
                    bool to_in_ext = false;
                    bool pruned = false;
                    size_t j = 0;
                    const size_t r_sz = row.size();
                    for (size_t i = 0; i < ne; ++i) {
                        const auto &[d, w] = ext_sorted[i];
                        if (d == to) {
                            to_in_ext = true;
                            pair_removed = vanishes[i] != 0;
                            delta += beta_end * static_cast<f64>(w);
                            continue;
                        }
                        while (j < r_sz && row[j].target < d) { ++j; }
                        const f64 dist_c = dist(to_x, to_y, ext_x[i], ext_y[i]);
                        if (j >= r_sz || row[j].target != d) { delta -= alpha_end + alpha_link * dist_c; }
                        delta -= beta_link * static_cast<f64>(w) * dist_c;
                        if (prune && (to_in_ext || d > to) && delta <= min_threshold) {
                            pruned = true;
                            break;
                        }
                    }
                    if (pruned) {
                        out[t] = -1e300;
                        continue;
                    }
                    if (c.weight_to_own > 0) {
                        const bool has_to_from = to_in_ext ? true : (q_weight(to, from) > 0);
                        if (!has_to_from || pair_removed) { delta -= alpha_end + alpha_link * dist_ca; }
                    }
                    out[t] = delta;
                }
            }

            bool can_resolve(const partition_t a, const partition_t c, const weight_t group_weight) const {
                const weight_t over = bweight(c) + group_weight - base_pm.get_lmax(c);
                if (over <= 0) { return true; }
                if (cfg.max_depth < 2) { return false; }
                if (cfg.max_depth > 2) { return true; }
                if (base_room) {
                    if (base_pm.get_lmax(a) - (bweight(a) - group_weight) >= over) { return true; }
                    for (const auto &he : q_neighbors(c)) {
                        const partition_t e = he.target;
                        if (e == c) { continue; }
                        const BlockRoom &br = (*base_room)[e];
                        const weight_t r_nbr = (br.id1 != c) ? br.max1 : br.max2;
                        if (br.self >= over || r_nbr >= over) { return true; }
                    }
                    return false;
                }
                const auto room = [&](const partition_t t) {
                    const weight_t w = t == a ? bweight(a) - group_weight : bweight(t);
                    return base_pm.get_lmax(t) - w;
                };
                for (const auto &he : q_neighbors(c)) {
                    const partition_t e = he.target;
                    if (e != c && room(e) >= over) { return true; }
                    for (const auto &hn : q_neighbors(e)) {
                        if (hn.target != c && room(hn.target) >= over) { return true; }
                    }
                }
                return false;
            }

            bool eject(const partition_t from, const bool last, std::vector<SpecMove> &chain,
                       f64 &total, partition_t &cur, const bool partial, const f64 min_chain_gain) {
                const weight_t bw_from = bweight(from);
                const weight_t over = bw_from - base_pm.get_lmax(from);
                if (over <= 0) { return true; }
                const weight_t lmin_from = base_pm.get_lmin(from);
                if (bw_from - over < lmin_from) { return false; }
                // Precompute max room among the ~2 blocks in delta_bw that lost weight (gained extra room)
                weight_t max_delta_room = 0;
                for (const auto &[blk, dbw] : delta_bw) {
                    if (blk != from && dbw < 0) {
                        const weight_t r = base_pm.get_lmax(blk) - (base_pm.bweights[blk] + dbw);
                        if (r > max_delta_room) { max_delta_room = r; }
                    }
                }

                // On final depth (`last == true`), pre-filter `ej_nbrs` to ONLY neighbors with >= `over` 1-/2-hop room
                if (last) {
                    ej_nbrs.clear();
                    const bool check_delta = (max_delta_room >= over);
                    for (const auto &he : q_neighbors(from)) {
                        const partition_t e = he.target;
                        bool ok = false;
                        if (base_room && !check_delta) {
                            const BlockRoom &br = (*base_room)[e];
                            const weight_t r_nbr = (br.id1 != from) ? br.max1 : br.max2;
                            ok = (br.self >= over || r_nbr >= over);
                        } else {
                            if (base_pm.get_lmax(e) - bweight(e) >= over) {
                                ok = true;
                            } else {
                                for (const auto &hn : q_neighbors(e)) {
                                    if (hn.target != from && base_pm.get_lmax(hn.target) - bweight(hn.target) >= over) {
                                        ok = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if (ok) { ej_nbrs.push_back(e); }
                    }
                    if (ej_nbrs.empty()) { return false; }
                    collect_groups_for_nbrs(from, ej_nbrs, ej_groups, ej_weights);
                } else {
                    collect_all_groups(from, ej_nbrs, ej_groups, ej_weights);
                }

                partition_t best_to = NO_ID;
                bool best_fits = false;
                f64 best_delta = -1e300;

                for (size_t idx = 0; idx < ej_nbrs.size(); ++idx) {
                    const partition_t e = ej_nbrs[idx];
                    const weight_t group_weight = ej_weights[idx];
                    if (group_weight == 0) { continue; }
                    const bool need_fit = last || best_fits;
                    if (!partial) {
                        if (group_weight < over || bw_from - group_weight < lmin_from) { continue; }
                        if (need_fit) {
                            bool room = false;
                            if (base_room && max_delta_room < group_weight) {
                                const BlockRoom &br = (*base_room)[e];
                                const weight_t r_nbr = (br.id1 != from) ? br.max1 : br.max2;
                                room = (br.self >= group_weight || r_nbr >= group_weight);
                            } else {
                                room = bweight(e) + group_weight <= base_pm.get_lmax(e);
                                for (const auto &hn : q_neighbors(e)) {
                                    if (room) { break; }
                                    room = hn.target != from && bweight(hn.target) + group_weight <= base_pm.get_lmax(hn.target);
                                }
                            }
                            if (!room) { continue; }
                        }
                    }
                    ej_cand.group.swap(ej_groups[idx]);
                    if (ej_cand.group.empty()) { continue; }
                    measure(from, ej_cand);
                    if (ej_cand.weight < over || bw_from - ej_cand.weight < lmin_from) { continue; }
                    if (need_fit && base_room && max_delta_room < ej_cand.weight && (*base_room)[e].max1 < ej_cand.weight) {
                        ej_targets.clear();
                        if (bweight(e) + ej_cand.weight <= base_pm.get_lmax(e)) { ej_targets.push_back(e); }
                        if (ej_targets.empty()) { continue; }
                    } else {
                        targets_of(from, e, ej_targets);
                        if (need_fit) {
                            size_t kept = 0;
                            for (const partition_t to : ej_targets) {
                                if (bweight(to) + ej_cand.weight <= base_pm.get_lmax(to)) { ej_targets[kept++] = to; }
                            }
                            ej_targets.resize(kept);
                            if (ej_targets.empty()) { continue; }
                        }
                    }
                    const f64 min_thr = last
                                            ? std::max(best_delta, min_chain_gain - total)
                                            : (best_fits ? best_delta : -1e300);
                    deltas(from, ej_targets, ej_cand, ej_deltas, min_thr);
                    for (size_t t = 0; t < ej_targets.size(); ++t) {
                        const partition_t to = ej_targets[t];
                        const bool fits = need_fit ? true : (bweight(to) + ej_cand.weight <= base_pm.get_lmax(to));
                        const f64 d = ej_deltas[t];
                        if (last && total + d <= min_chain_gain) { continue; }
                        const bool better = best_to == NO_ID || (fits && !best_fits) || (fits == best_fits && d > best_delta);
                        if (better) {
                            ej_best = ej_cand;
                            best_to = to;
                            best_fits = fits;
                            best_delta = d;
                        }
                    }
                }
                if (best_to == NO_ID) { return false; }
                // On the final depth (`last == true`), `best_to` is guaranteed to fit and the loop terminates
                // immediately, so skip mutating mod_rows in spec_apply.
                if (!last) {
                    spec_apply(ej_best, from, best_to);
                } else {
                    add_bweight(from, -ej_best.weight);
                    add_bweight(best_to, +ej_best.weight);
                }
                total += best_delta;
                const u32 e_off = static_cast<u32>(tmp_chain_exts.size());
                const u32 e_len = static_cast<u32>(ej_best.ext.size());
                tmp_chain_exts.insert(tmp_chain_exts.end(), ej_best.ext.begin(), ej_best.ext.end());
                chain.push_back(SpecMove{ej_best.group, from, best_to, ej_best.weight_to_own, e_off, e_len});
                cur = best_to;
                return true;
            }

            bool run_chain_from_measured(const partition_t a, const partition_t b,
                                         const Candidate &first_cand, const partition_t best_c,
                                         const f64 best_delta, const f64 min_chain_gain, SpecChain &out) {
                if (best_c == NO_ID || !can_resolve(a, best_c, first_cand.weight)) { return false; }
                // Fast-path: if best_c already has room at depth 0, skip spec_apply / mod_rows completely!
                if (base_pm.bweights[best_c] + first_cand.weight <= base_pm.get_lmax(best_c)) {
                    if (best_delta <= min_chain_gain) { return false; }
                    const u32 e_off0 = ext_arena ? static_cast<u32>(ext_arena->size()) : 0;
                    const u32 e_len0 = static_cast<u32>(first_cand.ext.size());
                    if (ext_arena) {
                        ext_arena->insert(ext_arena->end(), first_cand.ext.begin(), first_cand.ext.end());
                    }
                    out.moves.clear();
                    out.moves.push_back(SpecMove{first_cand.group, a, best_c, first_cand.weight_to_own, e_off0, e_len0});
                    out.gain = best_delta;
                    out.a = a;
                    out.b = b;
                    out.tid = worker_tid;
                    return true;
                }
                spec_chain.clear();
                tmp_chain_exts.clear();
                f64 total = best_delta;
                spec_apply(first_cand, a, best_c);
                const u32 e_off0 = 0;
                const u32 e_len0 = static_cast<u32>(first_cand.ext.size());
                tmp_chain_exts.insert(tmp_chain_exts.end(), first_cand.ext.begin(), first_cand.ext.end());
                spec_chain.push_back(SpecMove{first_cand.group, a, best_c, first_cand.weight_to_own, e_off0, e_len0});
                partition_t cur = best_c;
                bool resolved = false;
                for (u64 depth = 1; !resolved && depth < cfg.max_depth; ++depth) {
                    const bool last = depth + 1 == cfg.max_depth;
                    if (!eject(cur, last, spec_chain, total, cur, cfg.partial, min_chain_gain)) { break; }
                    resolved = bweight(cur) <= base_pm.get_lmax(cur);
                }
                const bool keep = resolved && total > min_chain_gain;
                if (keep) {
                    const u32 arena_base = ext_arena ? static_cast<u32>(ext_arena->size()) : 0;
                    if (ext_arena) {
                        ext_arena->insert(ext_arena->end(), tmp_chain_exts.begin(), tmp_chain_exts.end());
                        for (SpecMove &m : spec_chain) { m.e_off += arena_base; }
                    }
                    out.moves = spec_chain;
                    out.gain = total;
                    out.a = a;
                    out.b = b;
                    out.tid = worker_tid;
                }
                spec_reset();
                return keep;
            }

            bool speculate_from_group(const partition_t a, const partition_t b,
                                      std::vector<vertex_t> &grp, SpecChain &out) {
                spec_first.group.swap(grp);
                if (spec_first.group.empty()) { return false; }
                measure(a, spec_first);
                targets_of(a, b, spec_targets);
                partition_t best_c = NO_ID;
                f64 best_delta = cfg.min_gain;
                deltas(a, spec_targets, spec_first, target_deltas, cfg.min_gain);
                for (size_t t = 0; t < spec_targets.size(); ++t) {
                    if (target_deltas[t] > best_delta) { best_delta = target_deltas[t]; best_c = spec_targets[t]; }
                }
                return run_chain_from_measured(a, b, spec_first, best_c, best_delta, cfg.min_gain, out);
            }

        public:
            SpecWorker(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv,
                       const FlatView &t_q, const DistanceOracleT &t_oracle,
                       const WaverChainRefinementConfiguration &t_cfg,
                       const f64 t_ae, const f64 t_be, const f64 t_al, const f64 t_bl,
                       std::vector<std::pair<partition_t, weight_t> > *t_ext_arena = nullptr,
                       const int t_tid = -1,
                       const std::vector<BlockRoom> *t_room = nullptr,
                       const bv_manager_t::FlatView *t_flat_bv = nullptr)
                : g(t_g), base_pm(t_pm), bv(t_bv), flat_bv(t_flat_bv), base_q(t_q), base_room(t_room), oracle(t_oracle), cfg(t_cfg),
                  alpha_end(t_ae), beta_end(t_be), alpha_link(t_al), beta_link(t_bl),
                  can_prune_ub(t_ae >= 0.0 && t_be >= 0.0 && t_al >= 0.0 && t_bl >= 0.0),
                  ext_arena(t_ext_arena), worker_tid(t_tid) {
                grid_W = oracle.current_W();
                if (grid_W >= 2) {
                    grid_inv_W = static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(grid_W) - 1) /
                                                  static_cast<__uint128_t>(grid_W));
                }
            }

            // Explore block a in ONE DRAM pass over bv(a) (L1-cached per-vertex summary),
            // run eject() only on the top-2 depth-0 moves, and emit at most the single best chain per block a.
            void explore_block(const partition_t a, std::vector<SpecChain> &out_chains) {
                const RowSpan row = q_neighbors(a);
                const size_t nn = row.size();
                if (nn == 0) { return; }
                outer_nbrs.resize(nn);
                for (size_t i = 0; i < nn; ++i) { outer_nbrs[i] = row[i].target; }
                if (outer_idx_groups.size() < nn) { outer_idx_groups.resize(nn); }
                for (size_t i = 0; i < nn; ++i) { outer_idx_groups[i].clear(); }
                outer_weights.assign(nn, 0);

                const vertex_t *bptr = nullptr;
                size_t nb = 0;
                if (flat_bv) {
                    bptr = flat_bv->begin(a);
                    nb = flat_bv->size(a);
                } else {
                    bnd_verts.clear();
                    for (const vertex_t u : bv.boundary(a)) { bnd_verts.push_back(u); }
                    bptr = bnd_verts.data();
                    nb = bnd_verts.size();
                }
                if (nb == 0) { return; }
                bnd_own_total.resize(nb);
                bnd_ext_off.resize(nb + 1);
                bnd_ext_data.clear();

                for (size_t vi = 0; vi < nb; ++vi) {
                    if (vi + 6 < nb) { __builtin_prefetch(&g.neighborhoods[bptr[vi + 6]]); }
                    if (vi + 3 < nb) { __builtin_prefetch(&g.edges_v[g.neighborhoods[bptr[vi + 3]]]); }
                    if (vi + 1 < nb) {
                        const vertex_t pu = bptr[vi + 1];
                        for (size_t pj = g.neighborhoods[pu]; pj < g.neighborhoods[pu + 1]; ++pj) {
                            __builtin_prefetch(&base_pm[g.edges_v[pj]]);
                        }
                    }
                    const vertex_t u = bptr[vi];
                    const u32 vi32 = static_cast<u32>(vi);
                    const weight_t uw = g.v_weight(u);
                    const u32 ext_beg = static_cast<u32>(bnd_ext_data.size());
                    bnd_ext_off[vi] = ext_beg;
                    weight_t own_tot = 0;

                    partition_t last_d = NO_ID;
                    u32 last_slot = UINT32_MAX;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        const partition_t d = base_pm[v];
                        const weight_t w = g.edge_w(j);
                        if (d == a) {
                            own_tot += w;
                            continue;
                        }
                        u32 slot = UINT32_MAX;
                        if (d == last_d) {
                            slot = last_slot;
                        } else {
                            if (nn <= 16) {
                                for (size_t s = 0; s < nn; ++s) {
                                    if (outer_nbrs[s] == d) { slot = static_cast<u32>(s); break; }
                                }
                            } else {
                                const auto it = std::lower_bound(outer_nbrs.begin(), outer_nbrs.end(), d);
                                if (it != outer_nbrs.end() && *it == d) {
                                    slot = static_cast<u32>(it - outer_nbrs.begin());
                                }
                            }
                            last_d = d;
                            last_slot = slot;
                        }
                        if (slot == UINT32_MAX) { continue; }
                        bool merged = false;
                        for (size_t ei = ext_beg; ei < bnd_ext_data.size(); ++ei) {
                            if (bnd_ext_data[ei].first == slot) {
                                bnd_ext_data[ei].second += w;
                                merged = true;
                                break;
                            }
                        }
                        if (!merged) {
                            bnd_ext_data.emplace_back(slot, w);
                            outer_idx_groups[slot].push_back(vi32);
                            outer_weights[slot] += uw;
                        }
                    }
                    bnd_own_total[vi] = own_tot;
                }
                bnd_ext_off[nb] = static_cast<u32>(bnd_ext_data.size());
                slot_w.assign(nn, 0);

                const weight_t a_avail = base_pm.bweights[a] - base_pm.get_lmin(a);
                // Keep top-2 depth-0 moves by best_delta descending
                int n_top = 0;
                partition_t top_b[2] = {NO_ID, NO_ID};
                partition_t top_c[2] = {NO_ID, NO_ID};
                f64 top_d[2] = {cfg.min_gain, cfg.min_gain};

                for (size_t idx = 0; idx < nn; ++idx) {
                    const weight_t gw = outer_weights[idx];
                    if (gw == 0 || gw > a_avail) { continue; }
                    const auto &idx_grp = outer_idx_groups[idx];
                    const size_t gsz = idx_grp.size();
                    if (gsz == 0) { continue; }

                    // Measure group: slot-indexed external edges (already sorted, zero std::sort!) + gsz==1/2/>=3 fast-path
                    spec_first.weight = gw;
                    spec_first.weight_to_own = 0;
                    for (const u32 vi : idx_grp) {
                        spec_first.weight_to_own += bnd_own_total[vi];
                        for (u32 ei = bnd_ext_off[vi], ee = bnd_ext_off[vi + 1]; ei < ee; ++ei) {
                            slot_w[bnd_ext_data[ei].first] += bnd_ext_data[ei].second;
                        }
                    }
                    spec_first.ext.clear();
                    for (size_t s = 0; s < nn; ++s) {
                        const weight_t w = slot_w[s];
                        if (w != 0) {
                            slot_w[s] = 0;
                            spec_first.ext.emplace_back(outer_nbrs[s], w);
                        }
                    }
                    if (gsz == 2) {
                        const vertex_t u0 = bptr[idx_grp[0]];
                        const vertex_t u1 = bptr[idx_grp[1]];
                        for (size_t j = g.neighborhoods[u0]; j < g.neighborhoods[u0 + 1]; ++j) {
                            if (g.edges_v[j] == u1) {
                                spec_first.weight_to_own -= 2 * g.edge_w(j);
                                break;
                            }
                        }
                    } else if (gsz >= 3) {
                        bnd_sorted.resize(gsz);
                        for (size_t gi = 0; gi < gsz; ++gi) { bnd_sorted[gi] = {bptr[idx_grp[gi]], 0}; }
                        const bool use_bs = (gsz > 16);
                        if (use_bs) {
                            std::sort(bnd_sorted.begin(), bnd_sorted.end(),
                                      [](const auto &x, const auto &y) { return x.first < y.first; });
                        }
                        for (size_t gi = 0; gi < gsz; ++gi) {
                            const vertex_t u = bnd_sorted[gi].first;
                            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                const vertex_t v = g.edges_v[j];
                                bool in_g = false;
                                if (!use_bs) {
                                    for (size_t k_i = 0; k_i < gsz; ++k_i) {
                                        if (bnd_sorted[k_i].first == v) { in_g = true; break; }
                                    }
                                } else {
                                    const auto it = std::lower_bound(
                                        bnd_sorted.begin(), bnd_sorted.end(), v,
                                        [](const auto &p, const vertex_t t) { return p.first < t; });
                                    in_g = (it != bnd_sorted.end() && it->first == v);
                                }
                                if (in_g) { spec_first.weight_to_own -= g.edge_w(j); }
                            }
                        }
                    }

                    const partition_t b = outer_nbrs[idx];
                    targets_of(a, b, spec_targets);
                    const f64 min_thr = (n_top == 2) ? top_d[1] : cfg.min_gain;
                    deltas(a, spec_targets, spec_first, target_deltas, min_thr);
                    partition_t best_c = NO_ID;
                    f64 best_delta = min_thr;
                    for (size_t t = 0; t < spec_targets.size(); ++t) {
                        if (target_deltas[t] > best_delta) {
                            best_delta = target_deltas[t];
                            best_c = spec_targets[t];
                        }
                    }
                    if (best_c == NO_ID || !can_resolve(a, best_c, gw)) { continue; }

                    // Insert into top-2
                    int slot = -1;
                    if (n_top == 0 || best_delta > top_d[0]) {
                        if (n_top >= 1) {
                            top_b[1] = top_b[0];
                            top_c[1] = top_c[0];
                            top_d[1] = top_d[0];
                            top_cand[1] = std::move(top_cand[0]);
                        }
                        slot = 0;
                        if (n_top < 2) { ++n_top; }
                    } else if (n_top == 1 || best_delta > top_d[1]) {
                        slot = 1;
                        n_top = 2;
                    }
                    if (slot >= 0) {
                        top_b[slot] = b;
                        top_c[slot] = best_c;
                        top_d[slot] = best_delta;
                        top_cand[slot].weight = gw;
                        top_cand[slot].weight_to_own = spec_first.weight_to_own;
                        top_cand[slot].ext.swap(spec_first.ext);
                        top_cand[slot].group.clear();
                        top_cand[slot].group.reserve(idx_grp.size());
                        for (const u32 vi : idx_grp) { top_cand[slot].group.push_back(bptr[vi]); }
                    }
                }

                // Run eject() on top-2 starting moves; skip #2 only if #1's resolved gain already >= #2's depth-0 gain.
                SpecChain best_sc;
                bool has_best = false;
                f64 best_gain = cfg.min_gain;
                for (int ti = 0; ti < n_top; ++ti) {
                    if (ti > 0 && has_best && best_gain >= top_d[ti]) { break; }
                    SpecChain sc;
                    if (run_chain_from_measured(a, top_b[ti], top_cand[ti], top_c[ti], top_d[ti], best_gain, sc)) {
                        best_gain = sc.gain;
                        best_sc = std::move(sc);
                        has_best = true;
                    }
                }
                if (has_best) {
                    out_chains.push_back(std::move(best_sc));
                }
            }

            bool speculate_chain(const partition_t a, const partition_t b, SpecChain &out) {
                collect_group(a, b, spec_first.group);
                if (spec_first.group.empty()) { return false; }
                weight_t gw = 0;
                if (g.uniform_v_weights) {
                    gw = static_cast<weight_t>(spec_first.group.size());
                } else {
                    for (const vertex_t u : spec_first.group) { gw += g.v_weight(u); }
                }
                if (gw == 0 || base_pm.bweights[a] - gw < base_pm.get_lmin(a)) { return false; }
                std::vector<vertex_t> tmp;
                tmp.swap(spec_first.group);
                return speculate_from_group(a, b, tmp, out);
            }
        };

    public:
        template<typename DistanceOracleT>
        static void refine(graph_t &g,
                           p_manager_t &p_manager,
                           bv_manager_t &bv_manager,
                           const DistanceOracleT &d_oracle,
                           const WaverChainRefinementConfiguration &config,
                           const f64 alpha_end,
                           const f64 beta_end,
                           const f64 alpha_link,
                           const f64 beta_link,
                           MemoryPool *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            if (n_threads <= 1) {
                ChainEngine<DistanceOracleT>(g, p_manager, bv_manager, d_oracle, config,
                                             alpha_end, beta_end, alpha_link, beta_link, pool).run();
                return;
            }

            // Two-phase with zero-copy shared QuotientRows + lightweight thread-local overlays:
            // (1) Pre-build ONE shared QuotientRows in parallel; worker threads speculate chains using tiny overlays.
            // (2) Serial replay on primary engine (whose QuotientRows is already warm), best gain first.
            const u32 K = p_manager.get_k();
            {
            ChainEngine<DistanceOracleT> primary(g, p_manager, bv_manager, d_oracle, config,
                                                 alpha_end, beta_end, alpha_link, beta_link, pool);
            primary.init_fast_grid();

            f64 first_gain = 0.0;
            std::vector<std::vector<SpecChain> > found(n_threads);
            std::vector<std::vector<std::pair<partition_t, weight_t> > > t_exts(n_threads);
            std::vector<BlockRoom> block_room(K);
            std::vector<u32> wave_stamp(K, 0);
            u32 wave_epoch = 0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                const f64 t0 = omp_get_wtime();
                typename Base::Quotient::FlatView flat_q;
                {
                bv_manager_t::FlatView flat_bv;
                {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "build_q");
                    bv_manager.build_flat_view(flat_bv, n_threads);
                    primary.get_quotient().build_all_parallel(n_threads, &flat_bv);
                    primary.get_quotient().build_flat_view(flat_q, n_threads);
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(K >= 4096)
                    for (u32 x = 0; x < K; ++x) {
                        const weight_t bw = p_manager.bweights[x];
                        const weight_t lm = p_manager.get_lmax(x);
                        block_room[x].self = (bw < lm) ? (lm - bw) : 0;
                    }
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(K >= 4096)
                    for (u32 e = 0; e < K; ++e) {
                        weight_t m1 = 0, m2 = 0;
                        partition_t id1 = NO_ID;
                        for (const auto *it = flat_q.row_begin(e), *end = flat_q.row_end(e); it != end; ++it) {
                            const weight_t s = block_room[it->target].self;
                            if (s > m1) { m2 = m1; m1 = s; id1 = it->target; }
                            else if (s > m2) { m2 = s; }
                        }
                        block_room[e].max1 = m1;
                        block_room[e].max2 = m2;
                        block_room[e].id1 = id1;
                    }
                }
                primary.reset_touched();
                for (int t = 0; t < n_threads; ++t) {
                    found[t].clear();
                    t_exts[t].clear();
                }

                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "phase1");
                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    SpecWorker<DistanceOracleT> worker(g, p_manager, bv_manager, flat_q,
                                                       d_oracle, config, alpha_end, beta_end, alpha_link, beta_link,
                                                       &t_exts[tid], tid, &block_room, &flat_bv);
                    auto &local_found = found[tid];
                    #pragma omp for schedule(dynamic, 128)
                    for (u32 a = 0; a < K; ++a) {
                        if (flat_bv.size(a) == 0 || p_manager.bweights[a] <= p_manager.get_lmin(a)) {
                            continue;
                        }
                        worker.explore_block(a, local_found);
                    }
                }
                }
                } // free flat_bv immediately after phase1
                const f64 t1 = t0;
                const f64 t2 = omp_get_wtime();
                u64 committed = 0, rolled_back = 0;
                f64 gain = 0.0;
                std::vector<SpecChain> all;
                std::vector<const SpecChain *> retry;
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "phase2");
                size_t total_found = 0;
                for (int t = 0; t < n_threads; ++t) { total_found += found[t].size(); }
                all.reserve(total_found);
                for (int t = 0; t < n_threads; ++t) {
                    all.insert(all.end(),
                               std::make_move_iterator(found[t].begin()),
                               std::make_move_iterator(found[t].end()));
                    found[t].clear();
                }
                // Sort lightweight (gain, index) pairs in parallel instead of moving heavy SpecChain objects
                std::vector<std::pair<f64, u32>> order(total_found);
                f64 remaining = 0.0;
                #pragma omp parallel for schedule(static) num_threads(n_threads) reduction(+:remaining) if(total_found >= 16384)
                for (size_t i = 0; i < total_found; ++i) {
                    order[i] = {all[i].gain, static_cast<u32>(i)};
                    remaining += all[i].gain;
                }
                auto cmp_ord = [](const std::pair<f64, u32> &x, const std::pair<f64, u32> &y) {
                    return x.first > y.first;
                };
                if (n_threads > 1 && total_found >= 16384) {
                    const size_t chunk = (total_found + n_threads - 1) / n_threads;
                    #pragma omp parallel for schedule(static) num_threads(n_threads)
                    for (int t = 0; t < n_threads; ++t) {
                        const size_t lo = static_cast<size_t>(t) * chunk;
                        const size_t hi = std::min(total_found, lo + chunk);
                        if (lo < hi) { std::sort(order.begin() + lo, order.begin() + hi, cmp_ord); }
                    }
                    std::vector<std::pair<f64, u32>> tmp(total_found);
                    size_t width = chunk;
                    while (width < total_found) {
                        const size_t num_pairs = (total_found + 2 * width - 1) / (2 * width);
                        #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(num_pairs)))
                        for (size_t p = 0; p < num_pairs; ++p) {
                            const size_t lo = p * 2 * width;
                            const size_t mid = std::min(total_found, lo + width);
                            const size_t hi = std::min(total_found, lo + 2 * width);
                            std::merge(order.begin() + lo, order.begin() + mid,
                                       order.begin() + mid, order.begin() + hi,
                                       tmp.begin() + lo, cmp_ord);
                        }
                        order.swap(tmp);
                        width *= 2;
                    }
                } else {
                    std::sort(order.begin(), order.end(), cmp_ord);
                }
                const f64 cutoff = config.gain_cutoff_fraction * remaining;

                // Conflict-free parallel wave (disjoint {from, to} U ext across all moves) + serial replay tail
                ++wave_epoch;
                std::vector<u32> wave_batch;
                std::vector<u32> serial_queue;
                wave_batch.reserve(std::min<size_t>(total_found, K / 4 + 64));

                for (const auto &[g_val, idx] : order) {
                    if (remaining < cutoff) { break; }
                    remaining -= g_val;
                    const auto &c = all[idx];
                    if (primary.is_touched(c)) {
                        retry.push_back(&c);
                        continue;
                    }
                    const auto *base_ext = t_exts[c.tid].data();
                    bool conflict = false;
                    for (const SpecMove &m : c.moves) {
                        if (wave_stamp[m.from] == wave_epoch || wave_stamp[m.to] == wave_epoch) {
                            conflict = true;
                            break;
                        }
                        const auto *ep = base_ext + m.e_off;
                        for (u32 ei = 0; ei < m.e_len; ++ei) {
                            if (wave_stamp[ep[ei].first] == wave_epoch) {
                                conflict = true;
                                break;
                            }
                        }
                        if (conflict) { break; }
                    }
                    if (!conflict) {
                        for (const SpecMove &m : c.moves) {
                            wave_stamp[m.from] = wave_epoch;
                            wave_stamp[m.to] = wave_epoch;
                            primary.touched_blocks[m.from] = 1;
                            primary.touched_blocks[m.to] = 1;
                            const auto *ep = base_ext + m.e_off;
                            for (u32 ei = 0; ei < m.e_len; ++ei) {
                                wave_stamp[ep[ei].first] = wave_epoch;
                            }
                        }
                        wave_batch.push_back(idx);
                        ++committed;
                        gain += c.gain;
                        ++primary.diag[0][0];
                    } else {
                        for (const SpecMove &m : c.moves) {
                            wave_stamp[m.from] = wave_epoch;
                            wave_stamp[m.to] = wave_epoch;
                        }
                        serial_queue.push_back(idx);
                    }
                }

                const size_t wb_sz = wave_batch.size();
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads) if(wb_sz >= 256 && n_threads > 1)
                for (size_t wi = 0; wi < wb_sz; ++wi) {
                    const auto &c = all[wave_batch[wi]];
                    const auto *base_ext = t_exts[c.tid].data();
                    for (const SpecMove &m : c.moves) {
                        primary.apply_committed_move(m, base_ext + m.e_off);
                    }
                }

                for (const u32 idx : serial_queue) {
                    const auto &c = all[idx];
                    if (primary.is_touched(c)) {
                        retry.push_back(&c);
                        continue;
                    }
                    f64 g_real = 0.0;
                    if (primary.replay(c, g_real)) {
                        ++committed;
                        gain += g_real;
                    } else {
                        retry.push_back(&c);
                    }
                }
                for (int t = 0; t < n_threads; ++t) { t_exts[t].clear(); }
                }

                // Step 2: Retry conflicting chains on the already-updated shared p_manager & primary.quotient
                u64 retried_ok = 0;
                if (config.retry_conflicts && !retry.empty()) {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverChainRefinement", "retry");
                    std::vector<std::pair<partition_t, partition_t> > unique_pairs;
                    unique_pairs.reserve(retry.size());
                    for (const SpecChain *c : retry) {
                        unique_pairs.emplace_back(c->a, c->b);
                    }
                    std::sort(unique_pairs.begin(), unique_pairs.end());
                    unique_pairs.erase(std::unique(unique_pairs.begin(), unique_pairs.end()), unique_pairs.end());

                    std::vector<std::pair<partition_t, partition_t> > cand_edges;
                    cand_edges.reserve(unique_pairs.size());
                    partition_t last_a = NO_ID;
                    for (const auto &[a, b] : unique_pairs) {
                        if (a == last_a) continue;
                        cand_edges.emplace_back(a, b);
                        last_a = a;
                    }

                    std::vector<std::vector<SpecChain> > retry_found(n_threads);
                    const size_t n_cands = cand_edges.size();

                    primary.get_quotient().build_flat_view(flat_q, n_threads);
                    #pragma omp parallel num_threads(n_threads)
                    {
                        const int tid = omp_get_thread_num();
                        SpecWorker<DistanceOracleT> worker(g, p_manager, bv_manager, flat_q,
                                                           d_oracle, config, alpha_end, beta_end, alpha_link, beta_link,
                                                           &t_exts[tid], tid);
                        #pragma omp for schedule(dynamic, 128)
                        for (size_t i = 0; i < n_cands; ++i) {
                            const auto &[a, b] = cand_edges[i];
                            if (flat_q.weight(a, b) == 0) continue;
                            SpecChain sc;
                            if (worker.speculate_chain(a, b, sc)) {
                                retry_found[tid].push_back(std::move(sc));
                            }
                        }
                    }

                    std::vector<SpecChain> retry_all;
                    size_t total_rf = 0;
                    for (int t = 0; t < n_threads; ++t) { total_rf += retry_found[t].size(); }
                    retry_all.reserve(total_rf);
                    for (int t = 0; t < n_threads; ++t) {
                        retry_all.insert(retry_all.end(),
                                         std::make_move_iterator(retry_found[t].begin()),
                                         std::make_move_iterator(retry_found[t].end()));
                        retry_found[t].clear();
                    }
                    std::vector<std::pair<f64, u32>> r_order(total_rf);
                    for (size_t i = 0; i < total_rf; ++i) { r_order[i] = {retry_all[i].gain, static_cast<u32>(i)}; }
                    std::sort(r_order.begin(), r_order.end(),
                              [](const auto &x, const auto &y) { return x.first > y.first; });

                    ++wave_epoch;
                    std::vector<u32> r_wave;
                    std::vector<u32> r_serial;
                    for (const auto &[g_val, idx] : r_order) {
                        const auto &rc = retry_all[idx];
                        if (primary.is_touched(rc)) continue;
                        const auto *base_ext = t_exts[rc.tid].data();
                        bool conflict = false;
                        for (const SpecMove &m : rc.moves) {
                            if (wave_stamp[m.from] == wave_epoch || wave_stamp[m.to] == wave_epoch) {
                                conflict = true;
                                break;
                            }
                            const auto *ep = base_ext + m.e_off;
                            for (u32 ei = 0; ei < m.e_len; ++ei) {
                                if (wave_stamp[ep[ei].first] == wave_epoch) {
                                    conflict = true;
                                    break;
                                }
                            }
                            if (conflict) { break; }
                        }
                        if (!conflict) {
                            for (const SpecMove &m : rc.moves) {
                                wave_stamp[m.from] = wave_epoch;
                                wave_stamp[m.to] = wave_epoch;
                                primary.touched_blocks[m.from] = 1;
                                primary.touched_blocks[m.to] = 1;
                                const auto *ep = base_ext + m.e_off;
                                for (u32 ei = 0; ei < m.e_len; ++ei) {
                                    wave_stamp[ep[ei].first] = wave_epoch;
                                }
                            }
                            r_wave.push_back(idx);
                            ++committed;
                            ++retried_ok;
                            gain += rc.gain;
                        } else {
                            for (const SpecMove &m : rc.moves) {
                                wave_stamp[m.from] = wave_epoch;
                                wave_stamp[m.to] = wave_epoch;
                            }
                            r_serial.push_back(idx);
                        }
                    }
                    const size_t rw_sz = r_wave.size();
                    #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads) if(rw_sz >= 256 && n_threads > 1)
                    for (size_t wi = 0; wi < rw_sz; ++wi) {
                        const auto &rc = retry_all[r_wave[wi]];
                        const auto *base_ext = t_exts[rc.tid].data();
                        for (const SpecMove &m : rc.moves) {
                            primary.apply_committed_move(m, base_ext + m.e_off);
                        }
                    }
                    for (const u32 idx : r_serial) {
                        const auto &rc = retry_all[idx];
                        if (primary.is_touched(rc)) continue;
                        f64 g_real = 0.0;
                        if (primary.replay(rc, g_real)) {
                            ++committed;
                            ++retried_ok;
                            gain += g_real;
                        }
                    }
                    for (int t = 0; t < n_threads; ++t) { t_exts[t].clear(); }
                }
                rolled_back = retry.size() - retried_ok;
                const f64 t3 = omp_get_wtime();
                if (config.verbose) {
                    std::cout << "[chain-diag] kept " << primary.diag[0][0] + primary.diag[0][1]
                              << " | rejected(untouched/touched): moved " << primary.diag[1][0] << "/" << primary.diag[1][1]
                              << " lmin " << primary.diag[2][0] << "/" << primary.diag[2][1]
                              << " cap " << primary.diag[3][0] << "/" << primary.diag[3][1]
                              << " gain " << primary.diag[4][0] << "/" << primary.diag[4][1] << std::endl;
                    for (auto &row : primary.diag) { row[0] = row[1] = 0; }
                    std::cout << "[chain-time] build " << t1 - t0 << "s, phase1 " << t2 - t1 << "s, phase2 " << t3 - t2 << "s" << std::endl;
                    std::cout << "[chain] round " << round << ": " << all.size() << " speculated, " << committed
                              << " kept, " << rolled_back << " undone, gain " << gain << std::endl;
                }
                if (committed == 0) { break; }
                if (round == 0) { first_gain = gain; }
                if (config.min_round_gain > 0.0 && gain < config.min_round_gain * first_gain) { break; }
            }

            primary.release_memory();
            }
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_CHAIN_REFINEMENT_H
