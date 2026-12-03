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

        struct SpecChain {
            std::vector<Move> moves;
            f64 gain = 0.0;
            partition_t a = NO_ID, b = NO_ID;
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
                if (keep) { out.moves = spec_chain; out.gain = total; out.a = a; out.b = b; }
                finish(spec_chain, false, total, cfg.min_gain); // unlocks and undoes everything
                return keep;
            }

            // Re-applies a speculative chain on this (primary) engine; keeps it only if still valid and profitable.
            // diagnostics: [reason][touched_before]; reason 0 kept, 1 vertex moved, 2 lmin, 3 capacity, 4 gain too low
            u64 diag[5][2] = {{0,0},{0,0},{0,0},{0,0},{0,0}};
            std::vector<char> touched_blocks;
            void reset_touched() { touched_blocks.assign(k, 0); }

            bool is_touched(const SpecChain &sc) const {
                for (const Move &m: sc.moves) {
                    if (touched_blocks[m.from] || touched_blocks[m.to]) { return true; }
                }
                return false;
            }

            bool replay(const SpecChain &sc, f64 &total, std::vector<DeltaMove> *out_moves = nullptr) {
                if (is_touched(sc)) {
                    ++diag[1][1];
                    return false;
                }
                std::vector<Move> chain;
                total = 0.0;
                bool ok = true;
                int reason = 0;
                int tb = 0;
                for (const Move &m: sc.moves) {
                    for (const vertex_t u: m.group) { if (pm.partition[u] != m.from) { ok = false; reason = 1; break; } }
                    if (!ok) { break; }
                    Candidate c;
                    c.group = m.group;
                    measure(m.from, c);
                    if (pm.bweights[m.from] - c.weight < pm.get_lmin(m.from)) { ok = false; reason = 2; break; }
                    total += this->delta(m.from, m.to, c);
                    apply(c, m.from, m.to);
                    for (const vertex_t u: m.group) { locked[u] = 1; }
                    chain.push_back(Move{m.group, m.from, m.to});
                }
                if (ok) {
                    for (const Move &m: chain) {
                        if (pm.bweights[m.to] > pm.get_lmax(m.to) || pm.bweights[m.from] > pm.get_lmax(m.from)) { ok = false; reason = 3; break; }
                    }
                }
                const int r = finish(chain, ok, total, cfg.min_gain);
                if (ok && r <= 0) { reason = 4; }
                ++diag[reason][tb];
                if (r > 0) {
                    ++epoch;
                    for (const Move &m: chain) {
                        touched_blocks[m.from] = touched_blocks[m.to] = 1;
                        if (out_moves) {
                            for (const vertex_t u: m.group) {
                                out_moves->push_back(DeltaMove{u, g.v_weight(u), m.from, m.to});
                            }
                        }
                    }
                }
                return r > 0;
            }
        };

        // Lightweight thread-local read-only + tiny overlay worker for parallel chain speculation.
        // Eliminates n_threads full copies of PartitionManager, QuotientRows, in_group(g.n), and locked(g.n),
        // saving ~16 GB on L4 (~13.5 GB on crmhl-level-c) and all redundant quotient builds / memcpys.
        template<typename DistanceOracleT>
        class SpecWorker {
            using QuotientRows = Base::Quotient;
            using Entry = QuotientRows::Entry;

            const graph_t &g;
            const p_manager_t &base_pm;
            const bv_manager_t &bv;
            const QuotientRows &base_q;
            const DistanceOracleT &oracle;
            const WaverChainRefinementConfiguration &cfg;
            const f64 alpha_end, beta_end, alpha_link, beta_link;

            // Tiny per-chain overlays (max ~30 vertices, ~6 blocks, ~10 rows) -> O(1) clear/undo
            std::vector<std::pair<vertex_t, partition_t> > moved_v;
            std::vector<std::pair<partition_t, weight_t> > delta_bw;
            std::vector<std::pair<partition_t, std::vector<Entry> > > mod_rows;

            // Cached depth-0 group weights for the current outer block `cache_a`
            partition_t cache_a = NO_ID;
            std::vector<std::pair<partition_t, weight_t> > cache_gw;

            // Reusable scratch vectors
            Candidate spec_first;
            std::vector<partition_t> spec_targets;
            std::vector<f64> target_deltas;
            std::vector<Move> spec_chain;
            std::vector<std::pair<partition_t, weight_t> > ext_sorted;
            std::vector<char> vanishes;
            std::vector<partition_t> ext_x, ext_y;
            std::vector<partition_t> tmp_nb;

            inline partition_t part_of(const vertex_t u) const {
                if (__builtin_expect(!moved_v.empty(), 0)) {
                    for (size_t i = moved_v.size(); i-- > 0;) {
                        if (moved_v[i].first == u) { return moved_v[i].second; }
                    }
                }
                return base_pm[u];
            }

            inline bool is_locked(const vertex_t u) const {
                if (__builtin_expect(!moved_v.empty(), 0)) {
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

            inline const std::vector<Entry> &q_neighbors(const partition_t x) const {
                if (__builtin_expect(!mod_rows.empty(), 0)) {
                    for (const auto &r : mod_rows) {
                        if (r.first == x) { return r.second; }
                    }
                }
                return base_q.neighbors_const(x);
            }

            inline weight_t q_weight(const partition_t x, const partition_t y) const {
                const auto &row = q_neighbors(x);
                const auto it = std::lower_bound(row.begin(), row.end(), y,
                                                 [](const Entry &e, const partition_t t) { return e.target < t; });
                return it != row.end() && it->target == y ? it->weight : 0;
            }

            std::vector<Entry> &q_mut_row(const partition_t x) {
                for (auto &r : mod_rows) {
                    if (r.first == x) { return r.second; }
                }
                mod_rows.emplace_back(x, base_q.neighbors_const(x));
                return mod_rows.back().second;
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
                add_bweight(from, -c.weight);
                add_bweight(to, +c.weight);
                q_apply_group_move(from, to, c.ext, c.weight_to_own);
            }

            inline void spec_reset() {
                moved_v.clear();
                delta_bw.clear();
                mod_rows.clear();
            }

            void collect_group(const partition_t x, const partition_t e, std::vector<vertex_t> &out) const {
                out.clear();
                const size_t bn = bv.size(x);
                for (size_t i = 0; i < bn; ++i) {
                    const vertex_t u = bv.get(x, i);
                    if (is_locked(u)) { continue; }
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (part_of(g.edges_v[j]) == e) {
                            out.push_back(u);
                            break;
                        }
                    }
                }
            }

            void compute_group_weights(const partition_t x, std::vector<std::pair<partition_t, weight_t> > &out) {
                out.clear();
                const size_t bn = bv.size(x);
                for (size_t i = 0; i < bn; ++i) {
                    const vertex_t u = bv.get(x, i);
                    if (is_locked(u)) { continue; }
                    const weight_t uw = g.v_weight(u);
                    tmp_nb.clear();
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t e = part_of(g.edges_v[j]);
                        if (e != x) { tmp_nb.push_back(e); }
                    }
                    if (tmp_nb.empty()) { continue; }
                    std::sort(tmp_nb.begin(), tmp_nb.end());
                    tmp_nb.erase(std::unique(tmp_nb.begin(), tmp_nb.end()), tmp_nb.end());
                    for (const partition_t e : tmp_nb) {
                        bool found = false;
                        for (auto &p : out) {
                            if (p.first == e) { p.second += uw; found = true; break; }
                        }
                        if (!found) { out.emplace_back(e, uw); }
                    }
                }
            }

            weight_t weight_for_outer(const partition_t a, const partition_t b) {
                if (cache_a != a) {
                    compute_group_weights(a, cache_gw);
                    cache_a = a;
                }
                for (const auto &p : cache_gw) {
                    if (p.first == b) { return p.second; }
                }
                return 0;
            }

            void measure(const partition_t x, Candidate &c) const {
                c.weight = 0;
                c.weight_to_own = 0;
                std::sort(c.group.begin(), c.group.end());
                for (const vertex_t u : c.group) { c.weight += g.v_weight(u); }
                c.ext.clear();
                for (const vertex_t u : c.group) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        const partition_t d = part_of(v);
                        const weight_t w = g.edge_w(j);
                        if (d == x) {
                            if (!std::binary_search(c.group.begin(), c.group.end(), v)) {
                                c.weight_to_own += w;
                            }
                            continue;
                        }
                        bool found = false;
                        for (auto &p : c.ext) {
                            if (p.first == d) { p.second += w; found = true; break; }
                        }
                        if (!found) { c.ext.emplace_back(d, w); }
                    }
                }
            }

            void targets_of(const partition_t x, const partition_t e, std::vector<partition_t> &out) const {
                out.clear();
                out.push_back(e);
                for (const auto &he : q_neighbors(e)) {
                    if (he.target != x) { out.push_back(he.target); }
                }
            }

            void deltas(const partition_t from, const std::vector<partition_t> &targets, const Candidate &c,
                        std::vector<f64> &out) {
                ext_sorted = c.ext;
                std::sort(ext_sorted.begin(), ext_sorted.end());
                const size_t ne = ext_sorted.size();
                const partition_t W = oracle.current_W();
                const auto dist = [](const partition_t xp, const partition_t yp, const partition_t xq, const partition_t yq) {
                    return static_cast<f64>((xp > xq ? xp - xq : xq - xp) + (yp > yq ? yp - yq : yq - yp));
                };
                const partition_t from_x = from % W, from_y = from / W;
                ext_x.resize(ne);
                ext_y.resize(ne);
                f64 removed = 0.0, beta_from = 0.0;
                vanishes.assign(ne, 0);
                for (size_t i = 0; i < ne; ++i) {
                    const auto &[d, w] = ext_sorted[i];
                    ext_x[i] = d % W;
                    ext_y[i] = d / W;
                    const f64 dist_a = dist(from_x, from_y, ext_x[i], ext_y[i]);
                    const weight_t w_a_d = q_weight(from, d);
                    if (w_a_d > 0 && w_a_d == w) {
                        vanishes[i] = 1;
                        removed += alpha_end + alpha_link * dist_a;
                    }
                    beta_from += beta_link * static_cast<f64>(w) * dist_a;
                }
                out.resize(targets.size());
                for (size_t t = 0; t < targets.size(); ++t) {
                    const partition_t to = targets[t];
                    const partition_t to_x = to % W, to_y = to / W;
                    const auto &row = q_neighbors(to);
                    f64 delta = removed + beta_from;
                    bool pair_removed = false;
                    size_t j = 0;
                    for (size_t i = 0; i < ne; ++i) {
                        const auto &[d, w] = ext_sorted[i];
                        if (d == to) {
                            pair_removed = vanishes[i] != 0;
                            delta += beta_end * static_cast<f64>(w);
                            continue;
                        }
                        while (j < row.size() && row[j].target < d) { ++j; }
                        const f64 dist_c = dist(to_x, to_y, ext_x[i], ext_y[i]);
                        if (j >= row.size() || row[j].target != d) { delta -= alpha_end + alpha_link * dist_c; }
                        delta -= beta_link * static_cast<f64>(w) * dist_c;
                    }
                    if (c.weight_to_own > 0) {
                        const f64 w = static_cast<f64>(c.weight_to_own);
                        const f64 dist_ca = dist(to_x, to_y, from_x, from_y);
                        if (q_weight(to, from) == 0 || pair_removed) { delta -= alpha_end + alpha_link * dist_ca; }
                        delta -= beta_end * w + beta_link * w * dist_ca;
                    }
                    out[t] = delta;
                }
            }

            bool can_resolve(const partition_t a, const partition_t c, const weight_t group_weight) const {
                const weight_t over = bweight(c) + group_weight - base_pm.get_lmax(c);
                if (over <= 0) { return true; }
                if (cfg.max_depth < 2) { return false; }
                if (cfg.max_depth > 2) { return true; }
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

            bool eject(const partition_t from, const bool last, std::vector<Move> &chain,
                       f64 &total, partition_t &cur, const bool partial) {
                const weight_t over = bweight(from) - base_pm.get_lmax(from);
                if (over <= 0) { return true; }
                std::vector<std::pair<partition_t, weight_t> > gw;
                compute_group_weights(from, gw);
                std::sort(gw.begin(), gw.end());

                Candidate best, cand;
                partition_t best_to = NO_ID;
                bool best_fits = false;
                f64 best_delta = -1e300;
                std::vector<partition_t> targets;
                std::vector<f64> t_deltas;

                for (const auto &[e, group_weight] : gw) {
                    if (!partial) {
                        if (group_weight < over || bweight(from) - group_weight < base_pm.get_lmin(from)) { continue; }
                        if (last) {
                            bool room = bweight(e) + group_weight <= base_pm.get_lmax(e);
                            for (const auto &hn : q_neighbors(e)) {
                                if (room) { break; }
                                room = hn.target != from && bweight(hn.target) + group_weight <= base_pm.get_lmax(hn.target);
                            }
                            if (!room) { continue; }
                        }
                    }
                    collect_group(from, e, cand.group);
                    if (cand.group.empty()) { continue; }
                    measure(from, cand);
                    if (cand.weight < over) { continue; }
                    if (bweight(from) - cand.weight < base_pm.get_lmin(from)) { continue; }
                    targets_of(from, e, targets);
                    if (last) {
                        size_t kept = 0;
                        for (const partition_t to : targets) {
                            if (bweight(to) + cand.weight <= base_pm.get_lmax(to)) { targets[kept++] = to; }
                        }
                        targets.resize(kept);
                        if (targets.empty()) { continue; }
                    }
                    deltas(from, targets, cand, t_deltas);
                    for (size_t t = 0; t < targets.size(); ++t) {
                        const partition_t to = targets[t];
                        const bool fits = bweight(to) + cand.weight <= base_pm.get_lmax(to);
                        const f64 d = t_deltas[t];
                        const bool better = best_to == NO_ID || (fits && !best_fits) || (fits == best_fits && d > best_delta);
                        if (better) {
                            best = cand;
                            best_to = to;
                            best_fits = fits;
                            best_delta = d;
                        }
                    }
                }
                if (best_to == NO_ID) { return false; }
                spec_apply(best, from, best_to);
                total += best_delta;
                chain.push_back(Move{best.group, from, best_to});
                cur = best_to;
                return true;
            }

        public:
            std::vector<partition_t> outer_targets;

            SpecWorker(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv,
                       const QuotientRows &t_q, const DistanceOracleT &t_oracle,
                       const WaverChainRefinementConfiguration &t_cfg,
                       const f64 t_ae, const f64 t_be, const f64 t_al, const f64 t_bl)
                : g(t_g), base_pm(t_pm), bv(t_bv), base_q(t_q), oracle(t_oracle), cfg(t_cfg),
                  alpha_end(t_ae), beta_end(t_be), alpha_link(t_al), beta_link(t_bl) {}

            void invalidate_cache() { cache_a = NO_ID; }

            bool speculate_chain(const partition_t a, const partition_t b, SpecChain &out) {
                const weight_t group_weight = weight_for_outer(a, b);
                if (group_weight == 0 || bweight(a) - group_weight < base_pm.get_lmin(a)) { return false; }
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
                spec_apply(spec_first, a, best_c);
                spec_chain.push_back(Move{spec_first.group, a, best_c});
                partition_t cur = best_c;
                bool resolved = bweight(cur) <= base_pm.get_lmax(cur);
                for (u64 depth = 1; !resolved && depth < cfg.max_depth; ++depth) {
                    const bool last = depth + 1 == cfg.max_depth;
                    if (!eject(cur, last, spec_chain, total, cur, cfg.partial)) { break; }
                    resolved = bweight(cur) <= base_pm.get_lmax(cur);
                }
                const bool keep = resolved && total > cfg.min_gain;
                if (keep) { out.moves = spec_chain; out.gain = total; out.a = a; out.b = b; }
                spec_reset();
                return keep;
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
            ChainEngine<DistanceOracleT> primary(g, p_manager, bv_manager, d_oracle, config,
                                                 alpha_end, beta_end, alpha_link, beta_link, pool);

            f64 first_gain = 0.0;
            std::vector<std::vector<SpecChain> > found(n_threads);
            for (u64 round = 0; round < config.max_rounds; ++round) {
                const f64 t0 = omp_get_wtime();
                primary.get_quotient().build_all_parallel(n_threads);
                primary.reset_touched();
                for (int t = 0; t < n_threads; ++t) { found[t].clear(); }
                const f64 t1 = omp_get_wtime();

                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    SpecWorker<DistanceOracleT> worker(g, p_manager, bv_manager, primary.get_quotient(),
                                                       d_oracle, config, alpha_end, beta_end, alpha_link, beta_link);
                    #pragma omp for schedule(dynamic, 128)
                    for (u32 a = 0; a < K; ++a) {
                        if (bv_manager.size(a) == 0 || p_manager.bweights[a] <= p_manager.get_lmin(a)) {
                            continue;
                        }
                        worker.outer_targets.clear();
                        for (const auto &he : primary.get_quotient().neighbors_const(a)) {
                            if (he.weight > 0) {
                                worker.outer_targets.push_back(he.target);
                            }
                        }
                        for (const partition_t b : worker.outer_targets) {
                            SpecChain sc;
                            if (worker.speculate_chain(a, b, sc)) {
                                found[tid].push_back(std::move(sc));
                            }
                        }
                    }
                }
                const f64 t2 = omp_get_wtime();
                size_t total_found = 0;
                for (int t = 0; t < n_threads; ++t) { total_found += found[t].size(); }
                std::vector<SpecChain> all;
                all.reserve(total_found);
                for (int t = 0; t < n_threads; ++t) {
                    all.insert(all.end(),
                               std::make_move_iterator(found[t].begin()),
                               std::make_move_iterator(found[t].end()));
                    found[t].clear();
                }
                std::sort(all.begin(), all.end(), [](const SpecChain &x, const SpecChain &y) { return x.gain > y.gain; });
                f64 remaining = 0.0;
                for (const auto &c : all) { remaining += c.gain; }
                const f64 cutoff = config.gain_cutoff_fraction * remaining;
                u64 committed = 0, rolled_back = 0;
                f64 gain = 0.0;
                std::vector<const SpecChain *> retry;

                for (const auto &c : all) {
                    if (remaining < cutoff) { break; }
                    remaining -= c.gain;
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

                // Step 2: Retry conflicting chains on the already-updated shared p_manager & primary.quotient
                u64 retried_ok = 0;
                if (config.retry_conflicts && !retry.empty()) {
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

                    #pragma omp parallel num_threads(n_threads)
                    {
                        const int tid = omp_get_thread_num();
                        SpecWorker<DistanceOracleT> worker(g, p_manager, bv_manager, primary.get_quotient(),
                                                           d_oracle, config, alpha_end, beta_end, alpha_link, beta_link);
                        #pragma omp for schedule(dynamic, 128)
                        for (size_t i = 0; i < n_cands; ++i) {
                            const auto &[a, b] = cand_edges[i];
                            if (primary.get_quotient().weight_const(a, b) == 0) continue;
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
                    std::sort(retry_all.begin(), retry_all.end(), [](const SpecChain &x, const SpecChain &y) { return x.gain > y.gain; });

                    for (const auto &rc : retry_all) {
                        if (primary.is_touched(rc)) continue;
                        f64 g_real = 0.0;
                        if (primary.replay(rc, g_real)) {
                            ++committed;
                            ++retried_ok;
                            gain += g_real;
                        }
                    }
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
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_CHAIN_REFINEMENT_H
