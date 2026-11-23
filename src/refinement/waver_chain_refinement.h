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
                                             alpha_end, beta_end, alpha_link, beta_link).run();
                return;
            }

            // Two-phase: (1) every thread speculates chains on its own copy of the partition (the boundary vertex
            // manager is only read, never updated); no coloring, no barriers. (2) serial replay of the chains on the
            // real structures, best gain first, each re-validated.
            const u32 K = p_manager.get_k();
            std::vector<std::unique_ptr<PartitionManager>> local_pm(n_threads);
            std::vector<std::unique_ptr<ChainEngine<DistanceOracleT>>> engines(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                local_pm[t] = std::make_unique<PartitionManager>();
                local_pm[t]->initialize(p_manager.n, K, g.g_weight, pool);
                engines[t] = std::make_unique<ChainEngine<DistanceOracleT>>(g, *local_pm[t], bv_manager, d_oracle, config,
                                                                           alpha_end, beta_end, alpha_link, beta_link, pool);
                engines[t]->set_use_bv(false);
            }
            ChainEngine<DistanceOracleT> primary(g, p_manager, bv_manager, d_oracle, config,
                                                 alpha_end, beta_end, alpha_link, beta_link, pool);

            f64 first_gain = 0.0;
            std::vector<std::vector<SpecChain>> found(n_threads);
            for (u64 round = 0; round < config.max_rounds; ++round) {
                const f64 t0 = omp_get_wtime();
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (int t = 0; t < n_threads; ++t) {
                    local_pm[t]->copy_from(p_manager);
                    engines[t]->reset_quotient();
                    found[t].clear();
                }
                // build rows of the primary quotient serially up front is not needed (phase 1 uses local quotients)
                primary.reset_touched();
                const f64 t1 = omp_get_wtime();
                #pragma omp parallel for schedule(dynamic, 128) num_threads(n_threads)
                for (u32 a = 0; a < K; ++a) {
                    // Fast pruning: a block with no boundary vertices or no slack to give away cannot initiate any chain move
                    if (bv_manager.size(a) == 0 || p_manager.bweights[a] <= p_manager.get_lmin(a)) {
                        continue;
                    }
                    const int tid = omp_get_thread_num();
                    auto &eng = *engines[tid];
                    eng.outer_targets.clear();
                    for (const auto &he: eng.get_quotient().neighbors(a)) {
                        if (he.weight > 0) {
                            eng.outer_targets.push_back(he.target);
                        }
                    }
                    for (const partition_t b: eng.outer_targets) {
                        SpecChain sc;
                        if (eng.speculate_chain(a, b, sc)) {
                            found[tid].push_back(std::move(sc));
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
                for (const auto &c: all) { remaining += c.gain; }
                const f64 cutoff = config.gain_cutoff_fraction * remaining;
                u64 committed = 0, rolled_back = 0;
                f64 gain = 0.0;
                std::vector<const SpecChain *> retry;
                std::vector<DeltaMove> step1_moves;

                // Step 1: Replay candidates in gain order.
                // Fast filter: if any block involved in 'c' was already modified by an earlier
                // committed chain, it cannot succeed without clash, so defer directly to retry.
                for (const auto &c: all) {
                    if (remaining < cutoff) { break; }
                    remaining -= c.gain;
                    if (primary.is_touched(c)) {
                        retry.push_back(&c);
                        continue;
                    }
                    f64 g_real = 0.0;
                    if (primary.replay(c, g_real, &step1_moves)) {
                        ++committed;
                        gain += g_real;
                    } else {
                        retry.push_back(&c);
                    }
                }

                // Step 2: Retry conflicting chains on the modified partition state.
                // Deduplicate retries by source pair (a, b) so we don't repeat identical searches.
                u64 retried_ok = 0;
                if (config.retry_conflicts && !retry.empty()) {
                    std::vector<std::pair<partition_t, partition_t>> unique_pairs;
                    unique_pairs.reserve(retry.size());
                    for (const SpecChain *c: retry) {
                        unique_pairs.emplace_back(c->a, c->b);
                    }
                    std::sort(unique_pairs.begin(), unique_pairs.end());
                    unique_pairs.erase(std::unique(unique_pairs.begin(), unique_pairs.end()), unique_pairs.end());

                    // Group retries by a: only try one chain per source block 'a' to avoid redundant attempts
                    std::vector<std::pair<partition_t, partition_t>> cand_edges;
                    cand_edges.reserve(unique_pairs.size());
                    partition_t last_a = NO_ID;
                    for (const auto &[a, b]: unique_pairs) {
                        if (a == last_a) continue;
                        cand_edges.emplace_back(a, b);
                        last_a = a;
                    }

                    // Parallel speculation pass across all unique retry candidates:
                    // Instead of full copy_from(p_manager), replay only committed step1 moves into each thread-local partition manager
                    #pragma omp parallel for schedule(static) num_threads(n_threads)
                    for (int t = 0; t < n_threads; ++t) {
                        for (const auto &dm: step1_moves) {
                            local_pm[t]->move_serial(dm.u, dm.w, dm.from, dm.to);
                        }
                        engines[t]->reset_quotient();
                    }

                    std::vector<std::vector<SpecChain>> retry_found(n_threads);
                    const size_t n_cands = cand_edges.size();

                    #pragma omp parallel for schedule(dynamic, 128) num_threads(n_threads)
                    for (size_t i = 0; i < n_cands; ++i) {
                        const auto &[a, b] = cand_edges[i];
                        const int tid = omp_get_thread_num();
                        auto &eng = *engines[tid];
                        if (eng.get_quotient().weight(a, b) == 0) continue;
                        SpecChain sc;
                        if (eng.speculate_chain(a, b, sc)) {
                            retry_found[tid].push_back(std::move(sc));
                        }
                    }

                    // Gather and commit valid retry chains sequentially with fast conflict filter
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

                    for (const auto &rc: retry_all) {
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
                    for (auto &row: primary.diag) { row[0] = row[1] = 0; }
                    std::cout << "[chain-time] copy+reset " << t1 - t0 << "s, phase1 " << t2 - t1 << "s, phase2 " << t3 - t2 << "s" << std::endl;
                    std::cout << "[chain] round " << round << ": " << all.size() << " speculated, " << committed
                              << " kept, " << rolled_back << " undone, gain " << gain << std::endl;
                }
                if (committed == 0) { break; }
                if (round == 0) { first_gain = gain; }
                if (config.min_round_gain > 0.0 && gain < config.min_round_gain * first_gain) { break; }
            }

            primary.release_memory();
            for (int t = 0; t < n_threads; ++t) {
                if (engines[t]) {
                    engines[t]->release_memory();
                }
                if (local_pm[t]) {
                    local_pm[t]->release_memory();
                }
            }
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_CHAIN_REFINEMENT_H
