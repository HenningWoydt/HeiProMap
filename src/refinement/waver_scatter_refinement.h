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

// Scatter refinement (Waver). Spreads a sender group over the receiver and its neighbors. The sender group S_AB (the
// vertices of block A with an edge to block B) is not moved to one block but divided among B and all the quotient
// neighbors of B that still have room: every vertex goes to the block it has the most edge weight to, so each part
// merges into a message that block already sends. No block is ever overloaded. The parts are priced one after the
// other, each against the quotient left by the previous ones, and the move is kept if the total cost went down. It is
// dropped when a vertex finds no block with room. Options: --scatter-refinement, --scatter-rounds.

#ifndef HEIPROMAP_WAVER_SCATTER_REFINEMENT_H
#define HEIPROMAP_WAVER_SCATTER_REFINEMENT_H

#include <algorithm>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <malloc.h>
#include <omp.h>

#include "../definitions.h"
#include "../utility/profiler.h"
#include "waver_group_moves.h"

namespace HeiProMap {
    // Hyperparameters of the scatter refinement.
    class WaverScatterRefinementConfiguration {
    public:
        explicit WaverScatterRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_rounds = 3;       // rounds over all quotient edges; stops earlier once a round commits no move
        f64 min_round_gain = 0.0; // stop when a round gains less than this share of the gain of the first round (0: off)
        f64 min_gain = 1e-6;      // a scatter must improve the cost by more than this
        f64 gain_cutoff_fraction = 0.30; // default 30% cutoff on prefix sum of theoretical gain
        bool finest_topology = false; // run scatter refinement only on the finest topology level (depth == 0)
        bool post_chain_only = false; // run scatter only after chain/split, omitting the pre-chain pass
        u64 threads = 1;
        bool verbose = false;     // print the statistics of every round
    };

    class WaverScatterRefinement {
        using Base = WaverGroupMoves;
        using graph_t = Base::graph_t;
        using p_manager_t = Base::p_manager_t;
        using bv_manager_t = Base::bv_manager_t;
        using Candidate = Base::Candidate;
        using Move = Base::Move;
        using Ext = Base::Ext;

        template<typename DistanceOracleT>
        class ScatterEngine : public Base::Engine<DistanceOracleT> {
            using E = Base::Engine<DistanceOracleT>;
            using E::g; using E::pm; using E::blocks_by_degree; using E::quotient; using E::k; using E::epoch; using E::locked;
            using E::weight_for; using E::collect_group; using E::measure; using E::targets_of;
            using E::compute_affinity; using E::delta; using E::apply; using E::finish;
            const WaverScatterRefinementConfiguration &cfg;

        public:
            ScatterEngine(graph_t &t_g, p_manager_t &t_pm, bv_manager_t &t_bv, const DistanceOracleT &t_oracle,
                          const WaverScatterRefinementConfiguration &t_cfg,
                          const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                          MemoryPool *t_pool = nullptr)
                : E(t_g, t_pm, t_bv, t_oracle, t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, t_pool), cfg(t_cfg) {}

            void run() {
                f64 first_gain = 0.0;
                std::vector<partition_t> targets;
                for (u64 round = 0; round < cfg.max_rounds; ++round) {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverScatterRefinement", "round");
                    const std::vector<partition_t> order = blocks_by_degree();
                    u64 attempts = 0, committed = 0, rolled_back = 0;
                    f64 gain = 0.0;
                    for (const partition_t a: order) {
                        targets.clear();
                        for (const auto &he: quotient.neighbors(a)) { targets.push_back(he.target); }
                        for (const partition_t b: targets) {
                            if (quotient.weight(a, b) == 0) { continue; }
                            f64 scatter_gain = 0.0;
                            const int result = try_scatter(a, b, scatter_gain);
                            if (result == 0) { continue; }
                            ++attempts;
                            if (result > 0) {
                                ++committed;
                                ++epoch;
                                gain += scatter_gain;
                            } else {
                                ++rolled_back;
                            }
                        }
                    }
                    if (cfg.verbose) {
                        std::cout << "[scatter] round " << round << ": " << attempts << " tried, " << committed
                                  << " kept, " << rolled_back << " undone, gain " << gain << std::endl;
                    }
                    if (committed == 0) { break; }
                    if (round == 0) { first_gain = gain; }
                    if (cfg.min_round_gain > 0.0 && gain < cfg.min_round_gain * first_gain) { break; }
                }
            }

            struct ScatterPart {
                partition_t to;
                std::vector<vertex_t> vertices;
                Ext ext;
                weight_t weight_to_own;
                weight_t weight;
            };

            struct ScatterPlan {
                partition_t a = NO_ID;
                partition_t b = NO_ID;
                weight_t total_weight = 0;
                f64 gain = 0.0;
                std::vector<ScatterPart> parts;
            };

            // Speculatively evaluate a scatter of S_ab across b and quotient neighbors of b without modifying partition state.
            bool speculate_scatter(const partition_t a, const partition_t b, ScatterPlan &plan) {
                const weight_t group_weight = weight_for(a, b);
                if (group_weight == 0 || pm.bweights[a] - group_weight < pm.get_lmin(a)) { return false; }
                std::vector<partition_t> targets;
                targets_of(a, b, targets);
                const size_t nt = targets.size();
                std::vector<weight_t> room(nt);
                weight_t total_room = 0;
                for (size_t t = 0; t < nt; ++t) {
                    room[t] = std::max<weight_t>(0, pm.get_lmax(targets[t]) - pm.bweights[targets[t]]);
                    total_room += room[t];
                }
                if (total_room < group_weight) { return false; }
                Candidate whole;
                collect_group(a, b, whole.group);
                if (whole.group.empty()) { return false; }
                measure(a, whole);
                const size_t nv = whole.group.size();

                std::vector<f64> affinity;
                compute_affinity(whole.group, targets, affinity);

                std::vector<f64> best_affinity(nv, 0.0);
                for (size_t i = 0; i < nv; ++i) {
                    for (size_t t = 0; t < nt; ++t) { best_affinity[i] = std::max(best_affinity[i], affinity[i * nt + t]); }
                }
                std::vector<size_t> order(nv);
                for (size_t i = 0; i < nv; ++i) { order[i] = i; }
                std::stable_sort(order.begin(), order.end(),
                                 [&](const size_t x, const size_t y) { return best_affinity[x] > best_affinity[y]; });

                std::vector<std::vector<vertex_t>> parts(nt);
                for (const size_t i: order) {
                    const weight_t vw = g.v_weight(whole.group[i]);
                    size_t best = nt;
                    for (size_t t = 0; t < nt; ++t) {
                        if (room[t] < vw || affinity[i * nt + t] <= 0.0) { continue; }
                        if (best == nt || affinity[i * nt + t] > affinity[i * nt + best]) { best = t; }
                    }
                    if (best == nt) { return false; }
                    room[best] -= vw;
                    parts[best].push_back(whole.group[i]);
                }

                // Measure parts and compute net delta
                plan.a = a;
                plan.b = b;
                plan.total_weight = group_weight;
                plan.gain = 0.0;
                plan.parts.clear();

                for (size_t t = 0; t < nt; ++t) {
                    if (parts[t].empty()) { continue; }
                    Candidate part;
                    part.group = std::move(parts[t]);
                    measure(a, part);
                    const f64 d = delta(a, targets[t], part);
                    plan.gain += d;
                    // Apply to thread-local quotient copy for exact sequential delta pricing of parts
                    quotient.apply_group_move(a, targets[t], part.ext, part.weight_to_own);
                    plan.parts.push_back(ScatterPart{targets[t], std::move(part.group), std::move(part.ext), part.weight_to_own, part.weight});
                }

                // Rollback the thread-local quotient changes
                for (size_t i = plan.parts.size(); i-- > 0;) {
                    Candidate undo_c;
                    undo_c.group = plan.parts[i].vertices;
                    measure(plan.parts[i].to, undo_c);
                    quotient.apply_group_move(plan.parts[i].to, a, undo_c.ext, undo_c.weight_to_own);
                }

                return (plan.gain > cfg.min_gain);
            }

            int try_scatter(const partition_t a, const partition_t b, f64 &total) {
                const weight_t group_weight = weight_for(a, b);
                if (group_weight == 0 || pm.bweights[a] - group_weight < pm.get_lmin(a)) { return 0; }
                std::vector<partition_t> targets;
                targets_of(a, b, targets);
                const size_t nt = targets.size();
                std::vector<weight_t> room(nt);
                weight_t total_room = 0;
                for (size_t t = 0; t < nt; ++t) {
                    room[t] = std::max<weight_t>(0, pm.get_lmax(targets[t]) - pm.bweights[targets[t]]);
                    total_room += room[t];
                }
                if (total_room < group_weight) { return 0; }
                Candidate whole;
                collect_group(a, b, whole.group);
                if (whole.group.empty()) { return 0; }
                measure(a, whole);
                const size_t nv = whole.group.size();

                std::vector<f64> affinity;
                compute_affinity(whole.group, targets, affinity);

                std::vector<f64> best_affinity(nv, 0.0);
                for (size_t i = 0; i < nv; ++i) {
                    for (size_t t = 0; t < nt; ++t) { best_affinity[i] = std::max(best_affinity[i], affinity[i * nt + t]); }
                }
                std::vector<size_t> order(nv);
                for (size_t i = 0; i < nv; ++i) { order[i] = i; }
                std::stable_sort(order.begin(), order.end(),
                                 [&](const size_t x, const size_t y) { return best_affinity[x] > best_affinity[y]; });

                std::vector<std::vector<vertex_t> > parts(nt);
                for (const size_t i: order) {
                    const weight_t vw = g.v_weight(whole.group[i]);
                    size_t best = nt;
                    for (size_t t = 0; t < nt; ++t) {
                        if (room[t] < vw || affinity[i * nt + t] <= 0.0) { continue; }
                        if (best == nt || affinity[i * nt + t] > affinity[i * nt + best]) { best = t; }
                    }
                    if (best == nt) { return 0; }
                    room[best] -= vw;
                    parts[best].push_back(whole.group[i]);
                }

                std::vector<Move> chain;
                total = 0.0;
                for (size_t t = 0; t < nt; ++t) {
                    if (parts[t].empty()) { continue; }
                    Candidate part;
                    part.group = std::move(parts[t]);
                    measure(a, part);
                    total += delta(a, targets[t], part);
                    apply(part, a, targets[t]);
                    for (const vertex_t u: part.group) { locked[u] = 1; }
                    chain.push_back(Move{part.group, a, targets[t]});
                }
                return finish(chain, true, total, cfg.min_gain);
            }

            auto &get_quotient() { return quotient; }

            void commit_scatter_part(const partition_t from, const partition_t to, const std::vector<vertex_t> &group) {
                Candidate c;
                c.group = group;
                measure(from, c);
                apply(c, from, to);
            }

            f64 eval_scatter_part(const partition_t from, const partition_t to, const std::vector<vertex_t> &group) {
                Candidate c;
                c.group = group;
                measure(from, c);
                return delta(from, to, c);
            }
        };

    public:
        template<typename DistanceOracleT>
        static void refine(graph_t &g,
                           p_manager_t &p_manager,
                           bv_manager_t &bv_manager,
                           const DistanceOracleT &d_oracle,
                           const WaverScatterRefinementConfiguration &config,
                           const f64 alpha_end,
                           const f64 beta_end,
                           const f64 alpha_link,
                           const f64 beta_link,
                           MemoryPool *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverScatterRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            if (n_threads <= 1) {
                ScatterEngine<DistanceOracleT> engine(g, p_manager, bv_manager, d_oracle, config,
                                                     alpha_end, beta_end, alpha_link, beta_link, pool);
                engine.run();
                engine.release_memory();
                return;
            }

            const u32 K = p_manager.get_k();
            std::vector<ScatterEngine<DistanceOracleT>*> engines(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                engines[t] = new ScatterEngine<DistanceOracleT>(g, p_manager, bv_manager, d_oracle, config,
                                                                alpha_end, beta_end, alpha_link, beta_link, pool);
            }

            // Pre-build quotient rows so parallel access is read-only
            for (u32 p = 0; p < K; ++p) {
                engines[0]->get_quotient().neighbors(p);
            }

            // Phase 1 candidate structures
            using ScatterPart = typename ScatterEngine<DistanceOracleT>::ScatterPart;
            using ScatterPlan = typename ScatterEngine<DistanceOracleT>::ScatterPlan;

            std::vector<std::vector<ScatterPlan>> thread_plans(n_threads);

            f64 first_gain = 0.0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                for (int t = 0; t < n_threads; ++t) { thread_plans[t].clear(); }

                // Phase 1: Parallel speculative exploration (0 coloring barriers)
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (u32 a = 0; a < K; ++a) {
                    if (bv_manager.size(a) == 0 || p_manager.bweights[a] <= p_manager.get_lmin(a)) {
                        continue;
                    }
                    const int tid = omp_get_thread_num();
                    auto *eng = engines[tid];

                    std::vector<partition_t> targets;
                    for (const auto &he: engines[0]->get_quotient().neighbors(a)) {
                        targets.push_back(he.target);
                    }

                    for (const partition_t b: targets) {
                        if (engines[0]->get_quotient().weight(a, b) == 0) { continue; }
                        ScatterPlan plan;
                        if (eng->speculate_scatter(a, b, plan)) {
                            thread_plans[tid].push_back(std::move(plan));
                        }
                    }
                }

                // Phase 2: Serial merge, sort descending by gain, check capacity/ownership, and commit
                std::vector<ScatterPlan> all_plans;
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += thread_plans[t].size();
                all_plans.reserve(total_cands);
                for (int t = 0; t < n_threads; ++t) {
                    all_plans.insert(all_plans.end(),
                                     std::make_move_iterator(thread_plans[t].begin()),
                                     std::make_move_iterator(thread_plans[t].end()));
                    thread_plans[t].clear();
                }

                u64 committed = 0;
                f64 round_gain = 0.0;

                if (!all_plans.empty()) {
                    std::sort(all_plans.begin(), all_plans.end(),
                              [](const ScatterPlan &x, const ScatterPlan &y) {
                                  return x.gain > y.gain;
                              });

                    f64 total_theoretical_gain = 0.0;
                    for (const auto &plan : all_plans) { total_theoretical_gain += plan.gain; }
                    const f64 cutoff_gain = config.gain_cutoff_fraction * total_theoretical_gain;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    std::vector<u32> block_touched_stamp(K, 0);
                    u32 current_stamp = 1;

                    for (auto &plan : all_plans) {
                        if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain < cutoff_gain) {
                            break;
                        }
                        remaining_theoretical_gain -= plan.gain;

                        const partition_t a = plan.a;
                        if (block_touched_stamp[a] == current_stamp) { continue; }
                        bool conflict = false;
                        for (const auto &part : plan.parts) {
                            if (block_touched_stamp[part.to] == current_stamp) {
                                conflict = true;
                                break;
                            }
                        }
                        if (conflict) { continue; }

                        if (p_manager.bweights[a] - plan.total_weight < p_manager.get_lmin(a)) {
                            continue;
                        }

                        // Check room on all target blocks
                        bool room_ok = true;
                        for (const auto &part : plan.parts) {
                            if (p_manager.bweights[part.to] + part.weight > p_manager.get_lmax(part.to)) {
                                room_ok = false;
                                break;
                            }
                        }
                        if (!room_ok) { continue; }

                        // Check that all vertices still belong to block a
                        bool vertices_ok = true;
                        for (const auto &part : plan.parts) {
                            for (const vertex_t u : part.vertices) {
                                if (p_manager.partition[u] != a) {
                                    vertices_ok = false;
                                    break;
                                }
                            }
                            if (!vertices_ok) break;
                        }
                        if (!vertices_ok) { continue; }

                        // Apply the scatter moves serially via engines[0]
                        f64 actual_gain = 0.0;
                        for (auto &part : plan.parts) {
                            actual_gain += engines[0]->eval_scatter_part(a, part.to, part.vertices);
                            engines[0]->commit_scatter_part(a, part.to, part.vertices);
                        }

                        if (actual_gain > config.min_gain) {
                            round_gain += actual_gain;
                            ++committed;
                            block_touched_stamp[a] = current_stamp;
                            for (const auto &part : plan.parts) { block_touched_stamp[part.to] = current_stamp; }
                        } else {
                            // Rollback if gain degraded
                            for (size_t i = plan.parts.size(); i-- > 0;) {
                                engines[0]->commit_scatter_part(plan.parts[i].to, a, plan.parts[i].vertices);
                            }
                        }
                    }
                }

                if (config.verbose) {
                    std::cout << "[scatter] round " << round << ": " << all_plans.size() << " candidates, "
                              << committed << " committed, gain " << round_gain << std::endl;
                }

                if (committed == 0) { break; }
                if (round == 0) { first_gain = round_gain; }
                if (config.min_round_gain > 0.0 && round_gain < config.min_round_gain * first_gain) { break; }

                // Synchronize engines quotient across threads for next round
                if (round + 1 < config.max_rounds) {
                    for (int t = 1; t < n_threads; ++t) {
                        engines[t]->reset_quotient();
                    }
                }
            }

            for (int t = 0; t < n_threads; ++t) {
                if (engines[t]) {
                    engines[t]->release_memory();
                    delete engines[t];
                }
            }
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_SCATTER_REFINEMENT_H
