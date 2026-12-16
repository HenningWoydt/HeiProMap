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
        f64 gain_cutoff_fraction = 0.0;  // 0.0: replay 100% of speculative moves for best makespan/hop_vol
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

            f64 eval_and_commit_scatter_part(const partition_t from, const partition_t to, const std::vector<vertex_t> &group) {
                Candidate c;
                c.group = group;
                measure(from, c);
                const f64 d = delta(from, to, c);
                apply(c, from, to);
                return d;
            }
        };

        // Lightweight thread-local worker (~8 KB) for read-only parallel scatter speculation.
        // Replaces 8 full ScatterEngine copies (8 x QuotientRows + 8 x in_group(n) + 8 x locked(n)).
        template<typename DistanceOracleT>
        class ScatterWorker {
            const graph_t &g;
            const p_manager_t &pm;
            const bv_manager_t &bv;
            const typename Base::Quotient &shared_q;
            const DistanceOracleT &oracle;
            const WaverScatterRefinementConfiguration &cfg;
            f64 alpha_end, beta_end, alpha_link, beta_link;

            struct QDelta {
                partition_t x;
                partition_t y;
                int64_t dw;
            };

            std::vector<partition_t> nbr_targets;
            std::vector<std::vector<vertex_t>> groups;
            std::vector<weight_t> group_weights;
            std::vector<partition_t> targets;
            std::vector<weight_t> room;
            std::vector<f64> affinity;
            std::vector<f64> best_affinity;
            std::vector<size_t> order;
            std::vector<std::vector<vertex_t>> parts;
            std::vector<QDelta> q_overlay;
            Ext part_ext;

            weight_t eff_weight(const partition_t u, const partition_t v) const {
                int64_t w = static_cast<int64_t>(shared_q.weight_const(u, v));
                const partition_t lo = u < v ? u : v;
                const partition_t hi = u < v ? v : u;
                for (const auto &qd : q_overlay) {
                    if (qd.x == lo && qd.y == hi) { w += qd.dw; break; }
                }
                return w > 0 ? static_cast<weight_t>(w) : 0;
            }

            void add_q_delta(const partition_t u, const partition_t v, const int64_t dw) {
                if (dw == 0) { return; }
                const partition_t lo = u < v ? u : v;
                const partition_t hi = u < v ? v : u;
                for (auto &qd : q_overlay) {
                    if (qd.x == lo && qd.y == hi) {
                        qd.dw += dw;
                        return;
                    }
                }
                q_overlay.push_back({lo, hi, dw});
            }

            void measure_part(const partition_t a, std::vector<vertex_t> &grp,
                              Ext &ext, weight_t &weight_to_own, weight_t &grp_weight) const {
                grp_weight = 0;
                weight_to_own = 0;
                if (g.uniform_v_weights) {
                    grp_weight = static_cast<weight_t>(grp.size());
                } else {
                    for (const vertex_t u : grp) { grp_weight += g.v_weight(u); }
                }
                const bool use_bsearch = grp.size() > 16;
                if (use_bsearch) { std::sort(grp.begin(), grp.end()); }
                auto in_grp = [&](const vertex_t v) {
                    if (use_bsearch) { return std::binary_search(grp.begin(), grp.end(), v); }
                    for (const vertex_t gv : grp) { if (gv == v) { return true; } }
                    return false;
                };
                ext.clear();
                for (const vertex_t u : grp) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        const partition_t d = pm[v];
                        const weight_t w = g.edge_w(j);
                        if (d == a) {
                            if (!in_grp(v)) { weight_to_own += w; }
                            continue;
                        }
                        if (!ext.empty() && ext.back().first == d) {
                            ext.back().second += w;
                        } else {
                            ext.emplace_back(d, w);
                        }
                    }
                }
                if (ext.size() > 1) {
                    std::sort(ext.begin(), ext.end(),
                              [](const auto &x, const auto &y) { return x.first < y.first; });
                    size_t wr = 0;
                    for (size_t rd = 1; rd < ext.size(); ++rd) {
                        if (ext[rd].first == ext[wr].first) {
                            ext[wr].second += ext[rd].second;
                        } else {
                            ext[++wr] = ext[rd];
                        }
                    }
                    ext.resize(wr + 1);
                }
            }

            f64 delta_with_overlay(const partition_t A, const partition_t C,
                                   const Ext &ext, const weight_t weight_to_A) const {
                f64 d = 0.0;
                bool pair_A_C_removed = false;
                for (const auto &[D, w_g] : ext) {
                    const weight_t w_A_D = eff_weight(A, D);
                    if (w_A_D > 0 && w_A_D == w_g) {
                        d += alpha_end + alpha_link * static_cast<f64>(oracle.get(A, D));
                        if (D == C) { pair_A_C_removed = true; }
                    }
                    if (D != C) {
                        if (eff_weight(C, D) == 0) {
                            d -= alpha_end + alpha_link * static_cast<f64>(oracle.get(C, D));
                        }
                    }
                }
                if (weight_to_A > 0) {
                    if (eff_weight(C, A) == 0 || pair_A_C_removed) {
                        d -= alpha_end + alpha_link * static_cast<f64>(oracle.get(C, A));
                    }
                }
                for (const auto &[D, w_g] : ext) {
                    const f64 w = static_cast<f64>(w_g);
                    if (D == C) {
                        d += beta_end * w;
                        d += beta_link * w * static_cast<f64>(oracle.get(A, C));
                    } else {
                        d += beta_link * w * (static_cast<f64>(oracle.get(A, D)) - static_cast<f64>(oracle.get(C, D)));
                    }
                }
                if (weight_to_A > 0) {
                    const f64 w = static_cast<f64>(weight_to_A);
                    d -= beta_end * w;
                    d -= beta_link * w * static_cast<f64>(oracle.get(C, A));
                }
                return d;
            }

        public:
            using ScatterPart = typename ScatterEngine<DistanceOracleT>::ScatterPart;
            using ScatterPlan = typename ScatterEngine<DistanceOracleT>::ScatterPlan;

            ScatterWorker(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv,
                          const typename Base::Quotient &t_q, const DistanceOracleT &t_oracle,
                          const WaverScatterRefinementConfiguration &t_cfg,
                          const f64 t_ae, const f64 t_be, const f64 t_al, const f64 t_bl)
                : g(t_g), pm(t_pm), bv(t_bv), shared_q(t_q), oracle(t_oracle), cfg(t_cfg),
                  alpha_end(t_ae), beta_end(t_be), alpha_link(t_al), beta_link(t_bl) {}

            // Explore all quotient edges (a, b) of block a in a single boundary scan of a.
            void explore_block(const partition_t a, std::vector<ScatterPlan> &out_plans) {
                const auto &row_a = shared_q.neighbors_const(a);
                const size_t n_nbr = row_a.size();
                if (n_nbr == 0) { return; }

                nbr_targets.resize(n_nbr);
                for (size_t i = 0; i < n_nbr; ++i) { nbr_targets[i] = row_a[i].target; }
                if (groups.size() < n_nbr) { groups.resize(n_nbr); }
                for (size_t i = 0; i < n_nbr; ++i) { groups[i].clear(); }
                group_weights.assign(n_nbr, 0);

                // Collect all sender groups S_{a, b} in one O(n) pass over bv(a)
                for (const vertex_t u : bv.boundary(a)) {
                    const weight_t vw = g.v_weight(u);
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t d = pm[g.edges_v[j]];
                        if (d == a) { continue; }
                        size_t slot = n_nbr;
                        if (n_nbr <= 16) {
                            for (size_t s = 0; s < n_nbr; ++s) {
                                if (nbr_targets[s] == d) { slot = s; break; }
                            }
                        } else {
                            const auto it = std::lower_bound(nbr_targets.begin(), nbr_targets.end(), d);
                            if (it != nbr_targets.end() && *it == d) {
                                slot = static_cast<size_t>(it - nbr_targets.begin());
                            }
                        }
                        if (slot < n_nbr) {
                            auto &grp = groups[slot];
                            if (grp.empty() || grp.back() != u) {
                                grp.push_back(u);
                                group_weights[slot] += vw;
                            }
                        }
                    }
                }

                const weight_t a_avail = pm.bweights[a] - pm.get_lmin(a);
                for (size_t idx = 0; idx < n_nbr; ++idx) {
                    const weight_t gw = group_weights[idx];
                    if (gw == 0 || gw > a_avail) { continue; }
                    const auto &grp = groups[idx];
                    const partition_t b = nbr_targets[idx];

                    targets.clear();
                    targets.push_back(b);
                    for (const auto &he : shared_q.neighbors_const(b)) {
                        if (he.target != a) { targets.push_back(he.target); }
                    }
                    const size_t nt = targets.size();
                    room.resize(nt);
                    weight_t total_room = 0;
                    for (size_t t = 0; t < nt; ++t) {
                        const weight_t r = pm.bweights[targets[t]] < pm.get_lmax(targets[t])
                                               ? (pm.get_lmax(targets[t]) - pm.bweights[targets[t]])
                                               : 0;
                        room[t] = r;
                        total_room += r;
                    }
                    if (total_room < gw) { continue; }

                    const size_t nv = grp.size();
                    affinity.assign(nv * nt, 0.0);
                    for (size_t i = 0; i < nv; ++i) {
                        const vertex_t u = grp[i];
                        f64 *row = &affinity[i * nt];
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t d = pm[g.edges_v[j]];
                            for (size_t t = 0; t < nt; ++t) {
                                if (targets[t] == d) {
                                    row[t] += static_cast<f64>(g.edge_w(j));
                                    break;
                                }
                            }
                        }
                    }

                    best_affinity.assign(nv, 0.0);
                    for (size_t i = 0; i < nv; ++i) {
                        for (size_t t = 0; t < nt; ++t) {
                            best_affinity[i] = std::max(best_affinity[i], affinity[i * nt + t]);
                        }
                    }
                    order.resize(nv);
                    for (size_t i = 0; i < nv; ++i) { order[i] = i; }
                    std::stable_sort(order.begin(), order.end(),
                                     [&](const size_t x, const size_t y) { return best_affinity[x] > best_affinity[y]; });

                    if (parts.size() < nt) { parts.resize(nt); }
                    for (size_t t = 0; t < nt; ++t) { parts[t].clear(); }

                    bool feasible = true;
                    for (const size_t i : order) {
                        const weight_t vw = g.v_weight(grp[i]);
                        size_t best = nt;
                        for (size_t t = 0; t < nt; ++t) {
                            if (room[t] < vw || affinity[i * nt + t] <= 0.0) { continue; }
                            if (best == nt || affinity[i * nt + t] > affinity[i * nt + best]) { best = t; }
                        }
                        if (best == nt) { feasible = false; break; }
                        room[best] -= vw;
                        parts[best].push_back(grp[i]);
                    }
                    if (!feasible) { continue; }

                    q_overlay.clear();
                    ScatterPlan plan;
                    plan.a = a;
                    plan.b = b;
                    plan.total_weight = gw;
                    plan.gain = 0.0;

                    for (size_t t = 0; t < nt; ++t) {
                        if (parts[t].empty()) { continue; }
                        weight_t w_own = 0, p_w = 0;
                        measure_part(a, parts[t], part_ext, w_own, p_w);
                        const partition_t to = targets[t];
                        const f64 d = delta_with_overlay(a, to, part_ext, w_own);
                        plan.gain += d;
                        for (const auto &[nb, w] : part_ext) {
                            add_q_delta(a, nb, -static_cast<int64_t>(w));
                            if (nb != to) { add_q_delta(to, nb, static_cast<int64_t>(w)); }
                        }
                        if (w_own > 0) {
                            add_q_delta(a, to, static_cast<int64_t>(w_own));
                        }
                        plan.parts.push_back(ScatterPart{to, std::move(parts[t]), {}, w_own, p_w});
                    }
                    if (plan.gain > cfg.min_gain) {
                        out_plans.push_back(std::move(plan));
                    }
                }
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
            {
            ScatterEngine<DistanceOracleT> engine(g, p_manager, bv_manager, d_oracle, config,
                                                  alpha_end, beta_end, alpha_link, beta_link, pool);

            // Build all quotient rows once in parallel; Phase 2 updates them incrementally across rounds.
            engine.get_quotient().build_all_parallel(n_threads);

            using ScatterPlan = typename ScatterEngine<DistanceOracleT>::ScatterPlan;

            std::vector<std::vector<ScatterPlan>> thread_plans(n_threads);
            std::vector<u32> block_touched_stamp(K, 0);
            u32 current_stamp = 0;

            f64 first_gain = 0.0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                for (int t = 0; t < n_threads; ++t) { thread_plans[t].clear(); }

                // Phase 1: Parallel speculative exploration using lightweight read-only ScatterWorkers
                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    ScatterWorker<DistanceOracleT> worker(g, p_manager, bv_manager, engine.get_quotient(),
                                                          d_oracle, config, alpha_end, beta_end, alpha_link, beta_link);
                    auto &local_plans = thread_plans[tid];
                    #pragma omp for schedule(dynamic, 64)
                    for (u32 a = 0; a < K; ++a) {
                        if (bv_manager.size(a) == 0 || p_manager.bweights[a] <= p_manager.get_lmin(a)) {
                            continue;
                        }
                        worker.explore_block(a, local_plans);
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
                                  // ties broken by (a, b), unique per plan: the order of all_plans depends on the
                                  // thread schedule of phase 1
                                  if (x.gain != y.gain) { return x.gain > y.gain; }
                                  if (x.a != y.a) { return x.a < y.a; }
                                  return x.b < y.b;
                              });

                    f64 total_theoretical_gain = 0.0;
                    for (const auto &plan : all_plans) { total_theoretical_gain += plan.gain; }
                    const f64 cutoff_gain = config.gain_cutoff_fraction * total_theoretical_gain;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    ++current_stamp;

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

                        // Apply the scatter moves serially via single engine (1 measure per part)
                        f64 actual_gain = 0.0;
                        for (auto &part : plan.parts) {
                            actual_gain += engine.eval_and_commit_scatter_part(a, part.to, part.vertices);
                        }

                        if (actual_gain > config.min_gain) {
                            round_gain += actual_gain;
                            ++committed;
                            block_touched_stamp[a] = current_stamp;
                            for (const auto &part : plan.parts) { block_touched_stamp[part.to] = current_stamp; }
                        } else {
                            // Rollback if gain degraded
                            for (size_t i = plan.parts.size(); i-- > 0;) {
                                engine.commit_scatter_part(plan.parts[i].to, a, plan.parts[i].vertices);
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
            }

            engine.release_memory();
            }
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_SCATTER_REFINEMENT_H
