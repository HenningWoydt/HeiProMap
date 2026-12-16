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

#ifndef HEIPROMAP_WAVERMULTILEVEL_SOLVER_H
#define HEIPROMAP_WAVERMULTILEVEL_SOLVER_H

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <omp.h>

#include "../datastructures/boundary_vertex_manger.h"
#include "../datastructures/large_quotient_graph.h"
#include "../datastructures/partition_manager.h"

#include "../definitions.h"
#include "../configuration/WaverHeiProMap_configuration.h"
#include "../utility/macros.h"
#include "../utility/random_engine.h"
#include "../utility/assert_state.h"
#include "../utility/qap.h"
#include "../utility/spectral_tracker.h"
#include "../utility/rebalance_probe.h"
#include "../utility/waver_report.h"
#include "../utility/utils.h"

#include "../coarsening/global_path_algorithm.h"
#include "../coarsening/size_constrained_lp.h"
#include "../coarsening/heavy_edge_matching.h"
#include "../rebalance/rebalancer.h"
#include "../rebalance/empty_block_diffusion.h"
#include "../utility/grid_utils.h"
#include <kaHIP_interface.h>

#include "../uncoarsening/topology_uncoarsener.h"
#include "../refinement/waver_message_refinement.h"
#include "../refinement/waver_long_message_refinement.h"
#include "../refinement/waver_scatter_refinement.h"
#include "../refinement/waver_chain_refinement.h"
#include "../refinement/waver_split_refinement.h"
#include "../refinement/waver_busy_refinement.h"
#include "../refinement/waver_cycle_refinement.h"
#include "../refinement/waver_crowd_refinement.h"
#include "../refinement/waver_shift_refinement.h"
#include "../refinement/waver_smooth_refinement.h"
#include "../refinement/waver_sa_refinement.h"
#include "../refinement/waver_swap_refinement.h"
#include "../refinement/waver_group_swap_refinement.h"
#include "../distance_oracles/grid_distance_oracle.h"
#include "../init_partitioning/waver_greedy_partitioner.h"

namespace HeiProMap {
    // Multilevel mapping of the input graph directly onto the PE grid, without a prepartition: there is no quotient
    // graph, so the input vertices (not blocks) are coarsened, mapped and uncoarsened, and --imbalance bounds the PE
    // weights on every level.
    //
    // Pipeline:
    //   1. coarsen        the topology as far as it goes, then the graph until it has about initial_c vertices per
    //                     (coarse) PE
    //   2. initial        coarsest level: the cheapest of initial_kappa greedy partitions and the spectral placement,
    //                     then rebalanced and refined
    //   3. uncoarsen      level by level (a topology level when the coarse graph allows it, otherwise a graph level),
    //                     legalize and refine on every level
    class WaverMultilevelSolver {
        // ---- configuration and run state ----
        WaverHeiProMapConfiguration ac;
        RandomEngine random_engine;
        std::chrono::high_resolution_clock::time_point sp;
        WaverTimings timings;
        MemoryPool *m_pool_ptr = nullptr;
        MemoryPool m_internal_pool;
        MemoryPool &m_pool() { return m_pool_ptr ? *m_pool_ptr : m_internal_pool; }

        // ---- graph hierarchy and partition state ----
        std::vector<graph_t> graphs;
        std::vector<Mapping> mappings; // mappings[i]: graphs[i] -> graphs[i + 1]
        p_manager_t p_manager;
        bv_manager_t bv_manager;
        // Not maintained: the rebalancer takes them as arguments but does not read them with the tags used here.
        // solve() builds q_graph once for the report.
        LargeQuotientGraph q_graph;
        block_conn_t block_conn;
        GridDistanceOracle d_oracle;
        // The boundary matches the partition. Cleared whenever the partition changes without updating it (topology
        // uncoarsening, the refinements that relabel PEs).
        bool structures_fresh = false;
        u64 refinement_calls = 0; // numbers the files of --dump-state

        // cell_fine_counts[d][c]: the number of finest PEs merged into cell c of the topology at depth d. The balance a
        // coarse cell may have is that of its finest PEs together, so its limits are sums over these.
        std::vector<std::vector<partition_t> > cell_fine_counts;

        vertex_t max_n = 0; // size of the input graph, the largest graph: the state is allocated for it
        vertex_t max_m = 0;

        // ---- coarsening ----
        GlobalPathAlgorithmMatcher gpa_matcher;
        SizeConstrainedLP size_constrained_lp;
        HeavyEdgeMatching heavy_edge_matching;

        // ---- rebalancing ----
        Rebalancer rebalancer;

        // ---- initial placement ----
        SpectralTracker spectral; // the spectral placement of the coarsest level, a candidate besides the greedy ones
        std::vector<f64> dp_coords_x;
        std::vector<f64> dp_coords_y;
        u64 dp_last_W = 0;
        u64 dp_last_H = 0;

    public:
        WaverMultilevelSolver(graph_t &&g, graph_t &&t_topology, const WaverHeiProMapConfiguration &t_ac, MemoryPool *t_pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "constructor");
            sp = std::chrono::high_resolution_clock::now();

            ac = t_ac;
            if (ac.threads > 0) { omp_set_num_threads(static_cast<int>(ac.threads)); }
            m_pool_ptr = t_pool;
            graphs.reserve(100);
            max_n = g.n;
            max_m = g.m;
            graphs.emplace_back(std::move(g));
            graphs[0].set_pool(&m_pool());
            random_engine = RandomEngine(ac.seed);
            rebalancer.set_nearest_fallback(ac.rebalance_nearest);

            SpectralSmoothing smoothing = ac.spectral_smoothing;
            smoothing.threads = static_cast<int>(ac.threads);
            spectral.set_smoothing(smoothing);

            d_oracle.initialize(std::move(t_topology), ac.threads);
            ac.k = d_oracle.current_k();
            cell_fine_counts.emplace_back(ac.k, 1);

            // The helpers are sized for the input graph, the largest graph, and the finest topology; they are used on
            // the smaller graphs and coarser topologies as well.
            if (ac.coarsening_algorithm_id == COARSENING_ALG_GLOBAL_PATHS) {
                gpa_matcher.initialize(max_n, max_m, ac.k, ac.threads, random_engine, ac.global_path_algorithm_config);
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_SIZE_CONSTRAINED_LP) {
                size_constrained_lp.initialize(max_n, max_m, ac.k, random_engine.get_u64(), ac.size_constrained_lp_config);
            }
        }

        // Runs the whole pipeline and returns the PE of every vertex of the input graph.
        std::vector<vertex_t> solve() {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "solve");

            // Coarsen the topology as far as it goes, then the graph until it has about initial_c vertices per
            // (coarse) PE.
            while (d_oracle.can_coarsen(ac.coarsest_grid_min_k)) {
                d_oracle.coarsen();
                track_coarsened_cells();
                ac.k = d_oracle.current_k();
            }
            enter_topology_level(); // the coarsest one

            // With --kway-start the input graph is cut into one block per coarse PE first (minimum edge cut), the blocks
            // are mapped 1-1 onto the PEs, and the graph is coarsened within the blocks, so the coarsest graph carries
            // that mapping and needs no initial partitioning.
            if (ac.kway_start) { kway_start_mapping(); }
            for (u64 level = 0; graphs.back().n > d_oracle.current_k() * ac.initial_c; ++level) {
                coarsening(level);
                contraction();
                trace_hash("contraction level " + std::to_string(level));
                m_pool().trim();

                if (graphs.back().n == graphs[graphs.size() - 2].n) {
                    graphs.pop_back();
                    mappings.pop_back();
                    break;
                }
            }
            gpa_matcher = GlobalPathAlgorithmMatcher();
            m_pool().trim(0);

            if (!ac.dump_hierarchy.empty()) { dump_hierarchy(); }
            if (ac.kway_start) {
                print_level("k-way partition, mapped");
                finish_initial_partition();
            } else {
                // Multi-start selection at the coarsest level (< 0.2 s total):
                // run 5 trials with distinct seeds and keep the partition with lowest M_hat.
                constexpr int N_STARTS = 5;
                const u64 orig_seed = ac.seed;
                f64 best_m_hat = std::numeric_limits<f64>::max();
                std::vector<partition_t> best_part;
                for (int trial = 0; trial < N_STARTS; ++trial) {
                    ac.seed = orig_seed + static_cast<u64>(trial);
                    greedy_partitioning();
                    trace_hash("greedy trial " + std::to_string(trial));
                    if (trial == 0) { print_level("greedy partition"); }
                    spectral_placement();
                    trace_hash("spectral trial " + std::to_string(trial));
                    if (trial == 0) { print_level("initial partition (greedy / spectral)"); }
                    if (ac.initial_dreamplace) {
                        dreamplace_placement();
                        if (trial == 0) { print_level("initial partition (+ dreamplace)"); }
                    }
                    finish_initial_partition();
                    trace_hash("finish_initial trial " + std::to_string(trial));
                    const f64 mh = SpectralTracker::message_cost(
                        graphs.back(), p_manager.partition, d_oracle,
                        ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                    if (ac.trace_hash) { std::cout << "[trace] m_hat trial " << trial << " = " << std::hexfloat << mh << std::defaultfloat << std::endl; }
                    if (mh < best_m_hat) {
                        best_m_hat = mh;
                        best_part.assign(p_manager.partition.begin(),
                                         p_manager.partition.begin() + graphs.back().n);
                    }
                }
                ac.seed = orig_seed;
                for (vertex_t u = 0; u < graphs.back().n; ++u) {
                    p_manager.partition[u] = best_part[u];
                }
                p_manager.recalculate_weights(graphs.back());
                recompute_datastructures();
            }
            print_level("coarsest level refined");
            trace_hash("coarsest selected");

            for (u64 step = 0; uncoarsen_one_level(); ++step) {
                trace_hash("uncoarsen step " + std::to_string(step));
                settle_level();
                trace_hash("settle step " + std::to_string(step));
                m_pool().trim();
            }
            // Run a 2nd outer refinement pass on the finest level from a fresh snapshot
            // (without re-running diffuse) to close the frozen-snapshot two-phase gap.
            // Use 1 iteration of Message, 1 round of Smooth, and skip Chain/Scatter on this polish pass.
            if (graphs.size() == 1 && d_oracle.depth() == 0) {
                recompute_datastructures();
                const u64 saved_msg_iters = ac.waver_message_refinement_config.max_iters;
                const u64 saved_smooth_rounds = ac.waver_smooth_refinement_config.max_rounds;
                const bool saved_chain_en = ac.waver_chain_refinement_config.enabled;
                const bool saved_scatter_en = ac.waver_scatter_refinement_config.enabled;
                if (ac.waver_message_refinement_config.max_iters > 1) {
                    ac.waver_message_refinement_config.max_iters = 1;
                }
                if (ac.waver_smooth_refinement_config.max_rounds > 1) {
                    ac.waver_smooth_refinement_config.max_rounds = 1;
                }
                ac.waver_chain_refinement_config.enabled = false;
                ac.waver_scatter_refinement_config.enabled = false;
                refinement(true);
                ac.waver_message_refinement_config.max_iters = saved_msg_iters;
                ac.waver_smooth_refinement_config.max_rounds = saved_smooth_rounds;
                ac.waver_chain_refinement_config.enabled = saved_chain_en;
                ac.waver_scatter_refinement_config.enabled = saved_scatter_en;
            }

            if (d_oracle.depth() != 0) {
                std::cerr << "Error: uncoarsening stopped with the topology at depth " << d_oracle.depth()
                        << " (" << ac.k << " cells instead of " << cell_fine_counts.front().size() << " PEs)" << std::endl;
                const Mapping &topo_map = d_oracle.top_mapping();
                std::vector<size_t> children(ac.k, 0), count(ac.k, 0);
                for (partition_t f = 0; f < d_oracle.fine_k(); ++f) { ++children[topo_map.get(f)]; }
                for (vertex_t u = 0; u < graphs.back().n; ++u) { ++count[p_manager[u]]; }
                size_t bad = 0, worst = 0;
                for (partition_t c = 0; c < ac.k; ++c) {
                    if (count[c] < children[c]) { ++bad; if (bad == 1 || children[c] - count[c] > worst) { worst = children[c] - count[c]; } }
                }
                for (partition_t c = 0, shown = 0; c < ac.k && shown < 2; ++c) {
                    if (count[c] >= children[c]) { continue; }
                    ++shown;
                    partition_t nb[4];
                    const size_t nn = grid_neighbors(c, d_oracle.current_W(), ac.k, nb);
                    std::cerr << "  cell " << c << ": vertices " << count[c] << ", bweight " << p_manager.bweights[c]
                            << ", lmin " << p_manager.get_lmin(c) << ", lmax " << p_manager.get_lmax(c)
                            << ", children " << children[c] << ", counted fine " << cell_fine_counts.back()[c]
                            << ", W " << d_oracle.current_W() << ", neighbors:";
                    for (size_t i = 0; i < nn; ++i) { std::cerr << " " << nb[i] << "(" << count[nb[i]] << ")"; }
                    std::cerr << std::endl;
                }
                std::cerr << "  cells with fewer vertices than child cells: " << bad << ", largest shortfall " << worst
                        << ", graph vertices " << graphs.back().n << ", lmin of cell 0 " << p_manager.get_lmin(0) << std::endl;
                exit(EXIT_FAILURE);
            }

            if (ac.smash_rounds > 0) { smash(); }
            if (ac.vcycle) { vcycle(); }

            if (ac.waver_corner_refinement_config.enabled) {
                // single vertices move or swap between neighboring PEs so that the busiest engines get less work
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSolver", "corner_refinement");
                const auto t_corner = get_time_point();
                std::vector<partition_t> part = snapshot();
                const graph_t &g = graphs.back();
                const weight_t lmax = static_cast<weight_t>(std::ceil((1.0 + ac.imbalance) * static_cast<f64>(g.g_weight) / static_cast<f64>(ac.k)));
                WaverCornerRefinement::refine(g, part, ac.k, lmax, ac.waver_corner_refinement_config);
                load_partition(part);
                timings.corner_refine_ms += get_milli_seconds(t_corner, get_time_point());
                trace_hash("after corner");
            }

            trace_hash("final");
            std::vector<partition_t> result = snapshot();

            const auto ep = std::chrono::high_resolution_clock::now();
            const f64 duration = get_seconds(sp, ep);
            // Everything the phase timers do not cover: constructor (oracle, helper allocation), structure rebuilds, etc.
            timings.misc_ms = std::max(0.0, duration * 1000.0 - timings.total_ms());

            // The report only needs the quotient graph; the boundary is not kept up to date after the last refinement.
            q_graph.compute_from_scratch(graphs[0], p_manager);
            HEAVYASSERT(assert_bweights(graphs[0], p_manager, ac.k));
            const MessageCostBreakdown cost = get_message_cost(q_graph, ac.k, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const f64 max_link_load = get_max_link_load(q_graph, ac.k, d_oracle.current_W(), ac.alpha_link, ac.beta_link);
            const EndpointLoad endpoint = get_max_endpoint_load(q_graph, ac.k, ac.alpha_end(), ac.beta_end());
            const weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));

            print_waver_summary(std::cout, ac, graphs[0], duration, lmax, cost, max_link_load, endpoint, p_manager, timings);

            return result;
        }

    private:
        // ------------------------------------------------------------------------------------------------
        // determinism tracing (--trace-hash)
        // ------------------------------------------------------------------------------------------------

        // Prints FNV-1a hashes of the current graph (CSR structure and weights) and of its mapping, so the first
        // differing line between two runs with the same seed names the phase that diverged. Serial and off by default.
        void trace_hash(const std::string &what) const {
            if (!ac.trace_hash) { return; }
            const auto mix = [](u64 h, const u64 x) { return (h ^ x) * 1099511628211ULL; };
            const graph_t &g = graphs.back();
            u64 hg = 1469598103934665603ULL;
            u64 hs = 1469598103934665603ULL; // ignores the order of the edges within a neighborhood
            for (vertex_t u = 0; u < g.n; ++u) {
                hg = mix(hg, static_cast<u64>(g.v_weight(u)));
                u64 nb_sum = 0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    hg = mix(mix(hg, static_cast<u64>(g.edges_v[j])), static_cast<u64>(g.edge_w(j)));
                    nb_sum += mix(mix(1469598103934665603ULL, static_cast<u64>(g.edges_v[j])), static_cast<u64>(g.edge_w(j)));
                }
                hs = mix(mix(hs, static_cast<u64>(g.v_weight(u))), nb_sum);
            }
            u64 hp = 1469598103934665603ULL;
            for (vertex_t u = 0; u < g.n; ++u) { hp = mix(hp, static_cast<u64>(p_manager.partition[u])); }
            u64 hw = 1469598103934665603ULL;
            for (partition_t b = 0; b < ac.k; ++b) { hw = mix(hw, static_cast<u64>(p_manager.bweights[b])); }
            // Boundary manager: the members of every block's boundary list (bv_set) and their order in it (bv_order).
            u64 hb_set = 1469598103934665603ULL;
            u64 hb_order = 1469598103934665603ULL;
            for (partition_t b = 0; b < bv_manager.get_k(); ++b) {
                u64 members = 0;
                for (const vertex_t u: bv_manager.boundary(b)) {
                    members += mix(1469598103934665603ULL, static_cast<u64>(u));
                    hb_order = mix(hb_order, static_cast<u64>(u));
                }
                hb_set = mix(mix(hb_set, static_cast<u64>(bv_manager.size(b))), members);
            }
            std::cout << "[trace] " << what << " n=" << g.n << " k=" << ac.k << std::hex << " graph=" << hg
                      << " graph_set=" << hs << " part=" << hp << " bweights=" << hw << " bv_set=" << hb_set
                      << " bv_order=" << hb_order << std::dec << std::endl;
        }

        // ------------------------------------------------------------------------------------------------
        // setup
        // ------------------------------------------------------------------------------------------------

        // Resets the partition state for the current topology level: its number of cells and its weight limits. The
        // arrays are sized for the input graph, the largest graph, so they fit every level. The weights and limits are
        // those of the input graph (graphs[0]).
        void enter_topology_level() {
            structures_fresh = false;
            const graph_t &g = graphs[0];
            p_manager.initialize(max_n, ac.k, g.g_weight);
            p_manager.activate_all();
            set_cell_limits(g.g_weight, graphs.back());
            bv_manager.initialize(max_n, ac.k, &m_pool());
            rebalancer.initialize(max_n, max_m, ac.k, random_engine.get_u64());
        }

        // Records how many finest PEs each cell of the topology just coarsened by the oracle stands for.
        void track_coarsened_cells() {
            const Mapping &topo_map = d_oracle.top_mapping();
            const std::vector<partition_t> &fine = cell_fine_counts.back();
            std::vector<partition_t> coarse(d_oracle.current_k(), 0);
            for (partition_t f = 0; f < fine.size(); ++f) { coarse[topo_map.get(f)] += fine[f]; }
            cell_fine_counts.push_back(std::move(coarse));
        }

        // The allowed balance of a cell is that of the finest PEs it stands for, added up: at most the finest weight
        // limit each, and at least --min-fill of the average weight each (but one unit). Without the lower limit the
        // refinement drains cells to save messages, and a drained cell has too few vertices to be split into its child
        // cells, so the topology could only be uncoarsened on the finest graph.
        void set_cell_limits(const weight_t total_weight, const graph_t &level) {
            const std::vector<partition_t> &counts = cell_fine_counts.back();
            const f64 finest_k = static_cast<f64>(cell_fine_counts.front().size());
            const weight_t finest_lmax = std::ceil((1.0 + ac.imbalance) * (static_cast<f64>(total_weight) / finest_k));
            const f64 finest_avg = static_cast<f64>(total_weight) / finest_k;
            // On a coarse graph the vertices are heavy, and a balance of --imbalance cannot be reached with them: the
            // rebalancer would then force vertices into far-away cells. A cell may hold one heaviest vertex above its
            // average instead, which is the --imbalance limit once the vertices are light.
            weight_t heaviest = 1;
            if (ac.coarse_slack) {
                for (vertex_t u = 0; u < level.n; ++u) { heaviest = std::max(heaviest, level.v_weight(u)); }
            }
            for (partition_t c = 0; c < ac.k; ++c) {
                const weight_t floor_weight = std::max<weight_t>(1, std::floor(ac.min_fill * finest_avg));
                const weight_t slack_lmax = static_cast<weight_t>(std::ceil(static_cast<f64>(counts[c]) * finest_avg)) + heaviest;
                p_manager.set_lmax(c, std::max<weight_t>(counts[c] * finest_lmax, ac.coarse_slack ? slack_lmax : 0));
                p_manager.set_lmin(c, counts[c] * std::min(floor_weight, finest_lmax));
            }
        }

        // ------------------------------------------------------------------------------------------------
        // coarsening
        // ------------------------------------------------------------------------------------------------

        void coarsening(const u64 level) {
            auto p = get_time_point();
            mappings.emplace_back();
            mappings.back().initialize(graphs.back().n);

            if (ac.coarsening_algorithm_id == COARSENING_ALG_GLOBAL_PATHS) {
                gpa_matcher.match(level, graphs.back(), p_manager, mappings.back(), ac.imbalance);
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_SIZE_CONSTRAINED_LP) {
                size_constrained_lp.cluster(level, graphs.back(), p_manager, mappings.back(), ac.imbalance, ac.threads);
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_HEAVY_EDGE) {
                heavy_edge_matching.match(graphs.back(), p_manager, mappings.back(), ac.imbalance, random_engine.get_u64(), ac.heavy_edge_matching_config);
            } else {
                std::cerr << "Coarsening algorithm " << coarsening_algorithm_to_string(ac.coarsening_algorithm_id) << " with id " << ac.coarsening_algorithm_id << " not known!" << std::endl;
                exit(EXIT_FAILURE);
            }

            timings.coarsening_ms += get_milli_seconds(p, get_time_point());
        }

        void contraction() {
            auto p = get_time_point();
            graphs.emplace_back();
            graphs.back().contract(graphs[graphs.size() - 2], mappings.back(), ac.threads, ac.threads > 1);
            p_manager.contract(mappings.back());

            timings.contraction_ms += get_milli_seconds(p, get_time_point());
            HEAVYASSERT(assert_state_pre_partitioning(graphs.back(), p_manager, ac.k));
        }

        // ------------------------------------------------------------------------------------------------
        // initial partition
        // ------------------------------------------------------------------------------------------------

        // Cuts graphs[0] into one block per cell of the coarsest topology with KaMinPar, maps the blocks 1-1 onto the
        // cells (spectral placement of the quotient graph, then swaps of two blocks while the message cost drops),
        // and stores the mapping as the partition of graphs[0]. The coarsening that follows only merges vertices of
        // one cell.
        void kway_start_mapping() {
            HEIPROMAP_PROFILE_SCOPE("partition", "WaverSolver", "kway_start_mapping");
            const auto t_start = get_time_point();
            const graph_t &g = graphs[0];
            const partition_t k = ac.k;
            if (ac.kway_partition_file.empty()) {
                std::cout << "Error: --kway-start requires --kway-partition-file (KaMinPar has been removed)." << std::endl;
                exit(EXIT_FAILURE);
            }
            std::vector<partition_t> part(g.n);
            {
                // the partition of another partitioner (one block id per line), e.g. kaffpa
                std::ifstream in(ac.kway_partition_file);
                for (vertex_t u = 0; u < g.n; ++u) {
                    u64 b = 0;
                    if (!(in >> b) || b >= k) {
                        std::cerr << "Error: --kway-partition-file needs " << g.n << " block ids below " << k << std::endl;
                        exit(EXIT_FAILURE);
                    }
                    part[u] = static_cast<partition_t>(b);
                }
            }
            Mapping m;
            m.initialize(g.n);
            m.set_coarse_n(k);
            for (vertex_t u = 0; u < g.n; ++u) { m.set(u, part[u]); }
            graph_t q_buf;
            q_buf.contract(g, m, ac.threads, ac.threads > 1);
            const graph_t &q = q_buf;

            // block -> cell
            std::vector<partition_t> cell_of(k);
            {
                SpectralTracker tracker;
                SpectralSmoothing smoothing = ac.spectral_smoothing;
                smoothing.threads = static_cast<int>(ac.threads);
                tracker.set_smoothing(smoothing);
                tracker.init(q, ac.seed);
                tracker.place(q, d_oracle.current_topology(), d_oracle.current_W(), cell_of);
                std::vector<char> used(k, 0);
                bool bijection = true;
                for (partition_t b = 0; b < k; ++b) {
                    if (cell_of[b] >= k || used[cell_of[b]]) { bijection = false; break; }
                    used[cell_of[b]] = 1;
                }
                if (!bijection) { for (partition_t b = 0; b < k; ++b) { cell_of[b] = b; } }
            }

            // If --initial-dreamplace is enabled, run DREAMPlace on the quotient graph q
            if (ac.initial_dreamplace) {
                const u64 W = d_oracle.current_W();
                const u64 H = (k + W - 1) / W;
                const pid_t pid = getpid();
                const std::string in_file = "/tmp/dp_kway_q_" + std::to_string(pid) + ".graph";
                const std::string out_file = "/tmp/dp_kway_q_" + std::to_string(pid) + ".xy";

                bool dp_ok = false;
                std::vector<f64> cx(q.n), cy(q.n);
                {
                    std::ofstream ofs(in_file);
                    if (ofs.is_open()) {
                        ofs << q.n << " " << q.m << "\n";
                        for (vertex_t u = 0; u < q.n; ++u) {
                            for (size_t j = q.neighborhoods[u]; j < q.neighborhoods[u + 1]; ++j) {
                                const vertex_t v = q.edges_v[j];
                                ofs << u << " " << v << " " << q.edge_w(j) << "\n";
                            }
                        }
                        ofs.close();

                        const std::string cmd = "/home/henning/anaconda3/bin/python3 /home/henning/Projects/wse-spmv/tools/dreamplace_coarse_bridge.py "
                                              + in_file + " " + out_file + " "
                                              + std::to_string(W) + " " + std::to_string(H) + " " + std::to_string(k);
                        int ret = std::system(cmd.c_str());
                        std::remove(in_file.c_str());
                        if (ret == 0) {
                            std::ifstream ifs(out_file);
                            if (ifs.is_open()) {
                                bool read_all = true;
                                for (vertex_t u = 0; u < q.n; ++u) {
                                    if (!(ifs >> cx[u] >> cy[u])) { read_all = false; break; }
                                }
                                if (read_all) dp_ok = true;
                            }
                        }
                        std::remove(out_file.c_str());
                    }
                }

                if (dp_ok) {
                    std::vector<partition_t> dp_cell_of;
                    SpectralTracker::Vec vcx, vcy;
                    vcx.initialize(q.n);
                    vcy.initialize(q.n);
                    for (vertex_t u = 0; u < q.n; ++u) {
                        vcx[u] = cx[u];
                        vcy[u] = cy[u];
                    }
                    spectral.place_with(q, d_oracle.current_topology(), W, vcx, vcy, dp_cell_of);

                    std::vector<char> used(k, 0);
                    bool bijection = true;
                    for (partition_t b = 0; b < k; ++b) {
                        if (dp_cell_of[b] >= k || used[dp_cell_of[b]]) { bijection = false; break; }
                        used[dp_cell_of[b]] = 1;
                    }
                    if (bijection) {
                        const auto eval_cost = [&](const std::vector<partition_t> &map) {
                            f64 c = 0.0;
                            for (vertex_t u = 0; u < q.n; ++u) {
                                for (size_t j = q.neighborhoods[u]; j < q.neighborhoods[u + 1]; ++j) {
                                    const vertex_t v = q.edges_v[j];
                                    if (u < v) {
                                        const f64 h = static_cast<f64>(d_oracle.get(map[u], map[v]));
                                        const f64 w = static_cast<f64>(q.edge_w(j));
                                        c += ac.alpha_end() + ac.beta_end() * w + ac.alpha_link * h + ac.beta_link * h * w;
                                    }
                                }
                            }
                            return c;
                        };
                        const f64 spectral_cost = eval_cost(cell_of);
                        const f64 dp_cost = eval_cost(dp_cell_of);
                        const bool replace = dp_cost < spectral_cost;
                        if (ac.verbose || ac.level_stats) {
                            std::cout << "  [kway dreamplace quotient] spectral cost: " << spectral_cost
                                      << ", dreamplace cost: " << dp_cost
                                      << " -> " << (replace ? "ACCEPTED" : "REJECTED") << std::endl;
                        }
                        if (replace) {
                            cell_of = std::move(dp_cell_of);
                        }
                    }
                }
            }
            // cost of a block with its cell, over its edges (every pair of blocks is counted once, from the lower id)
            const auto pair_cost = [&](const partition_t a, const partition_t b, const f64 w) {
                const f64 h = static_cast<f64>(d_oracle.get(cell_of[a], cell_of[b]));
                return ac.alpha_end() + ac.beta_end() * w + ac.alpha_link * h + ac.beta_link * h * w;
            };
            const auto block_cost = [&](const partition_t a, const partition_t skip) {
                f64 c = 0.0;
                for (size_t j = q.neighborhoods[a]; j < q.neighborhoods[a + 1]; ++j) {
                    const partition_t b = q.edges_v[j];
                    if (b == skip) { continue; }
                    c += pair_cost(a, b, static_cast<f64>(q.edge_w(j)));
                }
                return c;
            };
            const auto edge_between = [&](const partition_t a, const partition_t b) {
                for (size_t j = q.neighborhoods[a]; j < q.neighborhoods[a + 1]; ++j) {
                    if (q.edges_v[j] == b) { return pair_cost(a, b, static_cast<f64>(q.edge_w(j))); }
                }
                return 0.0;
            };
            // swaps of two blocks, for as long as one lowers the cost; all pairs for few blocks, else the blocks whose
            // cells are at most 3 hops apart
            bool improved = true;
            for (int round = 0; round < 50 && improved; ++round) {
                improved = false;
                for (partition_t a = 0; a < k; ++a) {
                    for (partition_t c = a + 1; c < k; ++c) {
                        if (k > 64 && d_oracle.get(cell_of[a], cell_of[c]) > 3) { continue; }
                        const f64 before = block_cost(a, c) + block_cost(c, a) + edge_between(a, c);
                        std::swap(cell_of[a], cell_of[c]);
                        const f64 after = block_cost(a, c) + block_cost(c, a) + edge_between(a, c);
                        if (after < before - 1e-9) {
                            improved = true;
                        } else {
                            std::swap(cell_of[a], cell_of[c]);
                        }
                    }
                }
            }

            for (vertex_t u = 0; u < g.n; ++u) { p_manager.partition[u] = cell_of[part[u]]; }
            p_manager.recalculate_weights(g);
            recompute_datastructures();
            timings.initial_partitioning_ms += get_milli_seconds(t_start, get_time_point());
        }

        // Greedy partition of the coarsest level: the best of initial_kappa attempts (the first one in natural vertex
        // order, the others shuffled).
        void greedy_partitioning() {
            auto p = get_time_point();
            HEIPROMAP_PROFILE_SCOPE("partition", "partition", "partition");

            const graph_t &g = graphs.back();

            // p_manager.n: the arrays keep the size of the finest graph. The working copy carries the PE limits the
            // greedy partitioner respects.
            PartitionManager cur_pm;
            cur_pm.initialize(p_manager.n, ac.k, g.g_weight);
            cur_pm.copy_from(p_manager);
            PartitionManager best_pm;
            best_pm.initialize(p_manager.n, ac.k, g.g_weight);
            f64 best_cost = std::numeric_limits<f64>::max();
            AlignedArray<vertex_t> vertices;
            vertices.initialize(g.n);

            for (u64 trial = 0; trial < ac.initial_kappa; ++trial) {
                const u64 trial_seed = trial == 0 ? 0 : 1 + ac.seed + trial;
                waver_greedy_partition(g, d_oracle, ac.imbalance, trial_seed, cur_pm, vertices, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                const f64 cur_cost = get_waver_cost(g, cur_pm, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);

                if (trial == 0 || cur_cost < best_cost) {
                    best_cost = cur_cost;
                    best_pm.copy_from(cur_pm);
                }
            }

            p_manager.copy_from(best_pm);
            p_manager.recalculate_weights(g);

            timings.initial_partitioning_ms += get_milli_seconds(p, get_time_point());
        }

        // The spectral placement of the coarsest level (Laplacian eigenvectors cut by recursive coordinate bisection onto
        // the coarse grid) replaces the greedy partition if it has a lower message cost.
        bool spectral_placement() {
            auto p = get_time_point();
            HEIPROMAP_PROFILE_SCOPE("partition", "partition", "spectral_placement");

            const graph_t &g = graphs.back();
            spectral.init(g, ac.seed);
            std::vector<partition_t> part;
            spectral.place(g, d_oracle.current_topology(), d_oracle.current_W(), part);
            // The turn of the two smoothest vectors with the lowest message cost (see place_rotated).
            f64 turned_cost = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            for (u64 step = 1; step < ac.spectral_rotations; ++step) {
                const f64 theta = 0.5 * 3.14159265358979323846 * static_cast<f64>(step) / static_cast<f64>(ac.spectral_rotations);
                std::vector<partition_t> candidate;
                spectral.place_rotated(g, d_oracle.current_topology(), d_oracle.current_W(), theta, candidate);
                const f64 c = SpectralTracker::message_cost(g, candidate, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                if (c < turned_cost) {
                    turned_cost = c;
                    part = std::move(candidate);
                }
            }

            const f64 greedy_cost = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const f64 spectral_cost = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const bool replace = spectral_cost < greedy_cost;
            if (ac.level_stats) {
                std::vector<partition_t> greedy(g.n);
                for (vertex_t u = 0; u < g.n; ++u) { greedy[u] = p_manager.partition[u]; p_manager.partition[u] = part[u]; }
                p_manager.recalculate_weights(g);
                print_level("spectral placement");
                for (vertex_t u = 0; u < g.n; ++u) { p_manager.partition[u] = greedy[u]; }
                p_manager.recalculate_weights(g);
            }
            if (replace) {
                for (vertex_t u = 0; u < g.n; ++u) { p_manager.partition[u] = part[u]; }
                p_manager.recalculate_weights(g);
            }

            timings.spectral_ms += get_milli_seconds(p, get_time_point());
            return replace;
        }

        bool dreamplace_placement() {
            auto p = get_time_point();
            HEIPROMAP_PROFILE_SCOPE("partition", "partition", "dreamplace_placement");

            const graph_t &g = graphs.back();
            const u64 W = d_oracle.current_W();
            const u64 k = ac.k;
            const u64 H = (k + W - 1) / W;

            const pid_t pid = getpid();
            const std::string in_file = "/tmp/dp_coarse_" + std::to_string(pid) + ".graph";
            const std::string out_file = "/tmp/dp_coarse_" + std::to_string(pid) + ".xy";

            // Dump coarse graph
            {
                std::ofstream ofs(in_file);
                if (!ofs.is_open()) {
                    std::cerr << "[dreamplace] Failed to open " << in_file << " for writing\n";
                    return false;
                }
                // Header: n m
                ofs << g.n << " " << g.m << "\n";
                for (vertex_t u = 0; u < g.n; ++u) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        ofs << u << " " << v << " " << g.edge_w(j) << "\n";
                    }
                }
            }

            // Run dreamplace_coarse_bridge.py
            const std::string cmd = "/home/henning/anaconda3/bin/python3 /home/henning/Projects/wse-spmv/tools/dreamplace_coarse_bridge.py "
                                  + in_file + " " + out_file + " "
                                  + std::to_string(W) + " " + std::to_string(H) + " " + std::to_string(k);
            int ret = std::system(cmd.c_str());
            std::remove(in_file.c_str());

            if (ret != 0) {
                std::cerr << "[dreamplace] dreamplace_coarse_bridge.py returned " << ret << "\n";
                std::remove(out_file.c_str());
                return false;
            }

            // Read coordinates
            std::vector<f64> cx(g.n), cy(g.n);
            {
                std::ifstream ifs(out_file);
                if (!ifs.is_open()) {
                    std::cerr << "[dreamplace] Failed to open " << out_file << "\n";
                    return false;
                }
                for (vertex_t u = 0; u < g.n; ++u) {
                    if (!(ifs >> cx[u] >> cy[u])) {
                        std::cerr << "[dreamplace] Incomplete coordinates in " << out_file << "\n";
                        std::remove(out_file.c_str());
                        return false;
                    }
                }
            }
            std::remove(out_file.c_str());

            // Recursive coordinate bisection onto coarsest grid (same cut logic as spectral.place_with)
            std::vector<partition_t> part;
            SpectralTracker::Vec vcx, vcy;
            vcx.initialize(g.n);
            vcy.initialize(g.n);
            for (vertex_t u = 0; u < g.n; ++u) {
                vcx[u] = cx[u];
                vcy[u] = cy[u];
            }
            spectral.place_with(g, d_oracle.current_topology(), W, vcx, vcy, part);

            // Refine candidate partition with message refinement before cost evaluation
            if (ac.waver_message_refinement_config.enabled) {
                PartitionManager cand_pm;
                cand_pm.initialize(p_manager.n, k, g.g_weight);
                cand_pm.copy_from(p_manager);
                for (vertex_t u = 0; u < g.n; ++u) cand_pm.partition[u] = part[u];
                cand_pm.recalculate_weights(g);

                BoundaryVertexManager cand_bv;
                cand_bv.initialize(g.n, k);
                for (vertex_t u = 0; u < g.n; ++u) {
                    const partition_t u_id = cand_pm[u];
                    size_t n_diff = 0;
                    for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                        n_diff += (u_id != cand_pm[g.edges_v[i]]);
                    }
                    cand_bv.add_boundary_vertex_from_count(u, u_id, n_diff);
                }

                graph_t &mut_g = graphs.back();
                WaverMessageRefinement::refine(mut_g, cand_pm, cand_bv, d_oracle,
                                               ac.waver_message_refinement_config,
                                               ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);

                for (vertex_t u = 0; u < g.n; ++u) part[u] = cand_pm.partition[u];
            }

            const f64 current_cost = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const f64 dp_cost = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const bool replace = dp_cost < current_cost;

            if (ac.verbose || ac.level_stats) {
                std::cout << "  [initial dreamplace] current cost: " << current_cost << ", dreamplace cost: " << dp_cost
                          << " -> " << (replace ? "ACCEPTED" : "REJECTED") << std::endl;
            }

            if (replace) {
                for (vertex_t u = 0; u < g.n; ++u) p_manager.partition[u] = part[u];
                p_manager.recalculate_weights(g);
                dp_coords_x = cx;
                dp_coords_y = cy;
                dp_last_W = W;
                dp_last_H = H;
            }

            timings.spectral_ms += get_milli_seconds(p, get_time_point());
            return replace;
        }

        // The same steps as on every other level, after the partition of the coarsest level is set.
        void finish_initial_partition() {
            recompute_datastructures();
            rebalance(mappings.size());
            refinement();
            fill_underfull_cells();
        }

        // ------------------------------------------------------------------------------------------------
        // uncoarsening
        // ------------------------------------------------------------------------------------------------

        // Uncoarsens one thing: a topology level if the coarse graph allows it, otherwise a graph level. Never
        // both at once. Returns false once nothing is left to uncoarsen down to the input graph.
        bool uncoarsen_one_level() {
            if (can_uncoarsen_topology()) {
                uncoarsen_topology();
                return true;
            }
            if (mappings.empty()) { return false; }

            uncoarsening();
            return true;
        }

        // Mean number of neighbor blocks per PE (blocks with an edge between them), for the diagnostic print.
        f64 mean_block_degree() const {
            const graph_t &g = graphs.back();
            std::vector<std::vector<vertex_t> > blocks(ac.k);
            for (vertex_t u = 0; u < g.n; ++u) { blocks[p_manager[u]].push_back(u); }
            std::vector<partition_t> seen(ac.k, NO_ID);
            f64 total = 0.0;
            for (partition_t x = 0; x < ac.k; ++x) {
                for (const vertex_t u: blocks[x]) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t y = p_manager[g.edges_v[j]];
                        if (y != x && seen[y] != x) {
                            seen[y] = x;
                            total += 1.0;
                        }
                    }
                }
            }
            return total / static_cast<f64>(ac.k);
        }

        // Metrics of the mapping on the current level, printed with --level-stats (and the old one-line trace with
        // --busy-verbose): sizes, balance, message count and distance, the cost, and the exact engine load of the PEs.
        void print_level(const char *what) {
            if (ac.level_stats) {
                print_level_stats(what);
                return;
            }
            if (!ac.verbose) { return; }
            std::cout << "[level] " << what << ": graph n=" << graphs.back().n << " cells k=" << ac.k
                      << " mean neighbor cells " << mean_block_degree() << std::endl;
        }

        // Coarse-level (k <= 1000) X-Y max_link congestion swap pass.
        // Minimizes exact directed X-Y max_link by swapping hot-link contributors,
        // while keeping total hop cost within +2% of its starting value.
        void coarse_maxlink_swap_refine() {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            if (W <= 1 || k <= 1 || static_cast<int64_t>(k) % W != 0) { return; }
            const int64_t H = static_cast<int64_t>(k) / W;

            // 1. Build block-level communication graph: adj[u] = {(v, link_weight)}
            std::vector<std::vector<std::pair<partition_t, f64>>> adj(k);
            {
                std::vector<std::vector<vertex_t>> blocks(k);
                for (vertex_t u = 0; u < g.n; ++u) {
                    blocks[p_manager[u]].push_back(u);
                }
                std::vector<partition_t> seen(k, NO_ID);
                std::vector<f64> pair_w(k, 0.0);
                std::vector<partition_t> nbrs;
                for (partition_t x = 0; x < k; ++x) {
                    nbrs.clear();
                    for (const vertex_t u : blocks[x]) {
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t y = p_manager[g.edges_v[j]];
                            if (y == x) { continue; }
                            const f64 ew = static_cast<f64>(g.edge_w(j));
                            if (seen[y] != x) {
                                seen[y] = x;
                                pair_w[y] = ew;
                                nbrs.push_back(y);
                            } else {
                                pair_w[y] += ew;
                            }
                        }
                    }
                    adj[x].reserve(nbrs.size());
                    for (const partition_t y : nbrs) {
                        adj[x].emplace_back(y, ac.alpha_link + ac.beta_link * pair_w[y]);
                    }
                }
            }

            // 2. Maintain cell_of[block] and block_at[cell], plus X-Y difference arrays
            std::vector<partition_t> cell_of(k), block_at(k);
            std::iota(cell_of.begin(), cell_of.end(), partition_t{0});
            std::iota(block_at.begin(), block_at.end(), partition_t{0});

            // 2b. Global seam-unfolding flips (horizontal/vertical suffix flips and single-row/col flips)
            // for coarse grids (k <= 1000). A mirrored half-grid or row traps single-block swaps in a
            // local minimum; testing all suffix and single-row/col flips takes < 1 ms.
            bool any_changed = false;
            if (k <= 1000) {
                auto eval_hop_cost_only = [&]() -> f64 {
                    f64 hc = 0.0;
                    for (partition_t u = 0; u < k; ++u) {
                        const int64_t cu = static_cast<int64_t>(cell_of[u]);
                        const int64_t x0 = cu % W, y0 = cu / W;
                        for (const auto &[v, lw] : adj[u]) {
                            const int64_t cv = static_cast<int64_t>(cell_of[v]);
                            hc += lw * static_cast<f64>(std::abs(x0 - (cv % W)) + std::abs(y0 - (cv / W)));
                        }
                    }
                    return hc;
                };
                f64 cur_hc = eval_hop_cost_only();
                for (int round = 0; round < 5; ++round) {
                    bool improved = false;
                    auto try_flip = [&](auto flip_fn) {
                        for (partition_t u = 0; u < k; ++u) { cell_of[u] = flip_fn(cell_of[u]); }
                        const f64 cand_hc = eval_hop_cost_only();
                        if (cand_hc < cur_hc - 1e-6) {
                            cur_hc = cand_hc;
                            improved = true;
                            any_changed = true;
                        } else {
                            // involutory flip: apply again to revert
                            for (partition_t u = 0; u < k; ++u) { cell_of[u] = flip_fn(cell_of[u]); }
                        }
                    };
                    // Horizontal suffix flips (flip all rows y >= y_cut left-to-right)
                    for (int64_t y_cut = 1; y_cut < H; ++y_cut) {
                        try_flip([&](partition_t c) -> partition_t {
                            const int64_t x = static_cast<int64_t>(c) % W, y = static_cast<int64_t>(c) / W;
                            return (y >= y_cut) ? static_cast<partition_t>(y * W + (W - 1 - x)) : c;
                        });
                    }
                    // Vertical suffix flips (flip all cols x >= x_cut top-to-bottom)
                    for (int64_t x_cut = 1; x_cut < W; ++x_cut) {
                        try_flip([&](partition_t c) -> partition_t {
                            const int64_t x = static_cast<int64_t>(c) % W, y = static_cast<int64_t>(c) / W;
                            return (x >= x_cut) ? static_cast<partition_t>((H - 1 - y) * W + x) : c;
                        });
                    }
                    // Single-row horizontal flips
                    for (int64_t yr = 0; yr < H; ++yr) {
                        try_flip([&](partition_t c) -> partition_t {
                            const int64_t x = static_cast<int64_t>(c) % W, y = static_cast<int64_t>(c) / W;
                            return (y == yr) ? static_cast<partition_t>(y * W + (W - 1 - x)) : c;
                        });
                    }
                    // Single-col vertical flips
                    for (int64_t xc = 0; xc < W; ++xc) {
                        try_flip([&](partition_t c) -> partition_t {
                            const int64_t x = static_cast<int64_t>(c) % W, y = static_cast<int64_t>(c) / W;
                            return (x == xc) ? static_cast<partition_t>((H - 1 - y) * W + x) : c;
                        });
                    }
                    if (!improved) { break; }
                }
                if (any_changed) {
                    for (partition_t u = 0; u < k; ++u) { block_at[cell_of[u]] = u; }
                }
            }

            std::vector<f64> diff_e(k, 0.0), diff_w(k, 0.0); // row-major: y * W + x
            std::vector<f64> diff_s(k, 0.0), diff_n(k, 0.0); // col-major: x * H + y
            f64 hop_cost = 0.0;

            auto add_directed = [&](const partition_t u, const partition_t v, const f64 lw) {
                const int64_t cu = static_cast<int64_t>(cell_of[u]);
                const int64_t cv = static_cast<int64_t>(cell_of[v]);
                const int64_t x0 = cu % W, y0 = cu / W;
                const int64_t x1 = cv % W, y1 = cv / W;
                if (x1 > x0) {
                    diff_e[y0 * W + x0] += lw;
                    diff_e[y0 * W + x1] -= lw;
                    hop_cost += lw * static_cast<f64>(x1 - x0);
                } else if (x0 > x1) {
                    diff_w[y0 * W + x1] += lw;
                    diff_w[y0 * W + x0] -= lw;
                    hop_cost += lw * static_cast<f64>(x0 - x1);
                }
                if (y1 > y0) {
                    diff_s[x1 * H + y0] += lw;
                    diff_s[x1 * H + y1] -= lw;
                    hop_cost += lw * static_cast<f64>(y1 - y0);
                } else if (y0 > y1) {
                    diff_n[x1 * H + y1] += lw;
                    diff_n[x1 * H + y0] -= lw;
                    hop_cost += lw * static_cast<f64>(y0 - y1);
                }
            };

            for (partition_t u = 0; u < k; ++u) {
                for (const auto &[v, lw] : adj[u]) {
                    add_directed(u, v, lw);
                }
            }

            struct HotLink {
                f64 load = 0.0;
                int dir = 0; // 0=E, 1=W, 2=S, 3=N
                int64_t x = 0, y = 0;
            };
            auto eval_max_link = [&]() -> HotLink {
                HotLink best;
                for (int64_t y = 0; y < H; ++y) {
                    f64 ae = 0.0, aw = 0.0;
                    const int64_t base = y * W;
                    for (int64_t x = 0; x < W - 1; ++x) {
                        ae += diff_e[base + x];
                        aw += diff_w[base + x];
                        if (ae > best.load) { best = {ae, 0, x, y}; }
                        if (aw > best.load) { best = {aw, 1, x, y}; }
                    }
                }
                for (int64_t x = 0; x < W; ++x) {
                    f64 as = 0.0, an = 0.0;
                    const int64_t base = x * H;
                    for (int64_t y = 0; y < H - 1; ++y) {
                        as += diff_s[base + y];
                        an += diff_n[base + y];
                        if (as > best.load) { best = {as, 2, x, y}; }
                        if (an > best.load) { best = {an, 3, x, y}; }
                    }
                }
                return best;
            };

            auto apply_swap = [&](const partition_t a, const partition_t b) {
                for (const auto &[w, lw] : adj[a]) {
                    add_directed(a, w, -lw);
                    add_directed(w, a, -lw);
                }
                for (const auto &[w, lw] : adj[b]) {
                    if (w == a) { continue; }
                    add_directed(b, w, -lw);
                    add_directed(w, b, -lw);
                }
                const partition_t ca = cell_of[a], cb = cell_of[b];
                cell_of[a] = cb;
                cell_of[b] = ca;
                block_at[ca] = b;
                block_at[cb] = a;
                for (const auto &[w, lw] : adj[a]) {
                    add_directed(a, w, lw);
                    add_directed(w, a, lw);
                }
                for (const auto &[w, lw] : adj[b]) {
                    if (w == a) { continue; }
                    add_directed(b, w, lw);
                    add_directed(w, b, lw);
                }
            };

            const f64 max_allowed_hop_cost = hop_cost * (k <= 1000 ? 1.05 : 1.03);
            HotLink cur = eval_max_link();

            std::vector<f64> contrib(k, 0.0);
            std::vector<partition_t> hot_blocks;
            hot_blocks.reserve(k);

            const int MAX_PASSES = (k <= 1000) ? 100 : 40;
            constexpr size_t TOP_HOT = 8;
            for (int pass = 0; pass < MAX_PASSES; ++pass) {
                std::fill(contrib.begin(), contrib.end(), 0.0);
                for (partition_t u = 0; u < k; ++u) {
                    const int64_t cu = static_cast<int64_t>(cell_of[u]);
                    const int64_t x0 = cu % W, y0 = cu / W;
                    for (const auto &[v, lw] : adj[u]) {
                        const int64_t cv = static_cast<int64_t>(cell_of[v]);
                        const int64_t x1 = cv % W, y1 = cv / W;
                        bool hits = false;
                        if (cur.dir == 0) { hits = (y0 == cur.y && x0 <= cur.x && x1 > cur.x); }
                        else if (cur.dir == 1) { hits = (y0 == cur.y && x1 <= cur.x && x0 > cur.x); }
                        else if (cur.dir == 2) { hits = (x1 == cur.x && y0 <= cur.y && y1 > cur.y); }
                        else { hits = (x1 == cur.x && y1 <= cur.y && y0 > cur.y); }
                        if (hits) {
                            contrib[u] += lw;
                            contrib[v] += lw;
                        }
                    }
                }
                hot_blocks.clear();
                for (partition_t u = 0; u < k; ++u) {
                    if (contrib[u] > 0.0) { hot_blocks.push_back(u); }
                }
                if (hot_blocks.empty()) { break; }
                const size_t n_hot = std::min(hot_blocks.size(), TOP_HOT);
                std::partial_sort(hot_blocks.begin(), hot_blocks.begin() + n_hot, hot_blocks.end(),
                                  [&](const partition_t a, const partition_t b) { return contrib[a] > contrib[b]; });

                partition_t best_a = NO_ID, best_b = NO_ID;
                HotLink best_hl = cur;
                f64 best_hc = hop_cost;

                const int n_threads = std::max(1, static_cast<int>(ac.threads));
                if (n_threads > 1 && n_hot >= 2 && k >= 256) {
                    struct ThreadBest {
                        partition_t a = NO_ID, b = NO_ID;
                        HotLink hl;
                        f64 hc = 0.0;
                    };
                    std::vector<ThreadBest> t_best(n_hot);
                    for (size_t hi = 0; hi < n_hot; ++hi) {
                        t_best[hi].hl = cur;
                        t_best[hi].hc = hop_cost;
                    }
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(std::min<int>(n_threads, static_cast<int>(n_hot)))
                    for (size_t hi = 0; hi < n_hot; ++hi) {
                        std::vector<f64> l_de = diff_e, l_dw = diff_w, l_ds = diff_s, l_dn = diff_n;
                        std::vector<partition_t> l_cell = cell_of, l_blk = block_at;
                        f64 l_hop = hop_cost;

                        auto l_add = [&](const partition_t u, const partition_t v, const f64 lw) {
                            const int64_t cu = static_cast<int64_t>(l_cell[u]);
                            const int64_t cv = static_cast<int64_t>(l_cell[v]);
                            const int64_t x0 = cu % W, y0 = cu / W;
                            const int64_t x1 = cv % W, y1 = cv / W;
                            if (x1 > x0) {
                                l_de[y0 * W + x0] += lw; l_de[y0 * W + x1] -= lw;
                                l_hop += lw * static_cast<f64>(x1 - x0);
                            } else if (x0 > x1) {
                                l_dw[y0 * W + x1] += lw; l_dw[y0 * W + x0] -= lw;
                                l_hop += lw * static_cast<f64>(x0 - x1);
                            }
                            if (y1 > y0) {
                                l_ds[x1 * H + y0] += lw; l_ds[x1 * H + y1] -= lw;
                                l_hop += lw * static_cast<f64>(y1 - y0);
                            } else if (y0 > y1) {
                                l_dn[x1 * H + y1] += lw; l_dn[x1 * H + y0] -= lw;
                                l_hop += lw * static_cast<f64>(y0 - y1);
                            }
                        };
                        auto l_swap = [&](const partition_t a, const partition_t b) {
                            for (const auto &[w, lw] : adj[a]) { l_add(a, w, -lw); l_add(w, a, -lw); }
                            for (const auto &[w, lw] : adj[b]) { if (w != a) { l_add(b, w, -lw); l_add(w, b, -lw); } }
                            const partition_t ca = l_cell[a], cb = l_cell[b];
                            l_cell[a] = cb; l_cell[b] = ca;
                            l_blk[ca] = b; l_blk[cb] = a;
                            for (const auto &[w, lw] : adj[a]) { l_add(a, w, lw); l_add(w, a, lw); }
                            for (const auto &[w, lw] : adj[b]) { if (w != a) { l_add(b, w, lw); l_add(w, b, lw); } }
                        };
                        auto l_eval = [&]() -> HotLink {
                            HotLink best;
                            for (int64_t y = 0; y < H; ++y) {
                                f64 ae = 0.0, aw = 0.0;
                                const int64_t base = y * W;
                                for (int64_t x = 0; x < W - 1; ++x) {
                                    ae += l_de[base + x]; aw += l_dw[base + x];
                                    if (ae > best.load) { best = {ae, 0, x, y}; }
                                    if (aw > best.load) { best = {aw, 1, x, y}; }
                                }
                            }
                            for (int64_t x = 0; x < W; ++x) {
                                f64 as = 0.0, an = 0.0;
                                const int64_t base = x * H;
                                for (int64_t y = 0; y < H - 1; ++y) {
                                    as += l_ds[base + y]; an += l_dn[base + y];
                                    if (as > best.load) { best = {as, 2, x, y}; }
                                    if (an > best.load) { best = {an, 3, x, y}; }
                                }
                            }
                            return best;
                        };

                        const partition_t a = hot_blocks[hi];
                        const int64_t ca = static_cast<int64_t>(l_cell[a]);
                        const int64_t ax = ca % W, ay = ca / W;
                        const int64_t rad = (k <= 1000) ? std::max(W, H) : int64_t{6};
                        const int64_t x_lo = std::max<int64_t>(0, ax - rad), x_hi = std::min<int64_t>(W - 1, ax + rad);
                        const int64_t y_lo = std::max<int64_t>(0, ay - rad), y_hi = std::min<int64_t>(H - 1, ay + rad);
                        auto &tb = t_best[hi];
                        for (int64_t cy = y_lo; cy <= y_hi; ++cy) {
                            for (int64_t cx = x_lo; cx <= x_hi; ++cx) {
                                const partition_t c = static_cast<partition_t>(cy * W + cx);
                                const partition_t b = l_blk[c];
                                if (b == a) { continue; }
                                l_swap(a, b);
                                if (l_hop <= max_allowed_hop_cost) {
                                    const HotLink cand = l_eval();
                                    if (cand.load < tb.hl.load - 1e-6 ||
                                        (std::abs(cand.load - tb.hl.load) <= 1e-6 && l_hop < tb.hc - 1e-6)) {
                                        tb.hl = cand;
                                        tb.hc = l_hop;
                                        tb.a = a;
                                        tb.b = b;
                                    }
                                }
                                l_swap(a, b);
                            }
                        }
                    }
                    // Deterministic reduction in exact hi = 0..n_hot-1 order
                    for (size_t hi = 0; hi < n_hot; ++hi) {
                        const auto &tb = t_best[hi];
                        if (tb.a == NO_ID) { continue; }
                        if (tb.hl.load < best_hl.load - 1e-6 ||
                            (std::abs(tb.hl.load - best_hl.load) <= 1e-6 && tb.hc < best_hc - 1e-6)) {
                            best_hl = tb.hl;
                            best_hc = tb.hc;
                            best_a = tb.a;
                            best_b = tb.b;
                        }
                    }
                } else {
                for (size_t hi = 0; hi < n_hot; ++hi) {
                    const partition_t a = hot_blocks[hi];
                    const int64_t ca = static_cast<int64_t>(cell_of[a]);
                    const int64_t ax = ca % W, ay = ca / W;
                    const int64_t rad = (k <= 1000) ? std::max(W, H) : int64_t{6};
                    const int64_t x_lo = std::max<int64_t>(0, ax - rad), x_hi = std::min<int64_t>(W - 1, ax + rad);
                    const int64_t y_lo = std::max<int64_t>(0, ay - rad), y_hi = std::min<int64_t>(H - 1, ay + rad);
                    for (int64_t cy = y_lo; cy <= y_hi; ++cy) {
                        for (int64_t cx = x_lo; cx <= x_hi; ++cx) {
                            const partition_t c = static_cast<partition_t>(cy * W + cx);
                            const partition_t b = block_at[c];
                            if (b == a) { continue; }
                            apply_swap(a, b);
                            if (hop_cost <= max_allowed_hop_cost) {
                                const HotLink cand = eval_max_link();
                                if (cand.load < best_hl.load - 1e-6 ||
                                    (std::abs(cand.load - best_hl.load) <= 1e-6 && hop_cost < best_hc - 1e-6)) {
                                    best_hl = cand;
                                    best_hc = hop_cost;
                                    best_a = a;
                                    best_b = b;
                                }
                            }
                            apply_swap(a, b); // revert
                        }
                    }
                }
                }

                if (best_a == NO_ID) { break; }
                apply_swap(best_a, best_b);
                cur = best_hl;
                any_changed = true;
            }

            if (any_changed) {
                for (vertex_t u = 0; u < g.n; ++u) {
                    p_manager.partition[u] = cell_of[p_manager.partition[u]];
                }
                std::vector<weight_t> new_bw(k, 0);
                for (partition_t b = 0; b < k; ++b) {
                    new_bw[cell_of[b]] = p_manager.bweights[b];
                }
                for (partition_t b = 0; b < k; ++b) {
                    p_manager.bweights[b] = new_bw[b];
                }
            }
        }

        // Finest-level outlier-vertex long-message killer.
        // Finds vertices with edges >= (W + H) / 4 hops and relocates misplaced/disconnected
        // outlier vertices to their far neighbor's block (or a nearby grid neighbor with room)
        // whenever doing so strictly reduces both their max incident hop distance and hop cost.
        void eliminate_long_messages() {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            if (W <= 1 || k <= 1 || static_cast<int64_t>(k) % W != 0) { return; }
            const int64_t H = static_cast<int64_t>(k) / W;
            const int64_t min_dist = std::max<int64_t>(200, (W + H) / 4);

            auto grid_dist = [&](const partition_t a, const partition_t b) -> int64_t {
                const int64_t ax = static_cast<int64_t>(a) % W, ay = static_cast<int64_t>(a) / W;
                const int64_t bx = static_cast<int64_t>(b) % W, by = static_cast<int64_t>(b) / W;
                return std::abs(ax - bx) + std::abs(ay - by);
            };

            const int n_threads = std::max(1, omp_get_max_threads());
            std::vector<std::vector<std::pair<int64_t, vertex_t>>> thread_cands(n_threads);
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &local = thread_cands[tid];
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g.n; ++u) {
                    const partition_t pu = p_manager.partition[u];
                    int64_t max_d = 0;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t pv = p_manager.partition[g.edges_v[j]];
                        if (pv != pu) {
                            const int64_t d = grid_dist(pu, pv);
                            if (d > max_d) { max_d = d; }
                        }
                    }
                    if (max_d >= min_dist) {
                        local.emplace_back(max_d, u);
                    }
                }
            }

            std::vector<std::pair<int64_t, vertex_t>> cands;
            for (auto &v : thread_cands) {
                cands.insert(cands.end(), v.begin(), v.end());
            }
            if (cands.empty()) { return; }

            std::sort(cands.begin(), cands.end(),
                      [](const auto &a, const auto &b) { return a.first > b.first; });

            auto eval_vertex = [&](const vertex_t u, const partition_t target, int64_t &max_d_out, f64 &hop_cost_out) {
                max_d_out = 0;
                hop_cost_out = 0.0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t pv = p_manager.partition[g.edges_v[j]];
                    if (pv != target) {
                        const int64_t d = grid_dist(target, pv);
                        if (d > max_d_out) { max_d_out = d; }
                        hop_cost_out += static_cast<f64>(g.edge_w(j)) * static_cast<f64>(d);
                    }
                }
            };

            // Up to 3 passes so small multi-vertex outlier islands can migrate together
            for (int pass = 0; pass < 3; ++pass) {
                size_t moved = 0;
                for (const auto &[orig_d, u] : cands) {
                    const partition_t pu = p_manager.partition[u];
                    const weight_t uw = g.v_weight(u);
                    if (p_manager.bweights[pu] - uw < p_manager.get_lmin(pu)) { continue; }

                    int64_t cur_max_d = 0;
                    f64 cur_hc = 0.0;
                    eval_vertex(u, pu, cur_max_d, cur_hc);
                    if (cur_max_d < min_dist) { continue; }

                    // Collect unique neighbor blocks of u
                    partition_t best_t = NO_ID;
                    int64_t best_max_d = cur_max_d;
                    f64 best_hc = cur_hc;

                    auto try_target = [&](const partition_t t) {
                        if (t == pu) { return; }
                        if (p_manager.bweights[t] + uw > p_manager.get_lmax(t)) { return; }
                        int64_t md = 0;
                        f64 hc = 0.0;
                        eval_vertex(u, t, md, hc);
                        if (md < best_max_d && hc < cur_hc) {
                            best_max_d = md;
                            best_hc = hc;
                            best_t = t;
                        } else if (md == best_max_d && md < cur_max_d && hc < best_hc) {
                            best_hc = hc;
                            best_t = t;
                        }
                    };

                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t pv = p_manager.partition[g.edges_v[j]];
                        if (pv == pu) { continue; }
                        try_target(pv);
                        // If pv is full, also try its immediate 4-neighbors on the grid
                        if (p_manager.bweights[pv] + uw > p_manager.get_lmax(pv)) {
                            const int64_t vx = static_cast<int64_t>(pv) % W;
                            const int64_t vy = static_cast<int64_t>(pv) / W;
                            if (vx > 0) { try_target(static_cast<partition_t>(vy * W + (vx - 1))); }
                            if (vx + 1 < W) { try_target(static_cast<partition_t>(vy * W + (vx + 1))); }
                            if (vy > 0) { try_target(static_cast<partition_t>((vy - 1) * W + vx)); }
                            if (vy + 1 < H) { try_target(static_cast<partition_t>((vy + 1) * W + vx)); }
                        }
                    }

                    if (best_t != NO_ID) {
                        p_manager.partition[u] = best_t;
                        p_manager.bweights[pu] -= uw;
                        p_manager.bweights[best_t] += uw;
                        ++moved;
                    }
                }
                if (moved == 0) { break; }
            }

            // Stage 2: Connected-component island relocation (up to 16 vertices).
            // Relocates small disconnected islands inside `pu` as a unit to their far neighbor
            // (or a radius-3 grid neighbor with room) when doing so strictly reduces max hop distance.
            std::vector<vertex_t> comp;
            comp.reserve(17);
            for (const auto &[orig_d, seed_u] : cands) {
                const partition_t pu = p_manager.partition[seed_u];
                int64_t cur_max_d = 0;
                partition_t far_b = NO_ID;
                for (size_t j = g.neighborhoods[seed_u]; j < g.neighborhoods[seed_u + 1]; ++j) {
                    const partition_t pv = p_manager.partition[g.edges_v[j]];
                    if (pv != pu) {
                        const int64_t d = grid_dist(pu, pv);
                        if (d > cur_max_d) { cur_max_d = d; far_b = pv; }
                    }
                }
                if (cur_max_d < min_dist || far_b == NO_ID) { continue; }

                // Bounded BFS inside `pu` to check if `seed_u` is in a disconnected island <= 16 vertices
                comp.clear();
                comp.push_back(seed_u);
                bool too_big = false;
                for (size_t qi = 0; qi < comp.size(); ++qi) {
                    const vertex_t u = comp[qi];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        if (p_manager.partition[v] != pu) { continue; }
                        if (std::find(comp.begin(), comp.end(), v) == comp.end()) {
                            if (comp.size() >= 16) { too_big = true; break; }
                            comp.push_back(v);
                        }
                    }
                    if (too_big) { break; }
                }
                if (too_big || comp.size() <= 1) { continue; }

                weight_t gw = 0;
                for (const vertex_t u : comp) { gw += g.v_weight(u); }
                if (p_manager.bweights[pu] - gw < p_manager.get_lmin(pu)) { continue; }

                auto eval_comp_max_d = [&](const partition_t t) -> int64_t {
                    int64_t md = 0;
                    for (const vertex_t u : comp) {
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const vertex_t v = g.edges_v[j];
                            const partition_t pv = p_manager.partition[v];
                            if (pv == pu || pv == t) { continue; } // pu edges are internal to comp
                            const int64_t d = grid_dist(t, pv);
                            if (d > md) { md = d; }
                        }
                    }
                    return md;
                };

                const int64_t comp_cur_md = eval_comp_max_d(pu);
                if (comp_cur_md < min_dist) { continue; }

                partition_t best_t = NO_ID;
                int64_t best_md = comp_cur_md;
                const int64_t bx = static_cast<int64_t>(far_b) % W;
                const int64_t by = static_cast<int64_t>(far_b) / W;
                const int64_t y_lo = std::max<int64_t>(0, by - 3), y_hi = std::min<int64_t>(H - 1, by + 3);
                const int64_t x_lo = std::max<int64_t>(0, bx - 3), x_hi = std::min<int64_t>(W - 1, bx + 3);
                for (int64_t ny = y_lo; ny <= y_hi; ++ny) {
                    for (int64_t nx = x_lo; nx <= x_hi; ++nx) {
                        const partition_t t = static_cast<partition_t>(ny * W + nx);
                        if (t == pu) { continue; }
                        if (p_manager.bweights[t] + gw > p_manager.get_lmax(t)) { continue; }
                        const int64_t md = eval_comp_max_d(t);
                        if (md < best_md) {
                            best_md = md;
                            best_t = t;
                        }
                    }
                }
                if (best_t != NO_ID) {
                    for (const vertex_t u : comp) { p_manager.partition[u] = best_t; }
                    p_manager.bweights[pu] -= gw;
                    p_manager.bweights[best_t] += gw;
                }
            }
        }

        // Finest-level targeted busy-PE long-message block swap (< 1 s).
        // For PEs in the top 5% busiest that still have a message >= 400 hops, tries swapping
        // either endpoint block into a radius-2 window around the other endpoint whenever total
        // hop cost strictly drops and no longer message is created (engine loads are invariant).
        void targeted_busy_long_swap() {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            if (W <= 1 || k <= 1 || static_cast<int64_t>(k) % W != 0) { return; }
            const int64_t H = static_cast<int64_t>(k) / W;
            const int64_t min_dist = 400;

            WaverRegionLoad tracker;
            tracker.initialize(g, p_manager, k, ac.engine_costs, &m_pool(), max_n);

            // Build block -> vertices CSR + quotient rows in parallel
            const int n_threads = std::max(1, omp_get_max_threads());
            std::vector<size_t> blk_off(k + 1, 0);
            std::vector<vertex_t> blk_verts(g.n);
            {
                std::vector<std::vector<size_t>> tcnt(n_threads, std::vector<size_t>(k, 0));
                #pragma omp parallel num_threads(n_threads)
                {
                    auto &lc = tcnt[omp_get_thread_num()];
                    #pragma omp for schedule(static)
                    for (vertex_t u = 0; u < g.n; ++u) { ++lc[p_manager.partition[u]]; }
                }
                size_t run = 0;
                for (partition_t b = 0; b < k; ++b) {
                    blk_off[b] = run;
                    for (int t = 0; t < n_threads; ++t) {
                        const size_t c = tcnt[t][b];
                        tcnt[t][b] = run;
                        run += c;
                    }
                }
                blk_off[k] = run;
                #pragma omp parallel num_threads(n_threads)
                {
                    auto &lo = tcnt[omp_get_thread_num()];
                    #pragma omp for schedule(static)
                    for (vertex_t u = 0; u < g.n; ++u) { blk_verts[lo[p_manager.partition[u]]++] = u; }
                }
            }

            std::vector<std::vector<std::pair<partition_t, f64>>> rows(k);
            std::vector<f64> loads(k, 0.0);
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<f64> acc(k, 0.0);
                std::vector<partition_t> dirty;
                #pragma omp for schedule(dynamic, 64)
                for (partition_t b = 0; b < k; ++b) {
                    dirty.clear();
                    for (size_t idx = blk_off[b]; idx < blk_off[b + 1]; ++idx) {
                        const vertex_t u = blk_verts[idx];
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t nb = p_manager.partition[g.edges_v[j]];
                            if (nb == b) { continue; }
                            if (acc[nb] == 0.0) { dirty.push_back(nb); }
                            acc[nb] += static_cast<f64>(g.edge_w(j));
                        }
                    }
                    rows[b].reserve(dirty.size());
                    for (const partition_t nb : dirty) {
                        rows[b].emplace_back(nb, ac.alpha_link + ac.beta_link * acc[nb]);
                        acc[nb] = 0.0;
                    }
                    loads[b] = tracker.load(b, rows[b].size());
                }
            }

            std::vector<f64> sorted_loads = loads;
            const size_t p95_idx = std::min(sorted_loads.size() - 1,
                                            static_cast<size_t>(0.95 * static_cast<f64>(sorted_loads.size())));
            std::nth_element(sorted_loads.begin(), sorted_loads.begin() + p95_idx, sorted_loads.end());
            const f64 p95_load = sorted_loads[p95_idx];

            std::vector<partition_t> cell_of(k), block_at(k);
            std::iota(cell_of.begin(), cell_of.end(), partition_t{0});
            std::iota(block_at.begin(), block_at.end(), partition_t{0});

            auto grid_dist = [&](const partition_t c1, const partition_t c2) -> int64_t {
                const int64_t x1 = static_cast<int64_t>(c1) % W, y1 = static_cast<int64_t>(c1) / W;
                const int64_t x2 = static_cast<int64_t>(c2) % W, y2 = static_cast<int64_t>(c2) / W;
                return std::abs(x1 - x2) + std::abs(y1 - y2);
            };

            struct LongPair { int64_t dist; partition_t a, b; };
            std::vector<LongPair> pairs;
            for (partition_t a = 0; a < k; ++a) {
                if (loads[a] < p95_load) { continue; }
                for (const auto &[b, lw] : rows[a]) {
                    const int64_t d = grid_dist(cell_of[a], cell_of[b]);
                    if (d >= min_dist) { pairs.push_back({d, a, b}); }
                }
            }
            if (pairs.empty()) { return; }
            std::sort(pairs.begin(), pairs.end(), [](const LongPair &x, const LongPair &y) { return x.dist > y.dist; });
            if (pairs.size() > 200) { pairs.resize(200); }

            bool any_swapped = false;
            auto swap_delta = [&](const partition_t u, const partition_t v, int64_t &max_d_after) -> f64 {
                const partition_t cu = cell_of[u], cv = cell_of[v];
                f64 delta = 0.0;
                max_d_after = 0;
                for (const auto &[w, lw] : rows[u]) {
                    if (w == v) { continue; }
                    const int64_t d_old = grid_dist(cu, cell_of[w]);
                    const int64_t d_new = grid_dist(cv, cell_of[w]);
                    delta += lw * static_cast<f64>(d_new - d_old);
                    if (d_new > max_d_after) { max_d_after = d_new; }
                }
                for (const auto &[w, lw] : rows[v]) {
                    if (w == u) { continue; }
                    const int64_t d_old = grid_dist(cv, cell_of[w]);
                    const int64_t d_new = grid_dist(cu, cell_of[w]);
                    delta += lw * static_cast<f64>(d_new - d_old);
                    if (d_new > max_d_after) { max_d_after = d_new; }
                }
                return delta;
            };

            for (const auto &lp : pairs) {
                const int64_t cur_d = grid_dist(cell_of[lp.a], cell_of[lp.b]);
                if (cur_d < min_dist) { continue; }

                partition_t best_u = NO_ID, best_v = NO_ID;
                f64 best_delta = -1e-6;

                auto try_window = [&](const partition_t mover, const partition_t anchor) {
                    const partition_t ca = cell_of[anchor];
                    const int64_t ax = static_cast<int64_t>(ca) % W, ay = static_cast<int64_t>(ca) / W;
                    const int64_t y_lo = std::max<int64_t>(0, ay - 2), y_hi = std::min<int64_t>(H - 1, ay + 2);
                    const int64_t x_lo = std::max<int64_t>(0, ax - 2), x_hi = std::min<int64_t>(W - 1, ax + 2);
                    for (int64_t ny = y_lo; ny <= y_hi; ++ny) {
                        for (int64_t nx = x_lo; nx <= x_hi; ++nx) {
                            const partition_t c = static_cast<partition_t>(ny * W + nx);
                            const partition_t other = block_at[c];
                            if (other == mover || other == anchor) { continue; }
                            int64_t md_after = 0;
                            const f64 d = swap_delta(mover, other, md_after);
                            if (d < best_delta && md_after < cur_d) {
                                best_delta = d;
                                best_u = mover;
                                best_v = other;
                            }
                        }
                    }
                };

                try_window(lp.b, lp.a);
                try_window(lp.a, lp.b);

                if (best_u != NO_ID) {
                    const partition_t cu = cell_of[best_u], cv = cell_of[best_v];
                    cell_of[best_u] = cv;
                    cell_of[best_v] = cu;
                    block_at[cv] = best_u;
                    block_at[cu] = best_v;
                    any_swapped = true;
                }
            }

            if (any_swapped) {
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (vertex_t u = 0; u < g.n; ++u) {
                    p_manager.partition[u] = cell_of[p_manager.partition[u]];
                }
                std::vector<weight_t> new_bw(k, 0);
                for (partition_t b = 0; b < k; ++b) { new_bw[cell_of[b]] = p_manager.bweights[b]; }
                for (partition_t b = 0; b < k; ++b) { p_manager.bweights[b] = new_bw[b]; }
            }
        }

        // Fast makespan surrogate M_hat = max(max_load, max_link) + 3.5 * d_tail_busy for coarse multi-start selection.
        f64 compute_m_hat() {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            if (W <= 0 || k == 0 || static_cast<int64_t>(k) % W != 0) { return 0.0; }
            const int64_t H = static_cast<int64_t>(k) / W;

            WaverRegionLoad tracker;
            tracker.initialize(g, p_manager, k, ac.engine_costs, &m_pool(), max_n);
            std::vector<std::vector<vertex_t>> blocks(k);
            for (vertex_t u = 0; u < g.n; ++u) { blocks[p_manager[u]].push_back(u); }

            std::vector<f64> link_e(k, 0.0), link_w(k, 0.0), link_s(k, 0.0), link_n(k, 0.0);
            std::vector<partition_t> seen(k, NO_ID);
            std::vector<f64> pair_w(k, 0.0), loads(k, 0.0), max_dist_of(k, 0.0);
            std::vector<partition_t> pair_list;
            f64 max_load = 0.0;

            for (partition_t x = 0; x < k; ++x) {
                size_t degree = 0;
                pair_list.clear();
                const int64_t x0 = static_cast<int64_t>(x) % W, y0 = static_cast<int64_t>(x) / W;
                for (const vertex_t u : blocks[x]) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t y = p_manager[g.edges_v[j]];
                        if (y == x) { continue; }
                        const f64 ew = static_cast<f64>(g.edge_w(j));
                        if (seen[y] != x) {
                            seen[y] = x;
                            pair_w[y] = ew;
                            pair_list.push_back(y);
                            ++degree;
                            const int64_t x1 = static_cast<int64_t>(y) % W, y1 = static_cast<int64_t>(y) / W;
                            const f64 d = static_cast<f64>(std::abs(x0 - x1) + std::abs(y0 - y1));
                            if (d > max_dist_of[x]) { max_dist_of[x] = d; }
                        } else {
                            pair_w[y] += ew;
                        }
                    }
                }
                for (const partition_t y : pair_list) {
                    const int64_t x1 = static_cast<int64_t>(y) % W, y1 = static_cast<int64_t>(y) / W;
                    const f64 lw = ac.alpha_link + ac.beta_link * pair_w[y];
                    if (x1 > x0) { link_e[y0 * W + x0] += lw; link_e[y0 * W + x1] -= lw; }
                    else if (x0 > x1) { link_w[y0 * W + x1] += lw; link_w[y0 * W + x0] -= lw; }
                    if (y1 > y0) { link_s[y0 * W + x1] += lw; link_s[y1 * W + x1] -= lw; }
                    else if (y0 > y1) { link_n[y1 * W + x1] += lw; link_n[y0 * W + x1] -= lw; }
                }
                loads[x] = tracker.load(x, degree);
                if (loads[x] > max_load) { max_load = loads[x]; }
            }
            f64 max_link = 0.0;
            for (int64_t y = 0; y < H; ++y) {
                f64 ae = 0.0, aw = 0.0;
                for (int64_t x = 0; x < W; ++x) {
                    ae += link_e[y * W + x];
                    aw += link_w[y * W + x];
                    if (ae > max_link) { max_link = ae; }
                    if (aw > max_link) { max_link = aw; }
                }
            }
            for (int64_t x = 0; x < W; ++x) {
                f64 as = 0.0, an = 0.0;
                for (int64_t y = 0; y < H; ++y) {
                    as += link_s[y * W + x];
                    an += link_n[y * W + x];
                    if (as > max_link) { max_link = as; }
                    if (an > max_link) { max_link = an; }
                }
            }
            std::vector<f64> sorted_loads = loads;
            const size_t p95_idx = std::min(sorted_loads.size() - 1,
                                            static_cast<size_t>(0.95 * static_cast<f64>(sorted_loads.size())));
            std::nth_element(sorted_loads.begin(), sorted_loads.begin() + p95_idx, sorted_loads.end());
            const f64 p95_load = sorted_loads[p95_idx];
            f64 d_tail_busy = 0.0;
            for (partition_t x = 0; x < k; ++x) {
                if (loads[x] >= p95_load && max_dist_of[x] > d_tail_busy) {
                    d_tail_busy = max_dist_of[x];
                }
            }
            return std::max(max_load, max_link) + 3.5 * d_tail_busy;
        }

        // One line per refinement step with --level-stats: what the step did to the mapping, for the analysis of the levels.
        void print_step(const char *what) {
            trace_hash(std::string("after ") + what);
            if (ac.level_stats) { print_level_stats(what, true); }
        }

        void print_level_stats(const char *what, const bool brief = false) {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            WaverRegionLoad tracker;
            tracker.initialize(g, p_manager, k, ac.engine_costs, &m_pool(), max_n);
            std::vector<std::vector<vertex_t> > blocks(k);
            std::vector<f64> weight(k, 0.0);
            for (vertex_t u = 0; u < g.n; ++u) {
                blocks[p_manager[u]].push_back(u);
                weight[p_manager[u]] += static_cast<f64>(g.v_weight(u));
            }
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            const int64_t H = static_cast<int64_t>(k) / W;
            std::vector<f64> link_e(k, 0.0), link_w(k, 0.0), link_s(k, 0.0), link_n(k, 0.0);
            std::vector<partition_t> seen(k, NO_ID);
            std::vector<f64> pair_w(k, 0.0);
            std::vector<partition_t> pair_list;
            std::vector<f64> degrees(k, 0.0), loads(k, 0.0), max_dist_of(k, 0.0);
            f64 messages = 0.0, hops = 0.0, cut = 0.0, cut_hops = 0.0, far = 0.0, longest = 0.0;
            size_t empty = 0;
            f64 sr = 0, rr = 0, sv = 0, rv = 0;
            for (partition_t x = 0; x < k; ++x) {
                if (blocks[x].empty()) { ++empty; }
                size_t degree = 0;
                pair_list.clear();
                const int64_t x0 = static_cast<int64_t>(x) % W, y0 = static_cast<int64_t>(x) / W;
                for (const vertex_t u: blocks[x]) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t y = p_manager[g.edges_v[j]];
                        if (y == x) { continue; }
                        const int64_t x1 = static_cast<int64_t>(y) % W, y1 = static_cast<int64_t>(y) / W;
                        const int64_t dx = x0 - x1, dy = y0 - y1;
                        const f64 d = static_cast<f64>((dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy));
                        const f64 ew = static_cast<f64>(g.edge_w(j));
                        cut += 0.5 * ew;
                        cut_hops += 0.5 * ew * d;
                        if (seen[y] != x) {
                            seen[y] = x;
                            pair_w[y] = ew;
                            pair_list.push_back(y);
                            ++degree;
                            messages += 0.5;
                            hops += 0.5 * d;
                            if (d > 1.0) { far += 0.5; }
                            longest = std::max(longest, d);
                            if (d > max_dist_of[x]) { max_dist_of[x] = d; }
                        } else {
                            pair_w[y] += ew;
                        }
                    }
                }
                for (const partition_t y : pair_list) {
                    const int64_t x1 = static_cast<int64_t>(y) % W, y1 = static_cast<int64_t>(y) / W;
                    const f64 lw = ac.alpha_link + ac.beta_link * pair_w[y];
                    if (x1 > x0) { link_e[y0 * W + x0] += lw; link_e[y0 * W + x1] -= lw; }
                    else if (x0 > x1) { link_w[y0 * W + x1] += lw; link_w[y0 * W + x0] -= lw; }
                    if (y1 > y0) { link_s[y0 * W + x1] += lw; link_s[y1 * W + x1] -= lw; }
                    else if (y0 > y1) { link_n[y1 * W + x1] += lw; link_n[y0 * W + x1] -= lw; }
                }
                degrees[x] = static_cast<f64>(degree);
                loads[x] = tracker.load(x, degree);
                sr += static_cast<f64>(tracker.send_regions(x));
                rr += static_cast<f64>(tracker.receive_regions(x));
                sv += static_cast<f64>(tracker.send_values(x));
                rv += static_cast<f64>(tracker.receive_values(x));
            }
            f64 max_link = 0.0;
            for (int64_t y = 0; y < H; ++y) {
                f64 ae = 0.0, aw = 0.0;
                for (int64_t x = 0; x < W; ++x) {
                    ae += link_e[y * W + x];
                    aw += link_w[y * W + x];
                    if (ae > max_link) max_link = ae;
                    if (aw > max_link) max_link = aw;
                }
            }
            for (int64_t x = 0; x < W; ++x) {
                f64 as = 0.0, an = 0.0;
                for (int64_t y = 0; y < H; ++y) {
                    as += link_s[y * W + x];
                    an += link_n[y * W + x];
                    if (as > max_link) max_link = as;
                    if (an > max_link) max_link = an;
                }
            }
            const auto stat = [&](std::vector<f64> v, f64 &mean, f64 &p99, f64 &max) {
                mean = 0.0;
                for (const f64 x: v) { mean += x; }
                mean /= static_cast<f64>(v.size());
                std::sort(v.begin(), v.end());
                p99 = v[std::min(v.size() - 1, static_cast<size_t>(0.99 * static_cast<f64>(v.size())))];
                max = v.back();
            };
            f64 dm, dp, dx_, lm, lp, lx, wm, wp, wx;
            stat(degrees, dm, dp, dx_);
            stat(loads, lm, lp, lx);
            stat(weight, wm, wp, wx);
            const f64 kk = static_cast<f64>(k);
            // Compute d_tail_busy (max hop distance leaving the top 5% busiest PEs) and M_hat
            f64 d_tail_busy = 0.0;
            {
                std::vector<f64> sorted_loads = loads;
                const size_t p95_idx = std::min(sorted_loads.size() - 1,
                                                static_cast<size_t>(0.95 * static_cast<f64>(sorted_loads.size())));
                std::nth_element(sorted_loads.begin(), sorted_loads.begin() + p95_idx, sorted_loads.end());
                const f64 p95_load = sorted_loads[p95_idx];
                for (partition_t x = 0; x < k; ++x) {
                    if (loads[x] >= p95_load && max_dist_of[x] > d_tail_busy) {
                        d_tail_busy = max_dist_of[x];
                    }
                }
            }
            const f64 link_ratio = (lx > 0.0) ? (max_link / lx) : 0.0;
            const f64 m_hat = std::max(lx, max_link) + 3.5 * d_tail_busy;
            const f64 cost = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(),
                                                           ac.alpha_link, ac.beta_link);
            if (brief) {
                std::cout << "[step] " << std::setw(12) << what << ": k=" << k
                          << " msgs=" << messages << " hops=" << (messages > 0 ? hops / messages : 0.0)
                          << " cut_hops=" << cut_hops << " longest=" << longest << " cost=" << cost
                          << " max_load=" << lx << " max_link=" << max_link
                          << " link/eng=" << link_ratio << " d_tail_busy=" << d_tail_busy
                          << " M_hat=" << m_hat
                          << std::endl;
                return;
            }
            std::cout << "[level] " << what << ": n=" << g.n << " k=" << k << " empty=" << empty
                      << " | weight max/mean=" << wx / wm
                      << " | degree mean/p99/max=" << dm << "/" << dp << "/" << dx_
                      << " | messages=" << messages << " mean hops=" << (messages > 0 ? hops / messages : 0.0)
                      << " far(>1)=" << (messages > 0 ? far / messages : 0.0) << " longest=" << longest
                      << " | cut=" << cut << " cut/vertex=" << cut / static_cast<f64>(g.n)
                      << " cut hops=" << cut_hops << " | cost=" << cost
                      << " | per cell sendreg=" << sr / kk << " recvreg=" << rr / kk << " sendval=" << sv / kk
                      << " recvval=" << rv / kk << " | load mean/p99/max=" << lm << "/" << lp << "/" << lx << std::endl;
        }

        // Restores a valid, refined partition after a level change.
        void settle_level() {
            print_level("after the level change");
            legalize(mappings.size());
            trace_hash("legalize");
            refinement();
            trace_hash("refinement");
            print_level("settled");
            dump_partition("k" + std::to_string(ac.k) + "_n" + std::to_string(graphs.back().n) + "_settled");
            // The refinements keep the lower limits only as a limit on what they take from a cell; they can still leave
            // one short, which the next topology level cannot be split from.
            fill_underfull_cells();
        }

        // True if the topology can be uncoarsened one level now: there is a level left, every coarse cell holds at
        // least as many vertices (counted, not weighed) as it has child cells, and (while the graph is coarse) the
        // graph is not too small for the finer topology.
        bool can_uncoarsen_topology() {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "can_uncoarsen_topology");
            if (d_oracle.depth() == 0) return false;

            const partition_t coarse_k = d_oracle.current_k();
            const partition_t fine_k_val = d_oracle.fine_k();
            const Mapping &topo_map = d_oracle.top_mapping();

            std::vector<size_t> children_count(coarse_k, 0);
            for (partition_t f = 0; f < fine_k_val; ++f) {
                children_count[topo_map.get(f)]++;
            }

            // While the graph is coarse, keep at least topo_split_factor vertices per finer cell on average,
            // otherwise the finer topology is mostly empty/overloaded cells.
            if (!mappings.empty() && graphs.back().n < ac.topo_split_factor * fine_k_val) { return false; }
            // Counted from the partition: p_manager.size() is not kept up to date by the swap refinements.
            std::vector<size_t> vertex_count(coarse_k, 0);
            for (vertex_t u = 0; u < graphs.back().n; ++u) { ++vertex_count[p_manager[u]]; }
            for (partition_t c = 0; c < coarse_k; ++c) {
                if (vertex_count[c] < children_count[c]) { return false; }
            }

            return true;
        }

        void uncoarsen_topology() {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "uncoarsen_topology");
            auto p = get_time_point();

            // The child cells must be read before the oracle level is popped.
            const auto coarse_to_fine = TopologyUncoarsener::children(d_oracle);

            d_oracle.uncoarsen();
            cell_fine_counts.pop_back();
            ac.k = d_oracle.current_k();

            const std::vector<partition_t> old_partition = snapshot();

            enter_topology_level();
            p_manager.reset_weights();

            const auto t_split = get_time_point();
            const std::vector<partition_t> assignment = local_spectral_split(old_partition, coarse_to_fine);
            timings.spectral_ms += get_milli_seconds(t_split, get_time_point());
            if (ac.trace_hash) {
                u64 h = 1469598103934665603ULL;
                for (const partition_t a: assignment) { h = (h ^ static_cast<u64>(a)) * 1099511628211ULL; }
                std::cout << "[trace] local spectral split assignment=" << std::hex << h << std::dec << std::endl;
            }

            const TopologyUncoarsener::CostParams costs{ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link};
            TopologyUncoarsener(graphs.back(), p_manager, d_oracle, costs, coarse_to_fine).run_from_assignment(assignment);
            trace_hash("topology uncoarsener");

            if (ac.global_split) { try_global_split(); }
            if (ac.intermediate_dreamplace) { try_intermediate_dreamplace(); }
            dump_partition("split" + std::to_string(ac.k) + "_n" + std::to_string(graphs.back().n) + "_raw");
            timings.uncontraction_ms += get_milli_seconds(p, get_time_point());
        }

        // Places the whole current graph spectrally onto the current (just split) topology; it replaces the partition if
        // its message cost is lower than that of the local splits.
        void try_global_split() {
            auto p = get_time_point();
            const graph_t &g = graphs.back();
            spectral.init(g, ac.seed);
            std::vector<partition_t> part;
            spectral.place(g, d_oracle.current_topology(), d_oracle.current_W(), part);
            const f64 local_cost = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const f64 global_cost = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            if (ac.verbose) {
                std::cout << "[level] global split: local cost " << local_cost << ", global cost " << global_cost << std::endl;
            }
            if (global_cost < local_cost) {
                for (vertex_t u = 0; u < g.n; ++u) { p_manager.partition[u] = part[u]; }
                p_manager.recalculate_weights(g);
            }
            timings.spectral_ms += get_milli_seconds(p, get_time_point());
        }

        bool try_intermediate_dreamplace() {
            auto p = get_time_point();
            HEIPROMAP_PROFILE_SCOPE("partition", "partition", "intermediate_dreamplace");

            const graph_t &g = graphs.back();
            const u64 W = d_oracle.current_W();
            const u64 k = ac.k;
            const u64 H = (k + W - 1) / W;

            const pid_t pid = getpid();
            const std::string in_file = "/tmp/dp_int_" + std::to_string(pid) + ".graph";
            const std::string init_xy_file = "/tmp/dp_int_init_" + std::to_string(pid) + ".xy";
            const std::string out_file = "/tmp/dp_int_" + std::to_string(pid) + ".xy";

            // Dump intermediate graph
            {
                std::ofstream ofs(in_file);
                if (!ofs.is_open()) return false;
                ofs << g.n << " " << g.m << "\n";
                for (vertex_t u = 0; u < g.n; ++u) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        ofs << u << " " << v << " " << g.edge_w(j) << "\n";
                    }
                }
            }

            // Dump prolonged continuous coordinates if available and matching graph size
            const bool has_warm_start = (dp_coords_x.size() == g.n && dp_last_W > 0 && dp_last_H > 0);
            if (has_warm_start) {
                const f64 scale_x = static_cast<f64>(W) / static_cast<f64>(dp_last_W);
                const f64 scale_y = static_cast<f64>(H) / static_cast<f64>(dp_last_H);
                std::ofstream ofs(init_xy_file);
                for (vertex_t u = 0; u < g.n; ++u) {
                    ofs << (dp_coords_x[u] * scale_x) << " " << (dp_coords_y[u] * scale_y) << "\n";
                }
            }

            // Run dreamplace: 300 iterations
            const std::string init_arg = has_warm_start ? init_xy_file : "none";
            const std::string iter_arg = "300";
            const std::string cmd = "/home/henning/anaconda3/bin/python3 /home/henning/Projects/wse-spmv/tools/dreamplace_coarse_bridge.py "
                                  + in_file + " " + out_file + " "
                                  + std::to_string(W) + " " + std::to_string(H) + " " + std::to_string(k)
                                  + " " + init_arg + " " + iter_arg;
            int ret = std::system(cmd.c_str());
            std::remove(in_file.c_str());
            if (has_warm_start) std::remove(init_xy_file.c_str());

            if (ret != 0) {
                std::remove(out_file.c_str());
                return false;
            }

            std::vector<f64> cx(g.n), cy(g.n);
            {
                std::ifstream ifs(out_file);
                if (!ifs.is_open()) return false;
                for (vertex_t u = 0; u < g.n; ++u) {
                    if (!(ifs >> cx[u] >> cy[u])) {
                        std::remove(out_file.c_str());
                        return false;
                    }
                }
            }
            std::remove(out_file.c_str());

            // Recursive coordinate bisection onto intermediate grid
            std::vector<partition_t> part;
            SpectralTracker::Vec vcx, vcy;
            vcx.initialize(g.n);
            vcy.initialize(g.n);
            for (vertex_t u = 0; u < g.n; ++u) {
                vcx[u] = cx[u];
                vcy[u] = cy[u];
            }
            spectral.place_with(g, d_oracle.current_topology(), W, vcx, vcy, part);

            // Refine candidate partition with message refinement before cost evaluation
            if (ac.waver_message_refinement_config.enabled) {
                PartitionManager cand_pm;
                cand_pm.initialize(p_manager.n, k, g.g_weight);
                cand_pm.copy_from(p_manager);
                for (vertex_t u = 0; u < g.n; ++u) cand_pm.partition[u] = part[u];
                cand_pm.recalculate_weights(g);

                BoundaryVertexManager cand_bv;
                cand_bv.initialize(g.n, k);
                for (vertex_t u = 0; u < g.n; ++u) {
                    const partition_t u_id = cand_pm[u];
                    size_t n_diff = 0;
                    for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                        n_diff += (u_id != cand_pm[g.edges_v[i]]);
                    }
                    cand_bv.add_boundary_vertex_from_count(u, u_id, n_diff);
                }

                graph_t &mut_g = graphs.back();
                WaverMessageRefinement::refine(mut_g, cand_pm, cand_bv, d_oracle,
                                               ac.waver_message_refinement_config,
                                               ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);

                for (vertex_t u = 0; u < g.n; ++u) part[u] = cand_pm.partition[u];
            }

            const f64 current_cost = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const f64 dp_cost = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            const bool replace = dp_cost < current_cost;

            if (ac.verbose || ac.level_stats) {
                std::cout << "  [intermediate dreamplace k=" << k << (has_warm_start ? " warm" : " cold")
                          << "] local cost: " << current_cost << ", dreamplace cost: " << dp_cost
                          << " -> " << (replace ? "ACCEPTED" : "REJECTED") << std::endl;
            }

            if (replace) {
                for (vertex_t u = 0; u < g.n; ++u) p_manager.partition[u] = part[u];
                p_manager.recalculate_weights(g);
                dp_coords_x = std::move(cx);
                dp_coords_y = std::move(cy);
                dp_last_W = W;
                dp_last_H = H;
            }

            timings.spectral_ms += get_milli_seconds(p, get_time_point());
            return replace;
        }

        // Places the vertices of a coarse PE on its h x w child cells by a k-way partition of the subgraph they induce
        // (KaMinPar, minimum edge cut) into one block per child cell and a 1-1 mapping of the blocks to the cells that
        // minimizes the message cost: the messages between the blocks, and those to the outside neighbors, which are
        // fixed at term_row / term_col. All permutations are tried for up to 8 cells, otherwise swaps of two blocks from
        // several random starts. cell[i] = r * w + q for the child cell (r, q) of vertex i.
        void kway_local_placement(const graph_t &local, const size_t nv, const size_t h, const size_t w,
                                  const size_t row0, const size_t col0, const std::vector<vertex_t> &out_vertex,
                                  const std::vector<f64> &out_w, const std::vector<f64> &term_row,
                                  const std::vector<f64> &term_col, const u64 seed,
                                  std::vector<partition_t> &cell) const {
            HEIPROMAP_PROFILE_SCOPE("partition", "WaverSolver", "kway_local_placement");
            const size_t nc = h * w;
            std::vector<partition_t> block;
            {
                // kaffpa (KaHIP): strong or eco
                int n = static_cast<int>(nv), nparts = static_cast<int>(nc), edge_cut = 0;
                std::vector<int> vwgt(nv), xadj(nv + 1), adjwgt(local.neighborhoods[nv]), adjncy(local.neighborhoods[nv]), part(nv);
                for (size_t i = 0; i < nv; ++i) { vwgt[i] = static_cast<int>(local.v_weight(static_cast<vertex_t>(i))); }
                for (size_t i = 0; i <= nv; ++i) { xadj[i] = static_cast<int>(local.neighborhoods[i]); }
                for (size_t e = 0; e < adjncy.size(); ++e) {
                    adjncy[e] = static_cast<int>(local.edges_v[e]);
                    adjwgt[e] = static_cast<int>(local.edge_w(e));
                }
                double imbalance = std::max(ac.imbalance, 0.0);
                const int mode = ac.split_partitioner == "kaffpa-strong" ? STRONG : ECO;
                kaffpa(&n, vwgt.data(), xadj.data(), adjwgt.data(), adjncy.data(), &nparts, &imbalance, true,
                       static_cast<int>(seed), mode, &edge_cut, part.data());
                block.assign(part.begin(), part.end());
            }
            // weights between blocks, and from each block to each outside position
            std::vector<f64> between(nc * nc, 0.0);
            for (size_t i = 0; i < nv; ++i) {
                for (size_t j = local.neighborhoods[i]; j < local.neighborhoods[i + 1]; ++j) {
                    const size_t a = block[i], b = block[local.edges_v[j]];
                    if (a != b) { between[std::min(a, b) * nc + std::max(a, b)] += 0.5 * static_cast<f64>(local.edge_w(j)); }
                }
            }
            struct Terminal {
                size_t block;
                f64 row, col, weight;
            };
            std::vector<Terminal> terminals;
            {
                std::vector<std::tuple<size_t, f64, f64, f64> > raw;
                for (size_t e = 0; e < out_vertex.size(); ++e) {
                    raw.emplace_back(block[out_vertex[e]], term_row[e], term_col[e], out_w[e]);
                }
                std::sort(raw.begin(), raw.end());
                for (size_t e = 0; e < raw.size(); ++e) {
                    const auto &[b, r, c, wt] = raw[e];
                    if (!terminals.empty() && terminals.back().block == b && terminals.back().row == r && terminals.back().col == c) {
                        terminals.back().weight += wt;
                    } else {
                        terminals.push_back({b, r, c, wt});
                    }
                }
            }
            // the distance between two child cells, and the cost of a pair / terminal message
            const auto message = [&](const f64 d, const f64 weight) {
                return ac.alpha_end() + ac.alpha_link * d + (ac.beta_end() + ac.beta_link * d) * weight;
            };
            const auto cost = [&](const std::vector<size_t> &where) {
                f64 total = 0.0;
                for (size_t a = 0; a < nc; ++a) {
                    for (size_t b = a + 1; b < nc; ++b) {
                        const f64 wt = between[a * nc + b];
                        if (wt <= 0.0) { continue; }
                        const f64 d = std::abs(static_cast<f64>(where[a] / w) - static_cast<f64>(where[b] / w))
                                      + std::abs(static_cast<f64>(where[a] % w) - static_cast<f64>(where[b] % w));
                        total += message(d, wt);
                    }
                }
                for (const Terminal &t: terminals) {
                    const f64 d = std::abs(static_cast<f64>(row0 + where[t.block] / w) - t.row)
                                  + std::abs(static_cast<f64>(col0 + where[t.block] % w) - t.col);
                    total += message(d, t.weight);
                }
                return total;
            };

            std::vector<size_t> best(nc), cur(nc);
            for (size_t b = 0; b < nc; ++b) { best[b] = cur[b] = b; }
            f64 best_cost = cost(best);
            if (nc <= 8) {
                std::vector<size_t> perm(nc);
                for (size_t b = 0; b < nc; ++b) { perm[b] = b; }
                do {
                    const f64 c = cost(perm);
                    if (c < best_cost) {
                        best_cost = c;
                        best = perm;
                    }
                } while (std::next_permutation(perm.begin(), perm.end()));
            } else {
                std::mt19937_64 rng(seed * 7919 + 13);
                for (int start = 0; start < 20; ++start) {
                    if (start > 0) { std::shuffle(cur.begin(), cur.end(), rng); }
                    f64 c = cost(cur);
                    for (bool improved = true; improved;) {
                        improved = false;
                        for (size_t a = 0; a < nc; ++a) {
                            for (size_t b = a + 1; b < nc; ++b) {
                                std::swap(cur[a], cur[b]);
                                const f64 c2 = cost(cur);
                                if (c2 < c - 1e-9) {
                                    c = c2;
                                    improved = true;
                                } else {
                                    std::swap(cur[a], cur[b]);
                                }
                            }
                        }
                    }
                    if (c < best_cost) {
                        best_cost = c;
                        best = cur;
                    }
                }
            }
            cell.resize(nv);
            for (size_t i = 0; i < nv; ++i) { cell[i] = static_cast<partition_t>(best[block[i]]); }
        }

        // Spectral placement with fixed outside neighbors: the cell's vertices are placed where the quadratic wire length
        //   sum_inside w (x_i - x_j)^2 + sum_outside w (x_i - t)^2
        // is smallest, with the outside neighbors fixed at their positions t (a Dirichlet problem, the harmonic
        // coordinates), separately for the grid row and the grid column. Each is the solution of (L + D) x = b, where D
        // holds the weight of the edges leaving the cell, found by Jacobi-preconditioned CG. The coordinates are then
        // cut by recursive coordinate bisection with exact capacities, as in the plain spectral placement, so only
        // their order matters and the pull towards the terminals does not need to be scaled.
        void fixed_terminal_placement(const graph_t &local, const size_t nv, const std::vector<vertex_t> &out_vertex,
                                      const std::vector<f64> &out_w, const std::vector<f64> &term_row,
                                      const std::vector<f64> &term_col, const graph_t &sub_grid, const size_t w,
                                      std::vector<partition_t> &cell) const {
            std::vector<f64> diag(nv, 0.0), rhs_row(nv, 0.0), rhs_col(nv, 0.0), degree(nv, 0.0);
            f64 mean_row = 0.0, mean_col = 0.0, total_out = 0.0;
            for (size_t e = 0; e < out_vertex.size(); ++e) {
                diag[out_vertex[e]] += out_w[e];
                rhs_row[out_vertex[e]] += out_w[e] * term_row[e];
                rhs_col[out_vertex[e]] += out_w[e] * term_col[e];
                mean_row += out_w[e] * term_row[e];
                mean_col += out_w[e] * term_col[e];
                total_out += out_w[e];
            }
            mean_row /= total_out;
            mean_col /= total_out;
            f64 max_degree = 0.0;
            for (size_t i = 0; i < nv; ++i) {
                for (size_t j = local.neighborhoods[i]; j < local.neighborhoods[i + 1]; ++j) {
                    degree[i] += static_cast<f64>(local.edge_w(j));
                }
                max_degree = std::max(max_degree, degree[i] + diag[i]);
            }
            // a small pull to the mean terminal position keeps parts without outside edges determined
            const f64 ridge = 1e-6 * std::max(max_degree, 1.0);
            for (size_t i = 0; i < nv; ++i) {
                diag[i] += ridge;
                rhs_row[i] += ridge * mean_row;
                rhs_col[i] += ridge * mean_col;
            }

            const auto solve = [&](const std::vector<f64> &b, SpectralTracker::Vec &x_out) {
                std::vector<f64> x(nv, 0.0), r = b, z(nv), p, Ap(nv);
                for (size_t i = 0; i < nv; ++i) { z[i] = r[i] / (degree[i] + diag[i]); }
                p = z;
                f64 rz = 0.0, rr0 = 0.0;
                for (size_t i = 0; i < nv; ++i) { rz += r[i] * z[i]; rr0 += r[i] * r[i]; }
                for (int it = 0; it < 200 && rz > 0.0; ++it) {
                    f64 pAp = 0.0;
                    for (size_t i = 0; i < nv; ++i) {
                        f64 s = (degree[i] + diag[i]) * p[i];
                        for (size_t j = local.neighborhoods[i]; j < local.neighborhoods[i + 1]; ++j) {
                            s -= static_cast<f64>(local.edge_w(j)) * p[local.edges_v[j]];
                        }
                        Ap[i] = s;
                        pAp += p[i] * s;
                    }
                    if (!(pAp > 0.0)) { break; }
                    const f64 alpha = rz / pAp;
                    f64 rz_new = 0.0, rr = 0.0;
                    for (size_t i = 0; i < nv; ++i) {
                        x[i] += alpha * p[i];
                        r[i] -= alpha * Ap[i];
                        z[i] = r[i] / (degree[i] + diag[i]);
                        rz_new += r[i] * z[i];
                        rr += r[i] * r[i];
                    }
                    if (rr <= 1e-12 * rr0) { break; }
                    const f64 beta = rz_new / rz;
                    for (size_t i = 0; i < nv; ++i) { p[i] = z[i] + beta * p[i]; }
                    rz = rz_new;
                }
                x_out.initialize(nv);
                for (size_t i = 0; i < nv; ++i) { x_out[i] = x[i]; }
            };
            SpectralTracker::Vec row, col;
            solve(rhs_row, row);
            solve(rhs_col, col);
            SpectralTracker tracker;
            tracker.place_with(local, sub_grid, w, col, row, cell);
        }

        // Places the vertices verts (nv of them) onto the rectangle of fine cells with the top left cell
        // (row0_cell, col0_cell) and h rows and w columns, every cell about the same weight: a spectral placement of the
        // subgraph the vertices induce, the mirrored or transposed variant that puts the vertices with edges out of the
        // set closest to their outside neighbors, and (with --terminal-propagation) a pull towards those neighbors.
        // inside(v) tells whether a neighbor v belongs to the vertices; the position of an outside neighbor is its cell in
        // `assignment` if that is set, otherwise outside_centre(v), and outside_group(v) names the group it stands for.
        // The cell of every vertex is returned in result.
        template<typename InsideFn, typename CentreFn, typename GroupFn>
        void place_rectangle(const vertex_t *verts, const size_t nv, const size_t row0_cell, const size_t col0_cell,
                             const size_t h, const size_t w, const size_t fine_w, const InsideFn &inside,
                             const CentreFn &outside_centre, const GroupFn &outside_group,
                             const std::vector<partition_t> &assignment, std::vector<vertex_t> &local_id,
                             const u64 seed, std::vector<partition_t> &result,
                             const std::vector<partition_t> *old_part = nullptr,
                             const u8 *cell_color = nullptr, const int cur_color = 4) {
            const graph_t &g = graphs.back();
            SpectralSmoothing smoothing = ac.spectral_smoothing;
            smoothing.threads = 1;
            const size_t row0 = row0_cell, col0 = col0_cell;
            result.assign(nv, NO_ID);
            // The subgraph induced by the cell, and the edges that leave it.
            for (size_t i = 0; i < nv; ++i) { local_id[verts[i]] = static_cast<vertex_t>(i); }
            std::vector<weight_t> vw(nv), ew;
            std::vector<size_t> nb(nv + 1, 0);
            std::vector<vertex_t> ev;
            std::vector<vertex_t> out_vertex; // local vertex of every edge leaving the cell
            std::vector<f64> out_row, out_col, out_w;
            std::vector<vertex_t> out_neighbor; // the vertex outside the cell of every edge leaving it
            for (size_t i = 0; i < nv; ++i) {
                const vertex_t u = verts[i];
                vw[i] = g.v_weight(u);
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    if (inside(v)) {
                        ev.push_back(local_id[v]);
                        ew.push_back(g.edge_w(j));
                    } else {
                        out_vertex.push_back(static_cast<vertex_t>(i));
                        out_row.push_back(outside_centre(v).first);
                        out_col.push_back(outside_centre(v).second);
                        out_w.push_back(static_cast<f64>(g.edge_w(j)));
                        out_neighbor.push_back(v);
                    }
                }
                nb[i + 1] = ev.size();
            }
            graph_t local;
            local.initialize(static_cast<vertex_t>(nv), static_cast<vertex_t>(ev.size()), vw.data(), nb.data(), ew.data(), ev.data());

            // Where the outside neighbor of every edge leaving the cell is: its cell if that is split already, otherwise
            // the centre of its coarse cell.
            std::vector<f64> term_row(out_vertex.size()), term_col(out_vertex.size());
            for (size_t e = 0; e < out_vertex.size(); ++e) {
                const vertex_t v = out_neighbor[e];
                const bool ready = (!cell_color || !old_part || cell_color[(*old_part)[v]] < cur_color);
                if (ready && assignment[v] != NO_ID) {
                    term_row[e] = static_cast<f64>(assignment[v] / fine_w);
                    term_col[e] = static_cast<f64>(assignment[v] % fine_w);
                } else {
                    term_row[e] = out_row[e];
                    term_col[e] = out_col[e];
                }
            }

            graph_t sub_grid; // only its number of cells matters: every child cell has the same capacity
            sub_grid.n = static_cast<vertex_t>(h * w);
            std::vector<partition_t> cell;
            const bool kway = ac.split_kway && h * w > 1 && nv >= 2 * h * w;
            const bool fixed = !kway && ac.fixed_split && !out_vertex.empty();
            if (kway) {
                kway_local_placement(local, nv, h, w, row0, col0, out_vertex, out_w, term_row, term_col, seed, cell);
            } else if (fixed) {
                fixed_terminal_placement(local, nv, out_vertex, out_w, term_row, term_col, sub_grid, w, cell);
            } else if (nv <= 4 || h * w <= 1) {
                // Trivial cell: bypass expensive dense_solve/Cholesky factorization
                cell.resize(nv);
                const size_t num_cells = h * w;
                if (num_cells <= 1) {
                    std::fill(cell.begin(), cell.end(), 0);
                } else {
                    for (size_t i = 0; i < nv; ++i) {
                        cell[i] = static_cast<partition_t>(i % num_cells);
                    }
                }
            } else {
                SpectralTracker tracker;
                tracker.set_smoothing(smoothing);
                tracker.init(local, seed);
                tracker.place(local, sub_grid, w, cell);
            }

            // The best of the mirrored and transposed variants of the placement.
            const size_t variants = (fixed || kway) ? 1 : (h == w ? 8 : 4); // the terminals decide the orientation
            const auto position = [&](const partition_t p, const size_t variant) {
                size_t r = p / w, q = p % w;
                if (variant & 4) { std::swap(r, q); }
                if (variant & 1) { r = h - 1 - r; }
                if (variant & 2) { q = w - 1 - q; }
                return std::pair<size_t, size_t>(row0 + r, col0 + q);
            };
            size_t best_variant = 0;
            f64 best_cost = std::numeric_limits<f64>::max();
            for (size_t variant = 0; variant < variants; ++variant) {
                f64 cost = 0.0;
                for (size_t e = 0; e < out_vertex.size(); ++e) {
                    const auto pos = position(cell[out_vertex[e]], variant);
                    cost += out_w[e] * (std::abs(static_cast<f64>(pos.first) - out_row[e])
                                        + std::abs(static_cast<f64>(pos.second) - out_col[e]));
                }
                if (cost < best_cost) {
                    best_cost = cost;
                    best_variant = variant;
                }
            }
            // Terminal propagation: the vertices are pulled towards their neighbors, inside the cell and outside it,
            // starting from the spectral placement; the neighbors in cells that are split already count at their
            // cell, the others at the centre of their coarse cell. The result is spread over the child cells again
            // by rank, and it replaces the spectral placement if it has a lower cost.
            std::vector<partition_t> chosen(nv);
            for (size_t i = 0; i < nv; ++i) {
                const auto pos = position(cell[i], best_variant);
                chosen[i] = static_cast<partition_t>(pos.first * fine_w + pos.second);
            }
            if (ac.terminal_propagation) {
                // The message cost of a placement: every pair of cells that exchange values is one message (alpha_end
                // and the link cost of its distance), every cut edge adds its volume. A neighbor outside the cell
                // counts as its cell if that is split already, otherwise as its coarse cell.
                const auto placement_cost = [&](const std::vector<partition_t> &where) {
                    std::vector<std::pair<unsigned long long, f64> > pairs;
                    f64 total = 0.0;
                    const auto edge = [&](const unsigned long long id_a, const f64 ra, const f64 qa, const unsigned long long id_b, const f64 rb,
                                          const f64 qb, const f64 weight) {
                        if (id_a == id_b) { return; }
                        const f64 d = std::abs(ra - rb) + std::abs(qa - qb);
                        pairs.emplace_back(std::min(id_a, id_b) * 4294967296ULL + std::max(id_a, id_b), ac.alpha_end() + ac.alpha_link * d);
                        total += (ac.beta_end() + ac.beta_link * d) * weight;
                    };
                    for (size_t i = 0; i < nv; ++i) {
                        const f64 r = static_cast<f64>(where[i] / fine_w), q = static_cast<f64>(where[i] % fine_w);
                        for (size_t j = nb[i]; j < nb[i + 1]; ++j) {
                            const partition_t o = where[ev[j]];
                            edge(where[i], r, q, o, static_cast<f64>(o / fine_w), static_cast<f64>(o % fine_w), 0.5 * static_cast<f64>(ew[j]));
                        }
                    }
                    for (size_t e = 0; e < out_vertex.size(); ++e) {
                        const partition_t o = where[out_vertex[e]];
                        const vertex_t v = out_neighbor[e];
                        const unsigned long long other = assignment[v] != NO_ID ? assignment[v] : (1ULL << 31) + outside_group(v);
                        edge(o, static_cast<f64>(o / fine_w), static_cast<f64>(o % fine_w), other, term_row[e], term_col[e], out_w[e]);
                    }
                    std::sort(pairs.begin(), pairs.end());
                    for (size_t t = 0; t < pairs.size(); ++t) {
                        if (t == 0 || pairs[t].first != pairs[t - 1].first) { total += pairs[t].second; }
                    }
                    return total;
                };

                std::vector<f64> row(nv), col(nv), row0(nv), col0(nv), degree(nv, 0.0);
                for (size_t i = 0; i < nv; ++i) {
                    row0[i] = row[i] = static_cast<f64>(chosen[i] / fine_w);
                    col0[i] = col[i] = static_cast<f64>(chosen[i] % fine_w);
                    for (size_t j = nb[i]; j < nb[i + 1]; ++j) { degree[i] += static_cast<f64>(ew[j]); }
                }
                for (size_t e = 0; e < out_vertex.size(); ++e) { degree[out_vertex[e]] += out_w[e]; }
                std::vector<std::vector<size_t> > out_of(nv);
                for (size_t e = 0; e < out_vertex.size(); ++e) { out_of[out_vertex[e]].push_back(e); }
                for (int sweep = 0; sweep < 20; ++sweep) {
                    f64 max_diff = 0.0;
                    for (size_t i = 0; i < nv; ++i) {
                        // the anchor to the spectral position keeps the cell from collapsing onto its terminals
                        const f64 anchor = std::max(degree[i], 1.0);
                        f64 sr = anchor * row0[i], sc = anchor * col0[i], sw = anchor;
                        for (size_t j = nb[i]; j < nb[i + 1]; ++j) {
                            sr += static_cast<f64>(ew[j]) * row[ev[j]];
                            sc += static_cast<f64>(ew[j]) * col[ev[j]];
                            sw += static_cast<f64>(ew[j]);
                        }
                        for (const size_t e: out_of[i]) {
                            sr += out_w[e] * term_row[e];
                            sc += out_w[e] * term_col[e];
                            sw += out_w[e];
                        }
                        const f64 nr = sr / sw, nc = sc / sw;
                        const f64 diff = std::abs(nr - row[i]) + std::abs(nc - col[i]);
                        if (diff > max_diff) { max_diff = diff; }
                        row[i] = nr;
                        col[i] = nc;
                    }
                    if (max_diff < 1e-4) { break; }
                }
                // spread by rank: the child rows by the row coordinate, then the cells of a row by the column
                std::vector<size_t> by_row(nv);
                for (size_t i = 0; i < nv; ++i) { by_row[i] = i; }
                std::stable_sort(by_row.begin(), by_row.end(), [&](const size_t x, const size_t y) { return row[x] < row[y]; });
                std::vector<partition_t> moved(nv);
                for (size_t r = 0; r < h; ++r) {
                    const size_t lo = r * nv / h, hi = (r + 1) * nv / h;
                    std::vector<size_t> line(by_row.begin() + lo, by_row.begin() + hi);
                    std::stable_sort(line.begin(), line.end(), [&](const size_t x, const size_t y) { return col[x] < col[y]; });
                    for (size_t t = 0; t < line.size(); ++t) {
                        const size_t q = t * w / line.size();
                        moved[line[t]] = static_cast<partition_t>((row0_cell + r) * fine_w + col0_cell + q);
                    }
                }
                if (placement_cost(moved) < placement_cost(chosen)) { chosen = std::move(moved); }
            }
            for (size_t i = 0; i < nv; ++i) { result[i] = chosen[i]; }

        }

        // Reusable thread-local scratch for refine_split_cell (zero heap allocs per cell across 230k+ calls).
        struct SplitRefineScratch {
            static constexpr u64 kEmpty = ~u64{0};
            std::vector<u64> vol_keys;
            std::vector<f64> vol_vals;
            std::vector<u32> vol_used;
            u32 vol_mask = 0;

            std::vector<weight_t> load;
            std::vector<weight_t> child_lmin;
            std::vector<weight_t> child_lmax;
            std::vector<std::pair<u64, f64> > change;

            SplitRefineScratch() { init_table(256); }

            void init_table(const u32 cap) {
                vol_keys.assign(cap, kEmpty);
                vol_vals.assign(cap, 0.0);
                vol_used.clear();
                vol_mask = cap - 1;
            }

            void clear_vol() {
                for (const u32 idx : vol_used) {
                    vol_keys[idx] = kEmpty;
                    vol_vals[idx] = 0.0;
                }
                vol_used.clear();
            }

            void grow_table() {
                const u32 new_cap = static_cast<u32>(vol_keys.size()) * 2;
                std::vector<u64> nk(new_cap, kEmpty);
                std::vector<f64> nv(new_cap, 0.0);
                std::vector<u32> nu;
                nu.reserve(vol_used.size());
                const u32 nm = new_cap - 1;
                for (const u32 old_idx : vol_used) {
                    const u64 k = vol_keys[old_idx];
                    const f64 v = vol_vals[old_idx];
                    u32 h = static_cast<u32>((k * 0x9E3779B97F4A7C15ULL) >> 32) & nm;
                    while (nk[h] != kEmpty) { h = (h + 1) & nm; }
                    nk[h] = k;
                    nv[h] = v;
                    nu.push_back(h);
                }
                vol_keys.swap(nk);
                vol_vals.swap(nv);
                vol_used.swap(nu);
                vol_mask = nm;
            }

            inline void vol_add(const u64 k, const f64 delta) {
                if (vol_used.size() * 2 >= vol_keys.size()) { grow_table(); }
                u32 h = static_cast<u32>((k * 0x9E3779B97F4A7C15ULL) >> 32) & vol_mask;
                while (true) {
                    if (vol_keys[h] == k) {
                        vol_vals[h] += delta;
                        return;
                    }
                    if (vol_keys[h] == kEmpty) {
                        vol_keys[h] = k;
                        vol_vals[h] = delta;
                        vol_used.push_back(h);
                        return;
                    }
                    h = (h + 1) & vol_mask;
                }
            }

            inline f64 vol_get(const u64 k) const {
                u32 h = static_cast<u32>((k * 0x9E3779B97F4A7C15ULL) >> 32) & vol_mask;
                while (true) {
                    if (vol_keys[h] == k) { return vol_vals[h]; }
                    if (vol_keys[h] == kEmpty) { return 0.0; }
                    h = (h + 1) & vol_mask;
                }
            }
        };

        // Refines the placement of one coarse PE right after it was split, before the next one is: its vertices move
        // between its child cells (within their weight limits) while that lowers the message cost of the edges they
        // have. The neighbors outside the PE count at their cell if they are split already, otherwise at the centre
        // of their coarse PE, so a message to a PE that is not split yet is priced by its centre.
        void refine_split_cell(const partition_t c, const std::vector<partition_t> &children, const vertex_t *verts,
                               const size_t nv, const std::vector<partition_t> &old_partition,
                               const std::vector<f64> &centre_row, const std::vector<f64> &centre_col,
                               const size_t fine_w, const u64 inv_fine_w,
                               std::vector<partition_t> &assignment, SplitRefineScratch &sc,
                               const std::vector<partition_t> *snapshot = nullptr) const {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSolver", "refine_split_cell");
            const graph_t &g = graphs.back();
            constexpr u64 kCoarse = 1ULL << 31; // keys at or above this are coarse PEs that are not split yet
            // Vertices outside the cell are read from the snapshot if one is given: cells refined at the same time
            // write their own vertices, so their live assignment would depend on the thread schedule.
            const auto key_of = [&](const vertex_t v) -> u64 {
                const std::vector<partition_t> &src = (snapshot && old_partition[v] != c) ? *snapshot : assignment;
                return src[v] != NO_ID ? static_cast<u64>(src[v]) : kCoarse + old_partition[v];
            };
            const auto row_col_of = [&](const u64 key, f64 &r, f64 &col) {
                if (key >= kCoarse) {
                    const size_t idx = static_cast<size_t>(key - kCoarse);
                    r = centre_row[idx];
                    col = centre_col[idx];
                } else if (__builtin_expect(fine_w >= 2, 1)) {
                    const u64 ry = static_cast<u64>((static_cast<__uint128_t>(key) * inv_fine_w) >> 64);
                    r = static_cast<f64>(ry);
                    col = static_cast<f64>(key - ry * fine_w);
                } else {
                    r = static_cast<f64>(key);
                    col = 0.0;
                }
            };
            const auto pair_key = [](const u64 a, const u64 b) -> u64 {
                return a < b ? ((a << 32) | b) : ((b << 32) | a);
            };
            const f64 alpha_end_v = ac.alpha_end();
            const f64 beta_end_v = ac.beta_end();
            const f64 alpha_link_v = ac.alpha_link;
            const f64 beta_link_v = ac.beta_link;
            const auto pair_cost = [&](const u64 key, const f64 weight) -> f64 {
                if (weight <= 0.0) { return 0.0; }
                f64 ra, ca, rb, cb;
                row_col_of(key >> 32, ra, ca);
                row_col_of(key & 0xFFFFFFFFULL, rb, cb);
                const f64 d = std::abs(ra - rb) + std::abs(ca - cb);
                return alpha_end_v + alpha_link_v * d + (beta_end_v + beta_link_v * d) * weight;
            };

            const size_t nc = children.size();
            auto child_slot = [&](const partition_t p) -> size_t {
                for (size_t s = 0; s < nc; ++s) {
                    if (children[s] == p) { return s; }
                }
                return nc;
            };

            // the weight between every pair of cells that has an edge of the PE's vertices
            sc.clear_vol();
            sc.load.assign(nc, 0);
            sc.child_lmin.resize(nc);
            sc.child_lmax.resize(nc);
            for (size_t s = 0; s < nc; ++s) {
                sc.child_lmin[s] = p_manager.get_lmin(children[s]);
                sc.child_lmax[s] = p_manager.get_lmax(children[s]);
            }
            for (size_t i = 0; i < nv; ++i) {
                const vertex_t u = verts[i];
                const u64 ku = assignment[u];
                sc.load[child_slot(static_cast<partition_t>(ku))] += g.v_weight(u);
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    const u64 kv = key_of(v);
                    if (ku == kv) { continue; }
                    sc.vol_add(pair_key(ku, kv), static_cast<f64>(g.edge_w(j)) * (old_partition[v] == c ? 0.5 : 1.0));
                }
            }

            for (u64 pass = 0; pass < ac.split_refine_passes; ++pass) {
                size_t moved = 0;
                for (size_t i = 0; i < nv; ++i) {
                    const vertex_t u = verts[i];
                    const partition_t a = assignment[u];
                    const size_t sa = child_slot(a);
                    const weight_t uw = g.v_weight(u);
                    if (sc.load[sa] - uw < sc.child_lmin[sa]) { continue; }
                    bool boundary = false;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (key_of(g.edges_v[j]) != a) { boundary = true; break; }
                    }
                    if (!boundary) { continue; }

                    size_t best_s = nc;
                    f64 best_delta = -1e-9;
                    for (size_t st = 0; st < nc; ++st) {
                        const partition_t t = children[st];
                        if (st == sa || sc.load[st] + uw > sc.child_lmax[st]) { continue; }
                        // the change of the volume of every pair the edges of u are in
                        sc.change.clear();
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const vertex_t v = g.edges_v[j];
                            const u64 kv = key_of(v);
                            const f64 w = static_cast<f64>(g.edge_w(j));
                            if (kv != a) { sc.change.emplace_back(pair_key(a, kv), -w); }
                            if (kv != t) { sc.change.emplace_back(pair_key(t, kv), w); }
                        }
                        std::sort(sc.change.begin(), sc.change.end());
                        f64 delta = 0.0;
                        const size_t ch_sz = sc.change.size();
                        for (size_t x = 0; x < ch_sz;) {
                            const u64 pk = sc.change[x].first;
                            size_t y = x;
                            f64 d = 0.0;
                            while (y < ch_sz && sc.change[y].first == pk) { d += sc.change[y++].second; }
                            const f64 before = sc.vol_get(pk);
                            delta += pair_cost(pk, before + d) - pair_cost(pk, before);
                            x = y;
                        }
                        if (delta < best_delta) {
                            best_delta = delta;
                            best_s = st;
                        }
                    }
                    if (best_s == nc) { continue; }
                    const partition_t best = children[best_s];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const u64 kv = key_of(g.edges_v[j]);
                        const f64 w = static_cast<f64>(g.edge_w(j));
                        if (kv != a) { sc.vol_add(pair_key(a, kv), -w); }
                        if (kv != best) { sc.vol_add(pair_key(best, kv), w); }
                    }
                    sc.load[sa] -= uw;
                    sc.load[best_s] += uw;
                    assignment[u] = best;
                    ++moved;
                }
                if (moved == 0) { break; }
            }
        }

        // Splits every coarse cell into its child cells: the vertices of the cell, and only those, are placed onto the
        // child cells by a spectral placement of the subgraph they induce (Laplacian eigenvectors cut by recursive
        // coordinate bisection onto the sub-grid of the children). The sign and the axes of such a placement are
        // arbitrary, so the mirrored and, for a square sub-grid, transposed variants are tried and the one that puts the
        // vertices with edges out of the cell closest to the neighboring cells is kept. Returns the fine cell of every
        // vertex; the oracle has already been uncoarsened.
        std::vector<partition_t> local_spectral_split(const std::vector<partition_t> &old_partition,
                                                      const std::vector<std::vector<partition_t> > &coarse_to_fine) {
            HEIPROMAP_PROFILE_SCOPE("spectral", "WaverSolver", "local_spectral_split");
            const graph_t &g = graphs.back();
            const size_t fine_w = d_oracle.current_W();
            const partition_t coarse_k = static_cast<partition_t>(coarse_to_fine.size());

            // The vertices of each coarse cell, and the centre of each cell in fine grid coordinates.
            std::vector<size_t> first(coarse_k + 1, 0);
            for (vertex_t u = 0; u < g.n; ++u) { ++first[old_partition[u] + 1]; }
            for (partition_t c = 0; c < coarse_k; ++c) { first[c + 1] += first[c]; }
            std::vector<vertex_t> members(g.n);
            {
                std::vector<size_t> cursor(first.begin(), first.end() - 1);
                for (vertex_t u = 0; u < g.n; ++u) { members[cursor[old_partition[u]]++] = u; }
            }
            std::vector<f64> centre_row(coarse_k, 0.0), centre_col(coarse_k, 0.0);
            for (partition_t c = 0; c < coarse_k; ++c) {
                for (const partition_t f: coarse_to_fine[c]) {
                    centre_row[c] += static_cast<f64>(f / fine_w);
                    centre_col[c] += static_cast<f64>(f % fine_w);
                }
                centre_row[c] /= static_cast<f64>(coarse_to_fine[c].size());
                centre_col[c] /= static_cast<f64>(coarse_to_fine[c].size());
            }

            SpectralSmoothing smoothing = ac.spectral_smoothing;
            smoothing.threads = 1;
            std::vector<partition_t> assignment(g.n, NO_ID);

            const u64 inv_fine_w = (fine_w >= 2)
                                       ? static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(fine_w) - 1) /
                                                          static_cast<__uint128_t>(fine_w))
                                       : 0;
            // Disjoint cells write disjoint vertex subsets of shared_local_id -> 1 copy instead of n_threads copies
            // (saves ~1.0 GB on L1 / ~9.5 GB on L4).
            std::vector<vertex_t> shared_local_id(g.n);

            // 4-color checkerboard over coarse cells eliminates concurrent read/write data races on assignment[v]
            size_t coarse_w = 1;
            while (coarse_w < coarse_k && std::abs(centre_row[coarse_w] - centre_row[0]) < 1e-9) { ++coarse_w; }
            std::vector<u8> cell_color(coarse_k, 0);
            std::vector<partition_t> color_cells[4];
            struct CellRect {
                size_t row0 = 0, col0 = 0, h = 0, w = 0;
                bool rect_ok = false;
            };
            std::vector<CellRect> cell_rect(coarse_k);
            for (partition_t c = 0; c < coarse_k; ++c) {
                const size_t cr = static_cast<size_t>(c) / coarse_w;
                const size_t cc = static_cast<size_t>(c) % coarse_w;
                const u8 col = static_cast<u8>(((cr & 1) << 1) | (cc & 1));
                cell_color[c] = col;
                color_cells[col].push_back(c);
                const auto &children = coarse_to_fine[c];
                if (children.size() > 1) {
                    size_t r0 = children[0] / fine_w, r1 = r0, c0 = children[0] % fine_w, c1 = c0;
                    for (const partition_t f : children) {
                        r0 = std::min(r0, f / fine_w);
                        r1 = std::max(r1, f / fine_w);
                        c0 = std::min(c0, f % fine_w);
                        c1 = std::max(c1, f % fine_w);
                    }
                    const size_t hh = r1 - r0 + 1, ww = c1 - c0 + 1;
                    if (hh * ww == children.size()) {
                        cell_rect[c] = {r0, c0, hh, ww, true};
                    }
                }
            }

            const int n_threads = std::max(1, static_cast<int>(ac.threads));
            // Stage 2: the orientation chosen for every cell of the current color (0: keep), decided before any is applied.
            std::vector<u8> orient_of(coarse_k, 0);
            // Stage 3: the assignment at the start of the current color (see there).
            std::vector<partition_t> split_snapshot(ac.split_refine_passes > 0 ? g.n : 0);
            #pragma omp parallel num_threads(n_threads)
            {
                // Stage 1: Spectral placement of every coarse cell (4-color checkerboard, zero data race)
                for (int color = 0; color < 4; ++color) {
                    const auto &cells = color_cells[color];
                    const size_t n_cells = cells.size();
                    #pragma omp for schedule(dynamic, 32)
                    for (size_t ci = 0; ci < n_cells; ++ci) {
                        const partition_t c = cells[ci];
                        const std::vector<partition_t> &children = coarse_to_fine[c];
                        const size_t nv = first[c + 1] - first[c];
                        if (nv == 0) { continue; }
                        if (children.size() == 1) {
                            for (size_t i = first[c]; i < first[c + 1]; ++i) { assignment[members[i]] = children[0]; }
                            continue;
                        }
                        const CellRect &cr_info = cell_rect[c];
                        if (!cr_info.rect_ok || nv < 8) {
                            for (size_t i = 0; i < nv; ++i) {
                                assignment[members[first[c] + i]] = children[i * children.size() / nv];
                            }
                            continue;
                        }
                        std::vector<partition_t> placed;
                        place_rectangle(&members[first[c]], nv, cr_info.row0, cr_info.col0, cr_info.h, cr_info.w, fine_w,
                                        [&](const vertex_t v) { return old_partition[v] == c; },
                                        [&](const vertex_t v) { return std::pair<f64, f64>(centre_row[old_partition[v]], centre_col[old_partition[v]]); },
                                        [&](const vertex_t v) { return static_cast<unsigned long long>(old_partition[v]); },
                                        assignment, shared_local_id, ac.seed + c, placed,
                                        &old_partition, cell_color.data(), color);
                        for (size_t i = 0; i < nv; ++i) { assignment[members[first[c] + i]] = placed[i]; }
                    }
                }

                // Stage 2: Post-split coarse-cell orientation alignment (2 sweeps, 4-color checkerboard).
                // Fixes any coarse cell whose spectral orientation flipped relative to its fine-split neighbors.
                for (int sweep = 0; sweep < 2; ++sweep) {
                    for (int color = 0; color < 4; ++color) {
                        const auto &cells = color_cells[color];
                        const size_t n_cells = cells.size();
                        // Decide every cell of this color first, then apply: an edge can reach a cell of the same
                        // color (two cells away), whose assignment must not change while it is read.
                        #pragma omp for schedule(dynamic, 32)
                        for (size_t ci = 0; ci < n_cells; ++ci) {
                            const partition_t c = cells[ci];
                            orient_of[c] = 0;
                            const CellRect &cr_info = cell_rect[c];
                            const size_t nv = first[c + 1] - first[c];
                            if (!cr_info.rect_ok || nv < 8) { continue; }
                            const size_t r0 = cr_info.row0, c0 = cr_info.col0, hh = cr_info.h, ww = cr_info.w;
                            const bool square = (hh == ww);
                            const int n_orient = square ? 8 : 4;
                            f64 cost[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                            bool any_ext = false;
                            for (size_t i = first[c]; i < first[c + 1]; ++i) {
                                const vertex_t u = members[i];
                                const partition_t au = assignment[u];
                                const size_t lr = (au / fine_w) - r0;
                                const size_t lc = (au % fine_w) - c0;
                                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                    const vertex_t v = g.edges_v[j];
                                    if (old_partition[v] == c) { continue; }
                                    const partition_t av = assignment[v];
                                    const size_t vr = av / fine_w;
                                    const size_t vc = av % fine_w;
                                    const f64 ew = static_cast<f64>(g.edge_w(j));
                                    any_ext = true;
                                    auto add_d = [&](const int oi, const size_t ur, const size_t uc) {
                                        const size_t dr = ur > vr ? ur - vr : vr - ur;
                                        const size_t dc = uc > vc ? uc - vc : vc - uc;
                                        cost[oi] += ew * static_cast<f64>(dr + dc);
                                    };
                                    add_d(0, r0 + lr, c0 + lc);
                                    add_d(1, r0 + lr, c0 + (ww - 1 - lc));
                                    add_d(2, r0 + (hh - 1 - lr), c0 + lc);
                                    add_d(3, r0 + (hh - 1 - lr), c0 + (ww - 1 - lc));
                                    if (square) {
                                        add_d(4, r0 + lc, c0 + lr);
                                        add_d(5, r0 + lc, c0 + (ww - 1 - lr));
                                        add_d(6, r0 + (hh - 1 - lc), c0 + lr);
                                        add_d(7, r0 + (hh - 1 - lc), c0 + (ww - 1 - lr));
                                    }
                                }
                            }
                            if (!any_ext) { continue; }
                            int best_o = 0;
                            for (int oi = 1; oi < n_orient; ++oi) {
                                if (cost[oi] < cost[best_o] - 1e-6) { best_o = oi; }
                            }
                            orient_of[c] = static_cast<u8>(best_o);
                        }
                        // (implicit barrier: all decisions of this color are made)
                        #pragma omp for schedule(dynamic, 32)
                        for (size_t ci = 0; ci < n_cells; ++ci) {
                            const partition_t c = cells[ci];
                            const int best_o = orient_of[c];
                            if (best_o == 0) { continue; }
                            const CellRect &cr_info = cell_rect[c];
                            const size_t r0 = cr_info.row0, c0 = cr_info.col0, hh = cr_info.h, ww = cr_info.w;
                            for (size_t i = first[c]; i < first[c + 1]; ++i) {
                                const vertex_t u = members[i];
                                const partition_t au = assignment[u];
                                const size_t lr = (au / fine_w) - r0;
                                const size_t lc = (au % fine_w) - c0;
                                size_t nr = lr, nc = lc;
                                switch (best_o) {
                                    case 1: nc = ww - 1 - lc; break;
                                    case 2: nr = hh - 1 - lr; break;
                                    case 3: nr = hh - 1 - lr; nc = ww - 1 - lc; break;
                                    case 4: nr = lc; nc = lr; break;
                                    case 5: nr = lc; nc = ww - 1 - lr; break;
                                    case 6: nr = hh - 1 - lc; nc = lr; break;
                                    case 7: nr = hh - 1 - lc; nc = ww - 1 - lr; break;
                                    default: break;
                                }
                                assignment[u] = static_cast<partition_t>((r0 + nr) * fine_w + (c0 + nc));
                            }
                        }
                    }
                }

                // Stage 3: Boundary refinement of every coarse cell (4-color checkerboard, all neighbors already oriented!)
                if (ac.split_refine_passes > 0) {
                    SplitRefineScratch split_sc;
                    for (int color = 0; color < 4; ++color) {
                        const auto &cells = color_cells[color];
                        const size_t n_cells = cells.size();
                        // The assignment at the start of the color (the barrier of the previous loop has passed): the
                        // cells of one color read each other's vertices from it, not from the live assignment.
                        #pragma omp for schedule(static)
                        for (vertex_t v = 0; v < g.n; ++v) { split_snapshot[v] = assignment[v]; }
                        #pragma omp for schedule(dynamic, 32)
                        for (size_t ci = 0; ci < n_cells; ++ci) {
                            const partition_t c = cells[ci];
                            const std::vector<partition_t> &children = coarse_to_fine[c];
                            const size_t nv = first[c + 1] - first[c];
                            if (nv < 8 || !cell_rect[c].rect_ok) { continue; }
                            refine_split_cell(c, children, &members[first[c]], nv, old_partition, centre_row, centre_col,
                                              fine_w, inv_fine_w, assignment, split_sc, &split_snapshot);
                        }
                    }
                }
            }
            return assignment;
        }

        void uncoarsening() {
            auto p = get_time_point();

            const graph_t &finer = graphs[graphs.size() - 2];
            p_manager.uncontract(mappings.back());
            // the limits follow the heaviest vertex of the finer graph
            if (ac.coarse_slack) { set_cell_limits(graphs[0].g_weight, finer); }

            HEIPROMAP_PROFILE_SCOPE("uncontraction", "misc", "compute_from_scratch");
            bv_manager.reset(finer.n);
            for (vertex_t u = 0; u < finer.n; ++u) {
                const partition_t u_id = p_manager[u];
                size_t n_different = 0;

                for (size_t i = finer.neighborhoods[u]; i < finer.neighborhoods[u + 1]; ++i) {
                    n_different += (u_id != p_manager[finer.edges_v[i]]);
                }
                bv_manager.add_boundary_vertex_from_count(u, u_id, n_different);
            }

            // Prolong continuous coordinates if present
            if (dp_coords_x.size() == graphs.back().n) {
                std::vector<f64> fine_cx(finer.n), fine_cy(finer.n);
                for (vertex_t u = 0; u < finer.n; ++u) {
                    const vertex_t coarse_u = mappings.back().get(u);
                    fine_cx[u] = dp_coords_x[coarse_u];
                    fine_cy[u] = dp_coords_y[coarse_u];
                }
                dp_coords_x = std::move(fine_cx);
                dp_coords_y = std::move(fine_cy);
            } else {
                dp_coords_x.clear();
                dp_coords_y.clear();
            }

            graphs.pop_back();
            mappings.pop_back();

            structures_fresh = true;
            timings.uncontraction_ms += get_milli_seconds(p, get_time_point());
            HEAVYASSERT(state_is_consistent());
        }

        // ------------------------------------------------------------------------------------------------
        // rebalancing and refinement
        // ------------------------------------------------------------------------------------------------

        // Rebuilds the boundary vertices from the current partition.
        void recompute_datastructures() {
            bv_manager.compute_from_scratch(graphs.back(), p_manager, ac.threads);
            structures_fresh = true;
        }

        void rebalance(const u64 level) {
            auto p = get_time_point();
            RebalanceProbe probe;
            if (ac.rebalance_verbose) { probe.begin(graphs.back(), p_manager); }

            if (level == 0) {
                rebalancer.rebalance_last_layer<false, false>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
            } else {
                rebalancer.rebalance<false, false>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
            }

            timings.rebalance_ms += get_milli_seconds(p, get_time_point());
            if (ac.rebalance_verbose) {
                probe.end(graphs.back(), p_manager, d_oracle, ac.k, level, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
            }
            HEAVYASSERT(state_is_consistent());
        }

        // Makes the partition valid for the grid: rebalance, fill empty PEs, rebuild the derived state.
        // level is the number of graph levels still to uncoarsen.
        void legalize(const u64 level) {
            // The rebalancer reads the boundary (and keeps all structures up to date while it moves vertices), so they
            // have to match the partition first: they do not after a topology level or a refinement.
            if (!structures_fresh) { recompute_datastructures(); }
            if (ac.diffusion_rebalance) {
                diffusion_rebalance();
                print_step("flow");
            }
            rebalance(level);
            print_step("rebalance");
            const size_t moved = EmptyBlockDiffusion::diffuse(graphs.back(), p_manager, static_cast<size_t>(d_oracle.current_W()), ac.diffusion_equalize);
            print_step("diffuse");
            // The diffusion does not keep them up to date.
            const size_t filled = fill_underfull_cells();
            print_step("fill");
            if (moved > 0 || filled > 0) { recompute_datastructures(); }
        }

        // Writes the cell of every input vertex in the current state to <dump prefix>_<tag>.txt.
        void dump_partition(const std::string &tag) const {
            if (ac.dump_hierarchy.empty()) { return; }
            std::vector<vertex_t> cluster(mappings.empty() ? graphs.back().n : mappings.front().get_old_n());
            for (size_t i = 0; i < cluster.size(); ++i) { cluster[i] = static_cast<vertex_t>(i); }
            for (const Mapping &m: mappings) { for (vertex_t &c: cluster) { c = m.get(c); } }
            std::ofstream out(ac.dump_hierarchy + "_p_" + tag + ".txt");
            for (const vertex_t c: cluster) { out << p_manager[c] << "\n"; }
        }

        // Writes the graph, the partition and the parameters of the current level for a prototype outside the solver:
        // <prefix>_<call>.graph (METIS, vertex and edge weights), <prefix>_<call>.meta (the grid, the cost model, the weight
        // limits of the cells; the message cost of every dump is appended) and <prefix>_<call>_<tag>.part (the cell of every
        // vertex). The graph and the meta data are written with the first dump of a call.
        void dump_state(const std::string &tag) const {
            if (ac.dump_state.empty()) { return; }
            const graph_t &g = graphs.back();
            const std::string base = ac.dump_state + "_" + std::to_string(refinement_calls);
            const bool first = tag == "pre_group";
            if (first) {
                g.write_graph(base + ".graph");
                std::ofstream meta(base + ".meta");
                meta << std::setprecision(17) << "n " << g.n << "\nk " << ac.k << "\nW " << d_oracle.current_W()
                     << "\nalpha_end " << ac.alpha_end() << "\nbeta_end " << ac.beta_end() << "\nalpha_link " << ac.alpha_link
                     << "\nbeta_link " << ac.beta_link << "\nlmin";
                for (partition_t c = 0; c < ac.k; ++c) { meta << " " << p_manager.get_lmin(c); }
                meta << "\nlmax";
                for (partition_t c = 0; c < ac.k; ++c) { meta << " " << p_manager.get_lmax(c); }
                meta << std::endl;
            }
            std::ofstream part(base + "_" + tag + ".part");
            for (vertex_t u = 0; u < g.n; ++u) { part << p_manager[u] << "\n"; }
            std::ofstream meta(base + ".meta", std::ios::app);
            meta << std::setprecision(17) << "cost_" << tag << " "
                 << SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(),
                                                  ac.alpha_link, ac.beta_link) << std::endl;
        }

        // Writes, for every graph level, the cluster (vertex of that level) of every input vertex, one file per level.
        void dump_hierarchy() const {
            std::vector<vertex_t> cluster(mappings.empty() ? 0 : mappings.front().get_old_n());
            for (size_t i = 0; i < cluster.size(); ++i) { cluster[i] = static_cast<vertex_t>(i); }
            for (size_t level = 0; level < mappings.size(); ++level) {
                for (vertex_t &c: cluster) { c = mappings[level].get(c); }
                std::ofstream out(ac.dump_hierarchy + "_" + std::to_string(level + 1) + ".txt");
                for (const vertex_t c: cluster) { out << c << "\n"; }
            }
        }

        // Diffusion rebalancing: the cells outside their weight band get a flow towards the cells that have room, found as
        // the minimum-norm flow on the grid (a conjugate gradient solve of the grid Laplacian), and every unit of flow
        // across a grid edge is made by moving vertices of the sending cell into the receiving one, those with the best
        // gain first. Each vertex moves one hop, so no message gets long; the cells are handled from the highest
        // potential down, so a cell has received what it passes on. Does nothing if every cell is within its limits.
        void diffusion_rebalance() {
            HEIPROMAP_PROFILE_SCOPE("rebalance", "WaverSolver", "diffusion_rebalance");
            const graph_t &g = graphs.back();
            const size_t W = d_oracle.current_W();
            const partition_t k = ac.k;
            p_manager.recalculate_weights(g);
            bool over = false;
            for (partition_t x = 0; x < k && !over; ++x) { over = p_manager.bweights[x] > p_manager.get_lmax(x); }
            if (!over) { return; }

            // the right-hand side: the weight outside the band around the fair share
            std::vector<f64> b(k);
            f64 total_b = 0.0;
            const std::vector<partition_t> &counts = cell_fine_counts.back();
            f64 total_weight = 0.0, total_count = 0.0;
            for (partition_t x = 0; x < k; ++x) {
                total_weight += static_cast<f64>(p_manager.bweights[x]);
                total_count += static_cast<f64>(counts[x]);
            }
            for (partition_t x = 0; x < k; ++x) {
                const f64 fair = total_weight * static_cast<f64>(counts[x]) / total_count;
                const f64 w = static_cast<f64>(p_manager.bweights[x]);
                const f64 target = std::clamp(w, fair * (1.0 - 0.5 * ac.imbalance), fair * (1.0 + 0.5 * ac.imbalance));
                b[x] = w - target;
                total_b += b[x];
            }
            for (partition_t x = 0; x < k; ++x) { b[x] -= total_b / static_cast<f64>(k); }

            // conjugate gradient on L phi = b
            const auto multiply = [&](const std::vector<f64> &v, std::vector<f64> &out) {
                partition_t nbrs[4];
                for (partition_t x = 0; x < k; ++x) {
                    const size_t n = grid_neighbors(x, W, k, nbrs);
                    f64 sum = 0.0;
                    for (size_t i = 0; i < n; ++i) { sum += v[x] - v[nbrs[i]]; }
                    out[x] = sum;
                }
            };
            std::vector<f64> phi(k, 0.0), res = b, dir = b, mv(k);
            f64 rr = 0.0;
            for (const f64 v: res) { rr += v * v; }
            const f64 rr0 = rr;
            for (int it = 0; it < 4000 && rr > 1e-12 * rr0 && rr0 > 0.0; ++it) {
                multiply(dir, mv);
                f64 dm = 0.0;
                for (partition_t x = 0; x < k; ++x) { dm += dir[x] * mv[x]; }
                if (dm <= 0.0) { break; }
                const f64 step = rr / dm;
                f64 rr_new = 0.0;
                for (partition_t x = 0; x < k; ++x) {
                    phi[x] += step * dir[x];
                    res[x] -= step * mv[x];
                    rr_new += res[x] * res[x];
                }
                const f64 beta = rr_new / rr;
                for (partition_t x = 0; x < k; ++x) { dir[x] = res[x] + beta * dir[x]; }
                rr = rr_new;
            }

            std::vector<std::vector<vertex_t> > blocks(k);
            for (vertex_t u = 0; u < g.n; ++u) { blocks[p_manager[u]].push_back(u); }
            std::vector<partition_t> order(k);
            for (partition_t x = 0; x < k; ++x) { order[x] = x; }
            std::sort(order.begin(), order.end(), [&](const partition_t a, const partition_t c) { return phi[a] > phi[c]; });
            std::vector<std::pair<int64_t, vertex_t> > ranked;
            size_t moved = 0;
            for (const partition_t x: order) {
                partition_t nbrs[4];
                const size_t n = grid_neighbors(x, W, k, nbrs);
                for (size_t i = 0; i < n; ++i) {
                    const partition_t y = nbrs[i];
                    f64 flow = phi[x] - phi[y];
                    if (flow <= 0.5) { continue; }
                    // the vertices of x by their gain of moving to y
                    ranked.clear();
                    for (const vertex_t u: blocks[x]) {
                        if (p_manager[u] != x) { continue; }
                        int64_t gain = 0;
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t c = p_manager[g.edges_v[j]];
                            gain += (c == y) - (c == x);
                        }
                        ranked.emplace_back(-gain, u);
                    }
                    std::sort(ranked.begin(), ranked.end());
                    for (const auto &[neg_gain, u]: ranked) {
                        if (flow <= 0.5) { break; }
                        const weight_t w = g.v_weight(u);
                        if (static_cast<f64>(w) > 2.0 * flow) { continue; } // would overshoot more than it helps
                        if (p_manager.bweights[x] - w < p_manager.get_lmin(x)) { break; }
                        p_manager.move_serial(u, w, x, y);
                        blocks[y].push_back(u);
                        flow -= static_cast<f64>(w);
                        ++moved;
                    }
                }
            }
            if (ac.verbose) { std::cout << "[diffusion] moved " << moved << " vertices" << std::endl; }
            recompute_datastructures();
        }

        // Brings every cell up to its lower limit (one unit of weight per finest PE it stands for). Without it, a coarse
        // cell can end up with fewer vertices than child cells and the topology cannot be uncoarsened. The vertices come
        // from the nearest cell on the grid that has weight above its own lower limit and travel along the shortest
        // path, one vertex per step, so that every cell on the way stays within its limits. Returns the number of
        // vertex moves; only the partition and the block weights are updated.
        size_t fill_underfull_cells() {
            const partition_t k = ac.k;
            const graph_t &g = graphs.back();
            // The swap refinements relabel PEs without updating the block weights, so take them from the partition.
            p_manager.recalculate_weights(g);
            bool any = false;
            for (partition_t e = 0; e < k && !any; ++e) { any = p_manager.bweights[e] < p_manager.get_lmin(e); }
            if (!any) { return 0; }

            HEIPROMAP_PROFILE_SCOPE("rebalance", "WaverMultilevel", "fill_underfull_cells");
            std::vector<std::vector<vertex_t> > blk_v(k);
            for (vertex_t u = 0; u < g.n; ++u) { blk_v[p_manager.partition[u]].push_back(u); }

            // Moves one vertex of cell from to cell to that keeps from at or above its lower limit and to within its
            // upper limit. Returns false if there is none.
            const auto move_one = [&](const partition_t from, const partition_t to) {
                std::vector<vertex_t> &list = blk_v[from];
                for (size_t i = list.size(); i-- > 0;) {
                    const vertex_t u = list[i];
                    if (p_manager.partition[u] != from) {
                        list[i] = list.back();
                        list.pop_back();
                        continue;
                    }
                    const weight_t uw = g.v_weight(u);
                    if (p_manager.bweights[from] - uw < p_manager.get_lmin(from)) { continue; }
                    if (p_manager.bweights[to] + uw > p_manager.get_lmax(to)) { continue; }
                    list[i] = list.back();
                    list.pop_back();
                    p_manager.bweights[from] -= uw;
                    p_manager.bweights[to] += uw;
                    p_manager.partition[u] = to;
                    blk_v[to].push_back(u);
                    return true;
                }
                return false;
            };

            std::vector<partition_t> parent(k, NO_ID);
            std::vector<partition_t> visited_in(k, NO_ID); // the deficient cell whose search visited the cell last
            std::vector<partition_t> queue;
            size_t moved = 0;
            for (partition_t e = 0; e < k; ++e) {
                while (p_manager.bweights[e] < p_manager.get_lmin(e)) {
                    // Breadth-first over the grid to the nearest cell with weight above its lower limit.
                    queue.assign(1, e);
                    visited_in[e] = e;
                    partition_t donor = NO_ID;
                    for (size_t head = 0; head < queue.size() && donor == NO_ID; ++head) {
                        const partition_t c = queue[head];
                        partition_t nbrs[4];
                        const size_t n_nbrs = grid_neighbors(c, d_oracle.current_W(), k, nbrs);
                        for (size_t i = 0; i < n_nbrs; ++i) {
                            const partition_t v = nbrs[i];
                            if (visited_in[v] == e) { continue; }
                            visited_in[v] = e;
                            parent[v] = c;
                            if (p_manager.bweights[v] > p_manager.get_lmin(v)) { donor = v; break; }
                            queue.push_back(v);
                        }
                    }
                    if (donor == NO_ID) { break; }

                    // Shift one vertex along the path, starting at the donor so that each cell gives only after it
                    // has received.
                    bool shifted = true;
                    for (partition_t c = donor; c != e && shifted; c = parent[c]) {
                        shifted = move_one(c, parent[c]);
                        moved += shifted;
                    }
                    if (!shifted) { break; }
                }
            }
            return moved;
        }

        // Warm-started relaxation: every vertex starts at the centre of its cell, the positions are smoothed over the graph
        // (each vertex moves towards the weighted mean of its neighbors, held back by an anchor to its start), and the
        // vertices are then given to cells again, every vertex to the nearest cell around its position that still has room,
        // nearest pairs first. The new mapping is kept if its message cost is lower; repeats while that holds.
        void relax_refine() {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSolver", "relax_refine");
            const graph_t &g = graphs.back();
            const int64_t W = static_cast<int64_t>(d_oracle.current_W()), k = ac.k, H = k / W;
            struct Offer {
                float distance;
                vertex_t vertex;
                partition_t cell;
            };
            size_t kept = 0;
            for (u64 round = 0; round < ac.relax_rounds; ++round) {
                std::vector<float> r0(g.n), c0(g.n), r(g.n), c(g.n), wsum(g.n, 0.f);
                for (vertex_t u = 0; u < g.n; ++u) {
                    r0[u] = r[u] = static_cast<float>(p_manager[u] / W);
                    c0[u] = c[u] = static_cast<float>(p_manager[u] % W);
                }
                // only neighbors in the same or an adjacent cell pull: the map is folded, and the mean of far positions says nothing
                const auto near = [&](const vertex_t u, const vertex_t v) {
                    const int64_t dr = static_cast<int64_t>(p_manager[u] / W) - static_cast<int64_t>(p_manager[v] / W);
                    const int64_t dc = static_cast<int64_t>(p_manager[u] % W) - static_cast<int64_t>(p_manager[v] % W);
                    return dr >= -1 && dr <= 1 && dc >= -1 && dc <= 1;
                };
                for (vertex_t u = 0; u < g.n; ++u) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (near(u, g.edges_v[j])) { wsum[u] += static_cast<float>(g.edge_w(j)); }
                    }
                }
                std::vector<float> nr(g.n), nc(g.n);
                for (u64 sweep = 0; sweep < ac.relax_sweeps; ++sweep) {
                    for (vertex_t u = 0; u < g.n; ++u) {
                        const float anchor = static_cast<float>(ac.relax_anchor) * wsum[u];
                        float sr = anchor * r0[u], sc = anchor * c0[u];
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            if (!near(u, g.edges_v[j])) { continue; }
                            const float w = static_cast<float>(g.edge_w(j));
                            sr += w * r[g.edges_v[j]];
                            sc += w * c[g.edges_v[j]];
                        }
                        const float total = anchor + wsum[u];
                        nr[u] = total > 0.f ? sr / total : r0[u];
                        nc[u] = total > 0.f ? sc / total : c0[u];
                    }
                    r.swap(nr);
                    c.swap(nc);
                }
                // nearest pairs first
                std::vector<Offer> offers;
                offers.reserve(static_cast<size_t>(g.n) * 9);
                for (vertex_t u = 0; u < g.n; ++u) {
                    const int64_t cr = std::clamp<int64_t>(std::llround(r[u]), 0, H - 1), cc = std::clamp<int64_t>(std::llround(c[u]), 0, W - 1);
                    for (int64_t dr = -1; dr <= 1; ++dr) {
                        for (int64_t dc = -1; dc <= 1; ++dc) {
                            const int64_t qr = cr + dr, qc = cc + dc;
                            if (qr < 0 || qr >= H || qc < 0 || qc >= W) { continue; }
                            const float er = r[u] - static_cast<float>(qr), ec = c[u] - static_cast<float>(qc);
                            offers.push_back({er * er + ec * ec, u, static_cast<partition_t>(qr * W + qc)});
                        }
                    }
                }
                std::sort(offers.begin(), offers.end(), [](const Offer &a, const Offer &b) { return a.distance < b.distance; });
                std::vector<partition_t> part(g.n, NO_ID);
                std::vector<weight_t> load(k, 0);
                for (const Offer &o: offers) {
                    if (part[o.vertex] != NO_ID) { continue; }
                    const weight_t w = g.v_weight(o.vertex);
                    if (load[o.cell] + w > p_manager.get_lmax(o.cell)) { continue; }
                    part[o.vertex] = o.cell;
                    load[o.cell] += w;
                }
                for (vertex_t u = 0; u < g.n; ++u) {
                    if (part[u] != NO_ID) { continue; }
                    // the nearest cell with room, searched in growing squares around the position
                    const weight_t w = g.v_weight(u);
                    const int64_t cr = std::clamp<int64_t>(std::llround(r[u]), 0, H - 1), cc = std::clamp<int64_t>(std::llround(c[u]), 0, W - 1);
                    f64 best = 1e300;
                    partition_t cell = NO_ID;
                    for (int64_t radius = 2; radius <= std::max(H, W) && cell == NO_ID; ++radius) {
                        for (int64_t qr = std::max<int64_t>(0, cr - radius); qr <= std::min(H - 1, cr + radius); ++qr) {
                            for (int64_t qc = std::max<int64_t>(0, cc - radius); qc <= std::min(W - 1, cc + radius); ++qc) {
                                const partition_t x = static_cast<partition_t>(qr * W + qc);
                                if (load[x] + w > p_manager.get_lmax(x)) { continue; }
                                const f64 er = r[u] - static_cast<f64>(qr), ec = c[u] - static_cast<f64>(qc);
                                if (er * er + ec * ec < best) {
                                    best = er * er + ec * ec;
                                    cell = x;
                                }
                            }
                        }
                    }
                    if (cell == NO_ID) { cell = p_manager[u]; }
                    part[u] = cell;
                    load[cell] += w;
                }
                const f64 before = SpectralTracker::message_cost(g, p_manager.partition, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                const f64 after = SpectralTracker::message_cost(g, part, d_oracle, ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                if (ac.verbose) {
                    std::cout << "[relax] round " << round << ": cost " << before << " -> " << after << std::endl;
                }
                if (!(after < before)) { break; }
                for (vertex_t u = 0; u < g.n; ++u) { p_manager.partition[u] = part[u]; }
                p_manager.recalculate_weights(g);
                ++kept;
            }
            if (kept > 0) {
                fill_underfull_cells();
                recompute_datastructures();
            }
        }

        // Window re-embedding: every window of ac.window_size x ac.window_size cells is placed again from scratch (the
        // vertices of its cells are spread over its cells by place_rectangle, with the actual cells of the vertices
        // outside as terminals), and the new placement is kept if the message cost of the edges at the window drops and
        // every cell stays within its weight limits. The windows of a round do not overlap; later rounds shift them by
        // half a window.
        void window_refine() {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSolver", "window_refine");
            const graph_t &g = graphs.back();
            const size_t W = d_oracle.current_W(), k = ac.k, H = k / W;
            const size_t s = std::max<size_t>(2, ac.window_size);
            std::vector<partition_t> assignment(g.n);
            std::vector<vertex_t> local_id(g.n);
            const auto dist = [&](const partition_t a, const partition_t b) {
                const f64 dr = std::abs(static_cast<f64>(a / W) - static_cast<f64>(b / W));
                const f64 dc = std::abs(static_cast<f64>(a % W) - static_cast<f64>(b % W));
                return dr + dc;
            };
            size_t tried = 0, kept = 0;
            for (u64 round = 0; round < ac.window_rounds; ++round) {
                for (vertex_t u = 0; u < g.n; ++u) { assignment[u] = p_manager[u]; }
                std::vector<std::vector<vertex_t> > blocks(k);
                for (vertex_t u = 0; u < g.n; ++u) { blocks[assignment[u]].push_back(u); }
                const size_t shift = (round % 2 == 1) ? s / 2 : 0;
                size_t round_kept = 0;
                for (size_t r0 = 0; r0 < H + shift; r0 += s) {
                    for (size_t c0 = 0; c0 < W + shift; c0 += s) {
                        const size_t row0 = r0 < shift ? 0 : r0 - shift, col0 = c0 < shift ? 0 : c0 - shift;
                        const size_t row1 = std::min(H, r0 + s - shift), col1 = std::min(W, c0 + s - shift);
                        if (row1 <= row0 || col1 <= col0) { continue; }
                        const size_t h = row1 - row0, w = col1 - col0;
                        if (h * w < 2) { continue; }
                        std::vector<vertex_t> verts;
                        for (size_t r = row0; r < row1; ++r) {
                            for (size_t c = col0; c < col1; ++c) {
                                const auto &b = blocks[r * W + c];
                                verts.insert(verts.end(), b.begin(), b.end());
                            }
                        }
                        const size_t nv = verts.size();
                        if (nv < 8 * h * w / 2) { continue; }
                        const auto in_window = [&](const partition_t cell) {
                            const size_t r = cell / W, c = cell % W;
                            return r >= row0 && r < row1 && c >= col0 && c < col1;
                        };
                        std::vector<partition_t> placed;
                        place_rectangle(verts.data(), nv, row0, col0, h, w, W,
                                        [&](const vertex_t v) { return in_window(assignment[v]); },
                                        [&](const vertex_t v) { return std::pair<f64, f64>(static_cast<f64>(assignment[v] / W), static_cast<f64>(assignment[v] % W)); },
                                        [&](const vertex_t v) { return static_cast<unsigned long long>(assignment[v]); },
                                        assignment, local_id, ac.seed + round * 7919 + r0 * W + c0, placed);
                        ++tried;
                        // the cost of the edges at the window, before and after
                        const auto cost = [&](const bool after) {
                            std::vector<std::pair<unsigned long long, f64> > pairs;
                            f64 total = 0.0;
                            for (size_t i = 0; i < nv; ++i) {
                                const vertex_t u = verts[i];
                                const partition_t cu = after ? placed[i] : assignment[u];
                                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                    const vertex_t v = g.edges_v[j];
                                    const bool inside = in_window(assignment[v]);
                                    const partition_t cv = (after && inside) ? placed[local_id[v]] : assignment[v];
                                    if (cu == cv) { continue; }
                                    const f64 d = dist(cu, cv);
                                    total += (ac.beta_end() + ac.beta_link * d) * static_cast<f64>(g.edge_w(j)) * (inside ? 0.5 : 1.0);
                                    pairs.emplace_back(std::min<unsigned long long>(cu, cv) * 4294967296ULL + std::max<unsigned long long>(cu, cv),
                                                       ac.alpha_end() + ac.alpha_link * d);
                                }
                            }
                            std::sort(pairs.begin(), pairs.end());
                            for (size_t t = 0; t < pairs.size(); ++t) {
                                if (t == 0 || pairs[t].first != pairs[t - 1].first) { total += pairs[t].second; }
                            }
                            return total;
                        };
                        if (!(cost(true) < cost(false) - 1e-6)) { continue; }
                        // the weight limits
                        std::vector<weight_t> weight_after(k, 0);
                        std::vector<partition_t> cells;
                        for (size_t r = row0; r < row1; ++r) { for (size_t c = col0; c < col1; ++c) { cells.push_back(static_cast<partition_t>(r * W + c)); } }
                        for (size_t i = 0; i < nv; ++i) { weight_after[placed[i]] += g.v_weight(verts[i]); }
                        bool fits = true;
                        for (const partition_t x: cells) {
                            if (weight_after[x] > p_manager.get_lmax(x) || weight_after[x] < p_manager.get_lmin(x)) { fits = false; }
                        }
                        if (!fits) { continue; }
                        for (size_t i = 0; i < nv; ++i) {
                            const vertex_t u = verts[i];
                            if (placed[i] != p_manager[u]) { p_manager.move_serial(u, g.v_weight(u), p_manager[u], placed[i]); }
                        }
                        for (const partition_t x: cells) { blocks[x].clear(); }
                        for (size_t i = 0; i < nv; ++i) { blocks[placed[i]].push_back(verts[i]); assignment[verts[i]] = placed[i]; }
                        ++kept;
                        ++round_kept;
                    }
                }
                if (round_kept == 0) { break; }
            }
            if (ac.verbose) {
                std::cout << "[window] kept " << kept << " of " << tried << " windows" << std::endl;
            }
            recompute_datastructures();
        }

        // All refinements, in order. Each is switched on by its configuration. Simulated annealing swaps whole PEs.
        void refinement(const bool is_polish_pass = false) {
            auto p = get_time_point();
            ++refinement_calls;
            print_step("start");
            if (ac.relax_rounds > 0 && d_oracle.depth() == 0 && graphs.back().n >= ac.relax_min_n) {
                relax_refine();
                print_step("relax");
            }
            if (ac.window_rounds > 0 && d_oracle.depth() == 0 && graphs.back().n >= ac.window_min_n &&
                (ac.window_max_n == 0 || graphs.back().n <= ac.window_max_n)) {
                window_refine();
                print_step("window");
            }

            if (ac.waver_message_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverMessageRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle,
                                               ac.waver_message_refinement_config,
                                               ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                               &m_pool());
                timings.msg_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("msg");
            }

            if (ac.waver_scatter_refinement_config.enabled || ac.waver_chain_refinement_config.enabled
                || ac.waver_split_refinement_config.enabled) {
                dump_state("pre_group");
                auto sp_local = get_time_point();
                auto scatter_cfg = ac.waver_scatter_refinement_config;
                auto chain_cfg = ac.waver_chain_refinement_config;
                auto split_cfg = ac.waver_split_refinement_config;
                if (ac.intense_max_n > 0 && d_oracle.depth() == 0 && graphs.back().n <= ac.intense_max_n) {
                    scatter_cfg.max_rounds = ac.intense_rounds;
                    chain_cfg.max_depth = ac.intense_depth;
                    chain_cfg.max_rounds = ac.intense_rounds;
                    chain_cfg.partial = ac.intense_partial;
                    split_cfg.parts = ac.intense_split;
                    split_cfg.enabled = ac.intense_split >= 2;
                    split_cfg.max_depth = ac.intense_depth;
                    split_cfg.max_rounds = ac.intense_rounds;
                    split_cfg.partial = ac.intense_partial;
                }
                // After the message refinement: scatter, then chains and splits, then scatter again (they free room again).
                const bool scatter_active = scatter_cfg.enabled && (!scatter_cfg.finest_topology || d_oracle.depth() == 0);
                if (scatter_active && !scatter_cfg.post_chain_only) {
                    auto sp = get_time_point();
                    WaverScatterRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle, scatter_cfg,
                                                   ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                   &m_pool());
                    timings.scatter_refine_ms += get_milli_seconds(sp, get_time_point());
                    trace_hash("after scatter (pre-chain)");
                }
                if (chain_cfg.enabled && (!chain_cfg.finest_topology || d_oracle.depth() == 0)) {
                    auto sp = get_time_point();
                    WaverChainRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle, chain_cfg,
                                                 ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                 &m_pool());
                    timings.chain_refine_ms += get_milli_seconds(sp, get_time_point());
                    trace_hash("after chain");
                }
                if (split_cfg.enabled) {
                    auto sp = get_time_point();
                    WaverSplitRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle, split_cfg,
                                                 ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                 &m_pool());
                    timings.split_refine_ms += get_milli_seconds(sp, get_time_point());
                    trace_hash("after split");
                }
                if (scatter_active && (chain_cfg.enabled || split_cfg.enabled)) {
                    auto sp = get_time_point();
                    WaverScatterRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle, scatter_cfg,
                                                   ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                   &m_pool());
                    timings.scatter_refine_ms += get_milli_seconds(sp, get_time_point());
                    trace_hash("after scatter (post-chain)");
                }
                dump_state("post_group");
                print_step("group moves");
            }

            // Share a single WaverRegionLoad across Smooth -> Crowd -> Busy when weights match,
            // avoiding a redundant O(n + m) WaverRegionLoad::initialize() in Busy on every level.
            WaverRegionLoad shared_tracker;
            bool shared_tracker_valid = false;
            const auto &sc_w = ac.waver_smooth_refinement_config.costs;
            const auto &bc_w = ac.waver_busy_refinement_config.costs;
            const bool can_share_tracker =
                ac.waver_smooth_refinement_config.enabled &&
                ac.waver_busy_refinement_config.enabled &&
                ac.waver_busy_refinement_config.exact &&
                sc_w.message == bc_w.message &&
                sc_w.send_region == bc_w.send_region &&
                sc_w.receive_region == bc_w.receive_region &&
                sc_w.send_value == bc_w.send_value &&
                sc_w.receive_value == bc_w.receive_value &&
                sc_w.local_nnz == bc_w.local_nnz;

            if (ac.waver_smooth_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverSmoothRefinement::refine(graphs.back(), p_manager, d_oracle, ac.waver_smooth_refinement_config,
                                              &m_pool(), 0, can_share_tracker ? &shared_tracker : nullptr);
                if (can_share_tracker) { shared_tracker_valid = true; }
                recompute_datastructures(); // the smoothing moved vertices without telling the boundary structures
                timings.smooth_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("smooth");
            }

            if (ac.waver_cycle_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverCycleRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle,
                                             ac.waver_cycle_refinement_config,
                                             ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                shared_tracker_valid = false;
                timings.cycle_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("cycle");
            }

            if (ac.waver_crowd_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverCrowdRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle,
                                             ac.waver_crowd_refinement_config,
                                             ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                             &m_pool(), shared_tracker_valid ? &shared_tracker : nullptr);
                timings.crowd_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("crowd");
            }

            if (ac.waver_busy_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverBusyRefinementConfiguration busy_cfg = ac.waver_busy_refinement_config;
                WaverRegionLoad *busy_ext_tracker = shared_tracker_valid ? &shared_tracker : nullptr;
                if (graphs.size() == 1) {
                    if (busy_cfg.max_rounds >= 2) {
                        busy_cfg.max_rounds = is_polish_pass ? u64{2} : std::max(busy_cfg.max_rounds, u64{4});
                    }
                    // On the finest graph level, run all three stages on a single BusyEngine
                    // (reusing WaverRegionLoad and quotient graph without rebuilding them):
                    // (0) main busy pass,
                    // (1) top 1% busiest PEs (wide, parallel) to pull down the busy cluster,
                    // (2) top 0.1% busiest PEs (wide + chain-ejection, steeper p-norm) to crush peak max_engine.
                    WaverBusyRefinementConfiguration cluster_cfg = ac.waver_busy_refinement_config;
                    cluster_cfg.top_fraction = std::min(cluster_cfg.top_fraction, 0.01);
                    cluster_cfg.max_rounds = is_polish_pass ? u64{2} : std::max(cluster_cfg.max_rounds, u64{4});
                    cluster_cfg.wide = true;
                    cluster_cfg.chain = false;

                    WaverBusyRefinementConfiguration tail_cfg = ac.waver_busy_refinement_config;
                    tail_cfg.top_fraction = std::min(tail_cfg.top_fraction, 0.001);
                    tail_cfg.max_rounds = is_polish_pass ? u64{4} : std::max(tail_cfg.max_rounds, u64{8});
                    tail_cfg.max_tries = std::max(tail_cfg.max_tries, u64{32});
                    tail_cfg.power = std::max(tail_cfg.power, 12.0);
                    tail_cfg.wide = true;
                    tail_cfg.chain = true;

                    WaverBusyRefinement::refine_multi(graphs.back(), p_manager, bv_manager, d_oracle,
                                                      {busy_cfg, cluster_cfg, tail_cfg},
                                                      ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                      &m_pool(), 0, busy_ext_tracker);
                } else {
                    WaverBusyRefinement::refine(graphs.back(), p_manager, bv_manager, d_oracle,
                                                busy_cfg,
                                                ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link,
                                                &m_pool(), 0, busy_ext_tracker);
                }
                timings.busy_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("busy");
            }

            if (ac.waver_swap_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverSwapRefinementConfiguration swaps = ac.waver_swap_refinement_config;
                // On coarse topology levels (k <= 1000), use full-grid / larger-radius swaps (< 10 ms total)
                // to unfold any coarse-level spectral twist before splitting to finer levels.
                if (ac.k <= 100) {
                    const u64 W = d_oracle.current_W();
                    const u64 H = (W > 0) ? (ac.k / W) : ac.k;
                    swaps.radius = std::max(swaps.radius, W + H);
                    swaps.max_rounds = std::max(swaps.max_rounds, u64{10});
                } else if (ac.k <= 1000) {
                    swaps.radius = std::max(swaps.radius, u64{8});
                    swaps.max_rounds = std::max(swaps.max_rounds, u64{5});
                }
                // all PEs, then all sender groups, then all vertices; the swap of PEs leaves the boundary stale
                if (swaps.max_pe_swaps > 0) {
                    WaverSwapRefinement::swap_refine(graphs.back(), p_manager, d_oracle, swaps, ac.alpha_end(), ac.beta_end(),
                                                     ac.alpha_link, ac.beta_link, &m_pool());
                    if (ac.k <= 20000 && d_oracle.current_W() > 1) {
                        auto sp_cm = get_time_point();
                        coarse_maxlink_swap_refine();
                        timings.coarse_maxlink_ms += get_milli_seconds(sp_cm, get_time_point());
                    }
                    if (swaps.max_group_swaps > 0 || swaps.max_vertex_swaps > 0) { recompute_datastructures(); }
                }
                if (swaps.max_group_swaps > 0) {
                    WaverGroupSwapRefinement::refine_groups(graphs.back(), p_manager, bv_manager, d_oracle, swaps,
                                                            ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                }
                if (swaps.max_vertex_swaps > 0) {
                    WaverGroupSwapRefinement::refine_vertices(graphs.back(), p_manager, bv_manager, d_oracle, swaps,
                                                              ac.alpha_end(), ac.beta_end(), ac.alpha_link, ac.beta_link);
                }
                timings.swap_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("swap");
            }

            if (ac.waver_shift_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverShiftRefinement::refine(graphs.back(), p_manager, d_oracle, ac.waver_shift_refinement_config,
                                             ac.alpha_link, ac.beta_link);
                timings.shift_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("shift");
            }

            if (graphs.size() == 1 && d_oracle.current_W() > 1) {
                if (ac.outlier_elimination) {
                    auto sp_oe = get_time_point();
                    eliminate_long_messages();
                    timings.outlier_elim_ms += get_milli_seconds(sp_oe, get_time_point());
                    trace_hash("after outlier elimination");
                }
                if (ac.busy_long_swap) {
                    auto sp_bls = get_time_point();
                    targeted_busy_long_swap();
                    timings.busy_long_swap_ms += get_milli_seconds(sp_bls, get_time_point());
                    trace_hash("after busy long swap");
                }
            }

            if (ac.waver_long_message_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverLongMessageRefinement::refine(graphs.back(), p_manager, d_oracle,
                                                   ac.waver_long_message_refinement_config,
                                                   ac.alpha_end(), ac.beta_end(),
                                                   ac.alpha_link, ac.beta_link);
                timings.long_msg_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("long_msg");
            }

            if (ac.waver_sa_refinement_config.enabled) {
                auto sp_local = get_time_point();
                WaverSARefinement::refine(graphs.back(), p_manager, d_oracle,
                                          ac.waver_sa_refinement_config, ac.seed,
                                          ac.alpha_end(), ac.beta_end(),
                                          ac.alpha_link, ac.beta_link);
                timings.sa_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("sa");
            }

            if (ac.waver_link_refinement_config.enabled && (!ac.waver_link_refinement_config.finest_topology || d_oracle.depth() == 0)) {
                auto sp_local = get_time_point();
                WaverLinkRefinement::refine(graphs.back(), p_manager, d_oracle,
                                            ac.waver_link_refinement_config,
                                            ac.alpha_link, ac.beta_link,
                                            &m_pool(),
                                            ac.alpha_end(), ac.beta_end());
                timings.link_refine_ms += get_milli_seconds(sp_local, get_time_point());
                print_step("link");
            }

            structures_fresh = false; // the swap refinements relabel PEs in p_manager only
            timings.refinement_ms += get_milli_seconds(p, get_time_point());
            // The boundary is stale here by design, so only the partition and its weights can be checked.
            HEAVYASSERT(assert_bweights(graphs.back(), p_manager, ac.k));
        }

        // ------------------------------------------------------------------------------------------------
        // smash and repair
        // ------------------------------------------------------------------------------------------------

        // The exact engine load of every PE (see WaverRegionLoad) and its largest value, for the partition in p_manager.
        std::vector<f64> exact_loads() {
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            WaverRegionLoad tracker;
            tracker.initialize(g, p_manager, k, ac.engine_costs, &m_pool(), max_n);
            std::vector<std::vector<vertex_t> > blocks(k);
            for (vertex_t u = 0; u < g.n; ++u) { blocks[p_manager[u]].push_back(u); }
            std::vector<partition_t> seen(k, NO_ID);
            std::vector<f64> loads(k, 0.0);
            for (partition_t x = 0; x < k; ++x) {
                size_t degree = 0;
                for (const vertex_t u: blocks[x]) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t y = p_manager[g.edges_v[j]];
                        if (y != x && seen[y] != x) {
                            seen[y] = x;
                            ++degree;
                        }
                    }
                }
                loads[x] = tracker.load(x, degree);
            }
            return loads;
        }

        // Smash and repair, on the finished mapping: the busiest PEs are fragmented for good. Around each of them a
        // window of PEs (--smash-radius on every side) is emptied and all the vertices in it are placed again from scratch
        // onto the window, spectrally with the pull of their neighbors outside it, so that its content is spread over the
        // window in a new way. The windows of all the busiest PEs are smashed together; then the mapping is repaired like
        // after any uncoarsening step (rebalance, all refinements). The result is kept if the busiest PE has less load
        // (and the sum of the 8th powers of the loads does not rise), otherwise the old mapping is restored. Repeats for
        // --smash-rounds, each round taking the busiest PEs that no earlier round has smashed.
        void smash() {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "smash");
            auto p = get_time_point();
            const graph_t &g = graphs.back();
            const partition_t k = ac.k;
            const size_t W = d_oracle.current_W();
            const size_t H = (static_cast<size_t>(k) + W - 1) / W;
            const long radius = static_cast<long>(ac.smash_radius);

            const auto score = [&](const std::vector<f64> &loads) {
                f64 peak = 0.0, power = 0.0;
                for (const f64 l: loads) {
                    peak = std::max(peak, l);
                    power += std::pow(l / 1000.0, 8.0);
                }
                return std::pair<f64, f64>(peak, power);
            };

            std::vector<char> tried(k, 0);
            std::vector<vertex_t> local_id(g.n);
            for (u64 round = 0; round < ac.smash_rounds; ++round) {
                const std::vector<partition_t> saved = snapshot();
                load_partition(saved);
                const std::vector<f64> before = exact_loads();
                const auto [peak_before, power_before] = score(before);

                // the busiest PEs that were not smashed yet, with disjoint windows
                std::vector<partition_t> order(k);
                for (partition_t x = 0; x < k; ++x) { order[x] = x; }
                std::stable_sort(order.begin(), order.end(), [&](const partition_t a, const partition_t b) { return before[a] > before[b]; });
                std::vector<char> used(k, 0);
                struct Window {
                    size_t row0, col0, h, w;
                };
                std::vector<Window> windows;
                for (const partition_t x: order) {
                    if (windows.size() >= ac.smash_count) { break; }
                    if (tried[x]) { continue; }
                    const long row = static_cast<long>(x / W), col = static_cast<long>(x % W);
                    const long r0 = std::max(0L, row - radius), r1 = std::min(static_cast<long>(H) - 1, row + radius);
                    const long c0 = std::max(0L, col - radius), c1 = std::min(static_cast<long>(W) - 1, col + radius);
                    bool free_window = true;
                    for (long r = r0; r <= r1 && free_window; ++r) {
                        for (long c = c0; c <= c1; ++c) {
                            const long cell = r * static_cast<long>(W) + c;
                            if (cell >= static_cast<long>(k) || used[cell]) {
                                free_window = false;
                                break;
                            }
                        }
                    }
                    tried[x] = 1;
                    if (!free_window) { continue; }
                    for (long r = r0; r <= r1; ++r) {
                        for (long c = c0; c <= c1; ++c) { used[r * static_cast<long>(W) + c] = 1; }
                    }
                    windows.push_back({static_cast<size_t>(r0), static_cast<size_t>(c0), static_cast<size_t>(r1 - r0 + 1), static_cast<size_t>(c1 - c0 + 1)});
                }
                if (windows.empty()) { break; }

                std::vector<std::vector<vertex_t> > members(windows.size());
                std::vector<int> window_of(k, -1);
                for (size_t i = 0; i < windows.size(); ++i) {
                    for (size_t r = 0; r < windows[i].h; ++r) {
                        for (size_t c = 0; c < windows[i].w; ++c) { window_of[(windows[i].row0 + r) * W + windows[i].col0 + c] = static_cast<int>(i); }
                    }
                }
                for (vertex_t u = 0; u < g.n; ++u) {
                    const int wi = window_of[saved[u]];
                    if (wi >= 0) { members[wi].push_back(u); }
                }

                std::vector<partition_t> current = saved;
                const std::vector<partition_t> outside = saved; // the cells of the neighbors outside a window
                for (size_t i = 0; i < windows.size(); ++i) {
                    if (members[i].size() < 8) { continue; }
                    std::vector<partition_t> placed;
                    const int wi = static_cast<int>(i);
                    place_rectangle(members[i].data(), members[i].size(), windows[i].row0, windows[i].col0, windows[i].h,
                                    windows[i].w, W,
                                    [&](const vertex_t v) { return window_of[saved[v]] == wi; },
                                    [&](const vertex_t v) { return std::pair<f64, f64>(static_cast<f64>(saved[v] / W), static_cast<f64>(saved[v] % W)); },
                                    [&](const vertex_t v) { return static_cast<unsigned long long>(saved[v]); },
                                    outside, local_id, ac.seed + 7919 * (round + 1) + i, placed);
                    for (size_t j = 0; j < members[i].size(); ++j) { current[members[i][j]] = placed[j]; }
                }

                load_partition(current);
                // a window that does not respect the weight limits is not smashed after all
                for (size_t i = 0; i < windows.size(); ++i) {
                    bool ok = true;
                    for (size_t r = 0; r < windows[i].h && ok; ++r) {
                        for (size_t c = 0; c < windows[i].w; ++c) {
                            const partition_t cell = static_cast<partition_t>((windows[i].row0 + r) * W + windows[i].col0 + c);
                            if (p_manager.bweights[cell] > p_manager.get_lmax(cell) || p_manager.bweights[cell] < p_manager.get_lmin(cell)) {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if (!ok) {
                        for (const vertex_t u: members[i]) { current[u] = saved[u]; }
                    }
                }
                load_partition(current);
                const std::vector<f64> smashed = exact_loads();
                recompute_datastructures();
                settle_level(); // the repair
                const std::vector<f64> repaired = exact_loads();
                const auto [peak_after, power_after] = score(repaired);
                const bool better = peak_after < peak_before || (peak_after == peak_before && power_after < power_before);
                if (ac.verbose) {
                    std::cout << "[smash] round " << round << ": " << windows.size() << " windows, busiest PE " << peak_before
                              << " -> (smashed) " << score(smashed).first << " -> (repaired) " << peak_after
                              << (better ? ", kept" : ", restored") << std::endl;
                }
                if (!better) { load_partition(saved); }
            }
            timings.smash_ms += get_milli_seconds(p, get_time_point());
        }

        // ------------------------------------------------------------------------------------------------
        // V-cycle
        // ------------------------------------------------------------------------------------------------

        // V-cycle on the finished mapping: the graph is coarsened again, but only vertices placed on the same PE are
        // merged, so the mapping carries over to every level unchanged. There is no initial partitioning; the
        // coarsest level starts from the current mapping, which is refined there, and every finer level is legalized
        // and refined like in the main uncoarsening. The topology stays at its finest level throughout. The old mapping
        // is restored if the cycle does not lower the message cost.
        void vcycle() {
            HEIPROMAP_PROFILE_SCOPE("misc", "WaverSolver", "vcycle");
            auto p = get_time_point();
            const std::vector<partition_t> saved = snapshot();
            const f64 cost_before = current_message_cost();

            // the coarsening respects the partition: only vertices of one PE are matched
            recompute_datastructures();
            // solve() resets the matcher after the main coarsening to free its memory: set it up again for this one
            if (ac.coarsening_algorithm_id == COARSENING_ALG_GLOBAL_PATHS) {
                gpa_matcher.initialize(graphs.back().n, graphs.back().m, ac.k, ac.threads, random_engine,
                                       ac.global_path_algorithm_config);
            }
            for (u64 level = 0; graphs.back().n > d_oracle.current_k() * ac.vcycle_c; ++level) {
                coarsening(level);
                contraction();
                if (graphs.back().n == graphs[graphs.size() - 2].n) {
                    graphs.pop_back();
                    mappings.pop_back();
                    break;
                }
            }
            gpa_matcher = GlobalPathAlgorithmMatcher();
            m_pool().trim(0);

            finish_initial_partition();
            while (!mappings.empty()) {
                uncoarsening();
                settle_level();
                m_pool().trim();
            }

            const f64 cost_after = current_message_cost();
            if (ac.verbose) {
                std::cout << "[vcycle] message cost " << cost_before << " -> " << cost_after << std::endl;
            }
            if (cost_after >= cost_before) { load_partition(saved); }
            timings.vcycle_ms += get_milli_seconds(p, get_time_point());
        }

        void load_partition(const std::vector<partition_t> &part) {
            structures_fresh = false;
            for (vertex_t u = 0; u < graphs.back().n; ++u) { p_manager.partition[u] = part[u]; }
            p_manager.recalculate_weights(graphs.back());
        }

        f64 current_message_cost() {
            return SpectralTracker::message_cost(graphs.back(), p_manager.partition, d_oracle, ac.alpha_end(),
                                                 ac.beta_end(), ac.alpha_link, ac.beta_link);
        }

        // ------------------------------------------------------------------------------------------------
        // partition helpers
        // ------------------------------------------------------------------------------------------------

        std::vector<partition_t> snapshot() const {
            std::vector<partition_t> part(graphs.back().n);
            for (vertex_t u = 0; u < part.size(); ++u) { part[u] = p_manager[u]; }
            return part;
        }

        // The boundary matches the partition.
        // p_manager.size() is not kept up to date by the swap refinements, so the vertices per PE are not checked.
        bool state_is_consistent() const {
            return assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, ac.k, 1, false);
        }
    };
}

#endif //HEIPROMAP_WAVERMULTILEVEL_SOLVER_H
