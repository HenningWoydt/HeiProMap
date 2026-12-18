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

#ifndef HEIPROMAP_SOLVER_H
#define HEIPROMAP_SOLVER_H

#include <omp.h>
#include <cmath>

#include "../datastructures/boundary_vertex_manger.h"
#include "../datastructures/partition_manager.h"
#include "../datastructures/subgraph_extractor.h"
#include "../init_partitioning/neg_cycle_refinement.h"
#include "../datastructures/quotient_graph.h"
#include "../datastructures/large_quotient_graph.h"
#include "../datastructures/block_conn.h"
#include "../definitions.h"
#include "../utility/aligned_array.h"
#include "../utility/macros.h"
#include "../utility/random_engine.h"
#include "../utility/utils.h"
#include "../coarsening/global_path_algorithm.h"
#include "../coarsening/size_constrained_lp.h"
#include "../coarsening/heavy_edge_matching.h"
#include "../coarsening/suitor_matching.h"
#include "../coarsening/first_fit_matching.h"
#include "../coarsening/gpu_heipa_matching.h"
#include "../coarsening/local_max_matching.h"
#include "../refinement/jet_refinement.h"
#include "../rebalance/rebalancer.h"
#include "../init_partitioning/global_multisection.h"
#include "../refinement/flow_based_refinement.h"
#include "../refinement/simple_label_propagation_refinement.h"
#include "../refinement/simple_quotient_graph_refinement.h"
#include "../refinement/simple_flow_based_refinement.h"
#include "../configuration/HeiProMap_configuration.h"
#include "../utility/assert_state.h"
#include "../utility/qap.h"
#include "../distance_oracles/matrix_distance_oracle.h"
#include "../distance_oracles/binary_distance_oracle.h"
#include "../init_partitioning/kaffpa_partitioner.h"
#include "../init_partitioning/recursive_bisection.h"
#include "../utility/translation_table.h"
#include "HeiPa_solver.h"

namespace HeiProMap {
    template<typename DistanceOracleT = DistanceOracle, bool LARGE_K = false, typename QuotientGraphT = QuotientGraph>
    class HeiProMapSolver {
        AlgorithmConfiguration ac;
        RandomEngine random_engine;
        MemoryPool m_pool;
        f64 init_time = 0.0;

        // statistics
        weight_t initial_qap = 0;
        weight_t initial_max_block_weight = 0;
        size_t initial_n_empty_partitions = 0;
        size_t initial_n_overloaded_partitions = 0;
        weight_t initial_sum_too_much = 0;

        std::vector<graph_t> graphs;

        PartitionManager p_manager;
        BoundaryVertexManager bv_manager;
        QuotientGraphT q_graph;
        BlockConn block_conn;
        DistanceOracleT d_oracle;

        // matching
        std::vector<Mapping> mappings;
        GlobalPathAlgorithmMatcher gpa_matcher;
        SizeConstrainedLP size_constrained_lp;
        HeavyEdgeMatching heavy_edge_matching;
        SuitorMatching suitor_matching;
        FirstFitMatching first_fit_matching;
        GpuHeiPaMatching gpu_heipa_matching;
        LocalMaxMatching local_max_matching;

        Rebalancer rebalancer;

        // refinement
        LabelPropagationRefinement<LARGE_K> lp_refine;
        QuotientGraphRefinement<LARGE_K> qg_refine;
        FlowBasedRefinement<LARGE_K> flow_based_refinement;

        // simple refinement (no quotient graph / block connectivity), see ac.simple_refinement
        SimpleLabelPropagationRefinement<LARGE_K> simple_lp_refine;
        JetRefinement jet_refine;
        SimpleQuotientGraphRefinement<LARGE_K> simple_qg_refine;
        SimpleFlowBasedRefinement<LARGE_K> simple_flow_refine;
        SimpleLabelPropagationConfiguration simple_lp_config = SimpleLabelPropagationConfiguration("Simple Label Propagation");
        SimpleQuotientGraphRefinementConfiguration simple_qg_config = SimpleQuotientGraphRefinementConfiguration("Simple Quotient Graph");
        SimpleFlowBasedRefinementConfiguration simple_flow_config = SimpleFlowBasedRefinementConfiguration("Simple Flow Based");

        // deep initial partitioning (--deep-init): blocks that are not split yet carry the PEs of their subtree
        bool m_deep = false;
        weight_t m_cluster_lmax = 0;               // > 0: size bound of the coarsening (instead of lmax of the k blocks)
        std::vector<partition_t> m_k_rem;           // m_k_rem[l] = number of PEs below a block of level l
        std::vector<partition_t> m_blk_level;       // level of every block id (0 = final block)
        SubgraphExtractor m_sub_extractor;
        std::vector<partition_t> m_inter_ids;
        std::vector<partition_t> m_inter_dense;

        f64 misc_ms = 0.0;
        f64 coarsening_ms = 0.0;
        size_t n_levels = 0;       // number of graphs in the hierarchy (finest included) after coarsening
        vertex_t coarsest_n = 0;
        f64 contraction_ms = 0.0;
        f64 initial_partitioning_ms = 0.0;
        f64 uncontraction_ms = 0.0;
        f64 rebalance_ms = 0.0;
        f64 refinement_ms = 0.0;
        f64 lp_refine_ms = 0.0;
        f64 qg_refine_ms = 0.0;
        f64 flow_refine_ms = 0.0;


        struct level_info {
            u32 level = -1;
            vertex_t n = -1;
            vertex_t m = -1;

            weight_t comm_cost = -1;
            weight_t max_b_weight = -1;
            weight_t lmax = -1;
            f64 imb = -1.0;
            partition_t empty_partitions = -1;
            partition_t oload_partitions = -1;
            weight_t sum_oload_weights = -1;

            f64 t_coarsening = 0.0;
            f64 t_contraction = 0.0;
            f64 t_uncontraction = 0.0;
            f64 t_rebalance = 0.0;
            f64 t_refinement = 0.0;
        };

        std::vector<level_info> level_infos;

        inline void print_level_row(const level_info &L) {
            std::cout
                    << std::setw(3) << L.level << " | "
                    << std::setw(8) << L.n << " | "
                    << std::setw(11) << L.m << " | "
                    << std::setw(10) << L.comm_cost << " | "
                    << std::setw(7) << L.lmax << " | "
                    << std::setw(7) << L.max_b_weight << " | "
                    << std::setw(8) << L.imb << " | "
                    << std::setw(6) << (u32) L.empty_partitions << " | "
                    << std::setw(6) << (u32) L.oload_partitions << " | "
                    << std::setw(8) << L.sum_oload_weights << " | "
                    << std::setw(10) << L.t_coarsening << " | "
                    << std::setw(10) << L.t_contraction << " | "
                    << std::setw(10) << L.t_uncontraction << " | "
                    << std::setw(10) << L.t_rebalance << " | "
                    << std::setw(10) << L.t_refinement
                    << "\n";
        }

        inline void print_all_levels() {
            std::cout
                    << std::setw(3) << "Lvl" << " | "
                    << std::setw(8) << "n" << " | "
                    << std::setw(11) << "m" << " | "
                    << std::setw(10) << "comm cost" << " | "
                    << std::setw(7) << "lmax" << " | "
                    << std::setw(7) << "maxW" << " | "
                    << std::setw(8) << "imb" << " | "
                    << std::setw(6) << "empty" << " | "
                    << std::setw(6) << "oload" << " | "
                    << std::setw(8) << "w_oload" << " | "
                    << std::setw(10) << "t_c" << " | "
                    << std::setw(10) << "t_con" << " | "
                    << std::setw(10) << "t_unc" << " | "
                    << std::setw(10) << "t_reb" << " | "
                    << std::setw(10) << "t_ref"
                    << "\n";

            std::cout << std::string(100, '-') << "\n";
            for (const auto &L: level_infos) {
                print_level_row(L);
            }
        }

    private:
        void initialize_refiners() {
            if (ac.simple_refinement) {
                simple_lp_config = ac.get_simple_label_propagation_config();
                simple_qg_config = ac.get_simple_qg_refinement_config();
                simple_flow_config = ac.get_simple_flow_based_refinement_config();

                if (ac.jet_refinement) {
                    jet_refine.initialize(ac.k, ac.threads, random_engine.get_u64());
                    simple_lp_config.enabled = false;
                    if (ac.jet_replace_qg) { simple_qg_config.enabled = false; }
                }

                if (simple_lp_config.enabled) {
                    simple_lp_refine.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine.get_u64(), simple_lp_config, &m_pool);
                }
                if (simple_qg_config.enabled) {
                    simple_qg_refine.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine.get_u64(), simple_qg_config, &m_pool);
                }
                if (simple_flow_config.enabled) {
                    simple_flow_refine.initialize(graphs[0].n, ac.k, ac.threads, random_engine.get_u64(), simple_flow_config, &m_pool);
                }
                return;
            }

            if (ac.label_propagation_config.enabled) {
                lp_refine.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine.get_u64(), ac.label_propagation_config);
            }
            if (ac.quotient_graph_refinement_config.enabled) {
                qg_refine.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine.get_u64(), ac.quotient_graph_refinement_config, &m_pool);
            }
            if (ac.flow_based_refinement_config.enabled) {
                flow_based_refinement.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine.get_u64(), ac.flow_based_refinement_config, &m_pool);
            }
        }

    public:
        explicit HeiProMapSolver(const AlgorithmConfiguration &t_ac) {
            graphs.reserve(100);
            graphs.emplace_back(t_ac.graph_in);
            graphs[0].set_pool(&m_pool);

            auto sp = get_time_point();
            ac = t_ac;
            random_engine = RandomEngine(ac.seed);

            // manager
            p_manager.initialize(graphs[0].n, ac.k, graphs[0].g_weight, &m_pool);
            bv_manager.initialize(graphs[0].n, ac.k, &m_pool);
            if (!ac.simple_refinement) {
                q_graph.initialize(ac.k, &m_pool);
                block_conn.initialize(graphs[0].n, graphs[0].m, ac.k, &m_pool);
            }
            HEAVYASSERT(assert_state_pre_partitioning(graphs[0], p_manager, ac.k));

            // distance
            d_oracle.initialize(ac.hierarchy, ac.distance, &m_pool);

            // matching
            gpa_matcher.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine, ac.global_path_algorithm_config, &m_pool);
            size_constrained_lp.initialize(graphs[0].n, graphs[0].m, ac.k, random_engine.get_u64(), ac.size_constrained_lp_config, &m_pool);

            rebalancer.initialize(graphs[0].n, graphs[0].m, ac.k, random_engine.get_u64());

            // refinement
            initialize_refiners();

            auto ep = get_time_point();
            init_time += get_seconds(sp, ep);
        }

        explicit HeiProMapSolver(graph_t &&g, const AlgorithmConfiguration &t_ac) {
            graphs.reserve(100);
            graphs.emplace_back(std::move(g));
            graphs[0].set_pool(&m_pool);

            ac = t_ac;
            random_engine = RandomEngine(ac.seed);

            // manager
            p_manager.initialize(graphs[0].n, ac.k, graphs[0].g_weight, &m_pool);
            bv_manager.initialize(graphs[0].n, ac.k, &m_pool);
            if (!ac.simple_refinement) {
                q_graph.initialize(ac.k, &m_pool);
                block_conn.initialize(graphs[0].n, graphs[0].m, ac.k, &m_pool);
            }
            HEAVYASSERT(assert_state_pre_partitioning(graphs[0], p_manager, ac.k));

            // distance
            d_oracle.initialize(ac.hierarchy, ac.distance, &m_pool);

            // matching
            gpa_matcher.initialize(graphs[0].n, graphs[0].m, ac.k, ac.threads, random_engine, ac.global_path_algorithm_config, &m_pool);
            size_constrained_lp.initialize(graphs[0].n, graphs[0].m, ac.k, random_engine.get_u64(), ac.size_constrained_lp_config, &m_pool);

            rebalancer.initialize(graphs[0].n, graphs[0].m, ac.k, random_engine.get_u64());

            // refinement
            initialize_refiners();
        }

        const PartitionManager &solve_subproblem() {
            internal_solve();
            return p_manager;
        }

        const graph_t &get_graph(u64 level) const { return graphs[level]; }

        const PartitionManager &get_p_manager() const { return p_manager; }

        std::vector<vertex_t> solve() {
            const auto sp = std::chrono::high_resolution_clock::now();

            if (ac.hm_level > 0) {
                const weight_t total_weight = graphs[0].g_weight;
                HEAVYASSERT(assert_graph(graphs[0]));

                TranslationTable<vertex_t> tt;
                tt.reserve(graphs[0].n, graphs[0].n);
                for (vertex_t u = 0; u < graphs[0].n; ++u) {
                    tt.add(u, u);
                }
                recursive_solve(graphs[0], p_manager, ac.hierarchy, ac.distance, 0, 0, tt, total_weight);
                p_manager.recalculate_weights(graphs[0]);
                HEAVYASSERT(assert_state_after_partitioning(graphs[0], p_manager, ac.k));

            } else {
                internal_solve();
            }

            weight_t qap = get_qap_parallel(graphs[0], p_manager, d_oracle, ac.threads);

            std::vector<partition_t> p(graphs[0].n);
            for (vertex_t u = 0; u < graphs[0].n; ++u) { p[u] = p_manager[u]; }

            const auto ep = std::chrono::high_resolution_clock::now();
            f64 duration = get_seconds(sp, ep);

            weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));

            std::cout << "Graph                   : " << ac.graph_in << std::endl;
            std::cout << "Total time (s)          : " << duration + init_time << std::endl;
            std::cout << "#Nodes                  : " << graphs[0].n << std::endl;
            std::cout << "#Edges                  : " << graphs[0].m << std::endl;
            std::cout << "k                       : " << ac.k << std::endl;
            std::cout << "Hierarchy               : " << ac.hierarchy_string << std::endl;
            std::cout << "Distances               : " << ac.distance_string << std::endl;
            std::cout << "Distance Oracle         : " << (std::is_same_v<DistanceOracleT, BinaryDistanceOracle> ? "binary" : "matrix") << std::endl;
            std::cout << "Lmax                    : " << lmax << std::endl;
            std::cout << "#Levels                 : " << n_levels << std::endl;
            std::cout << "Coarsest n              : " << coarsest_n << std::endl;
            std::cout << "Threads                 : " << ac.threads << std::endl;
            std::cout << "--------------------------" << std::endl;
            std::cout << "Init. QAP               : " << initial_qap << std::endl;
            std::cout << "Init. max block w       : " << initial_max_block_weight << std::endl;
            std::cout << "Init. #empty partitions : " << initial_n_empty_partitions << std::endl;
            std::cout << "Init. #oload partitions : " << initial_n_overloaded_partitions << std::endl;
            std::cout << "Init. Sum oload weights : " << initial_sum_too_much << std::endl;
            std::cout << "--------------------------" << std::endl;
            std::cout << "Final QAP               : " << qap << std::endl;
            std::cout << "max block w             : " << max(p_manager.get_bweights()) << std::endl;

            size_t n_empty_partitions = 0;
            size_t n_overloaded_partitions = 0;
            weight_t sum_too_much = 0;
            for (partition_t id = 0; id < ac.k; ++id) {
                n_empty_partitions += p_manager.get_bweight(id) == 0;
                n_overloaded_partitions += p_manager.get_bweight(id) > lmax;
                sum_too_much += std::max((weight_t) 0, p_manager.get_bweight(id) - lmax);
            }
            std::cout << "#empty partitions       : " << n_empty_partitions << std::endl;
            std::cout << "#oload partitions       : " << n_overloaded_partitions << std::endl;
            std::cout << "Sum oload weights       : " << sum_too_much << std::endl;

            std::cout << "------- Time -------" << std::endl;
            std::cout << "Total solve time  : " << (duration + init_time) * 1000.0 << std::endl;
            std::cout << "Coarsening        : " << coarsening_ms << std::endl;
            std::cout << "Contraction       : " << contraction_ms << std::endl;
            std::cout << "Init. Part.       : " << initial_partitioning_ms << std::endl;
            std::cout << "Uncontraction     : " << uncontraction_ms << std::endl;
            std::cout << "Rebalance         : " << rebalance_ms << std::endl;
            std::cout << "Refinement        : " << refinement_ms << std::endl;
            std::cout << "  Label Prop.     : " << lp_refine_ms << std::endl;
            std::cout << "  Quotient Graph  : " << qg_refine_ms << std::endl;
            std::cout << "  Flow            : " << flow_refine_ms << std::endl;
            std::cout << "Misc              : " << misc_ms << std::endl;
            std::cout << "ALL               : " << coarsening_ms + contraction_ms + initial_partitioning_ms + uncontraction_ms + rebalance_ms + refinement_ms + misc_ms << std::endl;

            #if ENABLE_PROFILER
            print_all_levels();
            #endif

            return p;
        }

    private:
        void internal_solve() {
            u64 level = 0;
            u64 mult = ac.initial_c;

            f64 level_imbalance = 0.0;
            [[maybe_unused]] weight_t level_lmax = 0;

            const bool deep = ac.deep_init != 0 && ac.hierarchy.size() >= 2 && ac.coarsening_algorithm_id == COARSENING_ALG_SIZE_CONSTRAINED_LP;
            if (deep) { deep_setup(); }
            const vertex_t target_n = deep ? static_cast<vertex_t>(ac.hierarchy.back()) * mult : static_cast<vertex_t>(ac.k) * mult;

            while (graphs.back().n > target_n) {
                #if ENABLE_PROFILER
                level_infos.emplace_back();
                level_infos[level].level = level;
                level_infos[level].n = graphs.back().n;
                level_infos[level].m = graphs.back().m;
                #endif

                level_imbalance = ac.imbalance;
                level_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));

                coarsening(level, level_imbalance);
                contraction(level);

                if (graphs.back().n == graphs[graphs.size() - 2].n) {
                    graphs.pop_back();
                    mappings.pop_back();
                    break;
                }

                level += 1;
            }

            n_levels = graphs.size();
            coarsest_n = graphs.back().n;

            #if ENABLE_PROFILER
            // if the loop stopped because coarsening stalled, the entry of this level already exists
            if (level_infos.size() <= level) { level_infos.emplace_back(); }
            level_infos[level].level = level;
            level_infos[level].n = graphs.back().n;
            level_infos[level].m = graphs.back().m;
            #endif

            level_imbalance = ac.imbalance;
            level_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));

            if (!ac.coarsest_graph_out.empty()) {
                graphs.back().write_graph(ac.coarsest_graph_out);
            }

            if (deep) { deep_initial_partition(); } else { partition(level, level_imbalance); }
            initial_n_empty_partitions = 0;
            initial_n_overloaded_partitions = 0;
            initial_sum_too_much = 0;
            for (partition_t id = 0; id < ac.k; ++id) {
                initial_n_empty_partitions += p_manager.get_bweight(id) == 0;
                initial_n_overloaded_partitions += p_manager.get_bweight(id) > level_lmax;
                initial_sum_too_much += std::max((weight_t) 0, p_manager.get_bweight(id) - level_lmax);
            }

            if (deep && mappings.empty()) { deep_intermediate(0); }
            rebalancing(level, level_imbalance);
            refinement(level, level_imbalance);

            #if ENABLE_PROFILER
            level_infos[level].max_b_weight = p_manager.max_weight();
            level_infos[level].lmax = level_lmax;
            level_infos[level].imb = (f64) level_infos[level].max_b_weight / ((f64) graphs[0].g_weight / (f64) ac.k);
            level_infos[level].comm_cost = get_qap_parallel(graphs.back(), p_manager, d_oracle, ac.threads);
            level_infos[level].empty_partitions = p_manager.n_empty_blocks();
            level_infos[level].oload_partitions = p_manager.n_oload_blocks(level_lmax);
            level_infos[level].sum_oload_weights = p_manager.sum_oload_weight(level_lmax);
            #endif

            uncoarsen(level);
            m_deep = false;
            m_cluster_lmax = 0;

            for (u64 cycle = 0; cycle < ac.vcycles && graphs.size() == 1; ++cycle) {
                v_cycle();
            }
            for (u64 cycle = 0; cycle < ac.fcycles && graphs.size() == 1; ++cycle) {
                cycle_rec(true);
            }
            for (u64 cycle = 0; cycle < ac.perturb_cycles && graphs.size() == 1; ++cycle) {
                perturbation_step();
            }

            if (ac.final_refine_rounds > 0 && graphs.size() == 1) { final_refinement(); }
        }

        void uncoarsen(u64 level) {
            while (!mappings.empty()) {
                level -= 1;

                const f64 level_imbalance = ac.imbalance;
                [[maybe_unused]] const weight_t level_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));
                uncontraction(level);

                if (m_deep) { deep_intermediate(level); }

                rebalancing(level, level_imbalance);

                refinement(level, level_imbalance);

                #if ENABLE_PROFILER
                level_infos[level].max_b_weight = p_manager.max_weight();
                level_infos[level].lmax = level_lmax;
                level_infos[level].imb = (f64) level_infos[level].max_b_weight / ((f64) graphs[0].g_weight / (f64) ac.k);
                level_infos[level].comm_cost = get_qap_parallel(graphs.back(), p_manager, d_oracle, ac.threads);
                level_infos[level].empty_partitions = p_manager.n_empty_blocks();
                level_infos[level].oload_partitions = p_manager.n_oload_blocks(level_lmax);
                level_infos[level].sum_oload_weights = p_manager.sum_oload_weight(level_lmax);
                #endif
            }
        }

        // Iterated local search step: save the partition, move random vertices to a neighbouring block, repair and
        // improve with a V-cycle. The result is kept only if the QAP improved and no block is overloaded.
        void perturbation_step() {
            const graph_t &g = graphs[0];
            const weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) g.g_weight / (f64) ac.k));
            const weight_t qap_before = get_qap_parallel(g, p_manager, d_oracle, ac.threads);
            std::vector<partition_t> saved(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { saved[u] = p_manager[u]; }

            const u64 trials = static_cast<u64>(ac.perturb_strength * static_cast<f64>(g.n));
            std::vector<partition_t> cand;
            for (u64 t = 0; t < trials; ++t) {
                const vertex_t u = static_cast<vertex_t>(random_engine.get_u64() % g.n);
                const partition_t from = p_manager[u];
                cand.clear();
                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                    const partition_t b = p_manager[g.edges_v[i]];
                    if (b != from) { cand.push_back(b); }
                }
                if (cand.empty()) { continue; }
                const partition_t to = cand[random_engine.get_u64() % cand.size()];
                const weight_t w = g.uniform_v_weights ? 1 : g.v_weight(u);
                if (p_manager.get_bweight(to) + w > lmax) { continue; }
                p_manager.move_serial(u, w, from, to);
            }

            v_cycle();

            const weight_t qap_after = get_qap_parallel(g, p_manager, d_oracle, ac.threads);
            const bool feasible = max(p_manager.get_bweights()) <= lmax;
            if (!(qap_after < qap_before && feasible)) {
                p_manager.reset_weights();
                for (vertex_t u = 0; u < g.n; ++u) {
                    p_manager.set(u, g.uniform_v_weights ? 1 : g.v_weight(u), saved[u]);
                }
            }
        }

        // One V-cycle: coarsen the finest graph again, but only merge vertices of the same block of the current
        // partition, so the partition carries over to the coarsest level unchanged; then refine while uncoarsening.
        void v_cycle() { cycle_rec(false); }

        // V-cycle (f = false) or F-cycle (f = true) on the top graph of the stack, which carries the current partition.
        // The F-cycle descends twice per level: first recursively with an F-cycle, then (after refining, with the
        // improved partition) coarsens again and recurses with a V-cycle.
        void cycle_rec(const bool f) {
            const u64 level = graphs.size() - 1;
            const f64 level_imbalance = ac.imbalance;
            const u64 passes = f ? 2 : 1;

            for (u64 pass = 0; pass < passes; ++pass) {
                bool base = graphs.back().n <= ac.k * ac.initial_c;
                #if ENABLE_PROFILER
                // also the base level is indexed by the timers of rebalancing / refinement / uncontraction
                while (level_infos.size() <= level) { level_infos.emplace_back(); }
                #endif
                if (!base) {
                    coarsening(level, level_imbalance);
                    contraction(level);
                    if (graphs.back().n == graphs[graphs.size() - 2].n) {
                        graphs.pop_back();
                        mappings.pop_back();
                        base = true;
                    }
                }
                if (base) {
                    build_partition_state(false);
                    rebalancing(level, level_imbalance);
                    refinement(level, level_imbalance);
                    return;
                }
                p_manager.contract(mappings.back());
                cycle_rec(f && pass == 0);
                uncontraction(level);
                rebalancing(level, level_imbalance);
                refinement(level, level_imbalance);
            }
        }

        // repeats the refinement of the finest level while it still improves the QAP by at least final_refine_gain
        void final_refinement() {
            weight_t qap = get_qap_parallel(graphs[0], p_manager, d_oracle, ac.threads);
            const bool lp_on = simple_lp_config.enabled, qg_on = simple_qg_config.enabled;
            if (ac.final_refine_mode == 1) { simple_qg_config.enabled = false; }
            if (ac.final_refine_mode == 2) { simple_lp_config.enabled = false; }
            for (u64 round = 0; round < ac.final_refine_rounds; ++round) {
                refinement(0, ac.imbalance);
                const weight_t now = get_qap_parallel(graphs[0], p_manager, d_oracle, ac.threads);
                const bool go = (f64) (qap - now) >= ac.final_refine_gain * (f64) qap;
                qap = now;
                if (!go) { break; }
            }
            simple_lp_config.enabled = lp_on;
            simple_qg_config.enabled = qg_on;
        }
        void partition(u64 level, f64 level_imbalance) {
            auto sp = get_time_point();
            HEIPROMAP_PROFILE_SCOPE("partition", "partition", "partition");

            for (u64 iteration = 0; iteration < 1; ++iteration) {
                if (ac.partitioning_algorithm_id != PARTITIONING_ALG_MULTISECTION && ac.partitioning_algorithm_id != PARTITIONING_ALG_GREEDY && ac.partitioning_algorithm_id != PARTITIONING_ALG_FLOW_BISECTION && ac.partitioning_algorithm_id != PARTITIONING_ALG_GREEDY_GRAPH_GROWING && ac.partitioning_algorithm_id != PARTITIONING_ALG_ML_BISECTION) {
                    std::cerr << "Partitioning algorithm " << partitioning_algorithm_to_string(ac.partitioning_algorithm_id) << " with id " << ac.partitioning_algorithm_id << " not known!" << std::endl;
                    exit(EXIT_FAILURE);
                }

                // the initial partitioning always runs once (also with several threads: no best-of-x over thread seeds)
                if (ac.partitioning_algorithm_id == PARTITIONING_ALG_MULTISECTION) {
                    GlobalMultisectionPartitioner::partition(graphs.back(), p_manager, ac.hierarchy, ac.distance, level_imbalance, ac.global_multisection_config, 0);
                } else if (ac.partitioning_algorithm_id == PARTITIONING_ALG_FLOW_BISECTION) {
                    FlowBisectionPartitioner::partition(graphs.back(), p_manager, ac.hierarchy, ac.distance, level_imbalance, ac.flow_bisection_config, ac.seed, ac.threads);
                } else if (ac.partitioning_algorithm_id == PARTITIONING_ALG_GREEDY_GRAPH_GROWING) {
                    GggMultisectionPartitioner::partition(graphs.back(), p_manager, ac.hierarchy, level_imbalance, ac.seed, ac.ggg_tries);
                } else if (ac.partitioning_algorithm_id == PARTITIONING_ALG_ML_BISECTION) {
                    GggMultisectionPartitioner::partition(graphs.back(), p_manager, ac.hierarchy, level_imbalance, ac.seed, ac.ml_tries, true, ac.ml_flow_init ? &ac.flow_bisection_config : nullptr, ac.threads);
                } else {
                    AlignedArray<vertex_t> vertices;
                    vertices.initialize(graphs.back().n);
                    greedy_partition(graphs.back(), d_oracle, level_imbalance, ac.seed, p_manager, vertices);
                }

                build_partition_state(true);
            }
            auto ep = get_time_point();
            initial_partitioning_ms += get_milli_seconds(sp, ep);

            HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
        }

        // block weights, boundary vertices and quotient graph of the current (coarsest level) partition
        void build_partition_state(const bool record_initial) {
            {
                HEIPROMAP_PROFILE_SCOPE("partition", "misc", "initialize_datastructures");
                p_manager.reset_weights();
                // flat k-way partition: every block is a PE (level 0), the matchers only visit active blocks
                if (!m_deep) {
                    for (partition_t id = 0; id < ac.k; ++id) {
                        p_manager.set_hierarchy_level(id, 0);
                    }
                }
                bv_manager.reset();
                const bool use_ds = !ac.simple_refinement; // q_graph and block_conn
                if (use_ds) {
                    q_graph.initialize(ac.k, &m_pool);
                    block_conn.initialize(graphs.back().n, graphs.back().m, ac.k, &m_pool);
                    block_conn.reset_build();
                }

                for (vertex_t u = 0; u < graphs.back().n; ++u) {
                    if (use_ds) { block_conn.begin_vertex(graphs.back(), u); }

                    const partition_t u_id = p_manager[u];
                    const weight_t u_w = graphs.back().uniform_v_weights ? 1 : graphs.back().v_weight(u);
                    p_manager.set(u, u_w, u_id);

                    for (size_t i = graphs.back().neighborhoods[u]; i < graphs.back().neighborhoods[u + 1]; ++i) {
                        const vertex_t v = graphs.back().edges_v[i];
                        const weight_t w = graphs.back().edge_w(i);
                        const partition_t v_id = p_manager[v];

                        // build block_conns directly here
                        if (use_ds) { block_conn.add_connection(u, v_id, w); }

                        if (u_id != v_id) {
                            bv_manager.add(u, u_id); // boundary vertex
                            if (use_ds && u < v) {
                                q_graph.add_edge(u_id, v_id, w); // quotient graph
                            }
                        }
                    }
                }

                if (record_initial) {
                    initial_qap = get_qap_parallel(graphs.back(), p_manager, d_oracle, ac.threads);
                    initial_max_block_weight = max(p_manager.get_bweights());
                }
            }
        }

        // limits of the blocks: final blocks may weigh lmax, a block that is not split yet the weight of its PEs
        void set_block_lmax(const f64 level_imbalance) {
            const weight_t lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs.back().g_weight / (f64) ac.k));
            for (partition_t i = 0; i < ac.k; ++i) {
                p_manager.set_lmax(i, m_deep ? lmax * static_cast<weight_t>(m_k_rem[m_blk_level[i]]) : lmax);
            }
        }

        void deep_setup() {
            const size_t h = ac.hierarchy.size();
            m_deep = true;
            m_k_rem.assign(h + 1, 1);
            for (size_t i = 0; i < h; ++i) { m_k_rem[i + 1] = m_k_rem[i] * ac.hierarchy[i]; }
            m_blk_level.assign(ac.k, 0);
            m_inter_dense.assign(ac.k, std::numeric_limits<partition_t>::max());
            m_sub_extractor.initialize(ac.k, ac.threads, &m_pool);
            // coarse vertices may weigh as much as the bound of the top level blocks allows
            const weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));
            m_cluster_lmax = lmax * static_cast<weight_t>(m_k_rem[h - 1]);
        }

        // top level: z-way partition of the coarsest graph; block j gets the id j * (PEs of a top block)
        void deep_initial_partition() {
            auto sp = get_time_point();
            const graph_t &g = graphs.back();
            const size_t h = ac.hierarchy.size();
            const partition_t z = ac.hierarchy.back();
            const partition_t spacing = m_k_rem[h - 1];
            const weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));
            const weight_t child_lmax = lmax * static_cast<weight_t>(spacing);
            f64 imb = ((f64) (child_lmax * static_cast<weight_t>(z)) / (f64) g.g_weight) - 1.0;
            if (imb <= 0.0) { imb = 0.0001; }

            FlowBisectionPartitioner::partition(g, p_manager, {z}, {static_cast<weight_t>(1)}, imb, ac.flow_bisection_config, ac.seed, ac.threads);

            std::vector<partition_t> label(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { label[u] = p_manager[u] * spacing; }
            p_manager.reset_weights();
            for (vertex_t u = 0; u < g.n; ++u) { p_manager.set(u, g.uniform_v_weights ? 1 : g.v_weight(u), label[u]); }
            for (partition_t j = 0; j < z; ++j) {
                m_blk_level[j * spacing] = h - 1;
                p_manager.set_hierarchy_level(j * spacing, h - 1);
            }

            build_partition_state(true);
            initial_partitioning_ms += get_milli_seconds(sp, get_time_point());
        }

        // Splits every block that has enough vertices (or, on the finest level, every block) into the factor of its
        // hierarchy level. New blocks may be big enough to be split again.
        void deep_intermediate(const u64 level) {
            auto sp = get_time_point();
            const graph_t &g = graphs.back();
            const weight_t lmax = std::ceil((1.0 + ac.imbalance) * ((f64) graphs[0].g_weight / (f64) ac.k));
            bool any = false;

            while (true) {
                m_inter_ids.clear();
                for (partition_t id = 0; id < ac.k; ++id) {
                    if (!p_manager.is_active(id) || m_blk_level[id] == 0) { continue; }
                    const vertex_t threshold = ac.initial_c * ac.hierarchy[m_blk_level[id] - 1];
                    if (p_manager.size(id) >= threshold || level == 0) {
                        m_inter_dense[id] = m_inter_ids.size();
                        m_inter_ids.push_back(id);
                    }
                }
                if (m_inter_ids.empty()) { break; }
                any = true;

                m_sub_extractor.extract(g, p_manager, m_inter_ids, m_inter_dense);
                for (partition_t id: m_inter_ids) { m_inter_dense[id] = std::numeric_limits<partition_t>::max(); }

                for (size_t i = 0; i < m_inter_ids.size(); ++i) {
                    const partition_t block_id = m_inter_ids[i];
                    const partition_t block_level = m_blk_level[block_id];
                    const partition_t b = ac.hierarchy[block_level - 1];
                    const partition_t spacing = m_k_rem[block_level - 1];
                    const weight_t child_lmax = lmax * static_cast<weight_t>(spacing);

                    CSRGraph &sub_g = m_sub_extractor.graphs[i];
                    auto &tt = m_sub_extractor.tts[i];

                    if (sub_g.n > 0) {
                        f64 imb = ((f64) (child_lmax * static_cast<weight_t>(b)) / (f64) sub_g.g_weight) - 1.0;
                        if (imb <= 0.0) { imb = 0.0001; }

                        PartitionManager sub_pm;
                        sub_pm.initialize(sub_g.n, b, sub_g.g_weight, &m_pool);
                        FlowBisectionPartitioner::partition(sub_g, sub_pm, {b}, {static_cast<weight_t>(1)}, imb, ac.flow_bisection_config, ac.seed + block_id, 1);

                        for (vertex_t u = 0; u < sub_g.n; ++u) {
                            const partition_t sub_p = sub_pm[u];
                            if (sub_p == 0) { continue; }
                            p_manager.move(tt.get_o(u), sub_g.uniform_v_weights ? 1 : sub_g.v_weight(u), block_id, block_id + spacing * sub_p);
                        }
                        sub_pm.release_memory();
                    }

                    for (partition_t j = 0; j < b; ++j) {
                        const partition_t id = block_id + spacing * j;
                        m_blk_level[id] = block_level - 1;
                        p_manager.set_hierarchy_level(id, block_level - 1);
                    }
                }
            }
            m_sub_extractor.release_memory();

            if (any) { build_partition_state(false); }
            initial_partitioning_ms += get_milli_seconds(sp, get_time_point());
        }

        void coarsening(const u64 level, f64 level_imbalance) {
            auto sp = get_time_point();
            mappings.emplace_back();
            mappings.back().initialize(graphs.back().n);

            if (ac.coarsening_algorithm_id == COARSENING_ALG_GLOBAL_PATHS) {
                gpa_matcher.match(level, graphs.back(), p_manager, mappings.back(), level_imbalance);
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_SIZE_CONSTRAINED_LP) {
                if (m_cluster_lmax > 0) {
                    size_constrained_lp.cluster(level, graphs.back(), p_manager, mappings.back(), level_imbalance, ac.threads, m_cluster_lmax);
                } else {
                    size_constrained_lp.cluster(level, graphs.back(), p_manager, mappings.back(), level_imbalance, ac.threads);
                }
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_HEAVY_EDGE) {
                heavy_edge_matching.match(graphs.back(), p_manager, mappings.back(), level_imbalance, random_engine.get_u64(), ac.heavy_edge_matching_config);
            } else if ((ac.coarsening_algorithm_id == COARSENING_ALG_SUITOR || ac.coarsening_algorithm_id == COARSENING_ALG_LOCAL_MAX || ac.coarsening_algorithm_id == COARSENING_ALG_GPU_HEIPA) &&
                       static_cast<int>(level) < ac.heavy_edge_matching_config.first_fit_levels) {
                first_fit_matching.match(graphs.back(), p_manager, mappings.back(),
                                         std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) p_manager.k)), ac.threads);
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_SUITOR) {
                const weight_t suitor_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) p_manager.k));
                suitor_matching.match(graphs.back(), p_manager, mappings.back(), ac.heavy_edge_matching_config, suitor_lmax, ac.threads, random_engine.get_u64());
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_GPU_HEIPA) {
                const weight_t gh_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) p_manager.k));
                gpu_heipa_matching.match(graphs.back(), p_manager, mappings.back(), ac.heavy_edge_matching_config, gh_lmax, ac.threads, random_engine.get_u64());
            } else if (ac.coarsening_algorithm_id == COARSENING_ALG_LOCAL_MAX) {
                const weight_t lm_lmax = std::ceil((1.0 + level_imbalance) * ((f64) graphs[0].g_weight / (f64) p_manager.k));
                local_max_matching.match(graphs.back(), p_manager, mappings.back(), ac.heavy_edge_matching_config, lm_lmax, ac.threads, random_engine.get_u64());
            } else {
                std::cerr << "Coarsening algorithm " << coarsening_algorithm_to_string(ac.coarsening_algorithm_id) << " with id " << ac.coarsening_algorithm_id << " not known!" << std::endl;
                exit(EXIT_FAILURE);
            }

            auto ep = get_time_point();
            coarsening_ms += get_milli_seconds(sp, ep);

            #if ENABLE_PROFILER
            level_infos[level].t_coarsening += get_milli_seconds(sp, ep);
            #endif
        }

        void contraction([[maybe_unused]] const u64 level) {
            auto sp = get_time_point();

            size_t prev_idx = graphs.size() - 1;
            graphs.emplace_back(); // coarse the graph

            graphs.back().contract(graphs[prev_idx], mappings.back(), ac.threads, ac.use_parallel_contraction);
            // p_manager.contract(mappings.back());

            auto ep = get_time_point();
            contraction_ms += get_milli_seconds(sp, ep);

            #if ENABLE_PROFILER
            level_infos[level].t_contraction += get_milli_seconds(sp, ep);
            #endif

            // p_manager is not contracted here (no partition exists yet), so only check the graph
            HEAVYASSERT(assert_csr_structure(graphs.back(), ac.threads));
            HEAVYASSERT(assert_no_self_loops(graphs.back(), ac.threads));
            HEAVYASSERT(assert_no_double_edges(graphs.back(), ac.threads));
        }

        std::vector<std::vector<std::vector<vertex_t> > > m_thread_boundaries; // per thread, per block: boundary vertices found while uncontracting

        void uncontraction([[maybe_unused]] const u64 level) {
            auto sp = get_time_point();

            p_manager.uncontract(mappings.back(), ac.threads);

            HEIPROMAP_PROFILE_SCOPE("uncontraction", "misc", "compute_from_scratch");
            const graph_t &g_uncontracted = graphs[graphs.size() - 2];

            if (ac.simple_refinement) {
                bv_manager.build_from_graph(g_uncontracted, p_manager, ac.threads);
            } else if (ac.threads > 1) {
                bv_manager.parallel_reset(ac.threads);
                if (!ac.simple_refinement) { block_conn.parallel_initialize_offsets(g_uncontracted, ac.threads); }

                // kept between the levels: the buffers only grow (no allocation and no regrowth per level)
                m_thread_boundaries.resize(ac.threads);
                std::vector<std::vector<std::vector<vertex_t> > > &thread_boundaries = m_thread_boundaries;

                #pragma omp parallel num_threads(ac.threads)
                {
                    u64 tid = omp_get_thread_num();
                    thread_boundaries[tid].resize(ac.k);
                    for (auto &buffer: thread_boundaries[tid]) { buffer.clear(); }
                    vertex_t chunk = (g_uncontracted.n + ac.threads - 1) / ac.threads;
                    vertex_t start_u = std::min(g_uncontracted.n, tid * chunk);
                    vertex_t end_u = std::min(g_uncontracted.n, start_u + chunk);

                    for (vertex_t u = start_u; u < end_u; ++u) {
                        const partition_t u_id = p_manager[u];
                        size_t n_different = 0;
                        weight_t own_weight = 0;

                        if (ac.simple_refinement) {
                            // only the number of arcs into other blocks is needed: do not read the edge weights
                            for (size_t i = g_uncontracted.neighborhoods[u]; i < g_uncontracted.neighborhoods[u + 1]; ++i) {
                                n_different += (u_id != p_manager[g_uncontracted.edges_v[i]]);
                            }
                            if (n_different > 0) {
                                bv_manager.set_boundary_edges_count(u, n_different);
                                thread_boundaries[tid][u_id].push_back(u);
                            }
                            continue;
                        }

                        for (size_t i = g_uncontracted.neighborhoods[u]; i < g_uncontracted.neighborhoods[u + 1]; ++i) {
                            const vertex_t v = g_uncontracted.edges_v[i];
                            const weight_t w = g_uncontracted.edge_w(i);
                            const partition_t v_id = p_manager[v];

                            // rebuild block connections
                            if (u_id == v_id) {
                                own_weight += w;
                            } else if (!ac.simple_refinement) {
                                block_conn.add_connection(u, v_id, w);
                            }

                            // rebuild boundary information
                            n_different += (u_id != v_id);
                        }
                        if (own_weight > 0 && !ac.simple_refinement) {
                            block_conn.add_connection(u, u_id, own_weight);
                        }

                        if (n_different > 0) {
                            bv_manager.set_boundary_edges_count(u, n_different);
                            thread_boundaries[tid][u_id].push_back(u);
                        }
                    }
                }

                bv_manager.parallel_import_boundary_vertices(thread_boundaries, ac.threads);
            } else {
                bv_manager.reset();
                if (!ac.simple_refinement) {
                    block_conn.initialize(g_uncontracted.n, g_uncontracted.m, ac.k, &m_pool);
                    block_conn.reset_build();
                }

                for (vertex_t u = 0; u < g_uncontracted.n; ++u) {
                    const partition_t u_id = p_manager[u];
                    size_t n_different = 0;

                    if (ac.simple_refinement) {
                        for (size_t i = g_uncontracted.neighborhoods[u]; i < g_uncontracted.neighborhoods[u + 1]; ++i) {
                            n_different += (u_id != p_manager[g_uncontracted.edges_v[i]]);
                        }
                        bv_manager.add_boundary_vertex_from_count(u, u_id, n_different);
                        continue;
                    }

                    if (!ac.simple_refinement) { block_conn.begin_vertex(g_uncontracted, u); }
                    weight_t own_weight = 0;

                    for (size_t i = g_uncontracted.neighborhoods[u]; i < g_uncontracted.neighborhoods[u + 1]; ++i) {
                        const vertex_t v = g_uncontracted.edges_v[i];
                        const weight_t w = g_uncontracted.edge_w(i);
                        const partition_t v_id = p_manager[v];

                        // rebuild block connections
                        if (u_id == v_id) {
                            own_weight += w;
                        } else if (!ac.simple_refinement) {
                            block_conn.add_connection(u, v_id, w);
                        }

                        // rebuild boundary information
                        n_different += (u_id != v_id);
                    }
                    if (own_weight > 0 && !ac.simple_refinement) {
                        block_conn.add_connection(u, u_id, own_weight);
                    }
                    bv_manager.add_boundary_vertex_from_count(u, u_id, n_different);
                }
            }

            HEIPROMAP_PROFILE_SCOPE("uncontraction", "misc", "free_graph");
            graphs.pop_back(); // this is doing uncontraction
            mappings.pop_back();

            auto ep = get_time_point();

            uncontraction_ms += get_milli_seconds(sp, ep);

            #if ENABLE_PROFILER
            level_infos[level].t_uncontraction += get_milli_seconds(sp, ep);
            #endif

            HEAVYASSERT(assert_state_after_partitioning(graphs.back(),p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
        }

        void rebalancing(const u64 level, f64 level_imbalance) {
            auto sp = get_time_point();

            // the rebalancer reads the per-block limits from the partition manager
            set_block_lmax(level_imbalance);

            if (ac.simple_refinement) {
                if (level == 0) {
                    rebalancer.rebalance_last_layer<false, false>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
                } else {
                    rebalancer.rebalance<false, false>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
                }
            } else if (level == 0) {
                rebalancer.rebalance_last_layer<true, true>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
            } else {
                rebalancer.rebalance<true, true>(graphs.back(), p_manager, bv_manager, q_graph, d_oracle, block_conn);
            }

            auto ep = get_time_point();

            rebalance_ms += get_milli_seconds(sp, ep);

            #if ENABLE_PROFILER
            level_infos[level].t_rebalance += get_milli_seconds(sp, ep);
            #endif

            HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
        }

        void refinement(const u64 level, const f64 level_imbalance) {
            auto sp = get_time_point();

            set_block_lmax(level_imbalance);

            if (ac.simple_refinement) {
                if (ac.jet_refinement) {
                    auto sp_local = get_time_point();
                    jet_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager);
                    lp_refine_ms += get_milli_seconds(sp_local, get_time_point());
                }
                if (simple_lp_config.enabled) {
                    auto sp_local = get_time_point();
                    simple_lp_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager, q_graph, block_conn);
                    lp_refine_ms += get_milli_seconds(sp_local, get_time_point());
                }
                if (simple_qg_config.enabled) {
                    auto sp_local = get_time_point();
                    simple_qg_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager);
                    qg_refine_ms += get_milli_seconds(sp_local, get_time_point());
                }
                if (simple_flow_config.enabled) {
                    auto sp_local = get_time_point();
                    simple_flow_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager);
                    flow_refine_ms += get_milli_seconds(sp_local, get_time_point());
                }
            }

            if (ac.neg_cycle_refine_rounds > 0 && ac.simple_refinement) {
                graph_t &gr = graphs.back();
                NegativeCycleRefinement::run(gr, p_manager, ac.hierarchy, ac.distance, 0, ac.neg_cycle_refine_rounds,
                                             ac.flow_bisection_config.neg_cycle_len, ac.flow_bisection_config.neg_cycle_steps,
                                             [&](const vertex_t u, const weight_t w, const partition_t from, const partition_t to) {
                                                 bv_manager.move(gr, p_manager, u, from, to);
                                                 p_manager.move_serial(u, w, from, to);
                                             });
            }

            if (!ac.simple_refinement && ac.label_propagation_config.enabled) {
                auto sp_local = get_time_point();
                lp_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager, q_graph, block_conn);
                lp_refine_ms += get_milli_seconds(sp_local, get_time_point());
                HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
            }

            if (!ac.simple_refinement && ac.quotient_graph_refinement_config.enabled) {
                auto sp_local = get_time_point();
                qg_refine.refine(graphs.back(), d_oracle, bv_manager, p_manager, q_graph, block_conn);
                qg_refine_ms += get_milli_seconds(sp_local, get_time_point());
                HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
            }

            // if (ac.negative_cycle_config.enabled) {
            //     auto sp_local = get_time_point();
            //     negative_cycle_refinement.refine(graphs.back(), d_oracle, bv_manager, p_manager, q_graph, block_conn, p_manager.lmax, graphs.back().uniform_v_weights, graphs.back().uniform_e_weights);
            //     negative_cycle_refine_ms += get_milli_seconds(sp_local, get_time_point());
            //     HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
            // }

            if (!ac.simple_refinement && ac.flow_based_refinement_config.enabled) {
                auto sp_local = get_time_point();
                flow_based_refinement.refine(graphs.back(), d_oracle, bv_manager, p_manager, q_graph, block_conn);
                flow_refine_ms += get_milli_seconds(sp_local, get_time_point());
                HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
            }

            auto ep = get_time_point();

            refinement_ms += get_milli_seconds(sp, ep);

            #if ENABLE_PROFILER
            level_infos[level].t_refinement += get_milli_seconds(sp, ep);
            #endif

            HEAVYASSERT(assert_state_after_partitioning(graphs.back(), p_manager, bv_manager, q_graph, block_conn, ac.k, ac.threads, !ac.simple_refinement, !ac.simple_refinement));
        }

        inline f64 determine_adaptive_imbalance(f64 global_imbalance,
                                                u64 global_g_weight,
                                                u64 global_k,
                                                u64 local_g_weight,
                                                u64 local_k_rem,
                                                u64 depth) {
            f64 local_imbalance = (1.0 + global_imbalance) * ((f64) (local_k_rem * global_g_weight) / (f64) (global_k * local_g_weight));
            local_imbalance = std::pow(local_imbalance, (f64) 1 / (f64) depth) - 1.0;
            return local_imbalance;
        }

        void recursive_solve(graph_t &g, PartitionManager &p_manager, std::vector<partition_t> hierarchy,
                             std::vector<weight_t> distance, u64 current_level, u64 offset, const TranslationTable<vertex_t> &tt,
                             const weight_t total_weight) {
            if (hierarchy.empty()) {
                for (vertex_t u = 0; u < g.n; ++u) {
                    p_manager.set(tt.get_o(u), g.v_weight(u), offset);
                }
                return;
            }

            partition_t k_of_subgraph = prod<partition_t>(hierarchy);

            if (current_level >= ac.hm_level && hierarchy.size() > 1) {
                AlgorithmConfiguration sub_ac = ac;
                sub_ac.hierarchy = hierarchy;
                sub_ac.distance = distance;
                sub_ac.k = k_of_subgraph;
                f64 sub_imbalance = determine_adaptive_imbalance(ac.imbalance, total_weight, ac.k, g.g_weight, k_of_subgraph, 1);
                if (sub_imbalance < 0.0) {
                    sub_imbalance = 0.001;
                }
                sub_ac.imbalance = sub_imbalance;

                if (ac.config_name == "fast") {
                    sub_ac.set_fast();
                } else if (ac.config_name == "eco") {
                    sub_ac.set_eco();
                } else if (ac.config_name == "strong") {
                    sub_ac.set_strong();
                }

                std::vector<weight_t> v_weights(g.n);
                const weight_t *v_weights_ptr = g.v_weights.get_ptr();
                std::copy(v_weights_ptr, v_weights_ptr + g.n, v_weights.begin());
                if (sub_ac.use_binary_oracle()) {
                    HeiProMapSolver<BinaryDistanceOracle> sub_solver(std::move(g), sub_ac);
                    const PartitionManager &sub_p_manager = sub_solver.solve_subproblem();
                    HEAVYASSERT(assert_state_after_partitioning(sub_solver.get_graph(0), sub_p_manager, sub_p_manager.k));

                    for (vertex_t u = 0; u < sub_p_manager.n; ++u) {
                        p_manager.set(tt.get_o(u), v_weights[u], offset + sub_p_manager[u]);
                    }
                    HEAVYASSERT(assert_state_partial(sub_solver.get_graph(0), p_manager, tt, offset, k_of_subgraph));
                } else {
                    HeiProMapSolver<DistanceOracle> sub_solver(std::move(g), sub_ac);
                    const PartitionManager &sub_p_manager = sub_solver.solve_subproblem();
                    HEAVYASSERT(assert_state_after_partitioning(sub_solver.get_graph(0), sub_p_manager, sub_p_manager.k));

                    for (vertex_t u = 0; u < sub_p_manager.n; ++u) {
                        p_manager.set(tt.get_o(u), v_weights[u], offset + sub_p_manager[u]);
                    }
                    HEAVYASSERT(assert_state_partial(sub_solver.get_graph(0), p_manager, tt, offset, k_of_subgraph));
                }
                return;
            }

            partition_t k = hierarchy.back();
            hierarchy.pop_back();
            distance.pop_back();

            f64 per_level_epsilon = determine_adaptive_imbalance(ac.imbalance, total_weight, ac.k, g.g_weight, k_of_subgraph, hierarchy.size() + 1);
            if (per_level_epsilon < 0.0) {
                per_level_epsilon = 0.001;
            }

            AlignedArray<partition_t> partition;
            partition.initialize(g.n, 0);
            //
            HEIPROMAP_PROFILE_SCOPE("adaptive_solver", "adaptive_solver", "partition");

            KaffpaPartitionMode k_mode = KAFFPA_PARTITION_FAST;
            if (ac.config_name == "eco") {
                k_mode = KAFFPA_PARTITION_ECO;
            } else if (ac.config_name == "strong") {
                k_mode = KAFFPA_PARTITION_STRONG;
            }
            kaffpa_partition(g, k, per_level_epsilon, k_mode, ac.seed, partition, ac.global_multisection_config.kappa, ac.collect_dataset, ac.data_dir);


            std::vector<vertex_t> new_ns(k, 0);
            std::vector<vertex_t> new_ms(k, 0);
            std::vector<weight_t> new_ws(k, 0);
            for (vertex_t u = 0; u < g.n; ++u) {
                partition_t u_id = partition[u];
                new_ns[u_id] += 1;
                new_ws[u_id] += g.v_weight(u);
                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                    vertex_t v = g.edges_v[i];
                    partition_t v_id = partition[v];
                    if (v_id == u_id) { new_ms[u_id] += 1; }
                }
            }

            partition_t k_per_subgraph = prod<partition_t>(hierarchy);

            for (partition_t i = 0; i < k; ++i) {
                HEIPROMAP_PROFILE_SCOPE("adaptive_solver", "adaptive_solver", "extract_graph");
                graph_t sub_g(new_ns[i], new_ms[i], new_ws[i]);
                TranslationTable<vertex_t> sub_tt;
                sub_tt.reserve(new_ns[i], p_manager.n);

                std::vector<vertex_t> new_us(k, 0);
                for (vertex_t old_u = 0; old_u < g.n; ++old_u) {
                    if (partition[old_u] == i) {
                        sub_tt.add(tt.get_o(old_u), new_us[i]);
                        new_us[i] += 1;
                    }
                }

                std::vector<vertex_t> degrees(sub_g.n, 0);
                for (vertex_t old_u = 0; old_u < g.n; ++old_u) {
                    if (partition[old_u] == i) {
                        vertex_t new_u = sub_tt.get_n(tt.get_o(old_u));
                        for (size_t j = g.neighborhoods[old_u]; j < g.neighborhoods[old_u + 1]; ++j) {
                            vertex_t old_v = g.edges_v[j];
                            if (partition[old_v] == i) {
                                degrees[new_u]++;
                            }
                        }
                    }
                }

                sub_g.neighborhoods[0] = 0;
                for (vertex_t j = 0; j < sub_g.n; ++j) {
                    sub_g.neighborhoods[j + 1] = sub_g.neighborhoods[j] + degrees[j];
                }

                std::vector<vertex_t> cursor(sub_g.n, 0);
                for (vertex_t old_u = 0; old_u < g.n; ++old_u) {
                    if (partition[old_u] == i) {
                        vertex_t new_u = sub_tt.get_n(tt.get_o(old_u));
                        sub_g.v_weights[new_u] = g.v_weight(old_u);

                        for (size_t j = g.neighborhoods[old_u]; j < g.neighborhoods[old_u + 1]; ++j) {
                            vertex_t old_v = g.edges_v[j];
                            if (partition[old_v] == i) {
                                vertex_t new_v = sub_tt.get_n(tt.get_o(old_v));
                                size_t pos = sub_g.neighborhoods[new_u] + cursor[new_u];
                                sub_g.edges_v[pos] = new_v;
                                sub_g.edges_w[pos] = g.edge_w(j);
                                cursor[new_u]++;
                            }
                        }
                    }
                }
                HEAVYASSERT(assert_graph(sub_g));
                recursive_solve(sub_g, p_manager, hierarchy, distance, current_level + 1, offset + i * k_per_subgraph, sub_tt, total_weight);
            }

            HEAVYASSERT(assert_state_partial(g, p_manager, tt, offset, k_of_subgraph));
        }
    };
}

#endif //HEIPROMAP_SOLVER_H
