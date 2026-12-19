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

#ifndef HEIPROMAP_REFINER_CONFIGURATION_H
#define HEIPROMAP_REFINER_CONFIGURATION_H

#include <string>

#include "../definitions.h"
#include "../refinement/simple_label_propagation_refinement.h"
#include "../refinement/simple_quotient_graph_refinement.h"
#include "../refinement/simple_flow_based_refinement.h"

namespace HeiProMap {
    enum struct GrowthStrategy {
        BFS,
        HEAVY_FIRST,
        LIGHT_FIRST
    };

    class LabelPropagationConfiguration {
    public:
        explicit LabelPropagationConfiguration(std::string t_name) : name(std::move(t_name)) {
        }

        std::string name;
        bool enabled = false;
        u64 max_iteration = 25; // how many iterations to run the algorithm at most

        bool force_parallel_alg = false;
        bool use_edge_cut = true;
        bool use_active_scheduling = true;
        bool use_static_matchings = true;

        u64 max_matching_rounds = 512;
        u64 min_matching_threshold = 8;
    };

    class QuotientGraphRefinementConfiguration {
    public:
        explicit QuotientGraphRefinementConfiguration(const std::string &t_name) { name = t_name; }

        std::string name;
        bool enabled = false;
        u64 max_iteration = 1;
        u64 min_n_steps = 4;
        f64 alpha = 100.0;
        f64 beta = 1.0;
        bool use_active_scheduling = true;
        bool use_preemptive_exit = true;
        bool use_edge_cut = true;
        bool measure_qg_edge_cut = false;
    };

    class FlowBasedRefinementConfiguration final {
    public:
        explicit FlowBasedRefinementConfiguration(const std::string &t_name) {
            name = t_name;
        }

        std::string name;
        bool enabled = false;
        bool use_active_block_scheduling = true;
        u64 max_global_iteration = 1;
        u64 max_local_iteration = 3;
        f64 alpha = 2.0;
        f64 alpha_upper_bound = 8.0;
        f64 alpha_modifier = 2.0;
        bool use_closed_vertex_set = true;
        u64 closed_vertex_sets_repeats = 10;
        bool always_include_boundary = false;
        GrowthStrategy growth_strategy = GrowthStrategy::BFS;
        bool use_edge_cut = true;
        bool measure_flow_edge_cut = false;
    };

    /**
     * The refiners read their own configuration classes; these are the parameters the presets and command lines set.
     */
    inline SimpleLabelPropagationConfiguration to_simple_config(const LabelPropagationConfiguration &c) {
        SimpleLabelPropagationConfiguration s("Simple Label Propagation");
        s.enabled = c.enabled;
        s.max_iteration = c.max_iteration;
        s.force_parallel_alg = c.force_parallel_alg;
        s.use_edge_cut = c.use_edge_cut;
        // no quotient graph / block connectivity datastructures
        s.enable_q_graph = false;
        s.enable_block_conn = false;
        return s;
    }

    inline SimpleQuotientGraphRefinementConfiguration to_simple_config(const QuotientGraphRefinementConfiguration &c) {
        SimpleQuotientGraphRefinementConfiguration s("Simple Quotient Graph");
        s.enabled = c.enabled;
        s.max_iteration = c.max_iteration;
        s.min_n_steps = c.min_n_steps;
        s.alpha = c.alpha;
        s.use_preemptive_exit = c.use_preemptive_exit;
        s.use_edge_cut = c.use_edge_cut;
        return s;
    }

    inline SimpleFlowBasedRefinementConfiguration to_simple_config(const FlowBasedRefinementConfiguration &c) {
        SimpleFlowBasedRefinementConfiguration s("Simple Flow Based");
        s.enabled = c.enabled;
        s.max_global_iteration = c.max_global_iteration;
        s.max_local_iteration = c.max_local_iteration;
        s.alpha = c.alpha;
        s.alpha_upper_bound = c.alpha_upper_bound;
        s.alpha_modifier = c.alpha_modifier;
        s.use_closed_vertex_set = c.use_closed_vertex_set;
        s.closed_vertex_sets_repeats = c.closed_vertex_sets_repeats;
        s.use_edge_cut = c.use_edge_cut;
        s.always_include_boundary = c.always_include_boundary;
        return s;
    }
}

#endif // HEIPROMAP_REFINER_CONFIGURATION_H
