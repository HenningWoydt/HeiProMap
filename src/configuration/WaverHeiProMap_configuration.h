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

#ifndef HEIPROMAP_WAVERHEIPROMAP_CONFIGURATION_H
#define HEIPROMAP_WAVERHEIPROMAP_CONFIGURATION_H

#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "../definitions.h"
#include "../coarsening/global_path_algorithm.h"
#include "../coarsening/heavy_edge_matching.h"
#include "../coarsening/size_constrained_lp.h"
#include "../refinement/waver_long_message_refinement.h"
#include "../refinement/waver_chain_refinement.h"
#include "../refinement/waver_scatter_refinement.h"
#include "../refinement/waver_split_refinement.h"
#include "../refinement/waver_busy_refinement.h"
#include "../refinement/waver_corner_refinement.h"
#include "../refinement/waver_cycle_refinement.h"
#include "../refinement/waver_crowd_refinement.h"
#include "../refinement/waver_shift_refinement.h"
#include "../refinement/waver_smooth_refinement.h"
#include "../refinement/waver_message_refinement.h"
#include "../refinement/waver_sa_refinement.h"
#include "../refinement/waver_swap_refinement.h"
#include "../refinement/waver_link_refinement.h"
#include "../utility/spectral_tracker.h"
#include "../utility/utils.h"

namespace HeiProMap {

    constexpr size_t SpectralPrepartitionerAuto = static_cast<size_t>(-1); // equals SpectralPrepartitioner::kAuto

    enum COARSENING_ALGS {
        COARSENING_ALG_UNDEFINED,
        COARSENING_ALG_GLOBAL_PATHS,
        COARSENING_ALG_SIZE_CONSTRAINED_LP,
        COARSENING_ALG_HEAVY_EDGE
    };

    inline COARSENING_ALGS string_to_coarsening_algorithm(const std::string &str) {
        if (str == "UNDEFINED") return COARSENING_ALG_UNDEFINED;
        if (str == "global-paths") return COARSENING_ALG_GLOBAL_PATHS;
        if (str == "size-constrained-lp") return COARSENING_ALG_SIZE_CONSTRAINED_LP;
        if (str == "heavy-edge") return COARSENING_ALG_HEAVY_EDGE;
        return COARSENING_ALG_UNDEFINED;
    }

    inline std::string coarsening_algorithm_to_string(COARSENING_ALGS alg) {
        switch (alg) {
            case COARSENING_ALG_UNDEFINED:
                return "UNDEFINED";
            case COARSENING_ALG_GLOBAL_PATHS:
                return "global-paths";
            case COARSENING_ALG_SIZE_CONSTRAINED_LP:
                return "size-constrained-lp";
            case COARSENING_ALG_HEAVY_EDGE:
                return "heavy-edge";
            default:
                return "UNDEFINED";
        }
    }

    inline EdgeRatingFunction string_to_edge_rating_function(const std::string &str) {
        if (str == "weight") return EdgeRatingFunction::WEIGHT;
        if (str == "expansion") return EdgeRatingFunction::EXPANSION;
        if (str == "expansion*") return EdgeRatingFunction::EXPANSIONSTAR;
        if (str == "expansion**") return EdgeRatingFunction::EXPANSIONSTARSTAR;
        if (str == "innerouter") return EdgeRatingFunction::INNEROUTER;
        if (str == "message") return EdgeRatingFunction::MESSAGE;
        if (str == "message-sum") return EdgeRatingFunction::MESSAGESUM;
        std::cout << "Error: Invalid rating function '" << str << "'. Allowed values: weight, expansion, expansion*, expansion**, innerouter, message, message-sum" << std::endl;
        exit(EXIT_FAILURE);
    }

    // All settings of Waver-HeiProMap. --config selects a preset (fast, eco, strong, super-strong) that sets the effort
    // related settings; the options of the sections marked "overrides the preset" replace its settings.
    class WaverHeiProMapConfiguration {
    public:
        std::vector<CommandLineOption> options = {
            {"# Input and output", "", "", "", "", false},
            {"--help", "", "Produces the help message", "", "", false},
            {"--graph", "-g", "Filepath to the graph.", "", "", false},
            {"--topology", "-tp", "Filepath to the topology graph for the distance oracle.", "", "", false},
            {"--mapping", "-m", "Output filepath to the generated mapping.", "", "", false},
            {"--config", "-c", "The preset: fast, eco, strong or super-strong (increasing effort). The options of the sections marked \"overrides the preset\" replace its settings.", "", "", false},
            {"--mode", "", "How the mapping is found; the uncoarsening with refinement is the same for both: spectral (spectral Laplacian-RCB placement of the coarsest level; the spectral placement of the finest level is computed independently and replaces the result if it is cheaper) or multilevel (greedy partition of the coarsest level).", "spectral", "", false},

            {"# General", "", "", "", "", false},
            {"--imbalance", "-e", "Allowed imbalance of the PE weights (for example 0.03). It applies to the partition of the input graph into PEs (KaMinPar) and to the final level of the individual input vertices; all coarser levels map one vertex to each PE.", "0.03", "", false},
            {"--coarse-slack", "", "Multilevel mode: on a coarse graph a PE may hold one heaviest vertex above its average weight if --imbalance cannot be met with such heavy vertices (0/1).", "0", "", false},
            {"--kway-start", "", "Multilevel mode: cut the input graph into one block per coarsest PE with KaMinPar (minimum edge cut), map the blocks 1-1 onto the PEs, and coarsen the graph within the blocks, instead of coarsening freely and partitioning the coarsest graph (0/1).", "0", "", false},
            {"--kway-partition-file", "", "With --kway-start: read the k-way partition (one block id per line) from this file instead of calling KaMinPar.", "", "", false},
            {"--min-fill", "", "Multilevel mode: the lowest weight a PE may be refined down to, as a fraction of the average PE weight (for example 0.5). A coarse cell stands for several PEs and keeps that fraction of their total. Without a lower limit the refinement drains PEs to cut messages, and the topology can no longer be uncoarsened in time.", "0.5", "", false},
            {"--seed", "", "Seed for diversifying results (random if not given).", "", "", false},
            {"--threads", "-t", "Number of threads to use across the mapping pipeline.", "1", "", false},
            {"--verbose", "", "Print diagnostics of the multilevel mode: the effect of the level changes, the global split, the diffusion, the relaxation, the windows, smash and repair and the V-cycle (0/1).", "0", "", false},

            {"# Prepartition of the input graph", "", "", "", "", false},
            {"--prepartitioner", "", "Partitioner of the input graph into one block per PE if it has more vertices than PEs: kaminpar or spectral3d (multilevel three-eigenvector spectral embedding cut by recursive coordinate bisection).", "spectral3d", "", false},
            {"--kaminpar-preset", "", "KaMinPar preset used for that partition.", "largek", "", false},
            {"--kaminpar-threads", "", "Threads for the KaMinPar partition (0 = all hardware threads). Independent of --threads.", "0", "", false},

            {"# Spectral embedding", "", "", "", "", false},
            {"--prepartition-rotations", "", "Spectral prepartitioner: turns of the two smoothest vectors tried over a quarter turn (1: no turn); the partition with the smallest cut is kept.", "1", "", false},
            {"--prepartition-dims", "", "Spectral prepartitioner: eigenvectors the cuts use: 1-3 (every cut takes the one with the largest spread of those), 0 (column cuts the smoothest, row cuts the second: blocks line up with the grid, for 2D-like graphs) or auto (0 and 3 compete, the smaller cut wins).", "auto", "", false},
            {"--spectral-rounds", "", "Re-smoothing rounds of the spectral embedding after each prolongation (levels up to --spectral-big-n vertices).", "3", "", false},
            {"--spectral-depth", "", "CG iterations per re-smoothing round (levels up to --spectral-big-n vertices).", "24", "", false},
            {"--spectral-big-rounds", "", "Re-smoothing rounds on levels with more than --spectral-big-n vertices (the prepartitioner of a large input graph).", "1", "", false},
            {"--spectral-big-depth", "", "CG iterations per round on levels with more than --spectral-big-n vertices.", "8", "", false},
            {"--spectral-big-n", "", "Vertex count above which the --spectral-big-* settings apply.", "500000", "", false},

            {"# Communication cost model", "", "", "", "", false},
            {"--alpha-send", "", "Fixed send-side overhead per message (alpha_send).", "100.0", "", false},
            {"--alpha-recv", "", "Fixed receive-side overhead per message (alpha_recv).", "100.0", "", false},
            {"--alpha-link", "", "Fixed per-hop router overhead per message (alpha_link).", "2.0", "", false},
            {"--beta-send", "", "Volume-dependent send overhead per byte (beta_send).", "0.0", "", false},
            {"--beta-recv", "", "Volume-dependent receive overhead per byte (beta_recv).", "8.0", "", false},
            {"--beta-link", "", "Volume-dependent per-hop link cost per byte (beta_link).", "1.0", "", false},

            {"# Engine cost model (busy refinement, smash and the level statistics; cycles of the scheduler's timed model)", "", "", "", "", false},
            {"--engine-send-message", "", "Engine cost of sending one coalesced message.", "383", "", false},
            {"--engine-recv-message", "", "Engine cost of receiving one coalesced message.", "272", "", false},
            {"--engine-send-value", "", "Engine cost of every value in a message sent (a value sent to two PEs is in two messages).", "5.1", "", false},
            {"--engine-recv-value", "", "Engine cost of every value in a message received.", "15.3", "", false},
            {"--engine-local-nnz", "", "Engine cost of every matrix entry whose row and column are on the PE.", "4.5", "", false},
            {"--engine-send-region", "", "Engine cost of every region (contiguous slice) sent; 0 in the fitted model.", "0", "", false},
            {"--engine-recv-region", "", "Engine cost of every region received; 0 in the fitted model.", "0", "", false},

            {"# Corner refinement (overrides the preset)", "", "", "", "", false},
            {"--corner-rounds", "", "Rounds of the corner refinement on the finished mapping: single vertices move (or swap) between neighboring PEs so that the busiest engines get less work, small contacts between PEs shrink until the message is gone (0: off).", "", "", false},
            {"--corner-power", "", "Corner refinement: the engine loads are compared as sum(load^power).", "", "", false},
            {"--corner-tau", "", "Corner refinement: a contact of w cut edges counts as 1 - exp(-w / tau) messages.", "", "", false},
            {"--corner-top", "", "Corner refinement: the share of PEs, busiest first, whose vertices are tried in a round.", "", "", false},
            {"--corner-swap-top", "", "Corner refinement: a swap into a full PE is only tried for this share of the (vertex, PE) pairs whose single move raises the objective least (1: all).", "", "", false},
            {"--corner-pair", "", "Corner refinement: the objective is the sum over message pairs of (load_a + load_b)^power instead of sum(load^power), since a message needs both engines (0/1).", "", "", false},
            {"--corner-swaps", "", "Corner refinement: neighbors in a full PE a vertex may be swapped with.", "", "", false},
            {"--corner-cutoff-fraction", "", "Corner refinement: stop serial commit when remaining theoretical gain drops below this fraction (0.0 to disable).", "0.30", "", false},
            {"--corner-round-gain", "", "Corner refinement: stop when a round lowers the objective by less than this share (0: run all rounds).", "", "", false},
            {"--corner-verbose", "", "Print the statistics of every round of the corner refinement (0/1).", "", "", false},

            {"# Coarsening (overrides the preset)", "", "", "", "", false},
            {"--coarsening-vertices-per-pe", "", "The graph is coarsened to about this many vertices per (coarse) PE.", "", "", false},
            {"--coarsening", "", "Coarsening algorithm (global-paths, size-constrained-lp, heavy-edge).", "", "", false},
            {"--gpa-rating-function", "", "Global-paths coarsening: rating function (weight, expansion, expansion*, expansion**, innerouter, message, message-sum).", "", "", false},
            {"--gpa-random-level", "", "Global-paths coarsening: the coarsening levels below this one use a random matching instead of the rating-based one.", "", "", false},
            {"--gpa-edge-rating-tiebreaking", "", "Global-paths coarsening: also sort the edges of a thread when all its ratings are equal (true/false).", "", "", false},
            {"--gpa-two-hop-threshold", "", "Global-paths coarsening: minimum matched fraction below which two-hop matching is tried.", "", "", false},
            {"--sclp-max-rounds", "", "Size-constrained label propagation coarsening: maximum rounds.", "", "", false},
            {"--sclp-min-threshold", "", "Size-constrained label propagation coarsening: stop when fewer than this fraction of the vertices move.", "", "", false},
            {"--sclp-f", "", "Size-constrained label propagation coarsening: the cluster weight limit is the PE weight limit divided by f.", "", "", false},
            {"--sclp-rating-function", "", "Size-constrained label propagation coarsening: rating function (weight, expansion, expansion*, expansion**, innerouter, message, message-sum).", "", "", false},
            {"--sclp-use-degree-ordering", "", "Size-constrained label propagation coarsening: visit vertices by increasing degree (true/false).", "", "", false},
            {"--hem-rating-function", "", "Heavy-edge matching coarsening: rating function (weight, expansion, expansion*, expansion**, innerouter, message, message-sum).", "", "", false},

            {"# Initial mapping (overrides the preset)", "", "", "", "", false},
            {"--greedy-attempts", "", "Greedy partitions tried on the coarsest level; the best is kept (multilevel mode).", "", "", false},

            {"# Uncoarsening and refinement (overrides the preset)", "", "", "", "", false},
            {"--topology-uncoarsening-factor", "", "While graph levels are left, the topology is only uncoarsened if the graph has at least this many vertices per finer PE on average.", "", "", false},
            {"--message-refinement", "", "Run the message-group refinement on every level, including the individual input vertices (0/1).", "", "", false},
            {"--message-refinement-iterations", "", "Maximum iterations of the message-group refinement on one level.", "", "", false},
            {"--message-cutoff-fraction", "", "Fraction of remaining theoretical gain below which serial commit stops early (0.0 = off).", "", "", false},
            {"--message-verbose", "", "Print the statistics and the time split of every iteration of the message-group refinement (0/1).", "", "", false},
            {"--long-message-padding", "", "Rectangle padding of the long-message swap refinement (0 = off).", "", "", false},
            {"--scatter-refinement", "", "Run the scatter refinement, which spreads a sender group over the receiver and its neighbors, within their room, so that no block is overloaded (0/1). On in the presets, but off in the spectral mode unless set.", "", "", false},
            {"--scatter-rounds", "", "Maximum rounds of the scatter refinement on one level.", "", "", false},
            {"--scatter-cutoff-fraction", "", "Scatter refinement: stop serial commit when remaining theoretical gain drops below this fraction (0.0 to disable).", "0.30", "", false},
            {"--scatter-finest-topology", "", "Run scatter refinement only on the finest topology level (depth == 0) (0/1, default 0).", "", "", false},
            {"--scatter-post-chain-only", "", "Run scatter refinement only after chain refinement, skipping pre-chain pass (0/1, default 0).", "", "", false},
            {"--scatter-verbose", "", "Print the statistics of every round of the scatter refinement (0/1).", "", "", false},
            {"--chain-refinement", "", "Run the chain refinement, which moves a sender group into a block without room for it and passes the overload on along a chain of moves (0/1). On in the presets, but off in the spectral mode unless set.", "", "", false},
            {"--chain-depth", "", "Maximum number of moves in one chain of the chain refinement.", "", "", false},
            {"--chain-rounds", "", "Maximum rounds of the chain refinement on one level.", "", "", false},
            {"--chain-round-gain", "", "Chain refinement: stop when a round gains less than this share of the gain of the first round (0: off).", "", "", false},
            {"--chain-partial", "", "Chain refinement: an overloaded block may also give up only part of a sender group, the vertices tied most closely to the receiving block (0/1).", "", "", false},
            {"--chain-cutoff-fraction", "", "Chain refinement: stop serial commit when remaining theoretical gain drops below this fraction (0.0 to disable).", "0.30", "", false},
            {"--chain-retry", "", "Search chains that clashed in the parallel chain refinement again, serially (0/1, default 1).", "", "", false},
            {"--chain-finest-topology", "", "Run chain refinement only on the finest topology level (depth == 0) (0/1, default 0).", "", "", false},
            {"--chain-verbose", "", "Print the statistics of every round of the chain refinement (0/1).", "", "", false},
            {"--group-split-parts", "", "Run the split refinement, which splits a sender group among up to this many blocks, each vertex going to the block it has the most edge weight to (below 2: off). Off in the presets.", "", "", false},
            {"--group-split-depth", "", "Maximum number of moves that pass the load of overloaded blocks on in the split refinement.", "", "", false},
            {"--group-split-rounds", "", "Maximum rounds of the split refinement on one level.", "", "", false},
            {"--group-split-partial", "", "Split refinement: an overloaded block may also give up only part of a sender group (0/1).", "", "", false},
            {"--group-split-verbose", "", "Print the statistics of every round of the split refinement (0/1).", "", "", false},
            {"--shift-refinement", "", "Multilevel mode: run the shift refinement, which places the blocks of a long message next to each other and shifts the blocks on the way by one cell (0/1).", "", "", false},
            {"--shift-rounds", "", "Maximum rounds of the shift refinement on one level.", "", "", false},
            {"--shift-messages", "", "Shift refinement: the number of longest messages worked on per round.", "", "", false},
            {"--smooth-refinement", "", "Run the smooth refinement, which moves single boundary vertices to lower the neighbor cells, regions and hops (0/1).", "", "", false},
            {"--smooth-rounds", "", "Maximum sweeps of the smooth refinement on one level.", "", "", false},
            {"--smooth-hop-weight", "", "Smooth refinement: cost of one hop of one cut edge.", "", "", false},
            {"--smooth-cutoff-fraction", "", "Smooth refinement: stop serial commit when remaining theoretical gain drops below this fraction (0.0 to disable).", "0.30", "", false},
            {"--smooth-verbose", "", "Print the statistics of every sweep of the smooth refinement (0/1).", "", "", false},
            {"--shift-verbose", "", "Print the statistics of every round of the shift refinement (0/1).", "", "", false},
            {"--crowd-refinement", "", "Multilevel mode: run the crowd refinement, which shortens and separates the bounding boxes of the messages (0/1).", "", "", false},
            {"--crowd-rounds", "", "Maximum rounds of the crowd refinement on one level.", "", "", false},
            {"--crowd-top", "", "Crowd refinement: the share of messages, most crowded first, worked on per round.", "", "", false},
            {"--crowd-cutoff-fraction", "", "Crowd refinement: stop serial commit when remaining theoretical gain drops below this fraction (0.0 to disable).", "0.30", "", false},
            {"--crowd-verbose", "", "Print the statistics of every round of the crowd refinement (0/1).", "", "", false},
            {"--cycle-refinement", "", "Multilevel mode: run the cycle refinement, which moves sender groups around a cycle of blocks so that every block gives one and receives one (0/1).", "", "", false},
            {"--cycle-length", "", "Maximum number of blocks on a cycle of the cycle refinement.", "", "", false},
            {"--cycle-rounds", "", "Maximum rounds of the cycle refinement on one level.", "", "", false},
            {"--cycle-tries", "", "Cycle refinement: first moves tried per block and round.", "", "", false},
            {"--cycle-verbose", "", "Print the statistics of every round of the cycle refinement (0/1).", "", "", false},
            {"--busy-refinement", "", "Run the busy-PE refinement, which moves sender groups away from the blocks with the highest engine load (0/1).", "", "", false},
            {"--busy-rounds", "", "Maximum rounds of the busy-PE refinement on one level.", "", "", false},
            {"--busy-top", "", "Busy-PE refinement: the share of blocks, busiest first, worked on per round.", "", "", false},
            {"--busy-power", "", "Busy-PE refinement: the loads touched by a move are compared as sum(load^power).", "", "", false},
            {"--busy-alpha", "", "Busy-PE refinement: load per message (0: the alpha of the cost model).", "", "", false},
            {"--busy-beta", "", "Busy-PE refinement: load per unit of volume (0: the beta of the cost model).", "", "", false},
            {"--busy-exact", "", "Busy-PE refinement: the load of a block counts its send and receive regions and its values as well as its messages (0/1).", "", "", false},
            {"--busy-patience", "", "Busy-PE refinement: stop after this many rounds in a row that do not lower the max load (0: only when no move is kept).", "", "", false},
            {"--busy-tries", "", "Busy-PE refinement: sender groups tried per busy block and round.", "", "", false},
            {"--busy-chain", "", "Busy-PE refinement (exact load): a sender group may also move to a block without room if that block gives a group back (0/1).", "", "", false},
            {"--busy-wide", "", "Busy-PE refinement: a sender group may also move to any block it has edges to, which can end the message to its receiver (0/1).", "", "", false},
            {"--busy-verbose", "", "Print the statistics of every round of the busy-PE refinement (0/1).", "", "", false},
            {"--swap-radius", "", "Neighborhood radius of the swap refinement (1 = direct neighbors, 0 = off).", "", "", false},
            {"--swap-extended-neighborhood", "", "Also consider the neighborhoods of communication partners for swaps (0/1).", "", "", false},
            {"--max-pe-swaps", "", "Swap refinement, first stage: the most swaps of the contents of two PEs (0: skip the stage; default: no limit).", "", "", false},
            {"--max-group-swaps", "", "Swap refinement, second stage: the most swaps of a sender group of each of two PEs (0: skip the stage, the default).", "", "", false},
            {"--max-vertex-swaps", "", "Swap refinement, third stage: the most swaps of a vertex of each of two PEs (0: skip the stage, the default).", "", "", false},
            {"--link-refinement", "", "Run link-congestion refinement to reduce peak directed 2D mesh link load via targeted PE swaps (0/1).", "", "", false},
            {"--link-threshold", "", "Only run link refinement if initial max link load exceeds this threshold (0: always run when enabled).", "0.0", "", false},
            {"--link-min-ratio", "", "Scale-invariant threshold: only run link refinement while max_link_load / max_endpoint_load >= min_ratio (default 0.75, 0: off).", "0.75", "", false},
            {"--link-passes", "", "Maximum passes of link-congestion refinement.", "4", "", false},
            {"--link-hot-links", "", "Number of highest-load directed links to seed link refinement search.", "32", "", false},
            {"--link-hot-blocks", "", "Maximum number of link-contributing PEs examined per link refinement pass.", "128", "", false},
            {"--link-finest-topology", "", "Run link refinement only on the finest topology level (depth == 0) (0/1, default 1).", "1", "", false},
            {"--link-verbose", "", "Print link-congestion refinement progress (0/1).", "0", "", false},
            {"--annealing-iterations", "", "Number of simulated annealing swap iterations on every level (0 = off).", "0", "", false},
            {"--annealing-radius", "", "Max swap radius of the simulated annealing.", "", "", false},
            {"--smash-rounds", "", "Multilevel mode: rounds of smash and repair on the finished mapping: the windows around the busiest PEs are placed again from scratch and the mapping is repaired; kept if the busiest PE gets less load (0: off).", "", "", false},
            {"--smash-count", "", "Smash and repair: number of busiest PEs smashed per round.", "", "", false},
            {"--smash-radius", "", "Smash and repair: the window reaches this many PEs on every side of the busiest PE.", "", "", false},
            {"--rebalance-verbose", "", "Print for every call of the rebalancer the overload before and after, the vertices it moved and how far, and the message cost (0/1).", "0", "", false},
            {"--rebalance-nearest", "", "Rebalancer: a vertex of an overloaded block whose neighbors have no room goes to the nearest block with room instead of the first one by id (0/1).", "0", "", false},
            {"--level-stats", "", "Multilevel mode: print metrics of the mapping on every level, after the level change and after the refinement (0/1).", "", "", false},
            {"--diffusion-equalize", "", "Multilevel mode: after a level change also pull vertices from above-average into below-average PEs, without regard to the boundary (0/1, default 1).", "", "", false},
            {"--intense-max-n", "", "Multilevel mode: on the finest topology, graphs up to this many vertices use the --intense-* settings of the scatter, chain and split refinements (0: off).", "", "", false},
            {"--intense-depth", "", "Chain and split depth on the intense levels.", "", "", false},
            {"--intense-rounds", "", "Scatter, chain and split rounds on the intense levels.", "", "", false},
            {"--intense-partial", "", "Partial moves on the intense levels (0/1).", "", "", false},
            {"--intense-split", "", "Split parts on the intense levels (below 2: no split).", "", "", false},
            {"--window-rounds", "", "Multilevel mode: rounds of the window re-embedding on every level of the finest topology (0: off).", "", "", false},
            {"--window-size", "", "Window re-embedding: cells per side of a window.", "", "", false},
            {"--window-min-n", "", "Window re-embedding: only on graphs with at least this many vertices.", "", "", false},
            {"--window-max-n", "", "Window re-embedding: only on graphs with at most this many vertices (0: no limit).", "", "", false},
            {"--relax-rounds", "", "Multilevel mode: rounds of the warm-started relaxation on every level of the finest topology (0: off).", "", "", false},
            {"--relax-sweeps", "", "Relaxation: smoothing sweeps of the vertex positions per round.", "", "", false},
            {"--relax-anchor", "", "Relaxation: weight of the pull back to the current cell, relative to the pull of the neighbors.", "", "", false},
            {"--relax-min-n", "", "Relaxation: only on graphs with at least this many vertices.", "", "", false},
            {"--diffusion-rebalance", "", "Multilevel mode: before the rebalancer, move the excess weight of overloaded PEs along the grid by a diffusion flow, one hop at a time, taking the boundary vertices that fit the receiving PE best (0/1).", "", "", false},
            {"--dump-hierarchy", "", "Multilevel mode: write the cluster of every input vertex on every graph level to <prefix>_<level>.txt (level 1 is the first coarse graph).", "", "", false},
            {"--dump-state", "", "Multilevel mode: write the graph, the partition and the parameters of every level to <prefix>_<call>.graph/.meta and <prefix>_<call>_<tag>.part, just before (pre_group) and after (post_group) the scatter, chain and split refinements.", "", "", false},
            {"--spectral-rotations", "", "Multilevel mode: turns of the two smoothest vectors tried in the spectral placement of the coarsest level, evenly over a quarter turn (1: no turn).", "", "", false},
            {"--coarsest-grid-min-k", "", "Multilevel mode: stop coarsening the topology grid once cell count is <= this value (default 64, e.g. 100 for 10x10, 400 for 20x20 on 40x40).", "64", "", false},
            {"--initial-dreamplace", "", "Multilevel mode: run DREAMPlace electrostatic placement on coarsest level / kway quotient as competing initial placement candidate (0/1).", "0", "", false},
            {"--global-split", "", "Multilevel mode: at every topology split also place the whole current graph spectrally onto the finer grid, and keep it if its message cost is lower than that of the local splits (0/1).", "", "", false},
            {"--intermediate-dreamplace", "", "Multilevel mode: at intermediate topology splits, run DREAMPlace electrostatic placement as competing placement candidate (0/1).", "0", "", false},
            {"--terminal-propagation", "", "Multilevel mode: when a coarse PE is split, pull the placement of its vertices towards their neighbors in the neighboring cells (0/1).", "", "", false},
            {"--split-refine-passes", "", "Multilevel mode: right after a coarse PE is split into its child cells, its vertices move between them for up to this many passes while that lowers the message cost, before the next PE is split (0: off).", "0", "", false},
            {"--outlier-elimination", "", "Multilevel mode: on the finest level, eliminate the longest messages (outlier elimination) (0/1, default 1).", "1", "", false},
            {"--busy-long-swap", "", "Multilevel mode: on the finest level, run the targeted swaps of long messages at the busiest PEs (busy long swap) (0/1, default 1).", "1", "", false},
            {"--trace-hash", "", "Multilevel mode: print a hash of each coarse graph and of the mapping after every phase, to find where two runs with the same seed diverge (0/1, default 0).", "0", "", false},
            {"--split-kway", "", "Multilevel mode: the local split of a coarse PE cuts its vertices into one block per child cell with KaMinPar (minimum edge cut) and maps the blocks 1-1 onto the child cells by message cost, including the edges to the outside neighbors, instead of the spectral placement (0/1).", "0", "", false},
            {"--split-partitioner", "", "With --split-kway: the partitioner of the local split: kaminpar, kaffpa-strong or kaffpa-eco.", "kaminpar", "", false},
            {"--fixed-split", "", "Multilevel mode: the local spectral split places the vertices of a coarse PE with the neighbors outside it held fixed at their positions (harmonic coordinates, cut by recursive bisection) instead of the eigenvectors of the cell alone (0/1).", "", "", false},
            {"--vcycle-vertices-per-pe", "", "Multilevel mode: the V-cycle coarsens the graph to about this many vertices per PE.", "", "", false},
            {"--vcycle", "", "Multilevel mode: after the mapping is found, run a V-cycle: coarsen the graph again within the PEs of the current mapping, then uncoarsen with legalization and refinement on every level; the old mapping is kept if the cost does not drop (0/1).", "", "", false},
        };

    public:
        // graph information
        std::string graph_in;
        std::string topology_in;
        std::string mapping_out;
        partition_t k = 0; // run state: the number of PEs of the current topology level (set by the solver)

        f64 imbalance = 0.03;
        f64 min_fill = 0.5;
        bool coarse_slack = false;
        bool kway_start = false;
        std::string kway_partition_file;
        std::string mode = "spectral"; // spectral | multilevel
        std::string prepartitioner = "kaminpar";
        std::string kaminpar_preset = "largek";
        u64 kaminpar_threads = 0;
        u64 seed = 0;
        u64 threads = 1;
        u64 prepartition_rotations = 1;
        size_t prepartition_dims = SpectralPrepartitionerAuto; // see --prepartition-dims
        SpectralSmoothing spectral_smoothing;

        WaverRegionLoad::Weights engine_costs; // the engine cost model, see --engine-*
        WaverCornerRefinementConfiguration waver_corner_refinement_config; // run on the finished mapping

        // communication cost model: Cost(m) = (alpha_send + alpha_recv) + (beta_send + beta_recv)*S(m)
        //                                    + h(m) * alpha_link + h(m) * beta_link * S(m)
        f64 alpha_send = 100.0;
        f64 alpha_recv = 100.0;
        f64 alpha_link =   2.0;
        f64 beta_send  =   0.0;
        f64 beta_recv  =   8.0;
        f64 beta_link  =   1.0;

        // derived convenience accessors
        f64 alpha_end() const { return alpha_send + alpha_recv; }
        f64 beta_end()  const { return beta_send  + beta_recv;  }

        // ---- set by the preset ----
        std::string config_name = "undefined";
        u64 initial_c = 64;          // the graph is coarsened to about initial_c vertices per (coarse) PE
        u64 initial_kappa = 10;      // greedy partitions of the coarsest level
        u64 topo_split_factor = 4;
        bool vcycle = false;
        u64 smash_rounds = 0;   // multilevel: rounds of smash and repair on the finished mapping (0: off)
        u64 smash_count = 10;   // busiest PEs smashed per round
        u64 smash_radius = 1;   // a smashed window reaches this many PEs on every side of the busiest one
        bool rebalance_nearest = false;    // the residual overload goes to the nearest block with room
        bool rebalance_verbose = false;    // print the effect of every call of the rebalancer
        bool verbose = false;              // print the diagnostics of the multilevel mode
        bool level_stats = false;          // multilevel: print metrics of the mapping on every level
        bool diffusion_equalize = true;    // multilevel: the diffusion also equalizes the weights, not only fills empty PEs
        u64 intense_max_n = 0;             // multilevel: graphs up to this size, on the finest topology, merge more intensely
        u64 intense_depth = 3, intense_rounds = 6, intense_split = 3;
        bool intense_partial = true;
        u64 window_rounds = 0, window_size = 3, window_min_n = 0, window_max_n = 0; // multilevel: window re-embedding
        u64 relax_rounds = 0, relax_sweeps = 8, relax_min_n = 0; // multilevel: warm-started relaxation
        f64 relax_anchor = 0.5;
        bool diffusion_rebalance = false;  // multilevel: a diffusion flow on the grid moves the excess weight before the rebalancer
        std::string dump_state;            // multilevel: prefix of the files the state before and after the group refinements is written to
        std::string dump_hierarchy;        // multilevel: prefix of the files the clusters of every level are written to
        u64 spectral_rotations = 1;        // multilevel: turns of the two smoothest vectors tried in the coarsest spectral placement
        u64 coarsest_grid_min_k = 64;      // multilevel: stop coarsening topology when k <= this value
        bool initial_dreamplace = false;   // multilevel: run DREAMPlace electrostatic placement on coarsest level
        bool global_split = false;         // multilevel: a global spectral placement competes with the local splits
        bool intermediate_dreamplace = false; // multilevel: DREAMPlace competes at intermediate topology splits
        u64 split_refine_passes = 0;       // multilevel: passes of vertex moves over the child cells right after a coarse PE is split
        bool outlier_elimination = true;   // multilevel: eliminate the longest messages on the finest level
        bool busy_long_swap = true;        // multilevel: targeted long-message swaps at the busiest PEs on the finest level
        bool trace_hash = false;           // multilevel: print graph/mapping hashes after every phase (determinism debugging)
        std::string split_partitioner = "kaminpar";
        bool split_kway = false;           // multilevel: the local split is a k-way partition and a 1-1 mapping
        bool fixed_split = false;          // multilevel: the split of a coarse cell is computed with the outside neighbors fixed
        bool terminal_propagation = false; // multilevel: the split of a coarse cell is pulled towards the neighbors outside it
        u64 vcycle_c = 8;                 // the V-cycle coarsens the graph to about this many vertices per PE

        // coarsening algorithm
        std::string coarsening_algorithm_string;
        COARSENING_ALGS coarsening_algorithm_id = COARSENING_ALG_UNDEFINED;
        GlobalPathAlgorithmConfiguration global_path_algorithm_config;
        SizeConstrainedLPConfiguration size_constrained_lp_config;
        HeavyEdgeMatchingConfiguration heavy_edge_matching_config;

        // refinement algorithms
        WaverMessageRefinementConfiguration     waver_message_refinement_config     = WaverMessageRefinementConfiguration("Waver Message Refinement");
        WaverSwapRefinementConfiguration        waver_swap_refinement_config        = WaverSwapRefinementConfiguration("Waver Swap Refinement");
        WaverLongMessageRefinementConfiguration waver_long_message_refinement_config = WaverLongMessageRefinementConfiguration("Waver Long Message Refinement");
        WaverShiftRefinementConfiguration       waver_shift_refinement_config       = WaverShiftRefinementConfiguration("Waver Shift Refinement");
        WaverSmoothRefinementConfiguration      waver_smooth_refinement_config      = WaverSmoothRefinementConfiguration("Waver Smooth Refinement");
        WaverCrowdRefinementConfiguration       waver_crowd_refinement_config       = WaverCrowdRefinementConfiguration("Waver Crowd Refinement");
        WaverCycleRefinementConfiguration       waver_cycle_refinement_config       = WaverCycleRefinementConfiguration("Waver Cycle Refinement");
        WaverBusyRefinementConfiguration        waver_busy_refinement_config        = WaverBusyRefinementConfiguration("Waver Busy Refinement");
        WaverScatterRefinementConfiguration     waver_scatter_refinement_config     = WaverScatterRefinementConfiguration("Waver Scatter Refinement");
        WaverChainRefinementConfiguration       waver_chain_refinement_config       = WaverChainRefinementConfiguration("Waver Chain Refinement");
        WaverSplitRefinementConfiguration       waver_split_refinement_config       = WaverSplitRefinementConfiguration("Waver Split Refinement");
        WaverSARefinementConfiguration          waver_sa_refinement_config          = WaverSARefinementConfiguration("Waver Simulated Annealing");
        WaverLinkRefinementConfiguration        waver_link_refinement_config        = WaverLinkRefinementConfiguration("Waver Link Congestion Refinement");

        WaverHeiProMapConfiguration() = default;

        WaverHeiProMapConfiguration(int argc, char *argv[]) {
            // read command lines into vector
            std::vector<std::string> args(argv, argv + argc);

            // check for a help message
            for (int i = 1; i < argc; ++i) {
                if (args[i] == "--help") {
                    print_help_message();
                    exit(EXIT_SUCCESS);
                }
            }

            // read all command line args
            for (int i = 1; i < argc; ++i) {
                for (auto &[large_key, small_key, description, default_val, input, is_set]: options) {
                    if (large_key == args[i] || small_key == args[i]) {
                        if (i + 1 >= argc) {
                            std::cout << "Error: Command Line \"" << args[i] << "\" needs a value!" << std::endl;
                            exit(EXIT_FAILURE);
                        }
                        input = args[i + 1];
                        is_set = true;
                        i += 1;
                        break;
                    }
                }
            }

            graph_in = get("--graph");
            if (is_set("--topology")) { topology_in = get("--topology"); }
            if (is_set("--mapping")) { mapping_out = get("--mapping"); }

            imbalance = std::stod(get("--imbalance"));
            min_fill = std::stod(get("--min-fill"));
            coarse_slack = std::stoull(get("--coarse-slack")) != 0;
            kway_start = std::stoull(get("--kway-start")) != 0;
            if (is_set("--kway-partition-file")) { kway_partition_file = get("--kway-partition-file"); }
            mode = get("--mode");
            if (mode != "spectral" && mode != "multilevel") {
                std::cout << "Error: Invalid --mode '" << mode
                          << "'. Allowed values: spectral, multilevel" << std::endl;
                exit(EXIT_FAILURE);
            }
            prepartitioner = get("--prepartitioner");
            if (prepartitioner != "kaminpar" && prepartitioner != "spectral3d") {
                std::cout << "Error: Invalid --prepartitioner '" << prepartitioner
                          << "'. Allowed values: kaminpar, spectral3d" << std::endl;
                exit(EXIT_FAILURE);
            }
            kaminpar_preset = get("--kaminpar-preset");
            kaminpar_threads = std::stoull(get("--kaminpar-threads"));
            seed = is_set("--seed") ? std::stoull(get("--seed")) : std::random_device{}();
            threads = std::stoull(get("--threads"));

            prepartition_rotations = std::stoull(get("--prepartition-rotations"));
            prepartition_dims = get("--prepartition-dims") == "auto" ? SpectralPrepartitionerAuto
                                                                     : std::stoull(get("--prepartition-dims"));
            spectral_smoothing.rounds = std::stoi(get("--spectral-rounds"));
            spectral_smoothing.depth = std::stoi(get("--spectral-depth"));
            spectral_smoothing.big_rounds = std::stoi(get("--spectral-big-rounds"));
            spectral_smoothing.big_depth = std::stoi(get("--spectral-big-depth"));
            spectral_smoothing.big_n = std::stoull(get("--spectral-big-n"));
            if (spectral_smoothing.rounds < 0 || spectral_smoothing.depth < 1
                || spectral_smoothing.big_rounds < 0 || spectral_smoothing.big_depth < 1) {
                std::cout << "Error: --spectral-rounds and --spectral-big-rounds must be >= 0, "
                          << "--spectral-depth and --spectral-big-depth >= 1" << std::endl;
                exit(EXIT_FAILURE);
            }

            if (is_set("--alpha-send")) alpha_send = std::stod(get("--alpha-send"));
            if (is_set("--alpha-recv")) alpha_recv = std::stod(get("--alpha-recv"));
            if (is_set("--alpha-link")) alpha_link = std::stod(get("--alpha-link"));
            if (is_set("--beta-send"))  beta_send  = std::stod(get("--beta-send"));
            if (is_set("--beta-recv"))  beta_recv  = std::stod(get("--beta-recv"));
            if (is_set("--beta-link"))  beta_link  = std::stod(get("--beta-link"));

            engine_costs.message = std::stod(get("--engine-send-message")) + std::stod(get("--engine-recv-message"));
            engine_costs.send_value = std::stod(get("--engine-send-value"));
            engine_costs.receive_value = std::stod(get("--engine-recv-value"));
            engine_costs.local_nnz = std::stod(get("--engine-local-nnz"));
            engine_costs.send_region = std::stod(get("--engine-send-region"));
            engine_costs.receive_region = std::stod(get("--engine-recv-region"));
            waver_busy_refinement_config.costs = engine_costs;
            waver_smooth_refinement_config.costs = engine_costs;
            waver_smooth_refinement_config.threads = threads;
            waver_swap_refinement_config.threads = threads;
            waver_chain_refinement_config.threads = threads;
            waver_scatter_refinement_config.threads = threads;
            waver_link_refinement_config.threads = threads;
            waver_message_refinement_config.threads = threads;
            waver_crowd_refinement_config.threads = threads;

            if (!is_set("--config")) {
                std::cout << "Error: --config (or -c) must be specified." << std::endl;
                exit(EXIT_FAILURE);
            }
            config_name = get("--config");
            if (config_name == "fast") {
                set_fast();
            } else if (config_name == "eco") {
                set_eco();
            } else if (config_name == "strong") {
                set_strong();
            } else if (config_name == "super-strong") {
                set_super_strong();
            } else {
                std::cout << "Config " << config_name << " not recognized!" << std::endl;
                exit(EXIT_FAILURE);
            }

            // The spectral mode can run the group refinements too, but they gain little there (about 2% makespan in
            // fast, nothing in strong) for 2 to 3 seconds more: they are off unless a command line option asks for them.
            // The busy refinement pays there, mostly on graphs that are not meshes (on 25 synthetic instances fast is
            // 19% and strong 5% better in makespan with it, for 0.1 to 1.4 s on a graph with a million vertices), so it
            // is on in strong, as in the preset, and in fast.
            if (mode == "spectral") {
                waver_scatter_refinement_config.enabled = false;
                waver_chain_refinement_config.enabled = false;
                waver_split_refinement_config.enabled = false;
                if (config_name == "fast") { waver_busy_refinement_config.enabled = true; }
            }
            // The multilevel mode refines from the coarsest level down, where a second and third pass of the message
            // refinement pay off (on the 91M-vertex NASA mesh: 3 iterations -8.8% message cost for 2.2x the refinement
            // time, 10 iterations -12.6% for 3.9x), so fast uses 3. The spectral mode keeps 1.
            if (mode == "multilevel" && config_name == "fast") {
                waver_message_refinement_config.max_iters = 3;
                split_refine_passes = 2;
                waver_corner_refinement_config.enabled = true;
                waver_corner_refinement_config.max_rounds = 3;
                waver_corner_refinement_config.swap_top = 0.2; // swaps into full PEs only where the single move is cheap: -12% time, same makespan
            }

            apply_command_line_overrides();

            // the corner refinement weighs the engine work like the exact load: a message, a cut edge (a value sent and
            // received), an internal edge (two local matrix entries)
            waver_corner_refinement_config.message = engine_costs.message;
            waver_corner_refinement_config.cut_edge = engine_costs.send_value + engine_costs.receive_value;
            waver_corner_refinement_config.internal_edge = 2.0 * engine_costs.local_nnz;
            waver_corner_refinement_config.threads = threads;

            // the message ratings of the coarsening use the costs of the communication model
            global_path_algorithm_config.rating_alpha = static_cast<f32>(alpha_end());
            global_path_algorithm_config.rating_beta = static_cast<f32>(beta_end() + beta_link);

        }

        // The presets differ in how much effort they put in (greedy attempts, refinements, V-cycle) and in the coarsening
        // algorithm settings.

        void set_fast() {
            config_name = "fast";
            initial_c = 64;
            initial_kappa = 10;
            topo_split_factor = 4;
            vcycle = false;

            coarsening_algorithm_string = "global-paths";
            coarsening_algorithm_id = COARSENING_ALG_GLOBAL_PATHS;

            global_path_algorithm_config.rating_function = EdgeRatingFunction::EXPANSIONSTAR;
            global_path_algorithm_config.random_level = 0;
            global_path_algorithm_config.use_edge_rating_tiebreaking = false;
            heavy_edge_matching_config.rating_function = EdgeRatingFunction::EXPANSION;
            size_constrained_lp_config.max_rounds = 5;
            size_constrained_lp_config.min_threshold = 0.05;
            size_constrained_lp_config.f = 32.0;
            size_constrained_lp_config.rating_function = EdgeRatingFunction::WEIGHT;
            size_constrained_lp_config.use_degree_ordering = true;

            waver_message_refinement_config.enabled = true;
            waver_message_refinement_config.max_iters = 1;

            waver_scatter_refinement_config.enabled = true;
            waver_scatter_refinement_config.max_rounds = 1;
            waver_chain_refinement_config.enabled = true;
            waver_chain_refinement_config.max_rounds = 1;
            waver_chain_refinement_config.max_depth = 2;

            waver_smooth_refinement_config.enabled = true;
            waver_smooth_refinement_config.max_rounds = 1;

            waver_busy_refinement_config.enabled = true;
            waver_busy_refinement_config.max_rounds = 1;

            waver_long_message_refinement_config.enabled = false;
            waver_long_message_refinement_config.padding = 2;

            waver_swap_refinement_config.enabled = false;
            waver_swap_refinement_config.radius = 3;
            waver_swap_refinement_config.max_rounds = 3;
            waver_swap_refinement_config.extended = false;

            waver_sa_refinement_config.enabled = false;
            waver_sa_refinement_config.iterations = 1;
            waver_sa_refinement_config.radius = 10;
        }

        void set_eco() {
            config_name = "eco";
            initial_c = 64;
            initial_kappa = 25;
            topo_split_factor = 4;
            vcycle = false;

            waver_message_refinement_config.enabled = true;
            waver_message_refinement_config.max_iters = 10;
            waver_long_message_refinement_config.padding = 1;
            waver_long_message_refinement_config.enabled = false;
            waver_swap_refinement_config.radius = 1;
            waver_swap_refinement_config.enabled = true;
            waver_swap_refinement_config.extended = false;
            waver_sa_refinement_config.iterations = 2000;
            waver_sa_refinement_config.enabled = true;
            waver_sa_refinement_config.radius = 10;

            coarsening_algorithm_string = "global-paths";
            coarsening_algorithm_id = COARSENING_ALG_GLOBAL_PATHS;

            global_path_algorithm_config.rating_function = EdgeRatingFunction::EXPANSIONSTAR;
            global_path_algorithm_config.random_level = 0;
            global_path_algorithm_config.use_edge_rating_tiebreaking = false;
            global_path_algorithm_config.two_hop_threshold = 0.75;
            heavy_edge_matching_config.rating_function = EdgeRatingFunction::EXPANSIONSTAR;
            size_constrained_lp_config.max_rounds = 5;
            size_constrained_lp_config.min_threshold = 0.05;
            size_constrained_lp_config.f = 16.0;
        }

        void set_strong() {
            config_name = "strong";
            initial_c = 64;
            initial_kappa = 50;
            topo_split_factor = 4;
            vcycle = false;

            waver_message_refinement_config.enabled = true;
            waver_message_refinement_config.max_iters = 20;

            waver_scatter_refinement_config.enabled = true;
            waver_scatter_refinement_config.max_rounds = 2;
            waver_chain_refinement_config.enabled = true;
            waver_chain_refinement_config.max_depth = 2;
            waver_chain_refinement_config.max_rounds = 2;  // the third round gains under 10% of the first: 13% less time, same makespan
            waver_busy_refinement_config.enabled = true;
            waver_busy_refinement_config.max_rounds = 20;
            waver_busy_refinement_config.top_fraction = 0.5;
            waver_busy_refinement_config.power = 8.0;
            waver_busy_refinement_config.max_tries = 30;
            waver_busy_refinement_config.patience = 3;   // later rounds rarely lower the max load: 14% less time, same makespan
            waver_busy_refinement_config.exact = true;   // the load of a PE counts its regions and values
            waver_corner_refinement_config.enabled = true;  // single-vertex moves on the finished mapping
            waver_corner_refinement_config.max_rounds = 20;
            waver_corner_refinement_config.top_fraction = 0.3;  // the busiest third of the PEs: most of the gain for a third of the time
            split_kway = true;                           // multilevel: k-way local split (kaffpa eco) of a coarse PE
            split_partitioner = "kaffpa-eco";
            waver_long_message_refinement_config.padding = 1;
            waver_long_message_refinement_config.enabled = false;
            waver_swap_refinement_config.radius = 2;
            waver_swap_refinement_config.enabled = true;
            waver_swap_refinement_config.extended = false;
            waver_sa_refinement_config.iterations = 5000;
            waver_sa_refinement_config.enabled = true;
            waver_sa_refinement_config.radius = 10;

            coarsening_algorithm_string = "global-paths";
            coarsening_algorithm_id = COARSENING_ALG_GLOBAL_PATHS;

            global_path_algorithm_config.rating_function = EdgeRatingFunction::EXPANSIONSTAR;
            global_path_algorithm_config.random_level = 0;
            global_path_algorithm_config.use_edge_rating_tiebreaking = false;
            global_path_algorithm_config.two_hop_threshold = 0.75;
            heavy_edge_matching_config.rating_function = EdgeRatingFunction::EXPANSIONSTAR;
            size_constrained_lp_config.max_rounds = 5;
            size_constrained_lp_config.min_threshold = 0.05;
            size_constrained_lp_config.f = 16.0;
        }

        void set_super_strong() {
            config_name = "super-strong";
            initial_c = 16;
            initial_kappa = 100;
            topo_split_factor = 4;
            vcycle = true;

            waver_message_refinement_config.enabled = true;
            waver_message_refinement_config.max_iters = 50;
            waver_long_message_refinement_config.padding = 1;
            waver_long_message_refinement_config.enabled = false;
            waver_swap_refinement_config.radius = 2;
            waver_swap_refinement_config.enabled = true;
            waver_swap_refinement_config.extended = true;
            waver_sa_refinement_config.iterations = 10000;
            waver_sa_refinement_config.enabled = true;
            waver_sa_refinement_config.radius = 10;

            coarsening_algorithm_string = "global-paths";
            coarsening_algorithm_id = COARSENING_ALG_GLOBAL_PATHS;

            global_path_algorithm_config.random_level = 0;
            size_constrained_lp_config.max_rounds = 5;
            size_constrained_lp_config.min_threshold = 0.10;
            size_constrained_lp_config.f = 8.0;
        }

        /**
         * Gets the entered input as a string.
         *
         * @param var The option in interest.
         * @return The input.
         */
        std::string get(const std::string &var) {
            for (const auto &[large_key, small_key, description, default_val, input, is_set]: options) {
                if (large_key == var || small_key == var) {
                    if (input.empty() && default_val.empty()) {
                        std::cout << "Command Line \"" << var << "\" not set!" << std::endl;
                        exit(EXIT_FAILURE);
                    } else if (input.empty()) {
                        return default_val;
                    }
                    return input;
                }
            }
            std::cout << "Command Line \"" << var << "\" is not an allowed name!" << std::endl;
            exit(EXIT_FAILURE);
        }

        /**
         * Returns whether the option was entered.
         *
         * @param var The option in interest.
         * @return True if the option was entered, false else.
         */
        bool is_set(const std::string &var) {
            for (const auto &[large_key, small_key, description, default_val, input, is_set]: options) {
                if (large_key == var || small_key == var) {
                    return is_set;
                }
            }
            std::cout << "Command Line \"" << var << "\" is not an allowed name!" << std::endl;
            exit(EXIT_FAILURE);
        }

        /**
         * Prints the help message.
         */
        void print_help_message() {
            for (const auto &[large_key, small_key, description, default_val, input, is_set]: options) {
                if (large_key[0] == '#') {
                    std::cout << "\n" << large_key.substr(2) << ":" << std::endl;
                } else if (small_key.empty()) {
                    std::cout << "  " << large_key << " - " << description << std::endl;
                } else {
                    std::cout << "  " << large_key << ", " << small_key << " - " << description << std::endl;
                }
            }
        }

    private:
        // The options of the same names as the preset's settings override the preset.
        void apply_command_line_overrides() {
            if (is_set("--coarsening-vertices-per-pe")) initial_c = std::stoull(get("--coarsening-vertices-per-pe"));
            if (is_set("--greedy-attempts")) initial_kappa = std::stoull(get("--greedy-attempts"));
            if (is_set("--topology-uncoarsening-factor")) topo_split_factor = std::stoull(get("--topology-uncoarsening-factor"));
            if (is_set("--swap-radius")) {
                waver_swap_refinement_config.radius = std::stoull(get("--swap-radius"));
                waver_swap_refinement_config.enabled = waver_swap_refinement_config.radius > 0;
            }
            if (is_set("--max-pe-swaps")) waver_swap_refinement_config.max_pe_swaps = std::stoull(get("--max-pe-swaps"));
            if (is_set("--max-group-swaps")) waver_swap_refinement_config.max_group_swaps = std::stoull(get("--max-group-swaps"));
            if (is_set("--max-vertex-swaps")) waver_swap_refinement_config.max_vertex_swaps = std::stoull(get("--max-vertex-swaps"));
            // a stage asked for on the command line switches the swap refinement on
            if (waver_swap_refinement_config.radius > 0 && (is_set("--max-pe-swaps") || is_set("--max-group-swaps") ||
                                                              is_set("--max-vertex-swaps"))) {
                waver_swap_refinement_config.enabled = true;
            }
            if (is_set("--swap-extended-neighborhood")) waver_swap_refinement_config.extended = std::stoull(get("--swap-extended-neighborhood")) != 0;
            if (is_set("--scatter-refinement")) waver_scatter_refinement_config.enabled = std::stoull(get("--scatter-refinement")) != 0;
            if (is_set("--scatter-rounds")) waver_scatter_refinement_config.max_rounds = std::stoull(get("--scatter-rounds"));
            if (is_set("--scatter-cutoff-fraction")) waver_scatter_refinement_config.gain_cutoff_fraction = std::stod(get("--scatter-cutoff-fraction"));
            if (is_set("--scatter-finest-topology")) waver_scatter_refinement_config.finest_topology = std::stoull(get("--scatter-finest-topology")) != 0;
            if (is_set("--scatter-post-chain-only")) waver_scatter_refinement_config.post_chain_only = std::stoull(get("--scatter-post-chain-only")) != 0;
            if (is_set("--scatter-verbose")) waver_scatter_refinement_config.verbose = std::stoull(get("--scatter-verbose")) != 0;
            if (is_set("--chain-refinement")) waver_chain_refinement_config.enabled = std::stoull(get("--chain-refinement")) != 0;
            if (is_set("--chain-depth")) waver_chain_refinement_config.max_depth = std::stoull(get("--chain-depth"));
            if (is_set("--chain-rounds")) waver_chain_refinement_config.max_rounds = std::stoull(get("--chain-rounds"));
            if (is_set("--chain-round-gain")) waver_chain_refinement_config.min_round_gain = std::stod(get("--chain-round-gain"));
            if (is_set("--chain-partial")) waver_chain_refinement_config.partial = std::stoull(get("--chain-partial")) != 0;
            if (is_set("--chain-cutoff-fraction")) waver_chain_refinement_config.gain_cutoff_fraction = std::stod(get("--chain-cutoff-fraction"));
            if (is_set("--chain-retry")) waver_chain_refinement_config.retry_conflicts = std::stoull(get("--chain-retry")) != 0;
            if (is_set("--chain-finest-topology")) waver_chain_refinement_config.finest_topology = std::stoull(get("--chain-finest-topology")) != 0;
            if (is_set("--chain-verbose")) waver_chain_refinement_config.verbose = std::stoull(get("--chain-verbose")) != 0;
            if (is_set("--group-split-parts")) {
                waver_split_refinement_config.parts = std::stoull(get("--group-split-parts"));
                waver_split_refinement_config.enabled = waver_split_refinement_config.parts >= 2;
            }
            if (is_set("--group-split-depth")) waver_split_refinement_config.max_depth = std::stoull(get("--group-split-depth"));
            if (is_set("--group-split-rounds")) waver_split_refinement_config.max_rounds = std::stoull(get("--group-split-rounds"));
            if (is_set("--group-split-partial")) waver_split_refinement_config.partial = std::stoull(get("--group-split-partial")) != 0;
            if (is_set("--group-split-verbose")) waver_split_refinement_config.verbose = std::stoull(get("--group-split-verbose")) != 0;
            if (is_set("--smooth-refinement")) waver_smooth_refinement_config.enabled = std::stoull(get("--smooth-refinement")) != 0;
            if (is_set("--smooth-rounds")) waver_smooth_refinement_config.max_rounds = std::stoull(get("--smooth-rounds"));
            if (is_set("--smooth-hop-weight")) waver_smooth_refinement_config.hop_weight = std::stod(get("--smooth-hop-weight"));
            if (is_set("--smooth-cutoff-fraction")) waver_smooth_refinement_config.gain_cutoff_fraction = std::stod(get("--smooth-cutoff-fraction"));
            if (is_set("--smooth-verbose")) waver_smooth_refinement_config.verbose = std::stoull(get("--smooth-verbose")) != 0;
            if (is_set("--shift-refinement")) waver_shift_refinement_config.enabled = std::stoull(get("--shift-refinement")) != 0;
            if (is_set("--shift-rounds")) waver_shift_refinement_config.max_rounds = std::stoull(get("--shift-rounds"));
            if (is_set("--shift-messages")) waver_shift_refinement_config.max_messages = std::stoull(get("--shift-messages"));
            if (is_set("--shift-verbose")) waver_shift_refinement_config.verbose = std::stoull(get("--shift-verbose")) != 0;
            if (is_set("--crowd-refinement")) waver_crowd_refinement_config.enabled = std::stoull(get("--crowd-refinement")) != 0;
            if (is_set("--crowd-rounds")) waver_crowd_refinement_config.max_rounds = std::stoull(get("--crowd-rounds"));
            if (is_set("--crowd-top")) waver_crowd_refinement_config.top_fraction = std::stod(get("--crowd-top"));
            if (is_set("--crowd-cutoff-fraction")) waver_crowd_refinement_config.gain_cutoff_fraction = std::stod(get("--crowd-cutoff-fraction"));
            if (is_set("--crowd-verbose")) waver_crowd_refinement_config.verbose = std::stoull(get("--crowd-verbose")) != 0;
            if (is_set("--cycle-refinement")) waver_cycle_refinement_config.enabled = std::stoull(get("--cycle-refinement")) != 0;
            if (is_set("--cycle-length")) waver_cycle_refinement_config.max_length = std::stoull(get("--cycle-length"));
            if (is_set("--cycle-rounds")) waver_cycle_refinement_config.max_rounds = std::stoull(get("--cycle-rounds"));
            if (is_set("--cycle-tries")) waver_cycle_refinement_config.max_tries = std::stoull(get("--cycle-tries"));
            if (is_set("--cycle-verbose")) waver_cycle_refinement_config.verbose = std::stoull(get("--cycle-verbose")) != 0;
            if (is_set("--busy-refinement")) waver_busy_refinement_config.enabled = std::stoull(get("--busy-refinement")) != 0;
            if (is_set("--busy-rounds")) waver_busy_refinement_config.max_rounds = std::stoull(get("--busy-rounds"));
            if (is_set("--busy-top")) waver_busy_refinement_config.top_fraction = std::stod(get("--busy-top"));
            if (is_set("--busy-power")) waver_busy_refinement_config.power = std::stod(get("--busy-power"));
            if (is_set("--busy-alpha")) waver_busy_refinement_config.alpha = std::stod(get("--busy-alpha"));
            if (is_set("--busy-beta")) waver_busy_refinement_config.beta = std::stod(get("--busy-beta"));
            if (is_set("--busy-exact")) waver_busy_refinement_config.exact = std::stoull(get("--busy-exact")) != 0;
            if (is_set("--busy-patience")) waver_busy_refinement_config.patience = std::stoull(get("--busy-patience"));
            if (is_set("--busy-tries")) waver_busy_refinement_config.max_tries = std::stoull(get("--busy-tries"));
            if (is_set("--corner-rounds")) {
                waver_corner_refinement_config.max_rounds = std::stoull(get("--corner-rounds"));
                waver_corner_refinement_config.enabled = waver_corner_refinement_config.max_rounds > 0;
            }
            if (is_set("--corner-power")) waver_corner_refinement_config.power = std::stod(get("--corner-power"));
            if (is_set("--corner-tau")) waver_corner_refinement_config.tau = std::stod(get("--corner-tau"));
            if (is_set("--corner-top")) waver_corner_refinement_config.top_fraction = std::stod(get("--corner-top"));
            if (is_set("--corner-swap-top")) waver_corner_refinement_config.swap_top = std::stod(get("--corner-swap-top"));
            if (is_set("--corner-pair")) waver_corner_refinement_config.pair_objective = std::stoull(get("--corner-pair")) != 0;
            if (is_set("--corner-swaps")) waver_corner_refinement_config.swap_tries = std::stoull(get("--corner-swaps"));
            if (is_set("--corner-cutoff-fraction")) waver_corner_refinement_config.gain_cutoff_fraction = std::stod(get("--corner-cutoff-fraction"));
            if (is_set("--corner-round-gain")) waver_corner_refinement_config.round_gain = std::stod(get("--corner-round-gain"));
            if (is_set("--corner-verbose")) waver_corner_refinement_config.verbose = std::stoull(get("--corner-verbose")) != 0;
            if (is_set("--busy-chain")) waver_busy_refinement_config.chain = std::stoull(get("--busy-chain")) != 0;
            if (is_set("--busy-wide")) waver_busy_refinement_config.wide = std::stoull(get("--busy-wide")) != 0;
            if (is_set("--busy-verbose")) waver_busy_refinement_config.verbose = std::stoull(get("--busy-verbose")) != 0;
            if (is_set("--long-message-padding")) {
                waver_long_message_refinement_config.padding = std::stoull(get("--long-message-padding"));
                waver_long_message_refinement_config.enabled = waver_long_message_refinement_config.padding > 0;
            }
            if (is_set("--annealing-iterations")) {
                waver_sa_refinement_config.iterations = std::stoull(get("--annealing-iterations"));
                waver_sa_refinement_config.enabled = waver_sa_refinement_config.iterations > 0;
            }
            if (is_set("--annealing-radius")) waver_sa_refinement_config.radius = std::stoull(get("--annealing-radius"));
            if (is_set("--message-refinement")) waver_message_refinement_config.enabled = std::stoull(get("--message-refinement")) != 0;
            if (is_set("--message-refinement-iterations")) waver_message_refinement_config.max_iters = std::stoull(get("--message-refinement-iterations"));
            if (is_set("--message-cutoff-fraction")) waver_message_refinement_config.gain_cutoff_fraction = std::stod(get("--message-cutoff-fraction"));
            if (is_set("--message-verbose")) waver_message_refinement_config.verbose = std::stoull(get("--message-verbose")) != 0;
            if (is_set("--link-refinement")) waver_link_refinement_config.enabled = std::stoull(get("--link-refinement")) != 0;
            if (is_set("--link-threshold")) waver_link_refinement_config.min_threshold = std::stod(get("--link-threshold"));
            if (is_set("--link-min-ratio")) waver_link_refinement_config.min_ratio = std::stod(get("--link-min-ratio"));
            if (is_set("--link-passes")) waver_link_refinement_config.max_passes = std::stoull(get("--link-passes"));
            if (is_set("--link-hot-links")) waver_link_refinement_config.hot_links = std::stoull(get("--link-hot-links"));
            if (is_set("--link-hot-blocks")) waver_link_refinement_config.hot_blocks = std::stoull(get("--link-hot-blocks"));
            if (is_set("--link-finest-topology")) waver_link_refinement_config.finest_topology = std::stoull(get("--link-finest-topology")) != 0;
            if (is_set("--link-verbose")) waver_link_refinement_config.verbose = std::stoull(get("--link-verbose")) != 0;
            if (is_set("--smash-rounds")) smash_rounds = std::stoull(get("--smash-rounds"));
            if (is_set("--smash-count")) smash_count = std::stoull(get("--smash-count"));
            if (is_set("--smash-radius")) smash_radius = std::stoull(get("--smash-radius"));
            if (is_set("--rebalance-nearest")) rebalance_nearest = std::stoull(get("--rebalance-nearest")) != 0;
            if (is_set("--rebalance-verbose")) rebalance_verbose = std::stoull(get("--rebalance-verbose")) != 0;
            if (is_set("--verbose")) verbose = std::stoull(get("--verbose")) != 0;
            if (is_set("--level-stats")) level_stats = std::stoull(get("--level-stats")) != 0;
            if (is_set("--diffusion-equalize")) diffusion_equalize = std::stoull(get("--diffusion-equalize")) != 0;
            if (is_set("--intense-max-n")) intense_max_n = std::stoull(get("--intense-max-n"));
            if (is_set("--intense-depth")) intense_depth = std::stoull(get("--intense-depth"));
            if (is_set("--intense-rounds")) intense_rounds = std::stoull(get("--intense-rounds"));
            if (is_set("--intense-partial")) intense_partial = std::stoull(get("--intense-partial")) != 0;
            if (is_set("--intense-split")) intense_split = std::stoull(get("--intense-split"));
            if (is_set("--window-rounds")) window_rounds = std::stoull(get("--window-rounds"));
            if (is_set("--window-size")) window_size = std::stoull(get("--window-size"));
            if (is_set("--window-min-n")) window_min_n = std::stoull(get("--window-min-n"));
            if (is_set("--window-max-n")) window_max_n = std::stoull(get("--window-max-n"));
            if (is_set("--relax-rounds")) relax_rounds = std::stoull(get("--relax-rounds"));
            if (is_set("--relax-sweeps")) relax_sweeps = std::stoull(get("--relax-sweeps"));
            if (is_set("--relax-anchor")) relax_anchor = std::stod(get("--relax-anchor"));
            if (is_set("--relax-min-n")) relax_min_n = std::stoull(get("--relax-min-n"));
            if (is_set("--diffusion-rebalance")) diffusion_rebalance = std::stoull(get("--diffusion-rebalance")) != 0;
            if (is_set("--dump-hierarchy")) dump_hierarchy = get("--dump-hierarchy");
            if (is_set("--dump-state")) dump_state = get("--dump-state");
            if (is_set("--spectral-rotations")) spectral_rotations = std::stoull(get("--spectral-rotations"));
            if (is_set("--coarsest-grid-min-k")) coarsest_grid_min_k = std::stoull(get("--coarsest-grid-min-k"));
            if (is_set("--initial-dreamplace")) initial_dreamplace = std::stoull(get("--initial-dreamplace")) != 0;
            if (is_set("--global-split")) global_split = std::stoull(get("--global-split")) != 0;
            if (is_set("--intermediate-dreamplace")) intermediate_dreamplace = std::stoull(get("--intermediate-dreamplace")) != 0;
            if (is_set("--split-refine-passes")) split_refine_passes = std::stoull(get("--split-refine-passes"));
            if (is_set("--outlier-elimination")) outlier_elimination = std::stoull(get("--outlier-elimination")) != 0;
            if (is_set("--busy-long-swap")) busy_long_swap = std::stoull(get("--busy-long-swap")) != 0;
            if (is_set("--trace-hash")) trace_hash = std::stoull(get("--trace-hash")) != 0;
            if (is_set("--split-partitioner")) {
                split_partitioner = get("--split-partitioner");
                if (split_partitioner != "kaminpar" && split_partitioner != "kaffpa-strong" && split_partitioner != "kaffpa-eco") {
                    std::cout << "Error: Invalid --split-partitioner '" << split_partitioner << "'" << std::endl;
                    exit(EXIT_FAILURE);
                }
            }
            if (is_set("--split-kway")) split_kway = std::stoull(get("--split-kway")) != 0;
            if (is_set("--fixed-split")) fixed_split = std::stoull(get("--fixed-split")) != 0;
            if (is_set("--terminal-propagation")) terminal_propagation = std::stoull(get("--terminal-propagation")) != 0;
            if (is_set("--vcycle-vertices-per-pe")) vcycle_c = std::stoull(get("--vcycle-vertices-per-pe"));
            if (is_set("--vcycle")) vcycle = std::stoull(get("--vcycle")) != 0;

            if (is_set("--coarsening")) {
                coarsening_algorithm_string = get("--coarsening");
                coarsening_algorithm_id = string_to_coarsening_algorithm(coarsening_algorithm_string);
            }

            // GPA
            if (is_set("--gpa-rating-function")) {
                global_path_algorithm_config.rating_function = string_to_edge_rating_function(get("--gpa-rating-function"));
            }
            if (is_set("--gpa-random-level")) {
                global_path_algorithm_config.random_level = std::stoull(get("--gpa-random-level"));
            }
            if (is_set("--gpa-edge-rating-tiebreaking")) {
                std::string val = get("--gpa-edge-rating-tiebreaking");
                global_path_algorithm_config.use_edge_rating_tiebreaking = (val == "true" || val == "1");
            }
            if (is_set("--gpa-two-hop-threshold")) {
                global_path_algorithm_config.two_hop_threshold = std::stod(get("--gpa-two-hop-threshold"));
            }

            // SCLP
            if (is_set("--sclp-max-rounds")) {
                size_constrained_lp_config.max_rounds = std::stoull(get("--sclp-max-rounds"));
            }
            if (is_set("--sclp-min-threshold")) {
                size_constrained_lp_config.min_threshold = std::stod(get("--sclp-min-threshold"));
            }
            if (is_set("--sclp-f")) {
                size_constrained_lp_config.f = std::stod(get("--sclp-f"));
            }
            if (is_set("--sclp-rating-function")) {
                size_constrained_lp_config.rating_function = string_to_edge_rating_function(get("--sclp-rating-function"));
            }
            if (is_set("--sclp-use-degree-ordering")) {
                std::string val = get("--sclp-use-degree-ordering");
                size_constrained_lp_config.use_degree_ordering = (val == "true" || val == "1");
            }

            // HEM
            if (is_set("--hem-rating-function")) {
                heavy_edge_matching_config.rating_function = string_to_edge_rating_function(get("--hem-rating-function"));
            }
        }
    };
}

#endif //HEIPROMAP_WAVERHEIPROMAP_CONFIGURATION_H
