// Smooth refinement (Waver). Single boundary vertices move to another block where they have neighbors, if that lowers
// (neighbor cells) * message weight + (send regions, receive regions, values) * their weights + hops of cut edges. This is
// what the group moves cannot reach: a block that touches another through a single vertex loses that neighbor by giving the
// vertex away. Uses WaverRegionLoad for the region and value terms. Option: --smooth-refinement.

#ifndef HEIPROMAP_WAVER_SMOOTH_REFINEMENT_H
#define HEIPROMAP_WAVER_SMOOTH_REFINEMENT_H

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <unordered_map>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../distance_oracles/grid_distance_oracle.h"
#include "../utility/grid_utils.h"
#include "../utility/profiler.h"
#include "waver_region_load.h"

namespace HeiProMap {
    // Hyperparameters of the smooth refinement.
    class WaverSmoothRefinementConfiguration {
    public:
        explicit WaverSmoothRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_rounds = 5;       // sweeps over the boundary vertices; stops earlier once a sweep moves nothing
        f64 hop_weight = 1.0;     // cost of one hop of one cut edge, next to the engine load weights
        f64 min_gain = 1e-6;      // a move must lower the cost by more than this
        f64 gain_cutoff_fraction = 0.0;  // 0.0: replay 100% of speculative moves for best makespan/hop_vol
        WaverRegionLoad::Weights costs; // the engine cost model of the load terms
        u64 threads = 1;
        bool verbose = false;
    };

    // Fast open-addressing hash table for the cut edges between block pairs (pair_key -> count).
    struct WaverCutTable {
        struct Entry {
            u64 key = 0;
            int64_t count = 0;
        };
        std::vector<Entry> table;
        u64 mask = 0;

        void init(size_t expected_elements, const int n_threads = 1) {
            size_t cap = 16;
            while (cap < expected_elements * 2) { cap <<= 1; }
            mask = cap - 1;
            table.resize(cap);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(cap >= 65536 && n_threads > 1)
            for (size_t i = 0; i < cap; ++i) {
                table[i] = {0, 0};
            }
        }

        // Lock-free parallel insert when caller guarantees all keys are unique and non-zero.
        inline void insert_unique_parallel(u64 k, int64_t val) {
            u64 idx = hash(k) & mask;
            while (true) {
                u64 cur = __atomic_load_n(&table[idx].key, __ATOMIC_RELAXED);
                if (cur == 0) {
                    u64 expected = 0;
                    if (__atomic_compare_exchange_n(&table[idx].key, &expected, k, false,
                                                    __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                        table[idx].count = val;
                        return;
                    }
                }
                idx = (idx + 1) & mask;
            }
        }

        // Encodes an unordered block pair (x, y) of k blocks into a non-zero key (0 is the empty sentinel).
        static inline u64 pair_key(const partition_t k, const partition_t x, const partition_t y) {
            const u64 lo = std::min(x, y), hi = std::max(x, y);
            return lo * static_cast<u64>(k) + hi + 1; // +1 ensures key is never 0 (empty sentinel)
        }

        static inline u64 hash(u64 x) {
            x ^= x >> 30;
            x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27;
            x *= 0x94d049bb133111ebULL;
            x ^= x >> 31;
            return x;
        }

        inline int64_t get(u64 k) const {
            u64 idx = hash(k) & mask;
            while (true) {
                if (table[idx].key == k) { return table[idx].count; }
                if (table[idx].key == 0) { return 0; }
                idx = (idx + 1) & mask;
            }
        }

        inline void add(u64 k, int64_t delta) {
            u64 idx = hash(k) & mask;
            while (true) {
                if (table[idx].key == k) {
                    table[idx].count += delta;
                    return;
                }
                if (table[idx].key == 0) {
                    table[idx].key = k;
                    table[idx].count = delta;
                    return;
                }
                idx = (idx + 1) & mask;
            }
        }
    };

    // A move of smooth refinement: vertex u (weight) from block from to block to; delta < 0 is an improvement.
    struct WaverSmoothCandidate {
        vertex_t u;
        partition_t from;
        partition_t to;
        weight_t weight;
        f64 delta; // negative is improvement in smooth
    };

    // A block around a boundary vertex of block a: count edges of the vertex into it, cut_a the cut between a and it,
    // (bx, by) its grid position and dist_a its grid distance to a.
    struct WaverSmoothAround {
        partition_t block = NO_ID;
        int64_t count = 0;
        int64_t cut_a = 0;
        int64_t bx = 0;
        int64_t by = 0;
        f64 dist_a = 0.0;
    };

    // The thread-local scratch of smooth refinement.
    struct WaverSmoothScratch {
        std::vector<WaverSmoothAround> around;
        std::vector<partition_t> touched;
        std::vector<WaverSmoothCandidate> candidates;
    };

    // The cut between each pair of up to 8 blocks around a vertex (filled where at least one of the two has room for
    // it) and which of them have room; use is false (nothing filled) for fewer than 2 or more than 8 blocks around.
    struct WaverSmoothCutCache {
        int64_t cut_bc[8][8];
        bool has_room[8];
        bool use;
    };

    // Orders the candidates by most negative delta (largest gain) first. Ties broken by the vertex (one candidate per
    // vertex and round): the thread-local lists depend on the dynamic schedule, and the greedy commit on the order.
    struct WaverSmoothCandidateOrder {
        bool operator()(const WaverSmoothCandidate &x, const WaverSmoothCandidate &y) const {
            if (x.delta != y.delta) { return x.delta < y.delta; }
            return x.u < y.u;
        }
    };

    // Smooth refinement: single boundary vertices move to another cell where they have neighbors, if that lowers
    //   (neighbor cells) * message weight + (send regions, receive regions, values) * their weights + hops of cut edges.
    class WaverSmoothRefinement {
        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;

    public:
        static void refine(graph_t &g, p_manager_t &p_manager, const GridDistanceOracle &d_oracle,
                           const WaverSmoothRefinementConfiguration &config, MemoryPool *pool = nullptr,
                           const size_t capacity = 0, WaverRegionLoad *ext_tracker = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "refine");
            WaverSmoothRefinement r(g, p_manager, d_oracle, config, pool, capacity, ext_tracker);
            r.run();
        }

    private:
        graph_t &g;
        p_manager_t &p_manager;
        const WaverSmoothRefinementConfiguration &config;
        const int n_threads;
        const partition_t k;
        const int64_t W;       // the width of the grid
        const GridIndex grid;
        // Single shared tracker (read-only during parallel phase 1, mutated sequentially in phase 2)
        WaverRegionLoad local_tracker;
        WaverRegionLoad &tracker;
        // Keep flat CSR of boundary vertices directly (eliminates 862k block_boundary std::vector allocations!)
        // plus a small flat extra_bnd list for newly created boundary vertices between rounds.
        std::vector<size_t> bb_offset;
        std::vector<vertex_t> bb_verts;
        WaverCutTable cut;
        std::vector<WaverSmoothScratch> t_sc;
        // Dedicated touched flags for fast conflict filtering
        std::vector<u32> block_touched_stamp;
        u32 current_block_stamp = 0;
        std::vector<std::pair<partition_t, vertex_t>> extra_bnd;
        std::vector<size_t> extra_off;

        WaverSmoothRefinement(graph_t &t_g, p_manager_t &t_p_manager, const GridDistanceOracle &d_oracle,
                              const WaverSmoothRefinementConfiguration &t_config, MemoryPool *pool,
                              const size_t capacity, WaverRegionLoad *ext_tracker)
            : g(t_g), p_manager(t_p_manager), config(t_config),
              n_threads(std::max(1, static_cast<int>(t_config.threads))), k(t_p_manager.get_k()),
              W(static_cast<int64_t>(d_oracle.current_W())), grid(static_cast<u64>(W)),
              tracker(ext_tracker ? *ext_tracker : local_tracker),
              bb_offset(k + 1, 0), t_sc(n_threads), block_touched_stamp(k, 0) {
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "init_tracker");
                tracker.initialize(g, p_manager, k, config.costs, pool, capacity);
            }
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "build_cut");
                build_boundary();
                build_cut_table();
            }
        }

        /// Returns elapsed milliseconds since `t`.
        static inline f64 elapsed_ms(const std::chrono::steady_clock::time_point t) {
            return std::chrono::duration<f64, std::milli>(std::chrono::steady_clock::now() - t).count();
        }

        /// Sorts and merges thread-local candidate lists into `all_candidates` by descending gain.
        static void sort_candidates_parallel(std::vector<WaverSmoothScratch> &t_sc, const int n_threads,
                                             const size_t total_cands, std::vector<WaverSmoothCandidate> &all_candidates) {
            if (n_threads > 1 && total_cands >= 16384) {
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (int t = 0; t < n_threads; ++t) {
                    std::sort(t_sc[t].candidates.begin(), t_sc[t].candidates.end(), WaverSmoothCandidateOrder());
                }
                std::vector<std::vector<WaverSmoothCandidate>> cur(n_threads);
                for (int t = 0; t < n_threads; ++t) cur[t] = std::move(t_sc[t].candidates);
                while (cur.size() > 1) {
                    const size_t pairs = cur.size() / 2;
                    const size_t next_sz = (cur.size() + 1) / 2;
                    std::vector<std::vector<WaverSmoothCandidate>> nxt(next_sz);
                    #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(pairs)))
                    for (size_t i = 0; i < pairs; ++i) {
                        nxt[i].resize(cur[2 * i].size() + cur[2 * i + 1].size());
                        std::merge(cur[2 * i].begin(), cur[2 * i].end(),
                                   cur[2 * i + 1].begin(), cur[2 * i + 1].end(),
                                   nxt[i].begin(), WaverSmoothCandidateOrder());
                    }
                    if (cur.size() % 2 == 1) { nxt[next_sz - 1] = std::move(cur.back()); }
                    cur = std::move(nxt);
                }
                all_candidates = std::move(cur[0]);
            } else {
                all_candidates.reserve(total_cands);
                for (int t = 0; t < n_threads; ++t) {
                    all_candidates.insert(all_candidates.end(),
                                          std::make_move_iterator(t_sc[t].candidates.begin()),
                                          std::make_move_iterator(t_sc[t].candidates.end()));
                    t_sc[t].candidates.clear();
                }
                std::sort(all_candidates.begin(), all_candidates.end(), WaverSmoothCandidateOrder());
            }
        }

        // Builds the flat CSR of the boundary vertices of every block (bb_offset, bb_verts) in parallel.
        void build_boundary() {
            std::vector<std::vector<size_t>> thread_cnt(n_threads, std::vector<size_t>(k, 0));
            std::vector<char> is_bnd(g.n, 0);
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &local_cnt = thread_cnt[tid];
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g.n; ++u) {
                    const auto cv = tracker.connections(u);
                    const size_t csz = cv.size();
                    if (csz > 1 || (csz == 1 && cv[0].first != p_manager.partition[u])) {
                        is_bnd[u] = 1;
                        ++local_cnt[p_manager.partition[u]];
                    }
                }
            }
            size_t run = 0;
            for (partition_t p = 0; p < k; ++p) {
                bb_offset[p] = run;
                for (int t = 0; t < n_threads; ++t) {
                    const size_t c = thread_cnt[t][p];
                    thread_cnt[t][p] = run;
                    run += c;
                }
            }
            bb_offset[k] = run;
            bb_verts.resize(run);

            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &local_off = thread_cnt[tid];
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g.n; ++u) {
                    if (is_bnd[u]) {
                        bb_verts[local_off[p_manager.partition[u]]++] = u;
                    }
                }
            }
        }

        // Builds the cut table: the number of cut edges between every pair of blocks, from tracker.connections.
        void build_cut_table() {
            // Collect unique (key(x, y), count) pairs (y > x) in parallel directly from tracker.connections(u)
            std::vector<std::vector<std::pair<u64, int64_t>>> t_pairs(n_threads);
            {
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &my_pairs = t_pairs[tid];
                std::vector<int64_t> acc(k, 0);
                std::vector<partition_t> dirty;
                #pragma omp for schedule(dynamic, 64)
                for (partition_t x = 0; x < k; ++x) {
                    const size_t beg = bb_offset[x], end = bb_offset[x + 1];
                    if (beg == end) continue;
                    for (size_t idx = beg; idx < end; ++idx) {
                        const vertex_t u = bb_verts[idx];
                        for (const auto &[y, cnt] : tracker.connections(u)) {
                            if (y > x) {
                                if (acc[y] == 0) dirty.push_back(y);
                                acc[y] += static_cast<int64_t>(cnt);
                            }
                        }
                    }
                    for (const partition_t y : dirty) {
                        my_pairs.emplace_back(WaverCutTable::pair_key(k, x, y), acc[y]);
                        acc[y] = 0;
                    }
                    dirty.clear();
                }
            }

            size_t total_pairs = 0;
            for (int t = 0; t < n_threads; ++t) total_pairs += t_pairs[t].size();
            {
            cut.init(total_pairs + 2048, n_threads);
            #pragma omp parallel num_threads(n_threads) if(total_pairs >= 16384 && n_threads > 1)
            {
                const int tid = omp_get_thread_num();
                if (tid < n_threads) {
                    for (const auto &[k_pair, c] : t_pairs[tid]) {
                        cut.insert_unique_parallel(k_pair, c);
                    }
                    t_pairs[tid].clear();
                }
            }
            if (total_pairs < 16384 || n_threads <= 1) {
                for (int t = 0; t < n_threads; ++t) {
                    for (const auto &[k_pair, c] : t_pairs[t]) {
                        cut.add(k_pair, c);
                    }
                    t_pairs[t].clear();
                }
            }
            }
            }
        }

        // Indexes by block the boundary vertices added in the previous round (extra_bnd, extra_off); returns whether
        // there are any.
        bool index_extra_boundary(const u64 round) {
            if (round > 0 && !extra_bnd.empty()) {
                std::sort(extra_bnd.begin(), extra_bnd.end());
                extra_bnd.erase(std::unique(extra_bnd.begin(), extra_bnd.end()), extra_bnd.end());
                extra_off.assign(k + 1, 0);
                for (const auto &[blk, v] : extra_bnd) { ++extra_off[blk + 1]; }
                for (partition_t p = 0; p < k; ++p) { extra_off[p + 1] += extra_off[p]; }
            } else {
                extra_off.clear();
            }
            return !extra_off.empty();
        }

        // Phase 1: speculates in parallel the best move of every boundary vertex of every block.
        void speculate(const u64 round, const bool has_extra, const u32 prev_block_stamp) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase1");
            #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
            for (u32 a = 0; a < k; ++a) {
                speculate_block(a, round, has_extra, prev_block_stamp, t_sc[omp_get_thread_num()]);
            }
        }

        // The best moves of the boundary vertices of block a (the CSR ones and those added in the previous round).
        void speculate_block(const partition_t a, const u64 round, const bool has_extra, const u32 prev_block_stamp,
                             WaverSmoothScratch &sc) {
            if (p_manager.n_vertices[a] <= 1) return;
            if (g.uniform_v_weights && p_manager.bweights[a] - 1 < p_manager.lmin[a]) return;
            const size_t beg = bb_offset[a], end = bb_offset[a + 1];
            const size_t e_beg = has_extra ? extra_off[a] : 0;
            const size_t e_end = has_extra ? extra_off[a + 1] : 0;
            if (beg == end && e_beg == e_end) return;

            const bool a_touched = (round == 0) || (block_touched_stamp[a] == prev_block_stamp);
            int64_t ax, ay;
            grid.xy(a, ax, ay);

            const size_t total_v = (end - beg) + (e_end - e_beg);
            for (size_t idx = 0; idx < total_v; ++idx) {
                const vertex_t u = (idx < (end - beg)) ? bb_verts[beg + idx] : extra_bnd[e_beg + (idx - (end - beg))].second;
                if (p_manager.partition[u] != a) continue;
                const weight_t w = g.v_weight(u);
                if (!g.uniform_v_weights && p_manager.bweights[a] - w < p_manager.lmin[a]) {
                    continue;
                }
                best_move(u, w, a, ax, ay, a_touched, prev_block_stamp, sc);
            }
        }

        // The move of vertex u (weight w) of block a at (ax, ay) to the block around it that lowers the cost the most
        // (by more than min_gain); appended to sc.candidates if there is one. Only vertices next to a block touched
        // in the previous round (or of such a block, a_touched) are evaluated.
        void best_move(const vertex_t u, const weight_t w, const partition_t a, const int64_t ax, const int64_t ay,
                       const bool a_touched, const u32 prev_block_stamp, WaverSmoothScratch &sc) {
            const WaverRegionLoad::Weights &weights = config.costs;
            int64_t to_a = 0;
            int64_t max_foreign_room = 0;
            const bool any_touched = collect_around(u, w, a, a_touched, prev_block_stamp, sc, to_a, max_foreign_room);
            if (!any_touched || max_foreign_room == 0) return;

            const int64_t deg = static_cast<int64_t>(g.neighborhoods[u + 1] - g.neighborhoods[u]);
            if (cannot_profit(to_a, max_foreign_room, deg)) return;

            fill_around(a, ax, ay, sc);
            WaverSmoothCutCache cache;
            fill_cut_cache(w, sc, cache);

            const size_t n_ar = sc.around.size();
            const f64 max_val = static_cast<f64>(deg) * (weights.send_value + weights.receive_value);
            f64 best_delta = -config.min_gain;
            partition_t best = NO_ID;
            for (size_t ci = 0; ci < n_ar; ++ci) {
                const partition_t b = sc.around[ci].block;
                const int64_t to_b = sc.around[ci].count;
                if (cache.use ? !cache.has_room[ci] : (p_manager.bweights[b] + w > p_manager.lmax[b])) continue;

                f64 delta = move_delta(ci, to_a, sc, cache);

                const f64 delta_internal = weights.local_nnz * static_cast<f64>(2 * (to_b - to_a));
                if (delta + delta_internal - max_val >= best_delta) continue;

                if (!tracker.has_region_tracking()) {
                    delta += tracker.speculative_delta_load(u, a, b, to_a, to_b);
                } else {
                    tracker.clear_dirty();
                    tracker.move(u, a, b);
                    sc.touched = tracker.dirty_blocks();
                    f64 after = 0.0;
                    for (const partition_t x: sc.touched) after += tracker.load(x, 0);
                    tracker.move(u, b, a);
                    f64 before = 0.0;
                    for (const partition_t x: sc.touched) before += tracker.load(x, 0);
                    delta += after - before;
                }

                if (delta < best_delta) {
                    best_delta = delta;
                    best = b;
                }
            }
            if (best != NO_ID) {
                sc.candidates.push_back({u, a, best, w, best_delta});
            }
        }

        // The blocks around u other than its block a, with the edge count of u into each, into sc.around; to_a the edge
        // count into a and max_foreign_room the largest count into a block with room for u (weight w). Returns whether
        // a (a_touched) or one of the blocks around was touched in the previous round.
        bool collect_around(const vertex_t u, const weight_t w, const partition_t a, const bool a_touched,
                            const u32 prev_block_stamp, WaverSmoothScratch &sc, int64_t &to_a, int64_t &max_foreign_room) {
            // Read exact (block, count) directly from tracker.connections(u) (1 cache line vs scanning g.edges_v)
            sc.around.clear();
            bool any_touched = a_touched;
            for (const auto &[c, cnt] : tracker.connections(u)) {
                const int64_t icnt = static_cast<int64_t>(cnt);
                if (c == a) {
                    to_a = icnt;
                } else {
                    if (!any_touched && block_touched_stamp[c] == prev_block_stamp) {
                        any_touched = true;
                    }
                    if (p_manager.bweights[c] + w <= p_manager.lmax[c] && icnt > max_foreign_room) {
                        max_foreign_room = icnt;
                    }
                    sc.around.push_back({c, icnt, 0, 0, 0, 0.0});
                }
            }
            return any_touched;
        }

        // Fast pruning: a vertex (degree deg) whose connection to its own block (to_a) overwhelmingly exceeds
        // any candidate block with room (max_foreign_room), by more than the total degree can overcome in cut savings,
        // cannot profit.
        bool cannot_profit(const int64_t to_a, const int64_t max_foreign_room, const int64_t deg) const {
            const WaverRegionLoad::Weights &weights = config.costs;
            const f64 max_possible_gain = (weights.send_value + weights.receive_value) * deg + 2.0 * weights.message;
            return weights.local_nnz * 2.0 * static_cast<f64>(to_a - max_foreign_room) > max_possible_gain;
        }

        // The cut to a, the grid position and the grid distance to a (at (ax, ay)) of the blocks in sc.around.
        void fill_around(const partition_t a, const int64_t ax, const int64_t ay, WaverSmoothScratch &sc) const {
            for (auto &e: sc.around) {
                e.cut_a = cut.get(WaverCutTable::pair_key(k, a, e.block));
                grid.xy(e.block, e.bx, e.by);
                e.dist_a = grid_distance(ax, ay, e.bx, e.by);
            }
        }

        // For 2 to 8 blocks in sc.around: which have room for weight w, and the symmetric cut(b, c) once per unordered
        // pair (i < j) where at least one has room.
        void fill_cut_cache(const weight_t w, const WaverSmoothScratch &sc, WaverSmoothCutCache &cache) const {
            const size_t n_ar = sc.around.size();
            cache.use = (n_ar >= 2 && n_ar <= 8);
            if (!cache.use) return;
            for (size_t i = 0; i < n_ar; ++i) {
                cache.has_room[i] = (p_manager.bweights[sc.around[i].block] + w <= p_manager.lmax[sc.around[i].block]);
            }
            for (size_t i = 0; i < n_ar; ++i) {
                for (size_t j = i + 1; j < n_ar; ++j) {
                    if (cache.has_room[i] || cache.has_room[j]) {
                        const int64_t c_ij = cut.get(WaverCutTable::pair_key(k, sc.around[i].block, sc.around[j].block));
                        cache.cut_bc[i][j] = c_ij;
                        cache.cut_bc[j][i] = c_ij;
                    }
                }
            }
        }

        // The change of hops and of messages (block pairs with a cut) if the vertex (to_a edges into its block a) moves
        // to block sc.around[ci].
        f64 move_delta(const size_t ci, const int64_t to_a, const WaverSmoothScratch &sc,
                       const WaverSmoothCutCache &cache) const {
            const WaverRegionLoad::Weights &weights = config.costs;
            const size_t n_ar = sc.around.size();
            const auto &cand = sc.around[ci];
            const partition_t b = cand.block;
            const int64_t to_b = cand.count;

            f64 delta = config.hop_weight * cand.dist_a * static_cast<f64>(to_a - to_b);
            int64_t pairs = 0;
            {
                const int64_t before = cand.cut_a, after = before - to_b + to_a;
                pairs += (after > 0) - (before > 0);
            }
            if (n_ar > 1) {
                for (size_t oi = 0; oi < n_ar; ++oi) {
                    if (oi == ci) continue;
                    const auto &other = sc.around[oi];
                    const int64_t n_c = other.count;
                    const int64_t before_a = other.cut_a, after_a = before_a - n_c;
                    const int64_t before_b = cache.use ? cache.cut_bc[ci][oi] : cut.get(WaverCutTable::pair_key(k, b, other.block));
                    const int64_t after_b = before_b + n_c;
                    pairs += (after_a > 0) - (before_a > 0) + (after_b > 0) - (before_b > 0);
                    const f64 d_bc = grid_distance(cand.bx, cand.by, other.bx, other.by);
                    delta += config.hop_weight * static_cast<f64>(n_c) * (d_bc - other.dist_a);
                }
            }
            delta += 2.0 * weights.message * static_cast<f64>(pairs);
            return delta;
        }

        // Greedily applies the candidates (best first) that are still valid and touch no block moved in this round,
        // until the remaining gain falls to the cutoff fraction; returns the number of moves.
        u64 commit_candidates(const std::vector<WaverSmoothCandidate> &all_candidates, const u64 round) {
            f64 total_theoretical_gain = 0.0;
            for (const auto &cand : all_candidates) {
                total_theoretical_gain += -cand.delta;
            }
            const f64 cutoff_threshold = total_theoretical_gain * config.gain_cutoff_fraction;
            f64 remaining_theoretical_gain = total_theoretical_gain;

            const bool need_next_bnd = (round + 1 < config.max_rounds);
            u64 round_moves = 0;

            // If a or best has already been modified in this pass, skip to avoid stale load / cut clashes
            for (const auto &cand : all_candidates) {
                if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain <= cutoff_threshold) {
                    break;
                }
                remaining_theoretical_gain -= -cand.delta;

                if (!candidate_valid(cand)) continue;
                apply_move(cand);
                ++round_moves;
                if (need_next_bnd) {
                    record_boundary(cand.u, cand.from, cand.to);
                }
            }
            return round_moves;
        }

        // Whether both blocks of cand are untouched in this round, u is still in block from and the bounds hold.
        bool candidate_valid(const WaverSmoothCandidate &cand) const {
            const vertex_t u = cand.u;
            const partition_t a = cand.from;
            const partition_t best = cand.to;
            const weight_t w = cand.weight;

            // Fast conflict filter: both blocks must be untouched in this pass
            if (block_touched_stamp[a] == current_block_stamp || block_touched_stamp[best] == current_block_stamp) {
                return false;
            }

            // Validity check: bounds hold
            if (p_manager.partition[u] != a) return false;
            if (p_manager.n_vertices[a] <= 1 || p_manager.bweights[a] - w < p_manager.lmin[a]) return false;
            if (p_manager.bweights[best] + w > p_manager.lmax[best]) return false;
            return true;
        }

        // Moves u of cand from block from to block to: the cut table, the tracker and the partition, and marks both
        // blocks as touched in this round.
        void apply_move(const WaverSmoothCandidate &cand) {
            const vertex_t u = cand.u;
            const partition_t a = cand.from;
            const partition_t best = cand.to;
            auto &sc0 = t_sc[0];

            // Read exact around counts directly from tracker.connections(u)
            sc0.around.clear();
            int64_t to_a = 0;
            for (const auto &[c, cnt] : tracker.connections(u)) {
                if (c == a) {
                    to_a = static_cast<int64_t>(cnt);
                } else {
                    sc0.around.push_back({c, static_cast<int64_t>(cnt), 0, 0, 0, 0.0});
                }
            }

            for (const auto &e: sc0.around) {
                cut.add(WaverCutTable::pair_key(k, a, e.block), -e.count);
            }
            if (to_a > 0) {
                cut.add(WaverCutTable::pair_key(k, best, a), to_a);
            }
            for (const auto &e: sc0.around) {
                if (e.block != best) {
                    cut.add(WaverCutTable::pair_key(k, best, e.block), e.count);
                }
            }

            tracker.move(u, a, best);
            p_manager.move_serial(u, cand.weight, a, best);
            block_touched_stamp[a] = current_block_stamp;
            block_touched_stamp[best] = current_block_stamp;
        }

        // Records u (now in block best) and its neighbors left in block a as boundary vertices for the next round.
        void record_boundary(const vertex_t u, const partition_t a, const partition_t best) {
            extra_bnd.emplace_back(best, u);
            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                const vertex_t v = g.edges_v[j];
                const partition_t pv = p_manager.partition[v];
                if (pv == a) extra_bnd.emplace_back(a, v);
            }
        }

        void run() {
            using clock = std::chrono::steady_clock;
            f64 total_p1_ms = 0.0, total_sort_ms = 0.0, total_p2_ms = 0.0;

            u64 total_moves = 0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                u64 round_moves = 0;
                ++current_block_stamp;

                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].candidates.clear();
                }

                const bool has_extra = index_extra_boundary(round);

                // Phase 1: Parallel speculative exploration across all k blocks
                const u32 prev_block_stamp = current_block_stamp - 1;
                const auto t_p1_start = clock::now();
                speculate(round, has_extra, prev_block_stamp);
                total_p1_ms += elapsed_ms(t_p1_start);

                // Phase 2: Parallel sort + merge by gain descending (most negative delta first), and commit
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase2");
                const auto t_sort_start = clock::now();
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_sc[t].candidates.size();

                std::vector<WaverSmoothCandidate> all_candidates;
                if (total_cands > 0) {
                    sort_candidates_parallel(t_sc, n_threads, total_cands, all_candidates);
                    total_sort_ms += elapsed_ms(t_sort_start);

                    const auto t_p2_start = clock::now();
                    round_moves = commit_candidates(all_candidates, round);
                    total_p2_ms += elapsed_ms(t_p2_start);
                } else {
                    total_sort_ms += elapsed_ms(t_sort_start);
                }
                total_moves += round_moves;
                if (config.verbose) {
                    std::cout << "[smooth] round " << round << ": moved " << round_moves << " vertices" << std::endl;
                }
                if (round_moves == 0) break;
            }
            if (config.verbose) {
                std::cout << "[smooth-breakdown] P1: " << total_p1_ms << "ms, Sort: " << total_sort_ms
                          << "ms, P2: " << total_p2_ms << "ms" << std::endl;
                std::cout << "[smooth] total moves " << total_moves << std::endl;
            }
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_SMOOTH_REFINEMENT_H
