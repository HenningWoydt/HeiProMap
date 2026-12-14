// Smooth refinement (Waver). Single boundary vertices move to another block where they have neighbors, if that lowers
// (neighbor cells) * message weight + (send regions, receive regions, values) * their weights + hops of cut edges. This is
// what the group moves cannot reach: a block that touches another through a single vertex loses that neighbor by giving the
// vertex away. Uses WaverRegionLoad for the region and value terms. Option: --smooth-refinement.

#ifndef HEIPROMAP_WAVER_SMOOTH_REFINEMENT_H
#define HEIPROMAP_WAVER_SMOOTH_REFINEMENT_H

#include <algorithm>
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

    // Smooth refinement: single boundary vertices move to another cell where they have neighbors, if that lowers
    //   (neighbor cells) * message weight + (send regions, receive regions, values) * their weights + hops of cut edges.
    class WaverSmoothRefinement {
        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;

        // Fast open-addressing hash table for cut edges between blocks (u64 key -> int64_t count)
        struct FastCutTable {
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

    public:
        template<typename DistanceOracleT>
        static void refine(graph_t &g, p_manager_t &p_manager, const DistanceOracleT &d_oracle,
                           const WaverSmoothRefinementConfiguration &config, MemoryPool *pool = nullptr,
                           const size_t capacity = 0, WaverRegionLoad *ext_tracker = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            if (n_threads <= 1) {
                refine_sequential(g, p_manager, d_oracle, config, pool, capacity, ext_tracker);
                return;
            }
            refine_parallel(g, p_manager, d_oracle, config, n_threads, pool, capacity, ext_tracker);
        }

    private:
        struct CandidateMove {
            vertex_t u;
            partition_t from;
            partition_t to;
            weight_t weight;
            f64 delta; // negative is improvement in smooth
        };

        struct AroundEntry {
            partition_t block = NO_ID;
            int64_t count = 0;
            int64_t cut_a = 0;
            int64_t bx = 0;
            int64_t by = 0;
            f64 dist_a = 0.0;
        };

        struct ThreadScratch {
            std::vector<AroundEntry> around;
            std::vector<partition_t> touched;
            std::vector<CandidateMove> candidates;
        };

        /// Encodes an unordered block pair (x, y) into a non-zero 64-bit FastCutTable key.
        static inline u64 pair_key(const partition_t k, const partition_t x, const partition_t y) {
            const u64 lo = std::min(x, y), hi = std::max(x, y);
            return lo * static_cast<u64>(k) + hi + 1; // +1 ensures key is never 0 (empty sentinel)
        }

        /// Computes 2D grid coordinates (x, y) for PE `p` using precomputed Barrett reciprocal `inv_W`.
        static inline void grid_xy(const partition_t p, const int64_t W, const u64 inv_W, int64_t &x, int64_t &y) {
            if (__builtin_expect(W >= 2 && p < (partition_t{1} << 32), 1)) {
                const u64 ry = static_cast<u64>((static_cast<__uint128_t>(p) * inv_W) >> 64);
                y = static_cast<int64_t>(ry);
                x = static_cast<int64_t>(p) - y * W;
            } else {
                y = static_cast<int64_t>(p) / W;
                x = static_cast<int64_t>(p) - y * W;
            }
        }

        /// Returns Manhattan distance between PE `p` and PE `q` on a grid of width `W`.
        static inline f64 grid_dist(const partition_t p, const partition_t q, const int64_t W) {
            const int64_t dx = static_cast<int64_t>(p) % W - static_cast<int64_t>(q) % W;
            const int64_t dy = static_cast<int64_t>(p) / W - static_cast<int64_t>(q) / W;
            return static_cast<f64>((dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy));
        }

        /// Returns elapsed milliseconds since `t`.
        static inline f64 elapsed_ms(const std::chrono::steady_clock::time_point t) {
            return std::chrono::duration<f64, std::milli>(std::chrono::steady_clock::now() - t).count();
        }

        /// Comparator ordering CandidateMove by most negative delta (largest gain) first.
        static inline bool cmp_candidate_gain(const CandidateMove &x, const CandidateMove &y) {
            return x.delta < y.delta;
        }

        /// Builds a flat CSR of boundary vertices per block in parallel, eliminating k per-block vectors.
        static void build_boundary_csr(const graph_t &g, const p_manager_t &p_manager, const WaverRegionLoad &tracker,
                                       const partition_t k, const int n_threads,
                                       std::vector<size_t> &bb_offset, std::vector<vertex_t> &bb_verts) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "build_bb");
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

        /// Populates `cut` with exact cut-edge counts for all unordered block pairs in parallel.
        static void build_cut_table(const WaverRegionLoad &tracker, const partition_t k, const int n_threads,
                                    const std::vector<size_t> &bb_offset, const std::vector<vertex_t> &bb_verts,
                                    FastCutTable &cut) {
            std::vector<std::vector<std::pair<u64, int64_t>>> t_pairs(n_threads);
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "collect_cut");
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
                            my_pairs.emplace_back(pair_key(k, x, y), acc[y]);
                            acc[y] = 0;
                        }
                        dirty.clear();
                    }
                }
            }

            size_t total_pairs = 0;
            for (int t = 0; t < n_threads; ++t) total_pairs += t_pairs[t].size();
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "init_cut_table");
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

        /// Sorts and merges thread-local candidate lists into `all_candidates` by descending gain.
        static void sort_candidates_parallel(std::vector<ThreadScratch> &t_sc, const int n_threads,
                                             const size_t total_cands, std::vector<CandidateMove> &all_candidates) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase2_sort");
            if (n_threads > 1 && total_cands >= 16384) {
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (int t = 0; t < n_threads; ++t) {
                    std::sort(t_sc[t].candidates.begin(), t_sc[t].candidates.end(), cmp_candidate_gain);
                }
                std::vector<std::vector<CandidateMove>> cur(n_threads);
                for (int t = 0; t < n_threads; ++t) cur[t] = std::move(t_sc[t].candidates);
                while (cur.size() > 1) {
                    const size_t pairs = cur.size() / 2;
                    const size_t next_sz = (cur.size() + 1) / 2;
                    std::vector<std::vector<CandidateMove>> nxt(next_sz);
                    #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(pairs)))
                    for (size_t i = 0; i < pairs; ++i) {
                        nxt[i].resize(cur[2 * i].size() + cur[2 * i + 1].size());
                        std::merge(cur[2 * i].begin(), cur[2 * i].end(),
                                   cur[2 * i + 1].begin(), cur[2 * i + 1].end(),
                                   nxt[i].begin(), cmp_candidate_gain);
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
                std::sort(all_candidates.begin(), all_candidates.end(), cmp_candidate_gain);
            }
        }

        template<typename DistanceOracleT>
        static void refine_sequential(graph_t &g, p_manager_t &p_manager, const DistanceOracleT &d_oracle,
                                      const WaverSmoothRefinementConfiguration &config, MemoryPool *pool = nullptr,
                                      const size_t capacity = 0, WaverRegionLoad *ext_tracker = nullptr) {
            const partition_t k = p_manager.get_k();
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            const WaverRegionLoad::Weights &weights = config.costs;

            WaverRegionLoad local_tracker;
            WaverRegionLoad &tracker = ext_tracker ? *ext_tracker : local_tracker;
            tracker.initialize(g, p_manager, k, weights, pool, capacity);

            FastCutTable cut;
            size_t estimated_cut_pairs = 0;
            std::vector<vertex_t> boundary_vertices;
            boundary_vertices.reserve(g.n / 4);

            for (vertex_t u = 0; u < g.n; ++u) {
                const partition_t x = p_manager.partition[u];
                bool is_boundary = false;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t y = p_manager.partition[g.edges_v[j]];
                    if (y != x) {
                        is_boundary = true;
                        if (y > x) { ++estimated_cut_pairs; }
                    }
                }
                if (is_boundary) {
                    boundary_vertices.push_back(u);
                }
            }

            cut.init(estimated_cut_pairs + 1024);
            for (const vertex_t u: boundary_vertices) {
                const partition_t x = p_manager.partition[u];
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t y = p_manager.partition[g.edges_v[j]];
                    if (y > x) { cut.add(pair_key(k, x, y), 1); }
                }
            }

            std::vector<AroundEntry> around;
            std::vector<partition_t> touched;
            std::vector<vertex_t> next_boundary;
            std::vector<char> is_in_boundary(g.n, 0);
            for (const vertex_t u: boundary_vertices) { is_in_boundary[u] = 1; }

            u64 total_moves = 0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                u64 moves = 0;
                next_boundary.clear();

                for (const vertex_t u: boundary_vertices) {
                    const partition_t a = p_manager.partition[u];
                    const weight_t w = g.v_weight(u);
                    if (p_manager.n_vertices[a] <= 1 || p_manager.bweights[a] - w < p_manager.lmin[a]) {
                        next_boundary.push_back(u);
                        continue;
                    }

                    around.clear();
                    int64_t to_a = 0;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t c = p_manager.partition[g.edges_v[j]];
                        if (c == a) {
                            ++to_a;
                            continue;
                        }
                        bool found = false;
                        for (auto &e: around) {
                            if (e.block == c) {
                                ++e.count;
                                found = true;
                                break;
                            }
                        }
                        if (!found) {
                            around.push_back({c, 1, 0, 0, 0, 0.0});
                        }
                    }
                    if (around.empty()) {
                        is_in_boundary[u] = 0;
                        continue;
                    }

                    for (auto &e: around) {
                        e.cut_a = cut.get(pair_key(k, a, e.block));
                        e.dist_a = grid_dist(a, e.block, W);
                    }

                    f64 best_delta = -config.min_gain;
                    partition_t best = NO_ID;
                    for (const auto &cand: around) {
                        const partition_t b = cand.block;
                        const int64_t to_b = cand.count;
                        if (p_manager.bweights[b] + w > p_manager.lmax[b]) { continue; }
                        f64 delta = 0.0;
                        int64_t pairs = 0;
                        {
                            const int64_t before = cand.cut_a, after = before - to_b + to_a;
                            pairs += (after > 0) - (before > 0);
                            delta += config.hop_weight * cand.dist_a * static_cast<f64>(to_a - to_b);
                        }
                        for (const auto &other: around) {
                            if (other.block == b) { continue; }
                            const partition_t c = other.block;
                            const int64_t n_c = other.count;
                            const int64_t before_a = other.cut_a, after_a = before_a - n_c;
                            const int64_t before_b = cut.get(pair_key(k, b, c)), after_b = before_b + n_c;
                            pairs += (after_a > 0) - (before_a > 0) + (after_b > 0) - (before_b > 0);
                            delta += config.hop_weight * static_cast<f64>(n_c) * (grid_dist(b, c, W) - other.dist_a);
                        }
                        delta += 2.0 * weights.message * static_cast<f64>(pairs);

                        const f64 delta_internal = weights.local_nnz * static_cast<f64>(2 * (to_b - to_a));
                        const f64 max_value_savings = static_cast<f64>(g.neighborhoods[u + 1] - g.neighborhoods[u]) * (weights.send_value + weights.receive_value);
                        if (delta + delta_internal - max_value_savings >= best_delta) {
                            continue;
                        }

                        tracker.clear_dirty();
                        tracker.move(u, a, b);
                        touched = tracker.dirty_blocks();
                        f64 after = 0.0;
                        for (const partition_t x: touched) { after += tracker.load(x, 0); }
                        tracker.move(u, b, a);
                        f64 before = 0.0;
                        for (const partition_t x: touched) { before += tracker.load(x, 0); }
                        delta += after - before;

                        if (delta < best_delta) {
                            best_delta = delta;
                            best = b;
                        }
                    }
                    if (best == NO_ID) {
                        next_boundary.push_back(u);
                        continue;
                    }

                    for (const auto &e: around) {
                        cut.add(pair_key(k, a, e.block), -e.count);
                    }
                    if (to_a > 0) {
                        cut.add(pair_key(k, best, a), to_a);
                    }
                    for (const auto &e: around) {
                        if (e.block != best) {
                            cut.add(pair_key(k, best, e.block), e.count);
                        }
                    }
                    tracker.move(u, a, best);
                    p_manager.move_serial(u, w, a, best);
                    ++moves;

                    next_boundary.push_back(u);
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        if (!is_in_boundary[v]) {
                            is_in_boundary[v] = 1;
                            next_boundary.push_back(v);
                        }
                    }
                }
                total_moves += moves;
                boundary_vertices = std::move(next_boundary);
                if (config.verbose) {
                    std::cout << "[smooth] round " << round << ": moved " << moves << " vertices" << std::endl;
                }
                if (moves == 0) { break; }
            }
            if (config.verbose) { std::cout << "[smooth] total moves " << total_moves << std::endl; }
        }

        template<typename DistanceOracleT>
        static void refine_parallel(graph_t &g, p_manager_t &p_manager, const DistanceOracleT &d_oracle,
                                    const WaverSmoothRefinementConfiguration &config, const int n_threads,
                                    MemoryPool *pool = nullptr, const size_t capacity = 0,
                                    WaverRegionLoad *ext_tracker = nullptr) {
            const partition_t k = p_manager.get_k();
            const int64_t W = static_cast<int64_t>(d_oracle.current_W());
            const WaverRegionLoad::Weights &weights = config.costs;

            // Single shared tracker (read-only during parallel phase 1, mutated sequentially in phase 2)
            WaverRegionLoad local_tracker;
            WaverRegionLoad &tracker = ext_tracker ? *ext_tracker : local_tracker;
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "init_tracker");
                tracker.initialize(g, p_manager, k, weights, pool, capacity);
            }

            const u64 inv_W = (W >= 2)
                                  ? static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(W) - 1) /
                                                     static_cast<__uint128_t>(W))
                                  : 0;

            // Keep flat CSR of boundary vertices directly (eliminates 862k block_boundary std::vector allocations!)
            // plus a small flat extra_bnd list for newly created boundary vertices between rounds.
            std::vector<size_t> bb_offset(k + 1, 0);
            std::vector<vertex_t> bb_verts;
            FastCutTable cut;
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "build_cut");
                {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "build_bb");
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

                // Collect unique (key(x, y), count) pairs (y > x) in parallel directly from tracker.connections(u)
                std::vector<std::vector<std::pair<u64, int64_t>>> t_pairs(n_threads);
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "collect_cut");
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
                            my_pairs.emplace_back(pair_key(k, x, y), acc[y]);
                            acc[y] = 0;
                        }
                        dirty.clear();
                    }
                }

                size_t total_pairs = 0;
                for (int t = 0; t < n_threads; ++t) total_pairs += t_pairs[t].size();
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "init_cut_table");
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

            std::vector<ThreadScratch> t_sc(n_threads);

            using clock = std::chrono::steady_clock;
            f64 total_p1_ms = 0.0, total_sort_ms = 0.0, total_p2_ms = 0.0;

            // Dedicated touched flags for fast conflict filtering
            std::vector<u32> block_touched_stamp(k, 0);
            u32 current_block_stamp = 0;
            std::vector<std::pair<partition_t, vertex_t>> extra_bnd;
            std::vector<size_t> extra_off;

            u64 total_moves = 0;
            for (u64 round = 0; round < config.max_rounds; ++round) {
                u64 round_moves = 0;
                ++current_block_stamp;

                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].candidates.clear();
                }

                // If extra boundary vertices were added in the previous round, index them by block
                if (round > 0 && !extra_bnd.empty()) {
                    std::sort(extra_bnd.begin(), extra_bnd.end());
                    extra_bnd.erase(std::unique(extra_bnd.begin(), extra_bnd.end()), extra_bnd.end());
                    extra_off.assign(k + 1, 0);
                    for (const auto &[blk, v] : extra_bnd) { ++extra_off[blk + 1]; }
                    for (partition_t p = 0; p < k; ++p) { extra_off[p + 1] += extra_off[p]; }
                } else {
                    extra_off.clear();
                }
                const bool has_extra = !extra_off.empty();

                // Phase 1: Parallel speculative exploration across all k blocks
                const u32 prev_block_stamp = current_block_stamp - 1;
                const auto t_p1_start = clock::now();
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase1");
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (u32 a = 0; a < k; ++a) {
                    if (p_manager.n_vertices[a] <= 1) continue;
                    if (g.uniform_v_weights && p_manager.bweights[a] - 1 < p_manager.lmin[a]) continue;
                    const size_t beg = bb_offset[a], end = bb_offset[a + 1];
                    const size_t e_beg = has_extra ? extra_off[a] : 0;
                    const size_t e_end = has_extra ? extra_off[a + 1] : 0;
                    if (beg == end && e_beg == e_end) continue;

                    const bool a_touched = (round == 0) || (block_touched_stamp[a] == prev_block_stamp);
                    const int tid = omp_get_thread_num();
                    auto &sc = t_sc[tid];
                    int64_t ax, ay;
                    grid_xy(a, W, inv_W, ax, ay);

                    const size_t total_v = (end - beg) + (e_end - e_beg);
                    for (size_t idx = 0; idx < total_v; ++idx) {
                        const vertex_t u = (idx < (end - beg)) ? bb_verts[beg + idx] : extra_bnd[e_beg + (idx - (end - beg))].second;
                        if (p_manager.partition[u] != a) continue;
                        const weight_t w = g.v_weight(u);
                        if (!g.uniform_v_weights && p_manager.bweights[a] - w < p_manager.lmin[a]) {
                            continue;
                        }

                        // Read exact (block, count) directly from tracker.connections(u) (1 cache line vs scanning g.edges_v)
                        sc.around.clear();
                        int64_t to_a = 0;
                        int64_t max_foreign_room = 0;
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
                        if (!any_touched || max_foreign_room == 0) continue;

                        // Fast pruning: a vertex whose connection to its own block overwhelmingly exceeds
                        // any candidate block with room (by more than the total degree can overcome in cut savings) cannot profit
                        const int64_t deg = static_cast<int64_t>(g.neighborhoods[u + 1] - g.neighborhoods[u]);
                        const f64 max_possible_gain = (weights.send_value + weights.receive_value) * deg + 2.0 * weights.message;
                        if (weights.local_nnz * 2.0 * static_cast<f64>(to_a - max_foreign_room) > max_possible_gain) {
                            continue;
                        }

                        const size_t n_ar = sc.around.size();
                        for (auto &e: sc.around) {
                            e.cut_a = cut.get(pair_key(k, a, e.block));
                            grid_xy(e.block, W, inv_W, e.bx, e.by);
                            const int64_t dx = ax - e.bx, dy = ay - e.by;
                            e.dist_a = static_cast<f64>((dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy));
                        }

                        // Precompute symmetric cut(b, c) once per unordered pair (i < j) when at least one has room
                        int64_t cut_bc_small[8][8];
                        bool has_room_small[8];
                        const bool use_small_cache = (n_ar >= 2 && n_ar <= 8);
                        if (use_small_cache) {
                            for (size_t i = 0; i < n_ar; ++i) {
                                has_room_small[i] = (p_manager.bweights[sc.around[i].block] + w <= p_manager.lmax[sc.around[i].block]);
                            }
                            for (size_t i = 0; i < n_ar; ++i) {
                                for (size_t j = i + 1; j < n_ar; ++j) {
                                    if (has_room_small[i] || has_room_small[j]) {
                                        const int64_t c_ij = cut.get(pair_key(k, sc.around[i].block, sc.around[j].block));
                                        cut_bc_small[i][j] = c_ij;
                                        cut_bc_small[j][i] = c_ij;
                                    }
                                }
                            }
                        }

                        const f64 max_val = static_cast<f64>(deg) * (weights.send_value + weights.receive_value);
                        f64 best_delta = -config.min_gain;
                        partition_t best = NO_ID;
                        for (size_t ci = 0; ci < n_ar; ++ci) {
                            const auto &cand = sc.around[ci];
                            const partition_t b = cand.block;
                            const int64_t to_b = cand.count;
                            if (use_small_cache ? !has_room_small[ci] : (p_manager.bweights[b] + w > p_manager.lmax[b])) continue;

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
                                    const int64_t before_b = use_small_cache ? cut_bc_small[ci][oi] : cut.get(pair_key(k, b, other.block));
                                    const int64_t after_b = before_b + n_c;
                                    pairs += (after_a > 0) - (before_a > 0) + (after_b > 0) - (before_b > 0);
                                    const int64_t dx = cand.bx - other.bx, dy = cand.by - other.by;
                                    const f64 d_bc = static_cast<f64>((dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy));
                                    delta += config.hop_weight * static_cast<f64>(n_c) * (d_bc - other.dist_a);
                                }
                            }
                            delta += 2.0 * weights.message * static_cast<f64>(pairs);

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
                }
                }
                total_p1_ms += elapsed_ms(t_p1_start);

                // Phase 2: Parallel sort + merge by gain descending (most negative delta first), and commit
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase2");
                const auto t_sort_start = clock::now();
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_sc[t].candidates.size();

                std::vector<CandidateMove> all_candidates;
                if (total_cands > 0) {
                    sort_candidates_parallel(t_sc, n_threads, total_cands, all_candidates);
                    total_sort_ms += elapsed_ms(t_sort_start);

                    const auto t_p2_start = clock::now();
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSmoothRefinement", "phase2_commit");
                    f64 total_theoretical_gain = 0.0;
                    for (const auto &cand : all_candidates) {
                        total_theoretical_gain += -cand.delta;
                    }
                    const f64 cutoff_threshold = total_theoretical_gain * config.gain_cutoff_fraction;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    auto &sc0 = t_sc[0];
                    const bool need_next_bnd = (round + 1 < config.max_rounds);

                    // Pass 1: Greedily accept non-conflicting candidates
                    // If a or best has already been modified in this pass, skip to avoid stale load / cut clashes
                    for (const auto &cand : all_candidates) {
                        if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain <= cutoff_threshold) {
                            break;
                        }
                        remaining_theoretical_gain -= -cand.delta;

                        const vertex_t u = cand.u;
                        const partition_t a = cand.from;
                        const partition_t best = cand.to;
                        const weight_t w = cand.weight;

                        // Fast conflict filter: both blocks must be untouched in this pass
                        if (block_touched_stamp[a] == current_block_stamp || block_touched_stamp[best] == current_block_stamp) {
                            continue;
                        }

                        // Validity check: bounds hold
                        if (p_manager.partition[u] != a) continue;
                        if (p_manager.n_vertices[a] <= 1 || p_manager.bweights[a] - w < p_manager.lmin[a]) continue;
                        if (p_manager.bweights[best] + w > p_manager.lmax[best]) continue;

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

                        // Apply the move
                        for (const auto &e: sc0.around) {
                            cut.add(pair_key(k, a, e.block), -e.count);
                        }
                        if (to_a > 0) {
                            cut.add(pair_key(k, best, a), to_a);
                        }
                        for (const auto &e: sc0.around) {
                            if (e.block != best) {
                                cut.add(pair_key(k, best, e.block), e.count);
                            }
                        }

                        tracker.move(u, a, best);
                        p_manager.move_serial(u, w, a, best);
                        block_touched_stamp[a] = current_block_stamp;
                        block_touched_stamp[best] = current_block_stamp;
                        ++round_moves;

                        if (need_next_bnd) {
                            extra_bnd.emplace_back(best, u);
                            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                const vertex_t v = g.edges_v[j];
                                const partition_t pv = p_manager.partition[v];
                                if (pv == a) extra_bnd.emplace_back(a, v);
                            }
                        }
                    }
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
