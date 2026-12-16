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

#ifndef HEIPROMAP_CSR_GRAPH_H
#define HEIPROMAP_CSR_GRAPH_H

#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>

#include <omp.h>

#include "../utility/aligned_array.h"
#include "../definitions.h"
#include "../utility/matching.h"
#include "../utility/mapping.h"
#include "../utility/utils.h"
#include "../utility/profiler.h"

namespace HeiProMap {
    /**
    * Standard undirected Graph that can hold vertex and edge weights.
    */
    class CSRGraph {
    public:
        void infer_grid_coords() {
            if (n == 0) return;
            coords.resize(n);
            size_t W = 0;
            for (vertex_t i = 1; i < n; ++i) {
                if (neighborhoods[i+1] - neighborhoods[i] == 2) {
                    W = i + 1;
                    break;
                }
            }
            if (W == 0) W = 1;
            for (vertex_t i = 0; i < n; ++i) {
                coords[i] = { (double)(i % W), (double)(i / W) };
            }
        }
        std::vector<std::pair<double, double>> coords;
    public:
        vertex_t n = 0;
        size_t m = 0;
        s64 g_weight = 0;
        bool uniform_v_weights = true;
        bool uniform_e_weights = true;

        AlignedArray<weight_t> v_weights;
        AlignedArray<size_t> neighborhoods;
        AlignedArray<vertex_t> edges_v;
        AlignedArray<weight_t> edges_w;
        MemoryPool *m_pool = nullptr;

        CSRGraph() = default;

        size_t heap_bytes() const {
            return v_weights.heap_bytes() + neighborhoods.heap_bytes()
                 + edges_v.heap_bytes() + edges_w.heap_bytes();
        }

        void set_pool(MemoryPool *pool) {
            m_pool = pool;
            v_weights.set_pool(pool);
            neighborhoods.set_pool(pool);
            edges_v.set_pool(pool);
            edges_w.set_pool(pool);
        }

        explicit CSRGraph(const std::string &file_path, MemoryPool *pool = nullptr) {
            if (pool) set_pool(pool);
            HEIPROMAP_PROFILE_SCOPE("io", "CSRGraph", "allocate");
            if (!file_exists(file_path)) {
                std::cerr << "File " << file_path << " does not exist!" << std::endl;
                exit(EXIT_FAILURE);
            }

            // mmap the whole file
            MMap mm = mmap_file_ro(file_path);
            char *p = mm.data;
            const char *end = mm.data + mm.size; // (tiny fix: don't do -1)

            HEIPROMAP_PROFILE_SCOPE("io", "CSRGraph", "read_header");

            // skip comment lines
            while (*p == '%') {
                while (*p != '\n') { ++p; }
                ++p;
            }

            // skip whitespace
            while (*p == ' ') { ++p; }

            // read number of vertices
            n = 0;
            while (*p != ' ' && *p != '\n') {
                n = n * 10 + (vertex_t) (*p - '0');
                ++p;
            }

            // skip whitespace
            while (*p == ' ') { ++p; }

            // read number of edges
            m = 0;
            while (*p != ' ' && *p != '\n') {
                m = m * 10 + (vertex_t) (*p - '0');
                ++p;
            }
            m *= 2;

            // search end of line or fmt
            std::string fmt = "000";
            bool has_v_weights = false;
            bool has_e_weights = false;
            while (*p == ' ') { ++p; }
            if (*p != '\n') {
                // found fmt
                std::string tmp_fmt;
                while (*p != ' ' && *p != '\n') {
                    tmp_fmt += *p;
                    ++p;
                }
                if (tmp_fmt.size() == 1) {
                    fmt[2] = tmp_fmt[0];
                } else if (tmp_fmt.size() == 2) {
                    fmt[1] = tmp_fmt[0];
                    fmt[2] = tmp_fmt[1];
                } else if (tmp_fmt.size() == 3) {
                    fmt[0] = tmp_fmt[0];
                    fmt[1] = tmp_fmt[1];
                    fmt[2] = tmp_fmt[2];
                }
                // skip whitespaces
                while (*p == ' ') { ++p; }
            }
            g_weight = 0;
            v_weights.initialize(n);
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            edges_v.initialize(m);
            edges_w.initialize(m);
            has_v_weights = fmt[1] == '1';
            has_e_weights = fmt[2] == '1';
            uniform_v_weights = !has_v_weights;
            uniform_e_weights = !has_e_weights;

            HEIPROMAP_PROFILE_SCOPE("io", "CSRGraph", "read_edges");

            ++p;
            if (has_v_weights && has_e_weights) {
                read_edges<true, true>(p, end);
            } else if (has_v_weights && !has_e_weights) {
                read_edges<true, false>(p, end);
            } else if (!has_v_weights && has_e_weights) {
                read_edges<false, true>(p, end);
            } else {
                read_edges<false, false>(p, end);
            }

            // done with the file
            munmap_file(mm);

            if (uniform_v_weights) {
                v_weights.free_memory();
            }
            if (uniform_e_weights) {
                edges_w.free_memory();
            }
        }

        explicit CSRGraph(vertex_t t_n, vertex_t t_m, weight_t t_g_weight) {
            n = t_n;
            m = t_m;
            g_weight = t_g_weight;
            uniform_v_weights = false;
            uniform_e_weights = false;

            v_weights.initialize(n, 0);
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            edges_v.initialize(m);
            edges_w.initialize(m);
        }

        void initialize(const vertex_t t_n,
                        const vertex_t t_m,
                        const weight_t *t_v_weights,
                        const size_t *t_neighborhoods,
                        const weight_t *t_edges_w,
                        const vertex_t *t_edges_v,
                        MemoryPool *pool = nullptr) {
            set_pool(pool);
            n = t_n;
            m = t_m;
            g_weight = 0;
            v_weights.initialize(n);
            neighborhoods.initialize(n + 1);
            edges_v.initialize(m);
            edges_w.initialize(m);

            for (vertex_t u = 0; u < n; ++u) {
                v_weights[u] = t_v_weights[u];
                g_weight += t_v_weights[u];
                neighborhoods[u] = t_neighborhoods[u];
            }
            neighborhoods[n] = t_neighborhoods[n];

            for (vertex_t e = 0; e < m; ++e) {
                edges_v[e] = t_edges_v[e];
                edges_w[e] = t_edges_w[e];
            }
            uniform_v_weights = false;
            uniform_e_weights = false;
        }

        template<bool t_uniform_v_weights, bool t_uniform_e_weights>
        void contract(const CSRGraph &g,
                      const Mapping &mapping) {
            AlignedArray<vertex_t> n_mapped(m_pool);
            AlignedArray<vertex_t> n_mapped_prefix(m_pool);
            AlignedArray<vertex_t> cursor(m_pool);
            AlignedArray<vertex_t> mapped_vertices(m_pool);

            struct SeenEntry {
                u32 epoch;
                size_t idx;
            };
            AlignedArray<SeenEntry> seen_idx(m_pool);
            u32 epoch = 0;

            // allocate
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "allocate");

            n = mapping.get_coarse_n();
            g_weight = g.g_weight;
            uniform_v_weights = false;
            uniform_e_weights = false;
            v_weights.initialize(n, 0);
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            edges_v.initialize(g.m);
            edges_w.initialize(g.m);

            n_mapped.initialize(n, 0);
            n_mapped_prefix.initialize(n + 1);
            cursor.initialize(n + 1);
            mapped_vertices.initialize(g.n);

            seen_idx.initialize(n, {0, 0});

            // count how many vertices are mapped to each new vertex
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "n_mapped");
            for (vertex_t u = 0; u < g.n; ++u) {
                vertex_t map_u = mapping.get(u);
                n_mapped[map_u] += 1;
                v_weights[map_u] += t_uniform_v_weights ? 1 : g.v_weights[u];
            }

            // prefix sum on n_mapped
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "prefix_sum");
            n_mapped_prefix[0] = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                n_mapped_prefix[map_u + 1] = n_mapped_prefix[map_u] + n_mapped[map_u];
            }

            // copy so we have a cursor
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "copy_cursor");
            for (vertex_t map_u = 0; map_u < n + 1; ++map_u) {
                cursor[map_u] = n_mapped_prefix[map_u];
            }

            // insert mapped vertices
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "mapped_vertices");
            for (vertex_t u = 0; u < g.n; ++u) {
                vertex_t map_u = mapping.get(u);
                mapped_vertices[cursor[map_u]] = u;
                cursor[map_u] += 1;
            }

            // insert edges in real array
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "real_neighborhood");
            m = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                epoch += 1;
                for (u64 i = n_mapped_prefix[map_u]; i < n_mapped_prefix[map_u + 1]; ++i) {
                    vertex_t u = mapped_vertices[i];

                    if (i + 1 < n_mapped_prefix[map_u + 1]) {
                        __builtin_prefetch(&g.neighborhoods[mapped_vertices[i + 1]], 0, 1);
                    }

                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];

                        vertex_t map_v = mapping.get(v);
                        if (map_u == map_v) { continue; }
                        weight_t w = t_uniform_e_weights ? 1 : g.edges_w[j];

                        if (seen_idx[map_v].epoch == epoch) {
                            size_t k = seen_idx[map_v].idx;
                            edges_w[k] += w;
                        } else {
                            seen_idx[map_v].epoch = epoch;
                            seen_idx[map_v].idx = m;
                            edges_v[m] = map_v;
                            edges_w[m] = w;
                            m += 1;
                        }
                    }
                }
                neighborhoods[map_u + 1] = m;
            }
        }

        template<bool t_uniform_v_weights, bool t_uniform_e_weights>
        void parallel_contract(const CSRGraph &g,
                               const Mapping &mapping,
                               const u64 threads) {
            AlignedArray<size_t> overest_sizes(m_pool);
            AlignedArray<size_t> overest_neighborhood(m_pool);
            AlignedArray<vertex_t> m_per_thread(m_pool);
            AlignedArray<vertex_t> temp_edges_v(m_pool);
            AlignedArray<weight_t> temp_edges_w(m_pool);
            AlignedArray<vertex_t> sizes(m_pool);

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "allocate");
            n = mapping.get_coarse_n();
            g_weight = g.g_weight;
            uniform_v_weights = false;
            uniform_e_weights = false;
            v_weights.initialize(n, 0);
            overest_sizes.initialize(n, 0);
            overest_neighborhood.initialize(n + 1);

            AlignedArray<vertex_t> n_mapped(m_pool);
            n_mapped.initialize(n, 0);
            AlignedArray<vertex_t> cursor(m_pool);
            cursor.initialize(n + 1);
            AlignedArray<vertex_t> mapped_vertices(m_pool);
            mapped_vertices.initialize(g.n);

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "bucket_count");
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t u = 0; u < mapping.get_old_n(); ++u) {
                vertex_t map_u = mapping.get(u);
                __atomic_fetch_add(&n_mapped[map_u], (vertex_t)1, __ATOMIC_RELAXED);
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "prefix_sum");
            cursor[0] = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                cursor[map_u + 1] = cursor[map_u] + n_mapped[map_u];
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "bucket_fill");
            AlignedArray<vertex_t> bucket_pos(m_pool);
            bucket_pos.initialize(n);
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t i = 0; i < n; ++i) {
                bucket_pos[i] = cursor[i];
            }

            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t u = 0; u < mapping.get_old_n(); ++u) {
                vertex_t map_u = mapping.get(u);
                vertex_t pos = __atomic_fetch_add(&bucket_pos[map_u], (vertex_t)1, __ATOMIC_RELAXED);
                mapped_vertices[pos] = u;
            }

            // The atomic fill leaves each bucket in thread-arrival order; the edge insertion below lays out the coarse
            // neighborhoods in that order, so sort every bucket by fine id to make the coarse graph deterministic.
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                std::sort(mapped_vertices.begin() + cursor[map_u], mapped_vertices.begin() + cursor[map_u + 1]);
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "overest_sizes");
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                weight_t w_sum = 0;
                size_t deg_sum = 0;
                for (vertex_t k = cursor[map_u]; k < cursor[map_u + 1]; ++k) {
                    vertex_t u = mapped_vertices[k];
                    deg_sum += g.deg(u);
                    w_sum += t_uniform_v_weights ? 1 : g.v_weights[u];
                }
                overest_sizes[map_u] = deg_sum;
                v_weights[map_u] = w_sum;
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "overest_prefix_sum");
            overest_neighborhood[0] = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                overest_neighborhood[map_u + 1] = overest_neighborhood[map_u] + overest_sizes[map_u];
            }

            AlignedArray<vertex_t> cursor_start(m_pool);
            cursor_start.initialize(n + 1);
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t map_u = 0; map_u <= n; ++map_u) {
                cursor_start[map_u] = cursor[map_u];
            }


            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "allocate_insert_edges");

            m_per_thread.initialize(threads, 0);
            temp_edges_v.initialize(overest_neighborhood[n]);
            temp_edges_w.initialize(overest_neighborhood[n]);
            sizes.initialize(n, 0);

            #pragma omp parallel for schedule(static) num_threads(threads)
            for (size_t i = 0; i < overest_neighborhood[n]; ++i) {
                temp_edges_v[i] = g.n;
                // do not zero temp_edges_w to save memory bandwidth
            }


            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "insert_edges");

            m = 0;

            // Partition the *coarse* id space [0, m_n) into disjoint slices.
            auto slice_begin = [&](u64 t) -> vertex_t { return t * n / threads; };
            auto slice_end = [&](u64 t) -> vertex_t { return (t + 1) * n / threads; };

            #pragma omp parallel num_threads(threads)
            {
                const u64 tid = (u64) omp_get_thread_num();
                const vertex_t mu_beg = slice_begin(tid);
                const vertex_t mu_end = tid == threads - 1 ? n : slice_end(tid);

                size_t local_m = 0;
                for (vertex_t map_u = mu_beg; map_u < mu_end; ++map_u) {
                    size_t beg = overest_neighborhood[map_u];
                    size_t end = overest_neighborhood[map_u + 1];
                    size_t len = end - beg;
                    if (len == 0) continue;

                    for (size_t k = cursor_start[map_u]; k < cursor_start[map_u + 1]; ++k) {
                        vertex_t u = mapped_vertices[k];

                        for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                            const vertex_t v = g.edges_v[i];
                            vertex_t map_v = mapping.get(v);
                            if (map_u == map_v) { continue; }
                            weight_t w = t_uniform_e_weights ? 1 : g.edges_w[i];

                            // insert map_v
                            size_t j = beg + (map_v % len);
                            while (true) {
                                if (j == end) { j = beg; }
                                if (temp_edges_v[j] == map_v) {
                                    temp_edges_w[j] += w;
                                    break;
                                }
                                if (temp_edges_v[j] == g.n) {
                                    temp_edges_v[j] = map_v;
                                    temp_edges_w[j] = w;
                                    local_m += 1;
                                    sizes[map_u] += 1;
                                    break;
                                }
                                j += 1;
                            }
                        }
                    }
                }
                m_per_thread[tid] = local_m;
            }

            m = 0;
            for (size_t i = 0; i < threads; ++i) { m += m_per_thread[i]; }


            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "real_neighborhood");

            // insert edges in real array
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                neighborhoods[map_u + 1] = neighborhoods[map_u] + sizes[map_u];
            }


            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "copy_edges");

            edges_v.initialize(m);
            edges_w.initialize(m);

            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t map_u = 0; map_u < mapping.get_coarse_n(); ++map_u) {
                size_t cursor = neighborhoods[map_u];
                vertex_t valid_found = 0;
                vertex_t total_valid = sizes[map_u];
                for (size_t j = overest_neighborhood[map_u]; j < overest_neighborhood[map_u + 1]; ++j) {
                    if (valid_found == total_valid) break;
                    vertex_t map_v = temp_edges_v[j];
                    if (map_v != g.n) {
                        edges_v[cursor] = map_v;
                        edges_w[cursor] = temp_edges_w[j];
                        cursor += 1;
                        valid_found += 1;
                    }
                }
            }
        }

        template<bool t_uniform_v_weights, bool t_uniform_e_weights>
        void kaminpar_contract(const CSRGraph &g,
                               const Mapping &mapping,
                               const u64 threads) {
            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "allocate");
            n = mapping.get_coarse_n();
            g_weight = g.g_weight;
            uniform_v_weights = false;
            uniform_e_weights = false;
            v_weights.initialize(n, 0);

            AlignedArray<vertex_t> n_mapped(m_pool);
            n_mapped.initialize(n, 0);
            AlignedArray<vertex_t> bucket_offsets(m_pool);
            bucket_offsets.initialize(n + 1);
            AlignedArray<vertex_t> mapped_vertices(m_pool);
            mapped_vertices.initialize(g.n);

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "bucket_count");
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t u = 0; u < mapping.get_old_n(); ++u) {
                __atomic_fetch_add(&n_mapped[mapping.get(u)], (vertex_t)1, __ATOMIC_RELAXED);
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "prefix_sum");
            bucket_offsets[0] = 0;
            for (vertex_t i = 0; i < n; ++i) {
                bucket_offsets[i + 1] = bucket_offsets[i] + n_mapped[i];
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "bucket_fill");
            AlignedArray<vertex_t> bucket_pos(m_pool);
            bucket_pos.initialize(n);
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t i = 0; i < n; ++i) {
                bucket_pos[i] = bucket_offsets[i];
            }
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (vertex_t u = 0; u < mapping.get_old_n(); ++u) {
                vertex_t map_u = mapping.get(u);
                vertex_t pos = __atomic_fetch_add(&bucket_pos[map_u], (vertex_t)1, __ATOMIC_RELAXED);
                mapped_vertices[pos] = u;
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "count_degrees");
            AlignedArray<vertex_t> sizes(m_pool);
            sizes.initialize(n, 0);

            #pragma omp parallel num_threads(threads)
            {
                std::vector<vertex_t> ht_keys;

                #pragma omp for schedule(dynamic, 64)
                for (vertex_t map_u = 0; map_u < n; ++map_u) {
                    vertex_t deg_sum = 0;
                    weight_t w_sum = 0;
                    for (vertex_t k = bucket_offsets[map_u]; k < bucket_offsets[map_u + 1]; ++k) {
                        vertex_t u = mapped_vertices[k];
                        deg_sum += g.deg(u);
                        w_sum += t_uniform_v_weights ? 1 : g.v_weights[u];
                    }
                    v_weights[map_u] = w_sum;
                    if (deg_sum == 0) continue;

                    vertex_t ht_size = 1;
                    while (ht_size < deg_sum * 2) ht_size <<= 1;
                    vertex_t ht_mask = ht_size - 1;
                    ht_keys.assign(ht_size, g.n);

                    vertex_t count = 0;
                    for (vertex_t k = bucket_offsets[map_u]; k < bucket_offsets[map_u + 1]; ++k) {
                        vertex_t u = mapped_vertices[k];
                        for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                            vertex_t map_v = mapping.get(g.edges_v[i]);
                            if (map_u == map_v) continue;
                            vertex_t j = map_v & ht_mask;
                            while (true) {
                                if (ht_keys[j] == map_v) break;
                                if (ht_keys[j] == g.n) {
                                    ht_keys[j] = map_v;
                                    count++;
                                    break;
                                }
                                j = (j + 1) & ht_mask;
                            }
                        }
                    }
                    sizes[map_u] = count;
                }
            }

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "edge_prefix_sum");
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            for (vertex_t i = 0; i < n; ++i) {
                neighborhoods[i + 1] = neighborhoods[i] + sizes[i];
            }
            m = neighborhoods[n];

            HEIPROMAP_PROFILE_SCOPE("contraction", "CSRGraph", "write_edges");
            edges_v.initialize(m);
            edges_w.initialize(m);

            #pragma omp parallel num_threads(threads)
            {
                std::vector<vertex_t> ht_keys;
                std::vector<weight_t> ht_vals;

                #pragma omp for schedule(dynamic, 64)
                for (vertex_t map_u = 0; map_u < n; ++map_u) {
                    if (sizes[map_u] == 0) continue;

                    vertex_t deg_sum = 0;
                    for (vertex_t k = bucket_offsets[map_u]; k < bucket_offsets[map_u + 1]; ++k) {
                        deg_sum += g.deg(mapped_vertices[k]);
                    }

                    vertex_t ht_size = 1;
                    while (ht_size < deg_sum * 2) ht_size <<= 1;
                    vertex_t ht_mask = ht_size - 1;
                    ht_keys.assign(ht_size, g.n);
                    ht_vals.assign(ht_size, 0);

                    for (vertex_t k = bucket_offsets[map_u]; k < bucket_offsets[map_u + 1]; ++k) {
                        vertex_t u = mapped_vertices[k];
                        for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                            vertex_t map_v = mapping.get(g.edges_v[i]);
                            if (map_u == map_v) continue;
                            weight_t w = t_uniform_e_weights ? 1 : g.edges_w[i];
                            vertex_t j = map_v & ht_mask;
                            while (true) {
                                if (ht_keys[j] == map_v) {
                                    ht_vals[j] += w;
                                    break;
                                }
                                if (ht_keys[j] == g.n) {
                                    ht_keys[j] = map_v;
                                    ht_vals[j] = w;
                                    break;
                                }
                                j = (j + 1) & ht_mask;
                            }
                        }
                    }

                    size_t pos = neighborhoods[map_u];
                    for (vertex_t j = 0; j < ht_size; ++j) {
                        if (ht_keys[j] != g.n) {
                            edges_v[pos] = ht_keys[j];
                            edges_w[pos] = ht_vals[j];
                            pos++;
                        }
                    }
                }
            }
        }

        void contract(const CSRGraph &g, const Mapping &mapping, const u64 threads, const bool use_parallel = false, const bool use_kaminpar = false) {
            if (g.m_pool && !m_pool) { set_pool(g.m_pool); }
            if (use_kaminpar) {
                if (g.uniform_v_weights && g.uniform_e_weights) {
                    kaminpar_contract<true, true>(g, mapping, threads);
                } else if (g.uniform_v_weights) {
                    kaminpar_contract<true, false>(g, mapping, threads);
                } else if (g.uniform_e_weights) {
                    kaminpar_contract<false, true>(g, mapping, threads);
                } else {
                    kaminpar_contract<false, false>(g, mapping, threads);
                }
            } else if (!use_parallel) {
                if (g.uniform_v_weights && g.uniform_e_weights) {
                    contract<true, true>(g, mapping);
                } else if (g.uniform_v_weights) {
                    contract<true, false>(g, mapping);
                } else if (g.uniform_e_weights) {
                    contract<false, true>(g, mapping);
                } else {
                    contract<false, false>(g, mapping);
                }
            } else {
                if (g.uniform_v_weights && g.uniform_e_weights) {
                    parallel_contract<true, true>(g, mapping, threads);
                } else if (g.uniform_v_weights) {
                    parallel_contract<true, false>(g, mapping, threads);
                } else if (g.uniform_e_weights) {
                    parallel_contract<false, true>(g, mapping, threads);
                } else {
                    parallel_contract<false, false>(g, mapping, threads);
                }
            }
        }


        enum class ContractionMode { MAX, MIN, AVG };

        void contract_topology(const CSRGraph &g, const Mapping &mapping, ContractionMode mode) {
            n = mapping.get_coarse_n();
            g_weight = g.g_weight;
            uniform_v_weights = false;
            uniform_e_weights = false;
            v_weights.initialize(n, 0);

            AlignedArray<vertex_t> n_mapped;
            n_mapped.initialize(n, 0);
            for (vertex_t u = 0; u < g.n; ++u) {
                vertex_t map_u = mapping.get(u);
                n_mapped[map_u] += 1;
                v_weights[map_u] += g.uniform_v_weights ? 1 : g.v_weights[u];
            }

            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            
            // Temporary structures for edges
            std::vector<std::vector<std::pair<vertex_t, std::vector<weight_t>>>> temp_edges(n);

            for (vertex_t u = 0; u < g.n; ++u) {
                vertex_t map_u = mapping.get(u);
                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                    vertex_t v = g.edges_v[i];
                    weight_t w = g.uniform_e_weights ? 1 : g.edges_w[i];
                    vertex_t map_v = mapping.get(v);
                    
                    if (map_u == map_v) continue;
                    
                    bool found = false;
                    for (auto& edge : temp_edges[map_u]) {
                        if (edge.first == map_v) {
                            edge.second.push_back(w);
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        temp_edges[map_u].push_back({map_v, {w}});
                    }
                }
            }

            m = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                m += temp_edges[map_u].size();
            }

            edges_v.initialize(m);
            edges_w.initialize(m);
            
            size_t edge_idx = 0;
            for (vertex_t map_u = 0; map_u < n; ++map_u) {
                for (auto& edge : temp_edges[map_u]) {
                    edges_v[edge_idx] = edge.first;
                    weight_t final_w = edge.second[0];
                    if (mode == ContractionMode::MAX) {
                        for (weight_t w : edge.second) final_w = std::max(final_w, w);
                    } else if (mode == ContractionMode::MIN) {
                        for (weight_t w : edge.second) final_w = std::min(final_w, w);
                    } else if (mode == ContractionMode::AVG) {
                        weight_t sum = 0;
                        for (weight_t w : edge.second) sum += w;
                        final_w = sum / edge.second.size();
                    }
                    edges_w[edge_idx] = final_w;
                    edge_idx++;
                }
                neighborhoods[map_u + 1] = edge_idx;
            }

            coords.resize(n, {0.0, 0.0});
            std::vector<int> counts(n, 0);
            for (vertex_t u = 0; u < g.n; ++u) {
                vertex_t map_u = mapping.get(u);
                if (!g.coords.empty()) {
                    coords[map_u].first += g.coords[u].first;
                    coords[map_u].second += g.coords[u].second;
                }
                counts[map_u]++;
            }
            for(vertex_t u=0; u<n; ++u) {
                if(counts[u] > 0) {
                    coords[u].first /= counts[u];
                    coords[u].second /= counts[u];
                }
            }
        }
        // Move constructor
        CSRGraph(CSRGraph &&other) noexcept {
            n = other.n;
            m = other.m;
            g_weight = other.g_weight;
            uniform_v_weights = other.uniform_v_weights;
            uniform_e_weights = other.uniform_e_weights;

            v_weights = std::move(other.v_weights);
            neighborhoods = std::move(other.neighborhoods);
            edges_v = std::move(other.edges_v);
            edges_w = std::move(other.edges_w);
            coords = std::move(other.coords);
        }

        CSRGraph(const CSRGraph &other) {
            n = other.n;
            m = other.m;
            g_weight = other.g_weight;
            uniform_v_weights = other.uniform_v_weights;
            uniform_e_weights = other.uniform_e_weights;

            v_weights = other.v_weights;
            neighborhoods = other.neighborhoods;
            edges_v = other.edges_v;
            edges_w = other.edges_w;
            coords = other.coords;
        }

        CSRGraph &operator=(const CSRGraph &other) {
            if (this != &other) {
                n = other.n;
                m = other.m;
                g_weight = other.g_weight;
                uniform_v_weights = other.uniform_v_weights;
                uniform_e_weights = other.uniform_e_weights;

                v_weights = other.v_weights;
                neighborhoods = other.neighborhoods;
                edges_v = other.edges_v;
                edges_w = other.edges_w;
            coords = other.coords;
            }
            return *this;
        }

        size_t deg(const vertex_t u) const { return neighborhoods[u + 1] - neighborhoods[u]; }

        weight_t v_weight(const vertex_t i) const { return uniform_v_weights ? 1 : v_weights[i]; }
        weight_t edge_w(const size_t i) const { return uniform_e_weights ? 1 : edges_w[i]; }

        u64 hash() const {
            u64 h = 0;
            h ^= splitmix64(n);
            h ^= splitmix64(m);
            for (vertex_t i = 0; i < n; ++i) {
                h ^= splitmix64(v_weight(i) + i);
            }
            for (vertex_t i = 0; i < n + 1; ++i) {
                h ^= splitmix64(neighborhoods[i] + i);
            }
            for (vertex_t i = 0; i < m; ++i) {
                h ^= splitmix64(edges_v[i] + i);
                h ^= splitmix64(edge_w(i) + i);
            }
            return h;
        }

        void write_graph(const std::string &file_path) const {
            std::ofstream file(file_path);

            file << n << " " << m / 2 << " 011" << std::endl;
            for (size_t i = 0; i < n; ++i) {
                file << v_weight(i) << " ";
                for (size_t j = neighborhoods[i]; j < neighborhoods[i + 1]; ++j) {
                    file << edges_v[j] + 1 << " " << edge_w(j) << " ";
                }
                file << std::endl;
            }
        }

        void print_degree_distribution() const {
            std::unordered_map<size_t, size_t> degree_count;

            size_t max_deg = 0;

            // compute degrees
            for (vertex_t u = 0; u < n; ++u) {
                size_t deg = neighborhoods[u + 1] - neighborhoods[u];
                degree_count[deg]++;
                if (deg > max_deg) {
                    max_deg = deg;
                }
            }

            // move to vector for sorted output
            std::vector<std::pair<size_t, size_t> > dist;
            dist.reserve(degree_count.size());

            for (auto &p: degree_count) {
                dist.emplace_back(p); // (degree, count)
            }

            std::sort(dist.begin(), dist.end());

            // print
            std::cout << "#degree count\n";
            for (auto &[deg, count]: dist) {
                std::cout << deg << " " << count << "\n";
            }
        }

    private:
        template<bool has_v_weights, bool has_e_weights>
        void read_edges(char *p, const char *end) {
            vertex_t u = 0;
            size_t curr_m = 0;
            // Every loop is bounded by end: the last line of a file need not end with a newline (or a space), and the
            // bytes after the file are not part of it (reading on past them can leave the mapped pages).
            while (p < end) {
                while (p < end && *p == '%') {
                    while (p < end && *p != '\n') { ++p; }
                    ++p;
                }

                while (p < end && *p == ' ') { ++p; }

                weight_t vw = 1;
                if constexpr (has_v_weights) {
                    vw = 0;
                    while (p < end && *p != ' ' && *p != '\n') {
                        vw = vw * 10 + (weight_t) (*p - '0');
                        ++p;
                    }
                    while (p < end && *p == ' ') { ++p; }
                    if (vw != 1) { uniform_v_weights = false; }
                }
                v_weights[u] = vw;
                g_weight += vw;

                while (p < end && *p != '\n') {
                    vertex_t v = 0;
                    while (p < end && *p != ' ' && *p != '\n') {
                        v = v * 10 + (vertex_t) (*p - '0');
                        ++p;
                    }
                    while (p < end && *p == ' ') { ++p; }

                    weight_t w = 1;
                    if constexpr (has_e_weights) {
                        w = 0;
                        while (p < end && *p != ' ' && *p != '\n') {
                            w = w * 10 + (weight_t) (*p - '0');
                            ++p;
                        }
                        while (p < end && *p == ' ') { ++p; }
                        if (w != 1) { uniform_e_weights = false; }
                    }

                    edges_v[curr_m] = v - 1;
                    edges_w[curr_m] = w;
                    ++curr_m;
                }
                neighborhoods[u + 1] = curr_m;
                ++u;
                ++p;
            }

            if (curr_m != m) {
                std::cerr << "Number of expected edges " << m << " not equal to number edges " << curr_m << " found!\n";
                exit(EXIT_FAILURE);
            }
        }

    public:
        void clear() {
            n = 0;
            m = 0;
            g_weight = 0;

            v_weights.free_memory();
            neighborhoods.free_memory();
            edges_v.free_memory();
            edges_w.free_memory();
        }

        void resize(vertex_t t_n, vertex_t t_m, weight_t t_g_weight) {
            n = t_n;
            m = t_m;
            g_weight = t_g_weight;

            v_weights.initialize(n);
            neighborhoods.initialize(n + 1);
            neighborhoods[0] = 0;
            edges_v.initialize(m);
            edges_w.initialize(m);
        }
    };
}

#endif //HEIPROMAP_CSR_GRAPH_H
