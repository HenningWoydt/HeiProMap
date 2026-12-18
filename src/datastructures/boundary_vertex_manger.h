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

#ifndef HEIPROMAP_BOUNDARY_VERTEX_MANGER_H
#define HEIPROMAP_BOUNDARY_VERTEX_MANGER_H

#include <omp.h>
#include <vector>

#include "csr_graph.h"
#include "../distance_oracles/matrix_distance_oracle.h"
#include "partition_manager.h"
#include "../definitions.h"
#include "../utility/macros.h"

namespace HeiProMap {
    class BoundaryVertexManager {
        vertex_t m_n = 0;
        partition_t m_k = 0;

        AlignedArray<vertex_t> m_n_boundary_edges; // number of boundary edges for each vertex
        std::vector<std::vector<vertex_t> > m_boundaries; // boundary vertices per partition
        AlignedArray<size_t> m_vertex_idx; // index of vertex inside its partition boundary vector
        std::vector<size_t> m_build_offsets; // build_from_graph: per vertex block and partition, kept between calls

    public:
        size_t heap_bytes() const {
            size_t bytes = m_n_boundary_edges.heap_bytes() + m_vertex_idx.heap_bytes();
            for (partition_t id = 0; id < m_k; ++id) {
                bytes += m_boundaries[id].capacity() * sizeof(vertex_t);
            }
            return bytes;
        }

        void set_pool(MemoryPool *pool) {
            m_n_boundary_edges.set_pool(pool);
            m_vertex_idx.set_pool(pool);
        }

        void initialize(const vertex_t t_n,
                        const partition_t t_k,
                        MemoryPool *pool = nullptr) {
            if (pool) set_pool(pool);
            HEIPROMAP_PROFILE_SCOPE("misc", "BoundaryVertexManager", "initialize");

            m_n = t_n;
            m_k = t_k;

            m_n_boundary_edges.initialize(m_n, 0);
            m_vertex_idx.initialize(m_n, 0);

            m_boundaries.clear();
            m_boundaries.resize(m_k);
        }

        ~BoundaryVertexManager() = default;

        size_t size(const partition_t id) const {
            return m_boundaries[id].size();
        }

        size_t size() const {
            size_t n = 0;
            for (partition_t id = 0; id < m_k; ++id) {
                n += m_boundaries[id].size();
            }
            return n;
        }

        vertex_t get(const partition_t id, const size_t i) const {
            return m_boundaries[id][i];
        }

        const std::vector<vertex_t> &boundary(const partition_t id) const {
            return m_boundaries[id];
        }

        partition_t get_k() const {
            return m_k;
        }

        bool is_boundary(const vertex_t u) const {
            return m_n_boundary_edges[u] > 0;
        }

        void add(const vertex_t u,
                 const partition_t id) {
            ASSERT(id < m_k);
            if (m_n_boundary_edges[u] == 0) {
                m_vertex_idx[u] = m_boundaries[id].size();
                m_boundaries[id].push_back(u);
            }
            m_n_boundary_edges[u] += 1;
        }

        void add_new(const graph_t &g,
                     const p_manager_t &p_manager,
                     const vertex_t u,
                     const partition_t id) {
            ASSERT(id < m_k);
            u64 n_neighbors = 0;
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const vertex_t v = g.edges_v[i];

                partition_t v_id = p_manager[v];
                ASSERT(v_id < m_k);
                if (v_id != id) {
                    n_neighbors += 1;
                    add(v, v_id);
                }
            }

            if (n_neighbors > 0) {
                m_n_boundary_edges[u] = n_neighbors;
                m_vertex_idx[u] = m_boundaries[id].size();
                m_boundaries[id].push_back(u);
            }
        }

        void move(const graph_t &g,
                  const p_manager_t &p_manager,
                  const vertex_t u,
                  const partition_t old_id,
                  const partition_t new_id) {
            ASSERT(old_id < m_k);
            ASSERT(new_id < m_k);
            bool u_was_boundary = is_boundary(u);

            if (u_was_boundary) {
                remove(u, old_id);
            }

            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const vertex_t v = g.edges_v[i];
                partition_t v_id = p_manager[v];
                ASSERT(v_id < m_k);

                if (v_id == new_id) {
                    ASSERT(m_n_boundary_edges[u] > 0);
                    ASSERT(m_n_boundary_edges[v] > 0);
                    m_n_boundary_edges[u] -= 1;
                    m_n_boundary_edges[v] -= 1;
                    if (m_n_boundary_edges[v] == 0) {
                        remove(v, v_id);
                    }
                } else if (v_id == old_id) {
                    m_n_boundary_edges[u] += 1;
                    m_n_boundary_edges[v] += 1;
                    if (m_n_boundary_edges[v] == 1) {
                        emplace(v, v_id);
                    }
                }
            }

            if (m_n_boundary_edges[u] > 0) {
                emplace(u, new_id);
            }
        }

        void compute_from_scratch(const graph_t &g,
                                  const p_manager_t &p_manager) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "compute_from_scratch_serial");
            m_n = g.n;
            m_n_boundary_edges.initialize(m_n, 0);
            m_vertex_idx.initialize(m_n);

            for (partition_t id = 0; id < m_k; ++id) {
                m_boundaries[id].clear();
            }

            for (vertex_t u = 0; u < g.n; ++u) {
                size_t n_different = 0;
                partition_t u_id = p_manager[u];
                ASSERT(u_id < m_k);

                for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                    const vertex_t v = g.edges_v[i];
                    partition_t v_id = p_manager[v];
                    ASSERT(v_id < m_k);
                    n_different += (u_id != v_id);
                }

                if (n_different > 0) {
                    m_n_boundary_edges[u] = n_different;
                    m_vertex_idx[u] = m_boundaries[u_id].size();
                    m_boundaries[u_id].push_back(u);
                }
            }
        }

        // Boundary of the whole graph from the partition (every vertex is looked at once, nothing of the old state is read).
        // Equal to adding the vertices in ascending order: each boundary list is sorted by vertex id, for any number of
        // threads. Pass 1 counts the arcs into other blocks and the boundary vertices per block of vertices and partition,
        // pass 2 writes every vertex to its final position (no per-thread buffers, no merging).
        void build_from_graph(const graph_t &g, const p_manager_t &p_manager, const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "build_from_graph");
            const vertex_t n = g.n;
            const size_t k = m_k;
            const u64 T = (num_threads > 1 && n >= (1u << 16)) ? num_threads : 1;
            const size_t blocks = T == 1 ? 1 : T * 8;
            const size_t block_size = (static_cast<size_t>(n) + blocks - 1) / blocks;
            auto block_begin = [&](const size_t b) { return std::min<size_t>(n, b * block_size); };

            m_n_boundary_edges.initialize(n); // every entry is written below
            m_vertex_idx.initialize(n);
            m_build_offsets.resize(blocks * k);
            vertex_t *boundary_edges = m_n_boundary_edges.get_ptr();
            size_t *offsets = m_build_offsets.data();

            #pragma omp parallel for num_threads(T) schedule(dynamic, 1) if (T > 1)
            for (size_t b = 0; b < blocks; ++b) {
                size_t *row = offsets + b * k;
                std::fill_n(row, k, 0);
                for (size_t u = block_begin(b); u < block_begin(b + 1); ++u) {
                    const partition_t u_id = p_manager[u];
                    size_t n_different = 0;
                    for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                        n_different += (u_id != p_manager[g.edges_v[i]]);
                    }
                    boundary_edges[u] = n_different;
                    row[u_id] += (n_different > 0);
                }
            }

            // offsets[b * k + id] = number of boundary vertices of partition id in the blocks before b
            #pragma omp parallel for num_threads(T) schedule(static) if (T > 1 && k >= 64)
            for (size_t id = 0; id < k; ++id) {
                size_t total = 0;
                for (size_t b = 0; b < blocks; ++b) {
                    const size_t count = offsets[b * k + id];
                    offsets[b * k + id] = total;
                    total += count;
                }
                m_boundaries[id].resize(total);
            }

            #pragma omp parallel for num_threads(T) schedule(dynamic, 1) if (T > 1)
            for (size_t b = 0; b < blocks; ++b) {
                size_t *row = offsets + b * k;
                for (size_t u = block_begin(b); u < block_begin(b + 1); ++u) {
                    if (boundary_edges[u] == 0) continue;
                    const partition_t u_id = p_manager[u];
                    const size_t pos = row[u_id]++;
                    m_boundaries[u_id][pos] = u;
                    m_vertex_idx[u] = pos;
                }
            }
        }

        void add_boundary_vertex_from_count(const vertex_t u,
                                            const partition_t id,
                                            const size_t n_boundary_edges) {
            if (n_boundary_edges == 0) return;

            m_n_boundary_edges[u] = n_boundary_edges;
            m_vertex_idx[u] = m_boundaries[id].size();
            m_boundaries[id].push_back(u);
        }

        void reset(const vertex_t n) {
            HEIPROMAP_PROFILE_SCOPE("misc", "BoundaryVertexManager", "reset");

            m_n = n;
            m_n_boundary_edges.initialize(m_n, 0);
            m_vertex_idx.initialize(m_n);
            for (partition_t id = 0; id < m_k; ++id) {
                m_boundaries[id].clear();
            }
        }

        void reset() {
            reset(m_n);
        }

        void parallel_reset(const vertex_t n, const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "parallel_reset");

            m_n = n;
            m_n_boundary_edges.initialize(m_n);
            m_vertex_idx.initialize(m_n);
            #pragma omp parallel num_threads(num_threads)
            {
                u64 tid = omp_get_thread_num();
                vertex_t chunk = (m_n + num_threads - 1) / num_threads;
                vertex_t start_u = std::min(m_n, tid * chunk);
                vertex_t end_u = std::min(m_n, start_u + chunk);
                std::fill_n(m_n_boundary_edges.get_ptr() + start_u, end_u - start_u, 0);
            }
            #pragma omp parallel for schedule(static) num_threads(num_threads)
            for (partition_t id = 0; id < m_k; ++id) {
                m_boundaries[id].clear();
            }
        }

        void parallel_reset(const u64 num_threads) {
            parallel_reset(m_n, num_threads);
        }

        void parallel_import_boundary_vertices(const std::vector<std::vector<std::vector<vertex_t> > > &thread_boundaries, const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "parallel_import_boundary_vertices");

            std::vector<std::vector<size_t> > offsets(m_k, std::vector<size_t>(num_threads, 0));
            #pragma omp parallel for schedule(static) num_threads(num_threads)
            for (partition_t id = 0; id < m_k; ++id) {
                size_t total_bound = 0;
                for (u64 t = 0; t < num_threads; ++t) {
                    offsets[id][t] = total_bound;
                    total_bound += thread_boundaries[t][id].size();
                }
                m_boundaries[id].resize(total_bound);
            }

            #pragma omp parallel num_threads(num_threads)
            {
                u64 tid = omp_get_thread_num();
                for (partition_t id = 0; id < m_k; ++id) {
                    const auto &local_buf = thread_boundaries[tid][id];
                    size_t start_offset = offsets[id][tid];
                    for (size_t i = 0; i < local_buf.size(); ++i) {
                        vertex_t u = local_buf[i];
                        m_boundaries[id][start_offset + i] = u;
                        m_vertex_idx[u] = start_offset + i;
                    }
                }
            }
        }

        void set_boundary_edges_count(const vertex_t u, const size_t count) {
            m_n_boundary_edges[u] = count;
        }

        void compute_from_scratch(const graph_t &g,
                                  const p_manager_t &p_manager,
                                  const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "compute_from_scratch");
            if (num_threads <= 1) {
                compute_from_scratch(g, p_manager);
                return;
            }

            parallel_reset(g.n, num_threads);

            struct BoundaryEntry { vertex_t u; partition_t id; };
            std::vector<std::vector<BoundaryEntry>> thread_entries(num_threads);

            #pragma omp parallel num_threads(num_threads)
            {
                u64 tid = omp_get_thread_num();
                auto &entries = thread_entries[tid];

                #pragma omp for schedule(guided)
                for (vertex_t u = 0; u < g.n; ++u) {
                    size_t n_different = 0;
                    partition_t u_id = p_manager[u];

                    for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                        n_different += (u_id != p_manager[g.edges_v[i]]);
                    }

                    if (n_different > 0) {
                        m_n_boundary_edges[u] = n_different;
                        entries.push_back({u, u_id});
                    }
                }
            }

            // Count per block
            std::vector<size_t> counts(m_k, 0);
            for (u64 t = 0; t < num_threads; ++t) {
                for (const auto &e : thread_entries[t]) {
                    counts[e.id]++;
                }
            }

            #pragma omp parallel for schedule(static) num_threads(num_threads)
            for (partition_t id = 0; id < m_k; ++id) {
                m_boundaries[id].resize(counts[id]);
                counts[id] = 0;
            }

            for (u64 t = 0; t < num_threads; ++t) {
                for (const auto &e : thread_entries[t]) {
                    size_t idx = counts[e.id]++;
                    m_boundaries[e.id][idx] = e.u;
                    m_vertex_idx[e.u] = idx;
                }
            }
        }

        void copy_from(const BoundaryVertexManager &bm) {
            for (vertex_t u = 0; u < m_n; u++) {
                m_n_boundary_edges[u] = bm.m_n_boundary_edges[u];
                m_vertex_idx[u] = bm.m_vertex_idx[u];
            }
            m_boundaries = bm.m_boundaries;
        }

    private:
        void remove(const vertex_t u,
                    const partition_t id) {
            ASSERT(id < m_k);
            auto &boundary = m_boundaries[id];
            size_t u_idx = m_vertex_idx[u];
            ASSERT(u_idx < boundary.size());
            vertex_t last_vertex = boundary.back();

            boundary[u_idx] = last_vertex;
            m_vertex_idx[last_vertex] = u_idx;
            boundary.pop_back();
        }

        void emplace(const vertex_t u,
                     const partition_t id) {
            m_vertex_idx[u] = m_boundaries[id].size();
            m_boundaries[id].push_back(u);
        }
    };
}

#endif //HEIPROMAP_BOUNDARY_VERTEX_MANGER_H
