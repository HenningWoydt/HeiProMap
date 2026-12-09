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

#include <iterator>
#include "csr_graph.h"
#include "../distance_oracles/matrix_distance_oracle.h"
#include "partition_manager.h"
#include "../definitions.h"
#include "../utility/macros.h"

namespace HeiProMap {
    static constexpr vertex_t NO_VERTEX = std::numeric_limits<vertex_t>::max();

    class BoundaryVertexManager {
        vertex_t m_n = 0;
        partition_t m_k = 0;

        AlignedArray<vertex_t> m_n_boundary_edges; // number of boundary edges for each vertex
        // Flat doubly-linked list per partition block, backed entirely by AlignedArray
        AlignedArray<vertex_t> m_head;  // size m_k: head vertex for partition, or NO_VERTEX
        AlignedArray<size_t>   m_count; // size m_k: number of boundary vertices in partition
        AlignedArray<vertex_t> m_next;  // size m_n: next vertex in partition DLL, or NO_VERTEX
        AlignedArray<vertex_t> m_prev;  // size m_n: prev vertex in partition DLL, or NO_VERTEX

    public:
        // Forward iterator / view to allow `for (const vertex_t u : bv_manager.boundary(id))`
        // and standard range usage without allocating vectors.
        class View {
            const BoundaryVertexManager *m_mgr;
            partition_t m_id;
        public:
            class Iterator {
                const BoundaryVertexManager *m_mgr;
                vertex_t m_curr;
            public:
                using iterator_category = std::forward_iterator_tag;
                using value_type = vertex_t;
                using difference_type = std::ptrdiff_t;
                using pointer = const vertex_t*;
                using reference = const vertex_t&;

                Iterator(const BoundaryVertexManager *mgr, vertex_t curr) : m_mgr(mgr), m_curr(curr) {}
                vertex_t operator*() const { return m_curr; }
                Iterator &operator++() {
                    m_curr = m_mgr->m_next[m_curr];
                    return *this;
                }
                Iterator operator++(int) {
                    Iterator tmp = *this;
                    ++(*this);
                    return tmp;
                }
                bool operator==(const Iterator &other) const { return m_curr == other.m_curr; }
                bool operator!=(const Iterator &other) const { return m_curr != other.m_curr; }
            };

            View(const BoundaryVertexManager *mgr, partition_t id) : m_mgr(mgr), m_id(id) {}
            Iterator begin() const { return Iterator(m_mgr, m_mgr->m_head[m_id]); }
            Iterator end() const { return Iterator(m_mgr, NO_VERTEX); }
            size_t size() const { return m_mgr->m_count[m_id]; }
            bool empty() const { return m_mgr->m_count[m_id] == 0; }
        };

        size_t heap_bytes() const {
            return m_n_boundary_edges.heap_bytes() + m_head.heap_bytes() +
                   m_count.heap_bytes() + m_next.heap_bytes() + m_prev.heap_bytes();
        }

        void set_pool(MemoryPool *pool) {
            m_n_boundary_edges.set_pool(pool);
            m_head.set_pool(pool);
            m_count.set_pool(pool);
            m_next.set_pool(pool);
            m_prev.set_pool(pool);
        }

        void initialize(const vertex_t t_n,
                        const partition_t t_k,
                        MemoryPool *pool = nullptr) {
            if (pool) set_pool(pool);
            HEIPROMAP_PROFILE_SCOPE("misc", "BoundaryVertexManager", "initialize");

            m_n = t_n;
            m_k = t_k;

            m_n_boundary_edges.initialize(m_n, 0);
            m_head.initialize(m_k, NO_VERTEX);
            m_count.initialize(m_k, 0);
            m_next.initialize(m_n, NO_VERTEX);
            m_prev.initialize(m_n, NO_VERTEX);
        }

        ~BoundaryVertexManager() = default;

        size_t size(const partition_t id) const {
            ASSERT(id < m_k);
            return m_count[id];
        }

        size_t size() const {
            size_t n = 0;
            for (partition_t id = 0; id < m_k; ++id) {
                n += m_count[id];
            }
            return n;
        }

        vertex_t get(const partition_t id, const size_t i) const {
            ASSERT(id < m_k);
            ASSERT(i < m_count[id]);
            vertex_t curr = m_head[id];
            for (size_t step = 0; step < i; ++step) {
                curr = m_next[curr];
            }
            return curr;
        }

        View boundary(const partition_t id) const {
            ASSERT(id < m_k);
            return View(this, id);
        }

        // Compact read-only flat CSR snapshot of all block boundary lists.
        // Eliminates dependent linked-list pointer chasing (m_next[u]) during read-only Phase 1 scans.
        struct FlatView {
            std::vector<u32> off;
            std::vector<vertex_t> verts;

            inline const vertex_t *begin(const partition_t x) const { return verts.data() + off[x]; }
            inline const vertex_t *end(const partition_t x) const { return verts.data() + off[x + 1]; }
            inline size_t size(const partition_t x) const { return off[x + 1] - off[x]; }
        };

        void build_flat_view(FlatView &fv, const int n_threads) const {
            fv.off.resize(m_k + 1);
            fv.off[0] = 0;
            for (partition_t x = 0; x < m_k; ++x) {
                fv.off[x + 1] = fv.off[x] + static_cast<u32>(m_count[x]);
            }
            fv.verts.resize(fv.off[m_k]);
            #pragma omp parallel for schedule(dynamic, 256) num_threads(n_threads) if(m_k >= 4096 && n_threads > 1)
            for (partition_t x = 0; x < m_k; ++x) {
                vertex_t *dst = fv.verts.data() + fv.off[x];
                vertex_t curr = m_head[x];
                while (curr != NO_VERTEX) {
                    *dst++ = curr;
                    curr = m_next[curr];
                }
            }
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
                link_front(u, id);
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
                link_front(u, id);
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
                unlink(u, old_id);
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
                        unlink(v, v_id);
                    }
                } else if (v_id == old_id) {
                    m_n_boundary_edges[u] += 1;
                    m_n_boundary_edges[v] += 1;
                    if (m_n_boundary_edges[v] == 1) {
                        link_front(v, v_id);
                    }
                }
            }

            if (m_n_boundary_edges[u] > 0) {
                link_front(u, new_id);
            }
        }

        void compute_from_scratch(const graph_t &g,
                                  const p_manager_t &p_manager) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "compute_from_scratch_serial");
            reset(g.n);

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
                    add_boundary_vertex_from_count(u, u_id, n_different);
                }
            }
        }

        void add_boundary_vertex_from_count(const vertex_t u,
                                            const partition_t id,
                                            const size_t n_boundary_edges) {
            if (n_boundary_edges == 0) return;

            m_n_boundary_edges[u] = n_boundary_edges;
            link_front(u, id);
        }

        void reset(const vertex_t n) {
            HEIPROMAP_PROFILE_SCOPE("misc", "BoundaryVertexManager", "reset");

            m_n = n;
            m_n_boundary_edges.initialize(m_n, 0);
            m_head.initialize(m_k, NO_VERTEX);
            m_count.initialize(m_k, 0);
            m_next.initialize(m_n, NO_VERTEX);
            m_prev.initialize(m_n, NO_VERTEX);
        }

        void reset() {
            reset(m_n);
        }

        void parallel_reset(const vertex_t n, const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "parallel_reset");

            m_n = n;
            m_n_boundary_edges.initialize(m_n);
            m_next.initialize(m_n);
            m_prev.initialize(m_n);
            m_head.initialize(m_k);
            m_count.initialize(m_k);

            #pragma omp parallel num_threads(num_threads)
            {
                u64 tid = omp_get_thread_num();
                vertex_t chunk = (m_n + num_threads - 1) / num_threads;
                vertex_t start_u = tid * chunk;
                vertex_t end_u = std::min(m_n, start_u + chunk);
                if (start_u < end_u) {
                    std::fill_n(m_n_boundary_edges.get_ptr() + start_u, end_u - start_u, 0);
                    std::fill_n(m_next.get_ptr() + start_u, end_u - start_u, NO_VERTEX);
                    std::fill_n(m_prev.get_ptr() + start_u, end_u - start_u, NO_VERTEX);
                }
            }
            #pragma omp parallel for schedule(static) num_threads(num_threads)
            for (partition_t id = 0; id < m_k; ++id) {
                m_head[id] = NO_VERTEX;
                m_count[id] = 0;
            }
        }

        void parallel_reset(const u64 num_threads) {
            parallel_reset(m_n, num_threads);
        }

        void set_boundary_edges_count(const vertex_t u, const size_t count) {
            m_n_boundary_edges[u] = count;
        }

        void compute_from_scratch(const graph_t &g,
                                  const p_manager_t &p_manager,
                                  const u64 num_threads) {
            HEIPROMAP_PROFILE_SCOPE("recompute_datastructures", "bv_manager", "compute_from_scratch");
            if (num_threads <= 1 || m_k < num_threads) {
                compute_from_scratch(g, p_manager);
                return;
            }

            m_n = g.n;
            m_n_boundary_edges.initialize(m_n);
            m_next.initialize(m_n);
            m_prev.initialize(m_n);
            m_head.initialize(m_k);
            m_count.initialize(m_k);

            const u64 T = num_threads;
            const partition_t block_chunk = (m_k + T - 1) / T;
            // thread_buckets[tid][b] stores boundary vertices u discovered by thread tid whose block belongs to bucket b
            std::vector<std::vector<std::vector<vertex_t>>> thread_buckets(T, std::vector<std::vector<vertex_t>>(T));

            #pragma omp parallel num_threads(T)
            {
                const u64 tid = static_cast<u64>(omp_get_thread_num());
                auto &my_buckets = thread_buckets[tid];

                // Reset m_head/m_count for this thread's block range
                const partition_t b_start = tid * block_chunk;
                const partition_t b_end = std::min(m_k, b_start + block_chunk);
                for (partition_t id = b_start; id < b_end; ++id) {
                    m_head[id] = NO_VERTEX;
                    m_count[id] = 0;
                }

                // Deterministic static partition over u = 0..g.n-1; fuses m_n_boundary_edges/m_next/m_prev reset
                const vertex_t v_chunk = (g.n + T - 1) / T;
                const vertex_t u_start = tid * v_chunk;
                const vertex_t u_end = std::min(g.n, u_start + v_chunk);
                for (vertex_t u = u_start; u < u_end; ++u) {
                    size_t n_different = 0;
                    const partition_t u_id = p_manager[u];
                    for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                        n_different += (u_id != p_manager[g.edges_v[i]]);
                    }
                    m_n_boundary_edges[u] = n_different;
                    m_next[u] = NO_VERTEX;
                    m_prev[u] = NO_VERTEX;
                    if (n_different > 0) {
                        const u64 b = static_cast<u64>(u_id / block_chunk);
                        my_buckets[b].push_back(u);
                    }
                }

                #pragma omp barrier

                // Parallel deterministic linked-list insertion: thread tid owns blocks [b_start, b_end)
                // Visiting t = 0..T-1 preserves exact u = 0..g.n-1 insertion order.
                for (u64 t = 0; t < T; ++t) {
                    const auto &vec = thread_buckets[t][tid];
                    for (const vertex_t u : vec) {
                        link_front(u, p_manager[u]);
                    }
                }
            }
        }

        void copy_from(const BoundaryVertexManager &bm) {
            m_n = bm.m_n;
            m_k = bm.m_k;
            m_n_boundary_edges.initialize(m_n);
            m_next.initialize(m_n);
            m_prev.initialize(m_n);
            m_head.initialize(m_k);
            m_count.initialize(m_k);

            for (vertex_t u = 0; u < m_n; ++u) {
                m_n_boundary_edges[u] = bm.m_n_boundary_edges[u];
                m_next[u] = bm.m_next[u];
                m_prev[u] = bm.m_prev[u];
            }
            for (partition_t id = 0; id < m_k; ++id) {
                m_head[id] = bm.m_head[id];
                m_count[id] = bm.m_count[id];
            }
        }

    private:
        inline void link_front(const vertex_t u, const partition_t id) {
            ASSERT(id < m_k);
            ASSERT(u < m_n);
            vertex_t old_head = m_head[id];
            m_next[u] = old_head;
            m_prev[u] = NO_VERTEX;
            if (old_head != NO_VERTEX) {
                m_prev[old_head] = u;
            }
            m_head[id] = u;
            m_count[id]++;
        }

        inline void unlink(const vertex_t u, const partition_t id) {
            ASSERT(id < m_k);
            ASSERT(u < m_n);
            vertex_t p = m_prev[u];
            vertex_t n = m_next[u];

            if (p != NO_VERTEX) {
                m_next[p] = n;
            } else {
                ASSERT(m_head[id] == u);
                m_head[id] = n;
            }

            if (n != NO_VERTEX) {
                m_prev[n] = p;
            }

            m_prev[u] = NO_VERTEX;
            m_next[u] = NO_VERTEX;
            ASSERT(m_count[id] > 0);
            m_count[id]--;
        }
    };
}

#endif //HEIPROMAP_BOUNDARY_VERTEX_MANGER_H
