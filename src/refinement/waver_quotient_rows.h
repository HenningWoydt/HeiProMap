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

// The quotient graph of the Waver refinements, kept as one row per block (WaverQuotientRows), and the prefetching of the
// edge scans over a list of vertices (prefetch_ahead).

#ifndef HEIPROMAP_WAVER_QUOTIENT_ROWS_H
#define HEIPROMAP_WAVER_QUOTIENT_ROWS_H

#include <algorithm>
#include <cstring>
#include <utility>
#include <vector>

#include "../definitions.h"
#include "../datastructures/boundary_vertex_manger.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"

namespace HeiProMap {
    // The scans over the edges of a list of vertices read the neighbor list of a vertex and the block of each neighbor,
    // at random places of arrays that are far larger than the cache. While vertex i is worked on, the data of the next
    // ones is requested: the start of the neighbor list of vertex i + 8, the neighbor list of vertex i + 4, the
    // blocks of the neighbors of vertex i + 2. verts: the list of n vertices.
    inline void prefetch_ahead(const CSRGraph &g, const PartitionManager &pm, const size_t i, const size_t n,
                               const vertex_t *verts) {
        if (i + 8 < n) { __builtin_prefetch(&g.neighborhoods[verts[i + 8]]); }
        if (i + 4 < n) {
            const vertex_t u = verts[i + 4];
            __builtin_prefetch(&g.edges_v[g.neighborhoods[u]]);
            if (!g.uniform_e_weights) { __builtin_prefetch(&g.edges_w[g.neighborhoods[u]]); }
        }
        if (i + 2 < n) {
            const vertex_t u = verts[i + 2];
            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                __builtin_prefetch(&pm[g.edges_v[j]]);
            }
        }
    }

    // Orders of pairs by their first element (a block or a vertex): for std::sort and for std::lower_bound with a key.
    struct PairFirstLess {
        template<typename P>
        bool operator()(const P &a, const P &b) const { return a.first < b.first; }
    };
    struct PairFirstBefore {
        template<typename P, typename T>
        bool operator()(const P &p, const T &t) const { return p.first < t; }
    };

    // The quotient graph, kept as one row per block: the blocks it exchanges messages with (sorted by id) and the
    // edge weight to each. A row is built on first use from the boundary vertices of its block and dropped when a
    // move changes it, so no quotient graph has to be maintained outside the refinements that use it.
    class WaverQuotientRows {
    public:
        struct Entry {
            partition_t target;
            weight_t weight;
        };

        // The orders of a row: by target block.
        static bool target_before(const Entry &e, const partition_t t) { return e.target < t; }
        static bool target_less(const Entry &a, const Entry &b) { return a.target < b.target; }

        void initialize(const CSRGraph &t_g, const PartitionManager &t_pm, const BoundaryVertexManager &t_bv, const partition_t k) {
            g = &t_g;
            pm = &t_pm;
            bv = &t_bv;
            rows.assign(k, {});
            valid.assign(k, 0);
            acc.clear();
        }

        // Compact read-only flat CSR snapshot for cache-friendly Phase 1 exploration
        // (eliminates 2-level pointer chasing across 862k heap std::vectors).
        struct FlatView {
            std::vector<u32> off;
            std::vector<Entry> data;

            inline const Entry *row_begin(const partition_t x) const { return data.data() + off[x]; }
            inline const Entry *row_end(const partition_t x) const { return data.data() + off[x + 1]; }
            inline size_t row_size(const partition_t x) const { return off[x + 1] - off[x]; }

            inline weight_t weight(const partition_t x, const partition_t y) const {
                const Entry *beg = data.data() + off[x];
                const Entry *end = data.data() + off[x + 1];
                const Entry *it = std::lower_bound(beg, end, y, target_before);
                return (it != end && it->target == y) ? it->weight : 0;
            }

            inline void prefetch(const partition_t x) const {
                const Entry *p = data.data() + off[x];
                __builtin_prefetch(p);
                __builtin_prefetch(p + 4);
            }
        };

        void build_flat_view(FlatView &fv, const int n_threads) const {
            const size_t k = rows.size();
            fv.off.resize(k + 1);
            fv.off[0] = 0;
            for (size_t x = 0; x < k; ++x) {
                fv.off[x + 1] = fv.off[x] + static_cast<u32>(rows[x].size());
            }
            fv.data.resize(fv.off[k]);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096 && n_threads > 1)
            for (size_t x = 0; x < k; ++x) {
                const auto &r = rows[x];
                if (!r.empty()) {
                    std::memcpy(fv.data.data() + fv.off[x], r.data(), r.size() * sizeof(Entry));
                }
            }
        }

        const std::vector<Entry> &neighbors(const partition_t x) {
            if (!valid[x]) { build(x); }
            return rows[x];
        }

        const std::vector<Entry> &neighbors_const(const partition_t x) const {
            return rows[x];
        }

        weight_t weight_const(const partition_t x, const partition_t y) const {
            const std::vector<Entry> &row = rows[x];
            const auto it = std::lower_bound(row.begin(), row.end(), y, target_before);
            return it != row.end() && it->target == y ? it->weight : 0;
        }

        void build_all_parallel(const int n_threads, const BoundaryVertexManager::FlatView *flat_bv = nullptr) {
            const partition_t k = rows.size();
            if (n_threads <= 1 || k < 256) {
                for (partition_t x = 0; x < k; ++x) {
                    if (!valid[x]) { build(x); }
                }
                return;
            }
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<Entry> local_tmp;
                std::vector<vertex_t> local_bnd;
                local_tmp.reserve(32);
                local_bnd.reserve(32);
                #pragma omp for schedule(dynamic, 128)
                for (partition_t x = 0; x < k; ++x) {
                    if (valid[x]) { continue; }
                    local_tmp.clear();
                    const vertex_t *bptr = nullptr;
                    size_t nb = 0;
                    if (flat_bv) {
                        bptr = flat_bv->begin(x);
                        nb = flat_bv->size(x);
                    } else {
                        local_bnd.clear();
                        for (const vertex_t u : bv->boundary(x)) { local_bnd.push_back(u); }
                        bptr = local_bnd.data();
                        nb = local_bnd.size();
                    }
                    for (size_t bi = 0; bi < nb; ++bi) {
                        prefetch_ahead(*g, *pm, bi, nb, bptr);
                        const vertex_t u = bptr[bi];
                        for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                            const partition_t d = (*pm)[g->edges_v[j]];
                            if (d == x) { continue; }
                            const weight_t w = g->edge_w(j);
                            if (!local_tmp.empty() && local_tmp.back().target == d) {
                                local_tmp.back().weight += w;
                            } else {
                                local_tmp.push_back({d, w});
                            }
                        }
                    }
                    std::vector<Entry> &row = rows[x];
                    row.clear();
                    if (!local_tmp.empty()) {
                        std::sort(local_tmp.begin(), local_tmp.end(), target_less);
                        size_t wr = 0;
                        for (size_t rd = 1; rd < local_tmp.size(); ++rd) {
                            if (local_tmp[rd].target == local_tmp[wr].target) {
                                local_tmp[wr].weight += local_tmp[rd].weight;
                            } else {
                                local_tmp[++wr] = local_tmp[rd];
                            }
                        }
                        row.assign(local_tmp.begin(), local_tmp.begin() + wr + 1);
                    }
                    valid[x] = 1;
                }
            }
        }

        // Edge weight between the blocks x and y (x != y), 0 if they exchange no message.
        weight_t weight(const partition_t x, const partition_t y) {
            const std::vector<Entry> &row = neighbors(x);
            const auto it = std::lower_bound(row.begin(), row.end(), y, target_before);
            return it != row.end() && it->target == y ? it->weight : 0;
        }

        // Applies a change of the weight between the blocks x and y to the row of x. A row that has not been built
        // yet is left alone: it is built from the partition when it is first used.
        void add(const partition_t x, const partition_t y, const weight_t delta) {
            if (!valid[x]) { return; }
            std::vector<Entry> &row = rows[x];
            auto it = std::lower_bound(row.begin(), row.end(), y, target_before);
            if (it != row.end() && it->target == y) {
                it->weight += delta;
                if (it->weight == 0) { row.erase(it); }
            } else {
                row.insert(it, Entry{y, delta});
            }
        }

        // A group moved from the block a to the block c, after the move. ext holds the weight (d, w) from the group to
        // every block d != a, to_a the weight from the group to the vertices left in a.
        void apply_group_move(const partition_t a, const partition_t c,
                              const std::pair<partition_t, weight_t> *ext, const size_t e_len,
                              const weight_t to_a) {
            for (size_t i = 0; i < e_len; ++i) {
                const partition_t d = ext[i].first;
                const weight_t w = ext[i].second;
                add(a, d, -w);
                if (d == c) {
                    add(c, a, -w); // the edges between the group and c are inside c now
                } else {
                    add(c, d, w);
                    add(d, a, -w);
                    add(d, c, w);
                }
            }
            if (to_a > 0) {
                // the edges between the group and the rest of a are cut now
                add(a, c, to_a);
                add(c, a, to_a);
            }
        }

        void apply_group_move(const partition_t a, const partition_t c,
                              const std::vector<std::pair<partition_t, weight_t> > &ext, const weight_t to_a) {
            apply_group_move(a, c, ext.data(), ext.size(), to_a);
        }

        // Snapshot and restore rows for zero-overhead trial moves without updating boundary managers
        struct RowSnapshot {
            partition_t x;
            std::vector<Entry> row;
        };

        void snapshot_rows(const std::vector<partition_t> &affected,
                           std::vector<RowSnapshot> &out) {
            if (out.size() < affected.size()) { out.resize(affected.size()); }
            for (size_t i = 0; i < affected.size(); ++i) {
                const partition_t x = affected[i];
                if (!valid[x]) { build(x); }
                out[i].x = x;
                out[i].row = rows[x];
            }
        }

        void restore_rows(const std::vector<RowSnapshot> &snap, size_t count) {
            for (size_t i = 0; i < count; ++i) {
                rows[snap[i].x] = snap[i].row;
            }
        }

    private:
        const CSRGraph *g = nullptr;
        const PartitionManager *pm = nullptr;
        const BoundaryVertexManager *bv = nullptr;
        std::vector<std::vector<Entry> > rows;
        std::vector<char> valid;
        std::vector<weight_t> acc; // scratch: weight from the block being built to each block
        std::vector<partition_t> dirty; // blocks with a non-zero entry in acc

        void build(const partition_t x) {
            if (acc.size() < rows.size()) { acc.assign(rows.size(), 0); }
            for (const vertex_t u : bv->boundary(x)) {
                for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                    const partition_t d = (*pm)[g->edges_v[j]];
                    if (d == x) { continue; }
                    if (acc[d] == 0) { dirty.push_back(d); }
                    acc[d] += g->edge_w(j);
                }
            }
            std::sort(dirty.begin(), dirty.end());
            std::vector<Entry> &row = rows[x];
            row.clear();
            for (const partition_t d: dirty) {
                row.push_back({d, acc[d]});
                acc[d] = 0;
            }
            dirty.clear();
            valid[x] = 1;
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_QUOTIENT_ROWS_H
