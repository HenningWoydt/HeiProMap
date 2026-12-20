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

#ifndef HEIPROMAP_MAPPING_H
#define HEIPROMAP_MAPPING_H

#include <numeric>
#include <omp.h>
#include <vector>

#include "aligned_array.h"
#include "../definitions.h"

namespace HeiProMap {
    class Mapping {
        vertex_t old_n = 0;
        vertex_t coarse_n = 0;
        AlignedArray<vertex_t> map;

    public:
        explicit Mapping() = default;

        void initialize(vertex_t n) {
            old_n = n;
            map.initialize(n);
        }

        void set(vertex_t u, vertex_t v) { __atomic_store_n(&map[u], v, __ATOMIC_RELAXED); }
        vertex_t get(vertex_t u) const { return __atomic_load_n(&map[u], __ATOMIC_RELAXED); }
        void set_coarse_n(vertex_t n) { coarse_n = n; }
        vertex_t get_coarse_n() const { return coarse_n; }
        vertex_t get_old_n() const { return old_n; }

        // The mapping of a matching given by mate[0 .. old_n): mate[u] == none for an unmatched vertex, mate[u] = v and
        // mate[v] = u for a pair. A pair and an unmatched vertex get one coarse id, in order of the smallest member (the
        // same ids as numbering the vertices u with mate[u] == none or u < mate[u] in order). Sets the coarse n.
        template<typename MateT>
        void build_from_mates(const MateT *mate, const MateT none, const u64 threads) {
            const vertex_t n = old_n;
            const u64 T = (threads > 1 && n >= (1u << 16)) ? threads : 1;
            auto lo = [&](const u64 t) -> size_t { return static_cast<size_t>(n) * t / T; };
            auto is_rep = [&](const vertex_t u) { return mate[u] == none || static_cast<vertex_t>(mate[u]) > u; };
            std::vector<vertex_t> base(T + 1, 0);
            #pragma omp parallel for num_threads(T) schedule(static, 1) if (T > 1)
            for (u64 t = 0; t < T; ++t) {
                vertex_t c = 0;
                for (size_t u = lo(t); u < lo(t + 1); ++u) c += is_rep(static_cast<vertex_t>(u));
                base[t + 1] = c;
            }
            for (u64 t = 0; t < T; ++t) base[t + 1] += base[t];
            #pragma omp parallel for num_threads(T) schedule(static, 1) if (T > 1)
            for (u64 t = 0; t < T; ++t) {
                vertex_t next = base[t];
                for (size_t u = lo(t); u < lo(t + 1); ++u) {
                    if (is_rep(static_cast<vertex_t>(u))) map[u] = next++;
                }
            }
            #pragma omp parallel for num_threads(T) schedule(static, 1) if (T > 1)
            for (u64 t = 0; t < T; ++t) {
                for (size_t u = lo(t); u < lo(t + 1); ++u) {
                    if (!is_rep(static_cast<vertex_t>(u))) map[u] = map[mate[u]];
                }
            }
            coarse_n = base[T];
        }
    };
}

#endif //HEIPROMAP_MAPPING_H
