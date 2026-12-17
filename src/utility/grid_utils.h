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

#ifndef HEIPROMAP_GRID_UTILS_H
#define HEIPROMAP_GRID_UTILS_H

#include <cstddef>

#include "../definitions.h"

namespace HeiProMap {
    // Writes the (up to four) grid neighbors of cell b on a grid of width W with k cells (cell id = row * W + col)
    // to nbrs, in the order up, down, left, right, and returns how many there are.
    inline size_t grid_neighbors(const partition_t b, const size_t W, const partition_t k, partition_t *nbrs) {
        size_t cnt = 0;
        const size_t c = b % W;
        if (b >= static_cast<partition_t>(W)) nbrs[cnt++] = b - static_cast<partition_t>(W);
        if (b + static_cast<partition_t>(W) < k) nbrs[cnt++] = b + static_cast<partition_t>(W);
        if (c > 0) nbrs[cnt++] = b - 1;
        if (c + 1 < W && b + 1 < k) nbrs[cnt++] = b + 1;
        return cnt;
    }

    // Splits a cell id of a row-major grid of width W into (x, y) = (id % W, id / W). Instead of dividing it
    // multiplies by the precomputed reciprocal inv_W = ceil(2^64 / W), which is exact for W >= 2 and id < 2^32;
    // otherwise it falls back to plain division.
    struct GridIndex {
        u64 W = 1;
        u64 inv_W = 0;

        GridIndex() = default;
        explicit GridIndex(const u64 width)
            : W(width),
              inv_W(width >= 2 ? static_cast<u64>(((__uint128_t{1} << 64) + width - 1) / width) : 0) {}

        template<typename T>
        inline void xy(const partition_t id, T &x, T &y) const {
            if (__builtin_expect(W >= 2 && static_cast<u64>(id) < (u64{1} << 32), 1)) {
                y = static_cast<T>((static_cast<__uint128_t>(id) * inv_W) >> 64);
            } else {
                y = static_cast<T>(static_cast<u64>(id) / W);
            }
            x = static_cast<T>(id) - y * static_cast<T>(W);
        }

        // Manhattan distance between cells p and q.
        inline f64 distance(const partition_t p, const partition_t q) const;
    };

    // Manhattan distance between grid cells (x1, y1) and (x2, y2).
    template<typename T>
    inline f64 grid_distance(const T x1, const T y1, const T x2, const T y2) {
        return static_cast<f64>((x1 > x2 ? x1 - x2 : x2 - x1) + (y1 > y2 ? y1 - y2 : y2 - y1));
    }

    inline f64 GridIndex::distance(const partition_t p, const partition_t q) const {
        int64_t px, py, qx, qy;
        xy(p, px, py);
        xy(q, qx, qy);
        return grid_distance(px, py, qx, qy);
    }
}

#endif //HEIPROMAP_GRID_UTILS_H
