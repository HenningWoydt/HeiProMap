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

#ifndef HEIPROMAP_PARALLEL_SORT_H
#define HEIPROMAP_PARALLEL_SORT_H

#include <algorithm>
#include <cstddef>
#include <vector>

namespace HeiProMap {
    // Sorts v by cmp. With more than one thread and at least min_parallel elements, every thread sorts one chunk and
    // the sorted runs are then merged pairwise in parallel; otherwise std::sort. For a strict total order (no two
    // elements equivalent) both give the same result.
    template<typename T, typename Compare>
    void parallel_sort(std::vector<T> &v, const Compare &cmp, const int n_threads, const size_t min_parallel = 16384) {
        const size_t n = v.size();
        if (n_threads > 1 && n >= min_parallel) {
            const size_t chunk = (n + n_threads - 1) / n_threads;
            #pragma omp parallel for schedule(static) num_threads(n_threads)
            for (int t = 0; t < n_threads; ++t) {
                const size_t lo = static_cast<size_t>(t) * chunk;
                const size_t hi = std::min(n, lo + chunk);
                if (lo < hi) { std::sort(v.begin() + lo, v.begin() + hi, cmp); }
            }
            std::vector<T> tmp(n);
            size_t width = chunk;
            while (width < n) {
                const size_t num_pairs = (n + 2 * width - 1) / (2 * width);
                #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(num_pairs)))
                for (size_t p = 0; p < num_pairs; ++p) {
                    const size_t lo = p * 2 * width;
                    const size_t mid = std::min(n, lo + width);
                    const size_t hi = std::min(n, lo + 2 * width);
                    std::merge(v.begin() + lo, v.begin() + mid,
                               v.begin() + mid, v.begin() + hi,
                               tmp.begin() + lo, cmp);
                }
                v.swap(tmp);
                width *= 2;
            }
        } else {
            std::sort(v.begin(), v.end(), cmp);
        }
    }
} // namespace HeiProMap

#endif // HEIPROMAP_PARALLEL_SORT_H
