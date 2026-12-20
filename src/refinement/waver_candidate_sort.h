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

// Candidate sort (Waver). The refinements that search moves in parallel collect their candidates in one list per thread;
// waver_sort_candidates turns these into one list in a fixed order, independent of the thread schedule.

#ifndef HEIPROMAP_WAVER_CANDIDATE_SORT_H
#define HEIPROMAP_WAVER_CANDIDATE_SORT_H

#include <algorithm>
#include <iterator>
#include <vector>
#include <omp.h>

namespace HeiProMap {

    // The per-thread candidate lists of t_sc (member candidates, emptied) as one list all_candidates ordered by order:
    // for many candidates sorted per thread and merged as a parallel binary tree, otherwise concatenated and sorted.
    template<typename Scratch, typename Candidate, typename Order>
    void waver_sort_candidates(std::vector<Scratch> &t_sc, const int n_threads, const size_t total_cands,
                               std::vector<Candidate> &all_candidates, const Order order) {
        if (n_threads > 1 && total_cands >= 16384) {
            #pragma omp parallel for schedule(static) num_threads(n_threads)
            for (int t = 0; t < n_threads; ++t) {
                std::sort(t_sc[t].candidates.begin(), t_sc[t].candidates.end(), order);
            }
            std::vector<std::vector<Candidate>> cur(n_threads);
            for (int t = 0; t < n_threads; ++t) cur[t] = std::move(t_sc[t].candidates);
            while (cur.size() > 1) {
                const size_t pairs = cur.size() / 2;
                const size_t next_sz = (cur.size() + 1) / 2;
                std::vector<std::vector<Candidate>> nxt(next_sz);
                #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(pairs)))
                for (size_t i = 0; i < pairs; ++i) {
                    nxt[i].resize(cur[2 * i].size() + cur[2 * i + 1].size());
                    std::merge(cur[2 * i].begin(), cur[2 * i].end(),
                               cur[2 * i + 1].begin(), cur[2 * i + 1].end(),
                               nxt[i].begin(), order);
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
            std::sort(all_candidates.begin(), all_candidates.end(), order);
        }
    }

} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_CANDIDATE_SORT_H
