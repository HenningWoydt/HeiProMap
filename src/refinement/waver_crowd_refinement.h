// Crowd refinement (Waver). The scheduler places a message against everything its bounding box on the PE grid can
// touch, so messages whose boxes overlap compete. This refiner shortens and separates the boxes: for the most crowded
// messages (highest mean cover inside the box) it moves the sender group of either end to the other end or a neighbor of
// it, if that lowers the sum of squared covers of the grid cells. A move may not create more messages than it removes and
// no block may get more neighbors than the busiest had at the start of the round. Unit of work: whole sender groups.

#ifndef HEIPROMAP_WAVER_CROWD_REFINEMENT_H
#define HEIPROMAP_WAVER_CROWD_REFINEMENT_H

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#include <omp.h>

#include "../utility/profiler.h"
#include "waver_group_moves.h"
#include "waver_region_load.h"

namespace HeiProMap {
    // Hyperparameters of the crowd refinement.
    class WaverCrowdRefinementConfiguration {
    public:
        explicit WaverCrowdRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_rounds = 5;      // rounds; stops earlier once a round commits no move
        f64 top_fraction = 0.2;  // the share of messages, most crowded first, that is worked on in a round
        f64 min_gain = 0.5;      // a move must lower the overlap sum by more than this
        f64 gain_cutoff_fraction = 0.0;  // 0.0: replay 100% of speculative moves for best makespan/hop_vol
        u64 threads = 1;
        bool verbose = false;
    };

    // Crowd refinement: shortens and separates the bounding boxes of the messages.
    //
    // The scheduler places a message against everything its bounding box can touch, so a message competes with every
    // other message whose box overlaps its own. A message is a pair of blocks that exchange halo values, and its box is
    // the rectangle spanned by the two blocks on the grid. The cover of a grid cell is the number of boxes that contain
    // it; the sum of the squared covers is the number of ordered pairs of boxes, weighted by the area they share, so
    // lowering it lowers both the cover (long boxes) and the crowd (boxes in busy regions).
    //
    // For the most crowded messages (mean cover inside their box), the sender group of either endpoint is moved to the
    // other endpoint or to one of its neighbors, if that lowers the sum of squared covers. The boxes that appear and
    // disappear by the move are found from the quotient rows, and the cover grid is updated as they are priced. A move
    // must not create more messages than it removes, and no block may get more neighbors than the busiest block
    // had at the start of the round, so the engine load does not pay for the shorter boxes.
    class WaverCrowdRefinement {
        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;
        using bv_manager_t = BoundaryVertexManager;
        using Base = WaverGroupMoves;

    public:
        struct CrowdCandidate {
            partition_t from;
            partition_t to;
            partition_t via = 0; // the other end of the message the group was taken from; (from, via) is unique
            weight_t group_weight;
            int64_t gain; // -best_overlap
            std::vector<vertex_t> group;
        };

    private:
        template<typename DistanceOracleT>
        class CrowdEngine : public Base::Engine<DistanceOracleT> {
            using E = Base::Engine<DistanceOracleT>;
            using E::g; using E::pm; using E::quotient;
            using E::collect_group; using E::measure; using E::apply; using E::targets_of;

            struct PairChange {
                partition_t p, q;   // p < q
                weight_t delta;
            };

        public:
            CrowdEngine(graph_t &t_g, p_manager_t &t_pm, bv_manager_t &t_bv, const DistanceOracleT &t_oracle,
                        const WaverCrowdRefinementConfiguration &t_crowd,
                        const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                        MemoryPool *t_pool = nullptr)
                : E(t_g, t_pm, t_bv, t_oracle, t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, t_pool),
                  crowd(t_crowd) {
                W = static_cast<int64_t>(t_oracle.current_W());
                H = (static_cast<int64_t>(this->k) + W - 1) / W;
                cover.assign(static_cast<size_t>(W * H), 0);
            }

            void init_cover() {
                const int n_threads = omp_in_parallel() ? 1 : omp_get_max_threads();
                if (n_threads > 1) {
                    quotient.build_all_parallel(n_threads);
                }
                // Build cover via 2D difference array (imos 2D) in O(|E_q| + W*H) instead of O(sum of box areas).
                const size_t W1 = static_cast<size_t>(W + 1);
                const size_t H1 = static_cast<size_t>(H + 1);
                std::vector<int64_t> diff(W1 * H1, 0);
                const partition_t k = this->k;
                for (partition_t a = 0; a < k; ++a) {
                    const int64_t ax = static_cast<int64_t>(a) % W, ay = static_cast<int64_t>(a) / W;
                    for (const auto &he: quotient.neighbors(a)) {
                        if (a >= he.target) { continue; }
                        const int64_t bx = static_cast<int64_t>(he.target) % W, by = static_cast<int64_t>(he.target) / W;
                        const size_t x0 = static_cast<size_t>(std::min(ax, bx));
                        const size_t x1 = static_cast<size_t>(std::max(ax, bx));
                        const size_t y0 = static_cast<size_t>(std::min(ay, by));
                        const size_t y1 = static_cast<size_t>(std::max(ay, by));
                        diff[y0 * W1 + x0] += 1;
                        diff[y0 * W1 + (x1 + 1)] -= 1;
                        diff[(y1 + 1) * W1 + x0] -= 1;
                        diff[(y1 + 1) * W1 + (x1 + 1)] += 1;
                    }
                }
                for (int64_t y = 0; y < H; ++y) {
                    int64_t row_acc = 0;
                    const size_t yu = static_cast<size_t>(y);
                    for (int64_t x = 0; x < W; ++x) {
                        const size_t xu = static_cast<size_t>(x);
                        row_acc += diff[yu * W1 + xu];
                        const int64_t above = (y > 0) ? cover[(yu - 1) * static_cast<size_t>(W) + xu] : 0;
                        cover[yu * static_cast<size_t>(W) + xu] = above + row_acc;
                    }
                }
            }

            void build_cover_ps(std::vector<int64_t> &ps) const {
                const size_t W1 = static_cast<size_t>(W + 1);
                const size_t H1 = static_cast<size_t>(H + 1);
                ps.assign(W1 * H1, 0);
                for (int64_t y = 0; y < H; ++y) {
                    const size_t yu = static_cast<size_t>(y);
                    int64_t row_sum = 0;
                    for (int64_t x = 0; x < W; ++x) {
                        const size_t xu = static_cast<size_t>(x);
                        row_sum += cover[yu * static_cast<size_t>(W) + xu];
                        ps[(yu + 1) * W1 + (xu + 1)] = ps[yu * W1 + (xu + 1)] + row_sum;
                    }
                }
            }

            int64_t grid_W() const { return W; }
            int64_t grid_H() const { return H; }

            void set_cover(const std::vector<int64_t> &shared_cover) {
                cover = shared_cover;
            }

            const std::vector<int64_t> &get_cover() const {
                return cover;
            }

            auto &get_quotient() { return quotient; }

            void set_degree_cap(size_t cap) { degree_cap = cap; }

            // Find all quotient messages with their crowd score
            void gather_messages(std::vector<std::pair<f64, std::pair<partition_t, partition_t>>> &messages,
                                 size_t &max_degree, f64 &cover_sum, f64 &crowd_sum) {
                const partition_t k = this->k;
                max_degree = 0;
                cover_sum = 0.0;
                crowd_sum = 0.0;
                for (partition_t a = 0; a < k; ++a) {
                    max_degree = std::max(max_degree, quotient.neighbors(a).size());
                    for (const auto &he: quotient.neighbors(a)) {
                        if (a >= he.target) { continue; }
                        const f64 c = crowd_of(a, he.target);
                        messages.push_back({c, {a, he.target}});
                        crowd_sum += c;
                        cover_sum += static_cast<f64>(area_of(a, he.target));
                    }
                }
            }

            // Speculatively evaluate move of sender group from x towards y
            bool speculate_move(const partition_t x, const partition_t y, CrowdCandidate &cand) {
                Base::Candidate group;
                collect_group(x, y, group.group);
                if (group.group.empty()) { return false; }
                measure(x, group);
                if (pm.bweights[x] - group.weight < pm.get_lmin(x)) { return false; }
                std::vector<partition_t> targets;
                targets_of(x, y, targets);

                partition_t best = NO_ID;
                int64_t best_overlap = 0;
                bool any = false;
                std::vector<std::pair<std::pair<partition_t, partition_t>, int>> applied;
                for (const partition_t c: targets) {
                    if (pm.bweights[c] + group.weight > pm.get_lmax(c)) { continue; }
                    any = true;
                    bool ok = true;
                    const int64_t d = price(x, c, group, applied, ok);
                    undo_boxes(applied);
                    if (ok && static_cast<f64>(d) < -crowd.min_gain && d < best_overlap) {
                        best_overlap = d;
                        best = c;
                    }
                }
                if (!any || best == NO_ID) { return false; }

                cand.from = x;
                cand.to = best;
                cand.group_weight = group.weight;
                cand.gain = -best_overlap;
                cand.group = std::move(group.group);
                return true;
            }

            // Execute a committed move on the primary engine (updates quotient, cover, partition)
            WaverRegionLoad *ext_tracker = nullptr;
            void set_ext_tracker(WaverRegionLoad *t) { ext_tracker = t; }

            // Returns the actual overlap change (< 0 means improvement, so gain = -actual_d)
            int64_t commit_move(const CrowdCandidate &cand) {
                Base::Candidate group;
                group.group = cand.group;
                measure(cand.from, group);
                std::vector<std::pair<std::pair<partition_t, partition_t>, int>> applied;
                bool ok = true;
                const int64_t d = price(cand.from, cand.to, group, applied, ok);
                // leaves cover updated!
                applied.clear();
                apply(group, cand.from, cand.to);
                if (ext_tracker) {
                    for (const vertex_t u : group.group) { ext_tracker->move(u, cand.from, cand.to); }
                }
                return d;
            }

            void run() {
                init_cover();
                const partition_t k = this->k;
                for (u64 round = 0; round < crowd.max_rounds; ++round) {
                    std::vector<std::pair<f64, std::pair<partition_t, partition_t>>> messages;
                    size_t max_degree = 0;
                    f64 cover_sum = 0.0, crowd_sum = 0.0;
                    gather_messages(messages, max_degree, cover_sum, crowd_sum);
                    if (messages.empty()) { return; }
                    std::sort(messages.begin(), messages.end(),
                              [](const auto &x, const auto &y) { return x.first > y.first; });
                    messages.resize(std::max<size_t>(1, static_cast<size_t>(crowd.top_fraction *
                                                                            static_cast<f64>(messages.size()))));
                    degree_cap = max_degree;

                    u64 tried = 0, kept = 0;
                    f64 gain = 0.0;
                    for (const auto &[c, ab]: messages) {
                        const auto [a, b] = ab;
                        if (quotient.weight(a, b) == 0) { continue; }
                        for (int side = 0; side < 2; ++side) {
                            f64 g_gain = 0.0;
                            const int r = try_move(side == 0 ? a : b, side == 0 ? b : a, g_gain);
                            if (r == 0) { continue; }
                            ++tried;
                            if (r > 0) {
                                ++kept;
                                gain += g_gain;
                                break;
                            }
                        }
                    }
                    if (crowd.verbose) {
                        std::cout << "[crowd] round " << round << ": " << messages.size() << " of "
                                  << static_cast<size_t>(messages.size() / std::max(crowd.top_fraction, 1e-9))
                                  << " messages, mean crowd " << crowd_sum / static_cast<f64>(messages.size() /
                                      std::max(crowd.top_fraction, 1e-9))
                                  << ", total area " << cover_sum << ", " << tried << " moves tried, " << kept
                                  << " kept, overlap gain " << gain << std::endl;
                    }
                    if (kept == 0) { break; }
                }
            }

        private:
            const WaverCrowdRefinementConfiguration &crowd;
            int64_t W = 1, H = 1;
            std::vector<int64_t> cover;
            size_t degree_cap = 0;

            struct Box {
                int64_t x0, x1, y0, y1;
            };

            Box box_of(const partition_t p, const partition_t q) const {
                const int64_t px = static_cast<int64_t>(p) % W, py = static_cast<int64_t>(p) / W;
                const int64_t qx = static_cast<int64_t>(q) % W, qy = static_cast<int64_t>(q) / W;
                return {std::min(px, qx), std::max(px, qx), std::min(py, qy), std::max(py, qy)};
            }

            int64_t area_of(const partition_t p, const partition_t q) const {
                const Box b = box_of(p, q);
                return (b.x1 - b.x0 + 1) * (b.y1 - b.y0 + 1);
            }

            // The mean cover inside the box of a message.
            f64 crowd_of(const partition_t p, const partition_t q) const {
                const Box b = box_of(p, q);
                int64_t sum = 0;
                for (int64_t y = b.y0; y <= b.y1; ++y) {
                    for (int64_t x = b.x0; x <= b.x1; ++x) { sum += cover[static_cast<size_t>(y * W + x)]; }
                }
                return static_cast<f64>(sum) / static_cast<f64>((b.x1 - b.x0 + 1) * (b.y1 - b.y0 + 1));
            }

            // Adds (+1) or removes (-1) the box of a message and returns the change of the sum of squared covers.
            int64_t change_box(const partition_t p, const partition_t q, const int sign) {
                const Box b = box_of(p, q);
                int64_t d = 0;
                for (int64_t y = b.y0; y <= b.y1; ++y) {
                    for (int64_t x = b.x0; x <= b.x1; ++x) {
                        int64_t &c = cover[static_cast<size_t>(y * W + x)];
                        if (sign > 0) {
                            d += 2 * c + 1;
                            ++c;
                        } else {
                            --c;
                            d -= 2 * c + 1;
                        }
                    }
                }
                return d;
            }

            // The change of the pair weights if the group moves from x to c.
            void pair_changes(const partition_t x, const partition_t c, const Base::Candidate &group,
                              std::vector<PairChange> &out) const {
                auto add = [&](partition_t p, partition_t q, weight_t d) {
                    if (p == q || d == 0) { return; }
                    if (p > q) { std::swap(p, q); }
                    out.push_back({p, q, d});
                };
                out.clear();
                for (const auto &[d, w]: group.ext) {
                    add(x, d, -w);
                    if (d != c) { add(c, d, w); }
                }
                add(x, c, group.weight_to_own);
                std::sort(out.begin(), out.end(), [](const PairChange &a, const PairChange &b) {
                    return a.p != b.p ? a.p < b.p : a.q < b.q;
                });
                size_t w = 0;
                for (size_t i = 0; i < out.size(); ++i) {
                    if (w > 0 && out[w - 1].p == out[i].p && out[w - 1].q == out[i].q) {
                        out[w - 1].delta += out[i].delta;
                    } else {
                        out[w++] = out[i];
                    }
                }
                out.resize(w);
            }

            // Prices the move of `group` from x to c: updates the cover grid for the boxes that appear and disappear,
            // and returns the change of the overlap sum. `ok` is false if the move would create more messages than it
            // removes or give some block too many neighbors. The grid is left as after the move; undo_boxes()
            // restores it.
            int64_t price(const partition_t x, const partition_t c, const Base::Candidate &group,
                      std::vector<std::pair<std::pair<partition_t, partition_t>, int>> &applied, bool &ok) {
                std::vector<PairChange> changes;
                pair_changes(x, c, group, changes);
                int64_t d_overlap = 0;
                int appear = 0, vanish = 0;
                ok = true;
                std::vector<std::pair<partition_t, int>> degree_change;
                for (const PairChange &ch: changes) {
                    const weight_t old_w = quotient.weight(ch.p, ch.q);
                    const weight_t new_w = old_w + ch.delta;
                    if (old_w == 0 && new_w > 0) {
                        ++appear;
                        d_overlap += change_box(ch.p, ch.q, +1);
                        applied.push_back({{ch.p, ch.q}, +1});
                        degree_change.push_back({ch.p, 1});
                        degree_change.push_back({ch.q, 1});
                    } else if (old_w > 0 && new_w <= 0) {
                        ++vanish;
                        d_overlap += change_box(ch.p, ch.q, -1);
                        applied.push_back({{ch.p, ch.q}, -1});
                        degree_change.push_back({ch.p, -1});
                        degree_change.push_back({ch.q, -1});
                    }
                }
                if (appear > vanish) { ok = false; }
                std::sort(degree_change.begin(), degree_change.end());
                for (size_t i = 0; i < degree_change.size() && ok;) {
                    size_t j = i;
                    int net = 0;
                    while (j < degree_change.size() && degree_change[j].first == degree_change[i].first) {
                        net += degree_change[j].second;
                        ++j;
                    }
                    if (net > 0 && quotient.neighbors(degree_change[i].first).size() + static_cast<size_t>(net) >
                                       degree_cap) {
                        ok = false;
                    }
                    i = j;
                }
                return d_overlap;
            }

            void undo_boxes(std::vector<std::pair<std::pair<partition_t, partition_t>, int>> &applied) {
                for (size_t i = applied.size(); i-- > 0;) {
                    change_box(applied[i].first.first, applied[i].first.second, -applied[i].second);
                }
                applied.clear();
            }

            // Moves the sender group of x towards y (to y or a neighbor of y) if that lowers the overlap sum.
            // Returns 0 if there is nothing to try, +1 if a move was kept, -1 if moves were tried and none kept.
            int try_move(const partition_t x, const partition_t y, f64 &gain) {
                CrowdCandidate cand;
                if (!speculate_move(x, y, cand)) { return 0; }
                const int64_t d = commit_move(cand);
                gain = -static_cast<f64>(d);
                return 1;
            }
        };

        // Lightweight thread-local worker (~4 KB) for O(1) prefix-sum crowd pricing.
        // Replaces n_threads full CrowdEngine copies (n_threads x QuotientRows, cover, in_group(n), locked(n)).
        template<typename DistanceOracleT>
        class CrowdWorker {
            const graph_t &g;
            const p_manager_t &pm;
            const bv_manager_t &bv;
            const typename Base::Quotient &shared_q;
            const std::vector<int64_t> &cover_ps;
            const WaverCrowdRefinementConfiguration &crowd;
            int64_t W;
            size_t W1;
            size_t degree_cap;

            struct Box { int64_t x0, x1, y0, y1; };
            struct AppliedBox { Box b; int sign; };
            struct PairChange { partition_t p, q; int64_t delta; };

            std::vector<vertex_t> grp;
            std::vector<std::pair<partition_t, weight_t>> ext;
            std::vector<partition_t> targets;
            std::vector<PairChange> changes;
            std::vector<AppliedBox> applied;
            std::vector<std::pair<partition_t, int>> degree_change;

            inline Box box_of(const partition_t p, const partition_t q) const {
                const int64_t px = static_cast<int64_t>(p) % W, py = static_cast<int64_t>(p) / W;
                const int64_t qx = static_cast<int64_t>(q) % W, qy = static_cast<int64_t>(q) / W;
                return {std::min(px, qx), std::max(px, qx), std::min(py, qy), std::max(py, qy)};
            }

            inline int64_t rect_sum(const Box &b) const {
                const size_t x0 = static_cast<size_t>(b.x0), x1 = static_cast<size_t>(b.x1 + 1);
                const size_t y0 = static_cast<size_t>(b.y0), y1 = static_cast<size_t>(b.y1 + 1);
                return cover_ps[y1 * W1 + x1] - cover_ps[y0 * W1 + x1]
                     - cover_ps[y1 * W1 + x0] + cover_ps[y0 * W1 + x0];
            }

            static inline int64_t intersect_area(const Box &a, const Box &b) {
                const int64_t ix0 = std::max(a.x0, b.x0), ix1 = std::min(a.x1, b.x1);
                if (ix0 > ix1) { return 0; }
                const int64_t iy0 = std::max(a.y0, b.y0), iy1 = std::min(a.y1, b.y1);
                if (iy0 > iy1) { return 0; }
                return (ix1 - ix0 + 1) * (iy1 - iy0 + 1);
            }

            int64_t price_readonly(const partition_t x, const partition_t c,
                                   const weight_t weight_to_own, bool &ok) {
                auto add = [&](partition_t p, partition_t q, int64_t d) {
                    if (p == q || d == 0) { return; }
                    if (p > q) { std::swap(p, q); }
                    changes.push_back({p, q, d});
                };
                changes.clear();
                for (const auto &[d, w] : ext) {
                    add(x, d, -static_cast<int64_t>(w));
                    if (d != c) { add(c, d, static_cast<int64_t>(w)); }
                }
                add(x, c, static_cast<int64_t>(weight_to_own));
                std::sort(changes.begin(), changes.end(), [](const PairChange &a, const PairChange &b) {
                    return a.p != b.p ? a.p < b.p : a.q < b.q;
                });
                size_t wr = 0;
                for (size_t i = 0; i < changes.size(); ++i) {
                    if (wr > 0 && changes[wr - 1].p == changes[i].p && changes[wr - 1].q == changes[i].q) {
                        changes[wr - 1].delta += changes[i].delta;
                    } else {
                        changes[wr++] = changes[i];
                    }
                }
                changes.resize(wr);

                int64_t d_overlap = 0;
                int appear = 0, vanish = 0;
                ok = true;
                applied.clear();
                degree_change.clear();

                for (const PairChange &ch : changes) {
                    const int64_t old_w = static_cast<int64_t>(shared_q.weight_const(ch.p, ch.q));
                    const int64_t new_w = old_w + ch.delta;
                    int sign = 0;
                    if (old_w == 0 && new_w > 0) {
                        ++appear;
                        sign = +1;
                        degree_change.push_back({ch.p, 1});
                        degree_change.push_back({ch.q, 1});
                    } else if (old_w > 0 && new_w <= 0) {
                        ++vanish;
                        sign = -1;
                        degree_change.push_back({ch.p, -1});
                        degree_change.push_back({ch.q, -1});
                    }
                    if (sign != 0) {
                        const Box b = box_of(ch.p, ch.q);
                        const int64_t area = (b.x1 - b.x0 + 1) * (b.y1 - b.y0 + 1);
                        int64_t sum_c = rect_sum(b);
                        for (const auto &ab : applied) {
                            sum_c += ab.sign * intersect_area(b, ab.b);
                        }
                        d_overlap += (sign > 0) ? (2 * sum_c + area) : (-2 * sum_c + area);
                        applied.push_back({b, sign});
                    }
                }
                if (appear > vanish) { ok = false; return d_overlap; }
                std::sort(degree_change.begin(), degree_change.end());
                for (size_t i = 0; i < degree_change.size() && ok;) {
                    size_t j = i;
                    int net = 0;
                    while (j < degree_change.size() && degree_change[j].first == degree_change[i].first) {
                        net += degree_change[j].second;
                        ++j;
                    }
                    if (net > 0 && shared_q.neighbors_const(degree_change[i].first).size() + static_cast<size_t>(net) > degree_cap) {
                        ok = false;
                    }
                    i = j;
                }
                return d_overlap;
            }

        public:
            CrowdWorker(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv,
                        const typename Base::Quotient &t_q, const std::vector<int64_t> &t_ps,
                        const WaverCrowdRefinementConfiguration &t_crowd,
                        const int64_t t_W, const size_t t_cap)
                : g(t_g), pm(t_pm), bv(t_bv), shared_q(t_q), cover_ps(t_ps), crowd(t_crowd),
                  W(t_W), W1(static_cast<size_t>(t_W + 1)), degree_cap(t_cap) {}

            bool speculate_move(const partition_t x, const partition_t y, CrowdCandidate &cand) {
                grp.clear();
                for (const vertex_t u : bv.boundary(x)) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (pm[g.edges_v[j]] == y) {
                            grp.push_back(u);
                            break;
                        }
                    }
                }
                if (grp.empty()) { return false; }

                weight_t gw = 0;
                if (g.uniform_v_weights) {
                    gw = static_cast<weight_t>(grp.size());
                } else {
                    for (const vertex_t u : grp) { gw += g.v_weight(u); }
                }
                if (pm.bweights[x] - gw < pm.get_lmin(x)) { return false; }

                const bool use_bsearch = grp.size() > 16;
                if (use_bsearch) { std::sort(grp.begin(), grp.end()); }
                auto in_grp = [&](const vertex_t v) {
                    if (use_bsearch) { return std::binary_search(grp.begin(), grp.end(), v); }
                    for (const vertex_t gv : grp) { if (gv == v) { return true; } }
                    return false;
                };

                weight_t weight_to_own = 0;
                ext.clear();
                for (const vertex_t u : grp) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        const partition_t d = pm[v];
                        const weight_t w = g.edge_w(j);
                        if (d == x) {
                            if (!in_grp(v)) { weight_to_own += w; }
                            continue;
                        }
                        if (!ext.empty() && ext.back().first == d) {
                            ext.back().second += w;
                        } else {
                            ext.emplace_back(d, w);
                        }
                    }
                }
                if (ext.size() > 1) {
                    std::sort(ext.begin(), ext.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
                    size_t wr = 0;
                    for (size_t rd = 1; rd < ext.size(); ++rd) {
                        if (ext[rd].first == ext[wr].first) { ext[wr].second += ext[rd].second; }
                        else { ext[++wr] = ext[rd]; }
                    }
                    ext.resize(wr + 1);
                }

                targets.clear();
                targets.push_back(y);
                for (const auto &he : shared_q.neighbors_const(y)) {
                    if (he.target != x) { targets.push_back(he.target); }
                }

                partition_t best = NO_ID;
                int64_t best_overlap = 0;
                bool any = false;
                for (const partition_t c : targets) {
                    if (pm.bweights[c] + gw > pm.get_lmax(c)) { continue; }
                    any = true;
                    bool ok = true;
                    const int64_t d = price_readonly(x, c, weight_to_own, ok);
                    if (!ok || static_cast<f64>(d) >= -crowd.min_gain) { continue; }
                    // Ties (equal overlap) go to the lighter block, then the lower id, not to the first one in the
                    // quotient row, whose order is not deterministic.
                    if (best == NO_ID || d < best_overlap
                        || (d == best_overlap && (pm.bweights[c] < pm.bweights[best]
                                                  || (pm.bweights[c] == pm.bweights[best] && c < best)))) {
                        best_overlap = d;
                        best = c;
                    }
                }
                if (!any || best == NO_ID) { return false; }

                cand.from = x;
                cand.to = best;
                cand.via = y;
                cand.group_weight = gw;
                cand.gain = -best_overlap;
                cand.group = grp;
                return true;
            }
        };

    public:
        template<typename DistanceOracleT>
        static void refine(graph_t &g, p_manager_t &p_manager, bv_manager_t &bv_manager,
                           const DistanceOracleT &d_oracle, const WaverCrowdRefinementConfiguration &config,
                           const f64 alpha_end, const f64 beta_end, const f64 alpha_link, const f64 beta_link,
                           MemoryPool *pool = nullptr, WaverRegionLoad *ext_tracker = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverCrowdRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            if (n_threads <= 1) {
                CrowdEngine<DistanceOracleT> seq_engine(g, p_manager, bv_manager, d_oracle, config,
                                                        alpha_end, beta_end, alpha_link, beta_link, pool);
                seq_engine.set_ext_tracker(ext_tracker);
                seq_engine.run();
                return;
            }

            const u32 K = p_manager.get_k();
            {
            CrowdEngine<DistanceOracleT> engine(g, p_manager, bv_manager, d_oracle, config,
                                                alpha_end, beta_end, alpha_link, beta_link, pool);
            engine.set_ext_tracker(ext_tracker);
            engine.init_cover();

            const int64_t W = engine.grid_W();
            const size_t W1 = static_cast<size_t>(W + 1);
            std::vector<int64_t> cover_ps;
            std::vector<std::vector<CrowdCandidate>> thread_candidates(n_threads);
            std::vector<u32> block_touched_stamp(K, 0);
            u32 current_stamp = 0;

            for (u64 round = 0; round < config.max_rounds; ++round) {
                engine.build_cover_ps(cover_ps);

                // Parallel gather_messages using O(1) 2D prefix sums
                using MsgItem = std::pair<f64, std::pair<partition_t, partition_t>>;
                std::vector<std::vector<MsgItem>> t_msgs(n_threads);
                size_t max_degree = 0;
                const auto &shared_q = engine.get_quotient();

                #pragma omp parallel num_threads(n_threads) reduction(max:max_degree)
                {
                    const int tid = omp_get_thread_num();
                    auto &lm = t_msgs[tid];
                    #pragma omp for schedule(dynamic, 256)
                    for (u32 a = 0; a < K; ++a) {
                        const auto &row = shared_q.neighbors_const(a);
                        if (row.size() > max_degree) { max_degree = row.size(); }
                        const int64_t ax = static_cast<int64_t>(a) % W, ay = static_cast<int64_t>(a) / W;
                        for (const auto &he : row) {
                            if (a >= he.target) { continue; }
                            const int64_t bx = static_cast<int64_t>(he.target) % W, by = static_cast<int64_t>(he.target) / W;
                            const size_t x0 = static_cast<size_t>(std::min(ax, bx));
                            const size_t x1 = static_cast<size_t>(std::max(ax, bx));
                            const size_t y0 = static_cast<size_t>(std::min(ay, by));
                            const size_t y1 = static_cast<size_t>(std::max(ay, by));
                            const int64_t sum = cover_ps[(y1 + 1) * W1 + (x1 + 1)] - cover_ps[y0 * W1 + (x1 + 1)]
                                              - cover_ps[(y1 + 1) * W1 + x0] + cover_ps[y0 * W1 + x0];
                            const int64_t area = static_cast<int64_t>((x1 - x0 + 1) * (y1 - y0 + 1));
                            lm.push_back({static_cast<f64>(sum) / static_cast<f64>(area), {a, he.target}});
                        }
                    }
                }

                size_t total_msgs = 0;
                for (int t = 0; t < n_threads; ++t) { total_msgs += t_msgs[t].size(); }
                if (total_msgs == 0) { break; }

                std::vector<MsgItem> messages;
                messages.reserve(total_msgs);
                for (int t = 0; t < n_threads; ++t) {
                    messages.insert(messages.end(), t_msgs[t].begin(), t_msgs[t].end());
                    t_msgs[t].clear();
                }

                const size_t keep_n = std::max<size_t>(1, static_cast<size_t>(config.top_fraction * static_cast<f64>(messages.size())));
                if (keep_n < messages.size()) {
                    // Ties broken by the message (a, b): the gather order depends on the dynamic schedule.
                    std::nth_element(messages.begin(), messages.begin() + static_cast<std::ptrdiff_t>(keep_n), messages.end(),
                                     [](const auto &x, const auto &y) {
                                         return x.first != y.first ? x.first > y.first : x.second < y.second;
                                     });
                    messages.resize(keep_n);
                }

                engine.set_degree_cap(max_degree);
                for (int t = 0; t < n_threads; ++t) { thread_candidates[t].clear(); }

                const size_t num_msgs = messages.size();

                // Phase 1: Parallel speculative exploration using lightweight read-only CrowdWorkers
                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    CrowdWorker<DistanceOracleT> worker(g, p_manager, bv_manager, shared_q, cover_ps, config, W, max_degree);
                    auto &local_cands = thread_candidates[tid];
                    #pragma omp for schedule(dynamic, 32)
                    for (size_t i = 0; i < num_msgs; ++i) {
                        const auto [a, b] = messages[i].second;
                        if (shared_q.weight_const(a, b) == 0) { continue; }
                        for (int side = 0; side < 2; ++side) {
                            const partition_t x = (side == 0 ? a : b);
                            const partition_t y = (side == 0 ? b : a);
                            CrowdCandidate cand;
                            if (worker.speculate_move(x, y, cand)) {
                                local_cands.push_back(std::move(cand));
                                break;
                            }
                        }
                    }
                }

                // Phase 2: Serial merge, sort descending by gain, check capacity/ownership, and commit
                std::vector<CrowdCandidate> all_candidates;
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += thread_candidates[t].size();
                all_candidates.reserve(total_cands);
                for (int t = 0; t < n_threads; ++t) {
                    all_candidates.insert(all_candidates.end(),
                                          std::make_move_iterator(thread_candidates[t].begin()),
                                          std::make_move_iterator(thread_candidates[t].end()));
                    thread_candidates[t].clear();
                }

                u64 committed = 0;
                f64 round_gain = 0.0;

                if (!all_candidates.empty()) {
                    std::sort(all_candidates.begin(), all_candidates.end(),
                              [](const CrowdCandidate &x, const CrowdCandidate &y) {
                                  // Ties broken by (from, to, via); (from, via) is unique per candidate, since two
                                  // messages of one block can lead to the same target with different groups. The
                                  // candidate order depends on the dynamic schedule, the greedy commit on the order.
                                  if (x.gain != y.gain) { return x.gain > y.gain; }
                                  if (x.from != y.from) { return x.from < y.from; }
                                  return x.to != y.to ? x.to < y.to : x.via < y.via;
                              });

                    f64 total_theoretical_gain = 0.0;
                    for (const auto &cand : all_candidates) { total_theoretical_gain += static_cast<f64>(cand.gain); }
                    const f64 cutoff_gain = config.gain_cutoff_fraction * total_theoretical_gain;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    ++current_stamp;

                    for (const auto &cand : all_candidates) {
                        if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain < cutoff_gain) {
                            break;
                        }
                        remaining_theoretical_gain -= static_cast<f64>(cand.gain);

                        const partition_t from = cand.from;
                        const partition_t to = cand.to;

                        if (block_touched_stamp[from] == current_stamp || block_touched_stamp[to] == current_stamp) {
                            continue;
                        }

                        if (p_manager.bweights[from] - cand.group_weight < p_manager.get_lmin(from)) {
                            continue;
                        }
                        if (p_manager.bweights[to] + cand.group_weight > p_manager.get_lmax(to)) {
                            continue;
                        }

                        bool vertices_ok = true;
                        for (const vertex_t u : cand.group) {
                            if (p_manager.partition[u] != from) {
                                vertices_ok = false;
                                break;
                            }
                        }
                        if (!vertices_ok) { continue; }

                        const int64_t d = engine.commit_move(cand);
                        if (static_cast<f64>(d) < -config.min_gain) {
                            round_gain += -static_cast<f64>(d);
                            ++committed;
                            block_touched_stamp[from] = current_stamp;
                            block_touched_stamp[to] = current_stamp;
                        }
                    }
                }

                if (config.verbose) {
                    // Determinism tracing: the candidates in commit order (with their vertex groups, as sets and in
                    // order) and the partition after the round.
                    const auto mix = [](u64 h, const u64 x) { return (h ^ x) * 1099511628211ULL; };
                    u64 h_cand = 1469598103934665603ULL, h_group_set = h_cand, h_group_order = h_cand;
                    for (const auto &cand : all_candidates) {
                        h_cand = mix(mix(mix(h_cand, cand.from), cand.to), static_cast<u64>(cand.gain));
                        u64 members = 0;
                        for (const vertex_t u : cand.group) {
                            members += mix(1469598103934665603ULL, u);
                            h_group_order = mix(h_group_order, u);
                        }
                        h_group_set = mix(mix(h_group_set, cand.group.size()), members);
                    }
                    u64 h_part = 1469598103934665603ULL;
                    for (vertex_t u = 0; u < g.n; ++u) { h_part = mix(h_part, p_manager.partition[u]); }
                    std::cout << "[crowd] round " << round << ": " << all_candidates.size() << " candidates, "
                              << committed << " committed, overlap gain " << round_gain << std::hex
                              << " cand=" << h_cand << " group_set=" << h_group_set << " group_order=" << h_group_order
                              << " part=" << h_part << std::dec << std::endl;
                }

                if (committed == 0) { break; }
            }

            engine.release_memory();
            }
            malloc_trim(0);
        }
    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_CROWD_REFINEMENT_H
