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

#include "../utility/grid_utils.h"
#include "../utility/profiler.h"
#include "../distance_oracles/grid_distance_oracle.h"
#include "waver_group_moves.h"
#include "waver_quotient_rows.h"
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

    // A message (a, b), a < b, with the mean cover inside its box.
    struct WaverCrowdMessage {
        f64 mean_cover;
        partition_t a;
        partition_t b;
    };

    // Orders the messages by mean cover, highest first; ties broken by the message (a, b), since the gather order
    // depends on the dynamic schedule.
    struct WaverCrowdMessageOrder {
        bool operator()(const WaverCrowdMessage &x, const WaverCrowdMessage &y) const {
            if (x.mean_cover != y.mean_cover) { return x.mean_cover > y.mean_cover; }
            return x.a != y.a ? x.a < y.a : x.b < y.b;
        }
    };

    // A crowd move: the sender group of block from towards via moves to block to.
    struct WaverCrowdCandidate {
        partition_t from;
        partition_t to;
        partition_t via = 0; // the other end of the message the group was taken from; (from, via) is unique
        weight_t group_weight;
        int64_t gain; // -best_overlap
        std::vector<vertex_t> group;
    };

    // Orders the candidates by gain, highest first. Ties broken by (from, to, via); (from, via) is unique per
    // candidate, since two messages of one block can lead to the same target with different groups. The candidate
    // order depends on the dynamic schedule, the greedy commit on the order.
    struct WaverCrowdCandidateOrder {
        bool operator()(const WaverCrowdCandidate &x, const WaverCrowdCandidate &y) const {
            if (x.gain != y.gain) { return x.gain > y.gain; }
            if (x.from != y.from) { return x.from < y.from; }
            return x.to != y.to ? x.to < y.to : x.via < y.via;
        }
    };

    // The bounding box [x0, x1] x [y0, y1] of a message on the PE grid.
    struct WaverCrowdBox {
        int64_t x0, x1, y0, y1;
    };

    // A box added (sign +1) or removed (sign -1) while a move is priced.
    struct WaverCrowdAppliedBox {
        WaverCrowdBox b;
        int sign;
    };

    // The change delta of the weight of the block pair (p, q), p < q.
    struct WaverCrowdPairChange {
        partition_t p, q;
        int64_t delta;
    };

    struct WaverCrowdPairChangeOrder {
        bool operator()(const WaverCrowdPairChange &a, const WaverCrowdPairChange &b) const {
            return a.p != b.p ? a.p < b.p : a.q < b.q;
        }
    };

    // Adds the change d of the pair weight (p, q) to out, with p < q; skips p == q and d == 0.
    inline void waver_crowd_add_pair_change(partition_t p, partition_t q, const int64_t d,
                                            std::vector<WaverCrowdPairChange> &out) {
        if (p == q || d == 0) { return; }
        if (p > q) { std::swap(p, q); }
        out.push_back({p, q, d});
    }

    // The changes of the pair weights, sorted and merged, if a group with external edges ext and weight_to_own edge
    // weight to the rest of its block moves from x to c.
    inline void waver_crowd_pair_changes(const partition_t x, const partition_t c, const WaverGroupMoves::Ext &ext,
                                         const weight_t weight_to_own, std::vector<WaverCrowdPairChange> &out) {
        out.clear();
        for (const auto &[d, w] : ext) {
            waver_crowd_add_pair_change(x, d, -static_cast<int64_t>(w), out);
            if (d != c) { waver_crowd_add_pair_change(c, d, static_cast<int64_t>(w), out); }
        }
        waver_crowd_add_pair_change(x, c, static_cast<int64_t>(weight_to_own), out);
        std::sort(out.begin(), out.end(), WaverCrowdPairChangeOrder());
        size_t wr = 0;
        for (size_t i = 0; i < out.size(); ++i) {
            if (wr > 0 && out[wr - 1].p == out[i].p && out[wr - 1].q == out[i].q) {
                out[wr - 1].delta += out[i].delta;
            } else {
                out[wr++] = out[i];
            }
        }
        out.resize(wr);
    }

    // The bounding box of the message (p, q) on the grid.
    inline WaverCrowdBox waver_crowd_box(const GridIndex &grid, const partition_t p, const partition_t q) {
        int64_t px, py, qx, qy;
        grid.xy(p, px, py);
        grid.xy(q, qx, qy);
        return {std::min(px, qx), std::max(px, qx), std::min(py, qy), std::max(py, qy)};
    }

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

        class CrowdEngine : public Base::Engine<GridDistanceOracle> {
            using E = Base::Engine<GridDistanceOracle>;
            using E::g; using E::pm; using E::quotient;
            using E::collect_group; using E::measure; using E::apply; using E::targets_of;

        public:
            CrowdEngine(graph_t &t_g, p_manager_t &t_pm, bv_manager_t &t_bv, const GridDistanceOracle &t_oracle,
                        const WaverCrowdRefinementConfiguration &t_crowd,
                        const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                        MemoryPool *t_pool = nullptr)
                : E(t_g, t_pm, t_bv, t_oracle, t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, t_pool),
                  crowd(t_crowd) {
                W = static_cast<int64_t>(t_oracle.current_W());
                grid = GridIndex(static_cast<u64>(W));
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
                    int64_t ax, ay;
                    grid.xy(a, ax, ay);
                    for (const auto &he: quotient.neighbors(a)) {
                        if (a >= he.target) { continue; }
                        int64_t bx, by;
                        grid.xy(he.target, bx, by);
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

            auto &get_quotient() { return quotient; }

            void set_degree_cap(size_t cap) { degree_cap = cap; }

            // Execute a committed move on the primary engine (updates quotient, cover, partition)
            WaverRegionLoad *ext_tracker = nullptr;
            void set_ext_tracker(WaverRegionLoad *t) { ext_tracker = t; }

            // Returns the actual overlap change (< 0 means improvement, so gain = -actual_d)
            int64_t commit_move(const WaverCrowdCandidate &cand) {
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

        private:
            const WaverCrowdRefinementConfiguration &crowd;
            int64_t W = 1, H = 1;
            GridIndex grid;
            std::vector<int64_t> cover;
            size_t degree_cap = 0;


            // Adds (+1) or removes (-1) the box of a message and returns the change of the sum of squared covers.
            int64_t change_box(const partition_t p, const partition_t q, const int sign) {
                const WaverCrowdBox b = waver_crowd_box(grid, p, q);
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

            // Prices the move of `group` from x to c: updates the cover grid for the boxes that appear and disappear,
            // and returns the change of the overlap sum. `ok` is false if the move would create more messages than it
            // removes or give some block too many neighbors. The grid is left as after the move.
            int64_t price(const partition_t x, const partition_t c, const Base::Candidate &group,
                      std::vector<std::pair<std::pair<partition_t, partition_t>, int>> &applied, bool &ok) {
                std::vector<WaverCrowdPairChange> changes;
                waver_crowd_pair_changes(x, c, group.ext, group.weight_to_own, changes);
                int64_t d_overlap = 0;
                int appear = 0, vanish = 0;
                ok = true;
                std::vector<std::pair<partition_t, int>> degree_change;
                for (const WaverCrowdPairChange &ch: changes) {
                    const int64_t old_w = static_cast<int64_t>(quotient.weight(ch.p, ch.q));
                    const int64_t new_w = old_w + ch.delta;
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
        };

        // Lightweight thread-local worker (~4 KB) for O(1) prefix-sum crowd pricing.
        // Replaces n_threads full CrowdEngine copies (n_threads x QuotientRows, cover, in_group(n), locked(n)).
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
            GridIndex grid;

            std::vector<vertex_t> grp;
            std::vector<std::pair<partition_t, weight_t>> ext;
            std::vector<partition_t> targets;
            std::vector<WaverCrowdPairChange> changes;
            std::vector<WaverCrowdAppliedBox> applied;
            std::vector<std::pair<partition_t, int>> degree_change;

            inline int64_t rect_sum(const WaverCrowdBox &b) const {
                const size_t x0 = static_cast<size_t>(b.x0), x1 = static_cast<size_t>(b.x1 + 1);
                const size_t y0 = static_cast<size_t>(b.y0), y1 = static_cast<size_t>(b.y1 + 1);
                return cover_ps[y1 * W1 + x1] - cover_ps[y0 * W1 + x1]
                     - cover_ps[y1 * W1 + x0] + cover_ps[y0 * W1 + x0];
            }

            static inline int64_t intersect_area(const WaverCrowdBox &a, const WaverCrowdBox &b) {
                const int64_t ix0 = std::max(a.x0, b.x0), ix1 = std::min(a.x1, b.x1);
                if (ix0 > ix1) { return 0; }
                const int64_t iy0 = std::max(a.y0, b.y0), iy1 = std::min(a.y1, b.y1);
                if (iy0 > iy1) { return 0; }
                return (ix1 - ix0 + 1) * (iy1 - iy0 + 1);
            }

            // The change of the overlap sum (sum of squared covers) if the boxes of the pair changes that appear
            // (+1) or vanish (-1) are added or removed one after the other; counts them in appear and vanish and
            // records the degree changes of their blocks.
            int64_t overlap_change(int &appear, int &vanish) {
                int64_t d_overlap = 0;
                applied.clear();
                degree_change.clear();

                for (const WaverCrowdPairChange &ch : changes) {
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
                        const WaverCrowdBox b = waver_crowd_box(grid, ch.p, ch.q);
                        const int64_t area = (b.x1 - b.x0 + 1) * (b.y1 - b.y0 + 1);
                        int64_t sum_c = rect_sum(b);
                        for (const auto &ab : applied) {
                            sum_c += ab.sign * intersect_area(b, ab.b);
                        }
                        d_overlap += (sign > 0) ? (2 * sum_c + area) : (-2 * sum_c + area);
                        applied.push_back({b, sign});
                    }
                }
                return d_overlap;
            }

            // True if no block gets more neighbors than degree_cap by the degree changes.
            bool degree_cap_ok() {
                std::sort(degree_change.begin(), degree_change.end());
                for (size_t i = 0; i < degree_change.size();) {
                    size_t j = i;
                    int net = 0;
                    while (j < degree_change.size() && degree_change[j].first == degree_change[i].first) {
                        net += degree_change[j].second;
                        ++j;
                    }
                    if (net > 0 && shared_q.neighbors_const(degree_change[i].first).size() + static_cast<size_t>(net) > degree_cap) {
                        return false;
                    }
                    i = j;
                }
                return true;
            }

            // Prices the move of the group (ext, weight_to_own) from x to c against the read-only cover prefix sums.
            // ok is false if the move creates more messages than it removes or gives a block too many neighbors.
            int64_t price_readonly(const partition_t x, const partition_t c,
                                   const weight_t weight_to_own, bool &ok) {
                waver_crowd_pair_changes(x, c, ext, weight_to_own, changes);
                int appear = 0, vanish = 0;
                const int64_t d_overlap = overlap_change(appear, vanish);
                ok = appear <= vanish && degree_cap_ok();
                return d_overlap;
            }

            // Collects into grp the boundary vertices of x with an edge to y.
            void collect_sender_group(const partition_t x, const partition_t y) {
                grp.clear();
                for (const vertex_t u : bv.boundary(x)) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        if (pm[g.edges_v[j]] == y) {
                            grp.push_back(u);
                            break;
                        }
                    }
                }
            }

            // Fills targets with y and its quotient neighbors except x.
            void targets_of_message(const partition_t x, const partition_t y) {
                targets.clear();
                targets.push_back(y);
                for (const auto &he : shared_q.neighbors_const(y)) {
                    if (he.target != x) { targets.push_back(he.target); }
                }
            }

            // The target with room that lowers the overlap sum the most (by more than min_gain), or NO_ID; its
            // overlap change in best_overlap.
            partition_t best_target(const partition_t x, const weight_t gw, const weight_t weight_to_own,
                                    int64_t &best_overlap) {
                partition_t best = NO_ID;
                best_overlap = 0;
                for (const partition_t c : targets) {
                    if (pm.bweights[c] + gw > pm.get_lmax(c)) { continue; }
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
                return best;
            }

        public:
            CrowdWorker(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv,
                        const typename Base::Quotient &t_q, const std::vector<int64_t> &t_ps,
                        const WaverCrowdRefinementConfiguration &t_crowd,
                        const int64_t t_W, const size_t t_cap)
                : g(t_g), pm(t_pm), bv(t_bv), shared_q(t_q), cover_ps(t_ps), crowd(t_crowd),
                  W(t_W), W1(static_cast<size_t>(t_W + 1)), degree_cap(t_cap), grid(static_cast<u64>(t_W)) {}

            // Speculates the move of the sender group of x towards y to y or a neighbor of y; false if there is none.
            bool speculate_move(const partition_t x, const partition_t y, WaverCrowdCandidate &cand) {
                collect_sender_group(x, y);
                if (grp.empty()) { return false; }

                const weight_t gw = waver_group_weight(g, grp);
                if (pm.bweights[x] - gw < pm.get_lmin(x)) { return false; }

                weight_t weight_to_own = 0;
                waver_group_ext(g, pm, x, grp, ext, weight_to_own);

                targets_of_message(x, y);
                int64_t best_overlap = 0;
                const partition_t best = best_target(x, gw, weight_to_own, best_overlap);
                if (best == NO_ID) { return false; }

                cand.from = x;
                cand.to = best;
                cand.via = y;
                cand.group_weight = gw;
                cand.gain = -best_overlap;
                cand.group = grp;
                return true;
            }
        };

        // One FNV-1a step of the determinism trace hashes.
        static u64 trace_mix(const u64 h, const u64 x) { return (h ^ x) * 1099511628211ULL; }

    public:
        static void refine(graph_t &g, p_manager_t &p_manager, bv_manager_t &bv_manager,
                           const GridDistanceOracle &d_oracle, const WaverCrowdRefinementConfiguration &config,
                           const f64 alpha_end, const f64 beta_end, const f64 alpha_link, const f64 beta_link,
                           MemoryPool *pool = nullptr, WaverRegionLoad *ext_tracker = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverCrowdRefinement", "refine");
            {
                WaverCrowdRefinement r(g, p_manager, bv_manager, d_oracle, config,
                                       alpha_end, beta_end, alpha_link, beta_link, pool, ext_tracker);
                r.run();
            }
            malloc_trim(0);
        }

    private:
        graph_t &g;
        p_manager_t &p_manager;
        bv_manager_t &bv_manager;
        const WaverCrowdRefinementConfiguration &config;
        const int n_threads;
        const u32 K;

        CrowdEngine engine; // commits the moves in phase 2; its quotient rows are shared read-only in phase 1
        const int64_t W;    // the width of the grid
        const size_t W1;    // W + 1, the row length of cover_ps
        const GridIndex grid;
        std::vector<int64_t> cover_ps; // the 2D prefix sums of the cover grid, rebuilt every round
        std::vector<std::vector<WaverCrowdCandidate>> thread_candidates; // the candidates found by each thread
        std::vector<u32> block_touched_stamp; // == current_stamp: the block was changed in the current round
        u32 current_stamp = 0;
        u64 committed = 0;    // the moves committed in the current round
        f64 round_gain = 0.0; // their summed overlap gain

        WaverCrowdRefinement(graph_t &t_g, p_manager_t &t_p_manager, bv_manager_t &t_bv_manager,
                             const GridDistanceOracle &t_d_oracle, const WaverCrowdRefinementConfiguration &t_config,
                             const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                             MemoryPool *pool, WaverRegionLoad *ext_tracker)
            : g(t_g), p_manager(t_p_manager), bv_manager(t_bv_manager), config(t_config),
              n_threads(std::max(1, static_cast<int>(t_config.threads))), K(t_p_manager.get_k()),
              engine(t_g, t_p_manager, t_bv_manager, t_d_oracle, t_config,
                     t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, pool),
              W(engine.grid_W()), W1(static_cast<size_t>(W + 1)), grid(static_cast<u64>(W)),
              thread_candidates(n_threads), block_touched_stamp(K, 0) {
            engine.set_ext_tracker(ext_tracker);
            engine.init_cover();
        }

        void run() {
            for (u64 round = 0; round < config.max_rounds; ++round) {
                engine.build_cover_ps(cover_ps);

                std::vector<WaverCrowdMessage> messages;
                size_t max_degree = 0;
                if (!gather_messages(messages, max_degree)) { break; }
                keep_most_crowded(messages);

                engine.set_degree_cap(max_degree);
                for (int t = 0; t < n_threads; ++t) { thread_candidates[t].clear(); }
                speculate(messages, max_degree);

                std::vector<WaverCrowdCandidate> all_candidates;
                gather_candidates(all_candidates);
                committed = 0;
                round_gain = 0.0;
                if (!all_candidates.empty()) { commit_candidates(all_candidates); }

                if (config.verbose) { print_round(round, all_candidates); }

                if (committed == 0) { break; }
            }

            engine.release_memory();
        }

        // Computes in parallel the mean cover inside the box of every message (O(1) by the 2D prefix sums) and the
        // largest block degree. False if there is no message.
        bool gather_messages(std::vector<WaverCrowdMessage> &messages, size_t &max_degree) {
            std::vector<std::vector<WaverCrowdMessage>> t_msgs(n_threads);
            const auto &shared_q = engine.get_quotient();

            #pragma omp parallel num_threads(n_threads) reduction(max:max_degree)
            {
                const int tid = omp_get_thread_num();
                auto &lm = t_msgs[tid];
                #pragma omp for schedule(dynamic, 256)
                for (u32 a = 0; a < K; ++a) {
                    const auto &row = shared_q.neighbors_const(a);
                    if (row.size() > max_degree) { max_degree = row.size(); }
                    int64_t ax, ay;
                    grid.xy(a, ax, ay);
                    for (const auto &he : row) {
                        if (a >= he.target) { continue; }
                        int64_t bx, by;
                        grid.xy(he.target, bx, by);
                        const size_t x0 = static_cast<size_t>(std::min(ax, bx));
                        const size_t x1 = static_cast<size_t>(std::max(ax, bx));
                        const size_t y0 = static_cast<size_t>(std::min(ay, by));
                        const size_t y1 = static_cast<size_t>(std::max(ay, by));
                        const int64_t sum = cover_ps[(y1 + 1) * W1 + (x1 + 1)] - cover_ps[y0 * W1 + (x1 + 1)]
                                          - cover_ps[(y1 + 1) * W1 + x0] + cover_ps[y0 * W1 + x0];
                        const int64_t area = static_cast<int64_t>((x1 - x0 + 1) * (y1 - y0 + 1));
                        lm.push_back({static_cast<f64>(sum) / static_cast<f64>(area), a, he.target});
                    }
                }
            }

            size_t total_msgs = 0;
            for (int t = 0; t < n_threads; ++t) { total_msgs += t_msgs[t].size(); }
            if (total_msgs == 0) { return false; }

            messages.reserve(total_msgs);
            for (int t = 0; t < n_threads; ++t) {
                messages.insert(messages.end(), t_msgs[t].begin(), t_msgs[t].end());
                t_msgs[t].clear();
            }
            return true;
        }

        // Keeps only the top_fraction most crowded messages (at least one).
        void keep_most_crowded(std::vector<WaverCrowdMessage> &messages) const {
            const size_t keep_n = std::max<size_t>(1, static_cast<size_t>(config.top_fraction * static_cast<f64>(messages.size())));
            if (keep_n < messages.size()) {
                std::nth_element(messages.begin(), messages.begin() + static_cast<std::ptrdiff_t>(keep_n), messages.end(),
                                 WaverCrowdMessageOrder());
                messages.resize(keep_n);
            }
        }

        // Phase 1: every thread speculates on its messages with a lightweight read-only CrowdWorker; per message the
        // move of the first side (a, then b) that finds one.
        void speculate(const std::vector<WaverCrowdMessage> &messages, const size_t max_degree) {
            const size_t num_msgs = messages.size();
            const auto &shared_q = engine.get_quotient();
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                CrowdWorker worker(g, p_manager, bv_manager, shared_q, cover_ps, config, W, max_degree);
                auto &local_cands = thread_candidates[tid];
                #pragma omp for schedule(dynamic, 32)
                for (size_t i = 0; i < num_msgs; ++i) {
                    const partition_t a = messages[i].a;
                    const partition_t b = messages[i].b;
                    if (shared_q.weight_const(a, b) == 0) { continue; }
                    for (int side = 0; side < 2; ++side) {
                        const partition_t x = (side == 0 ? a : b);
                        const partition_t y = (side == 0 ? b : a);
                        WaverCrowdCandidate cand;
                        if (worker.speculate_move(x, y, cand)) {
                            local_cands.push_back(std::move(cand));
                            break;
                        }
                    }
                }
            }
        }

        // Moves the candidates found by the threads into all_candidates.
        void gather_candidates(std::vector<WaverCrowdCandidate> &all_candidates) {
            size_t total_cands = 0;
            for (int t = 0; t < n_threads; ++t) total_cands += thread_candidates[t].size();
            all_candidates.reserve(total_cands);
            for (int t = 0; t < n_threads; ++t) {
                all_candidates.insert(all_candidates.end(),
                                      std::make_move_iterator(thread_candidates[t].begin()),
                                      std::make_move_iterator(thread_candidates[t].end()));
                thread_candidates[t].clear();
            }
        }

        // Phase 2: commits the candidates serially, highest gain first, if they are still valid.
        void commit_candidates(std::vector<WaverCrowdCandidate> &all_candidates) {
            std::sort(all_candidates.begin(), all_candidates.end(), WaverCrowdCandidateOrder());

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
                if (!candidate_valid(cand)) { continue; }

                const int64_t d = engine.commit_move(cand);
                if (static_cast<f64>(d) < -config.min_gain) {
                    round_gain += -static_cast<f64>(d);
                    ++committed;
                    block_touched_stamp[cand.from] = current_stamp;
                    block_touched_stamp[cand.to] = current_stamp;
                }
            }
        }

        // True if neither block of cand was changed in the current round, from stays above lmin, to below lmax, and
        // all vertices of the group are still in from.
        bool candidate_valid(const WaverCrowdCandidate &cand) const {
            const partition_t from = cand.from;
            const partition_t to = cand.to;
            if (block_touched_stamp[from] == current_stamp || block_touched_stamp[to] == current_stamp) { return false; }
            if (p_manager.bweights[from] - cand.group_weight < p_manager.get_lmin(from)) { return false; }
            if (p_manager.bweights[to] + cand.group_weight > p_manager.get_lmax(to)) { return false; }
            for (const vertex_t u : cand.group) {
                if (p_manager.partition[u] != from) { return false; }
            }
            return true;
        }

        // Determinism tracing: the candidates in commit order (with their vertex groups, as sets and in order) and the
        // partition after the round.
        void print_round(const u64 round, const std::vector<WaverCrowdCandidate> &all_candidates) const {
            u64 h_cand = 1469598103934665603ULL, h_group_set = h_cand, h_group_order = h_cand;
            for (const auto &cand : all_candidates) {
                h_cand = trace_mix(trace_mix(trace_mix(h_cand, cand.from), cand.to), static_cast<u64>(cand.gain));
                u64 members = 0;
                for (const vertex_t u : cand.group) {
                    members += trace_mix(1469598103934665603ULL, u);
                    h_group_order = trace_mix(h_group_order, u);
                }
                h_group_set = trace_mix(trace_mix(h_group_set, cand.group.size()), members);
            }
            u64 h_part = 1469598103934665603ULL;
            for (vertex_t u = 0; u < g.n; ++u) { h_part = trace_mix(h_part, p_manager.partition[u]); }
            std::cout << "[crowd] round " << round << ": " << all_candidates.size() << " candidates, "
                      << committed << " committed, overlap gain " << round_gain << std::hex
                      << " cand=" << h_cand << " group_set=" << h_group_set << " group_order=" << h_group_order
                      << " part=" << h_part << std::dec << std::endl;
        }
    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_CROWD_REFINEMENT_H
