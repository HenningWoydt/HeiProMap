#ifndef HEIPROMAP_REGION_BK_H
#define HEIPROMAP_REGION_BK_H

#include <cstring>
#include <vector>

#include "../init_partitioning/flow_network.h"
#include "../utility/memory_stack.h"

namespace HeiProMap {
    /**
     * Incremental Boykov-Kolmogorov max flow on a region network of the flow refinement. It has the interface of
     * PushRelabel that the network builders use (init / add_edge), with explicit terminal nodes s and t, and can add
     * terminals after the first solve (the flow and the search trees are kept), which is used to pierce an imbalanced cut.
     */
    class RegionBK : protected FlowNetwork {
        struct E {
            int u, v;
            s64 cap, rcap;
        };

        std::vector<E> edges;
        std::vector<int> pos;
        int s_ = 0, t_ = 0;

    public:
        void init(const int n, const int s, const int t, const int, MemoryStack &) {
            nl = N = n;
            s_ = s;
            t_ = t;
            edges.clear();
        }

        void add_edge(const int u, const int v, const s64 cap, const s64 rcap = 0) { edges.push_back({u, v, cap, rcap}); }

        /// builds the network and solves it from scratch; returns the flow
        s64 solve() {
            first.initialize(N + 1, 0);
            for (const E &e: edges) { first[e.u + 1]++; first[e.v + 1]++; }
            for (int i = 0; i < N; ++i) { first[i + 1] += first[i]; }
            na = (size_t) first[N];
            arcs.initialize(na);
            pos.assign(first.get_ptr(), first.get_ptr() + N);
            for (const E &e: edges) {
                const int a = pos[e.u]++, b = pos[e.v]++;
                arcs[a] = {e.v, b, e.cap};
                arcs[b] = {e.u, a, e.rcap};
            }
            label.initialize(N, 0);
            isact.initialize(N, 0);
            pa.initialize(N, -1);
            act.initialize(N + 1);
            orph.initialize(N);
            verified.initialize(N, Verified{0, 0});
            bk_time = 0;
            reset_trees();
            set_terminal(s_, 1);
            set_terminal(t_, 2);
            bk_start();
            return bk_maxflow();
        }

        /// residual network and search trees (the state after a max flow); restored to continue from a parent node
        struct Snapshot {
            std::vector<Arc> arcs;
            std::vector<char> lab;
            std::vector<int> par;
        };

        Snapshot snapshot() const {
            Snapshot sn;
            sn.arcs.assign(arcs.get_ptr(), arcs.get_ptr() + na);
            sn.lab.assign(label.get_ptr(), label.get_ptr() + N);
            sn.par.assign(pa.get_ptr(), pa.get_ptr() + N);
            return sn;
        }

        void restore(const Snapshot &sn) {
            std::memcpy(arcs.get_ptr(), sn.arcs.data(), na * sizeof(Arc));
            std::memcpy(label.get_ptr(), sn.lab.data(), (size_t) N);
            std::memcpy(pa.get_ptr(), sn.par.data(), (size_t) N * sizeof(int));
            std::fill_n(isact.get_ptr(), N, 0);
            act_h = act_t = 0;
            orph_n = 0;
        }

        void add_sink(const int v) { bk_add_sink(v); }
        void add_source(const int v) { bk_add_source(v); }
        s64 augment() { return bk_maxflow(); }
        bool on_source_side(const int v) const { return label[v] == 1; }
    };
}

#endif // HEIPROMAP_REGION_BK_H
