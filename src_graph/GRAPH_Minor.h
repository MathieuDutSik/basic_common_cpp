// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_MINOR_H_
#define SRC_GRAPH_GRAPH_MINOR_H_

// Testing whether a graph H is a minor of a graph G.
//
// H is a minor of G if and only if there is a "minor model" of H in G, that
// is, a family (B_h) of pairwise disjoint, non-empty, connected vertex sets of
// G (the branch sets), one for each vertex h of H, such that for every edge
// {h, h'} of H there is an edge of G between B_h and B_h'.
//
// The algorithm is exact (it always gives the right answer) and works in two
// stages.
//
// (1) Reductions of G that do not change the answer:
//   * if min deg(H) >= 1, the isolated vertices of G are removed;
//   * if min deg(H) >= 2, the vertices of degree 1 of G are removed;
//   * if min deg(H) >= 3, a vertex of degree 2 of G is contracted into one of
//     its neighbors (in a model, such a vertex is never a branch set by itself,
//     so it shares its branch set with one of its neighbors);
//   * if H is connected, then G is split into its connected components;
//   * if H is 2-connected, then G is split into its blocks (a 2-connected
//     minor of G is a minor of one of the blocks of G).
//   Those operations are applied recursively.
//
// (2) Quick rejection by minor monotone invariants of the remaining pieces:
//   * if G and H are connected, contracting G to |V(H)| vertices removes at
//     least |V(G)| - |V(H)| edges, so |E(G)| - |V(G)| + |V(H)| >= |E(H)|;
//   * a lower bound on the treewidth of H larger than an upper bound on the
//     treewidth of G;
//   * H non-planar and G planar.
//
// (3) A constraint search. Each vertex v of G has a domain D(v) of possible
//   labels: one of the vertices of H or "unused". If G and H are connected,
//   the label "unused" is not needed (an unused vertex adjacent to a branch
//   set can be added to it), so the search is for a partition of V(G) into
//   connected parts. The search branches on the label of the vertices next
//   to the unfinished branch sets and after each decision applies the
//   propagations:
//   * the vertices with label h must be in one connected component of the
//     subgraph induced by the vertices whose domain contains h. The label h
//     is removed from the other vertices;
//   * a vertex whose removal disconnects the fixed vertices of B_h is in B_h;
//   * a vertex whose removal separates B_h from B_h' for an edge {h, h'} of
//     H that is not yet realized has to be in B_h or B_h';
//   * for every edge {h, h'} of H there must be an edge {x, y} of G with h in
//     D(x) and h' in D(y);
//   * growth by degree: B_h needs deg_H(h) distinct neighbors. If the fixed
//     part of B_h has fewer possible neighbors, B_h has to grow, and if only
//     one neighbor can be in B_h, it is in B_h;
//   * if all vertices are used, an edge budget: the edges inside the branch
//     sets (at least |B_h| - 1 plus the cycle rank of the fixed part) and
//     the edges between fixed branch sets that do not realize a new edge of
//     H must leave at least |E(H)| edges;
//   * the symmetries of H coming from twins (vertices with the same
//     neighborhood) are broken by requiring min(B_a) < min(B_b).
//   The values are tried by first starting new branch sets, then growing the
//   smallest adjacent ones, which finds models quickly when they exist.
//
// Induced minors.
// H is an induced minor of G if H is obtained from an induced subgraph of G
// by contracting edges. Equivalently, there is a minor model such that there
// is no edge of G between B_h and B_h' when h and h' are not adjacent in H.
// First the search for a (non-induced) minor is done, since it is much
// stronger: if there is no minor, there is no induced minor, and if the model
// found happens to be induced, we are done. Otherwise, the same algorithm is
// used with the following changes:
//   * the propagation removes from the neighbors of a fixed vertex of B_h the
//     labels h' not adjacent to h;
//   * the unused vertices are always allowed (adding a vertex to a branch set
//     can create a forbidden adjacency), so the edge count bound and the edge
//     budget, which rely on all vertices being used, are not applied;
//   * the contraction of the vertices of degree 2 is not done. The deletion
//     of vertices of degree 0 and 1, the split into connected components and
//     blocks and the rejection by treewidth and planarity remain valid (an
//     induced minor is a minor);
//   * maximal models: an unused vertex adjacent to B_h could be added to B_h
//     unless it is adjacent to a branch set B_h' with h' not adjacent to h.
//     So unused vertices without such a neighbor are excluded. (For minors
//     with unused vertices, i.e. for H disconnected, this means that an
//     unused vertex is not adjacent to any branch set.)
// Note that testing induced minors is NP-complete even for some fixed H,
// while it is polynomial for minors. The search can be slow when the answer
// is negative while H is a minor of G.
//
// The main functions are:
//   GRAPH_FindMinorModel(G, H, os)        : the model if it exists.
//   GRAPH_IsMinor(G, H, os)               : true if H is a minor of G.
//   GRAPH_IsMinorModel(G, H, model)       : checks a model.
//   GRAPH_FindInducedMinorModel(G, H, os) : the induced model if it exists.
//   GRAPH_IsInducedMinor(G, H, os)        : true if H is an induced minor.
//   GRAPH_IsInducedMinorModel(G, H, model): checks an induced model.
// A model is a std::vector<size_t> of length |V(G)| giving for each vertex of
// G its vertex of H, or std::numeric_limits<size_t>::max() if unused.
// The graph types are the ones of src_graph (GetNbVert / Adjacency).
// The number of vertices of H is limited to 63.
//
// Alternative approach, not implemented: Mixed Integer Linear Programming.
// This is what SageMath does in Graph.minor (src/sage/graphs/graph.py). It is
// much slower than the search above (with the default solver of SageMath,
// K_6 in the Petersen graph takes 74s and K_7 in the 5-cube takes 187s,
// against less than 10ms here), but it could be useful with a strong MILP
// solver. The formulation is a feasibility
// problem (no objective) with the variables:
//   * rs[h, v] in {0, 1} for h in V(H), v in V(G): v is in B_h;
//   * t[h, e] in {0, 1} for h in V(H), e in E(G): e is an edge of a spanning
//     tree of B_h;
//   * r[h, (u, v)] >= 0, real, for h in V(H) and each orientation (u, v) of
//     an edge of G: an orientation of the tree edges;
//   * w[(h1, h2), (v1, v2)] >= 0, real, for each orientation (h1, h2) of an
//     edge of H and each edge {v1, v2} of G: the edge {v1, v2} realizes
//     {h1, h2} with v1 in B_h1 and v2 in B_h2.
// The constraints are:
//   (a) disjointness: sum_h rs[h, v] <= 1 for every v;
//   (b) tree edges inside the branch sets: t[h, uv] <= rs[h, u] and
//       t[h, uv] <= rs[h, v];
//   (c) sum_e t[h, e] = sum_v rs[h, v] - 1 for every h. In particular B_h is
//       non-empty;
//   (d) no cycle: r[h, (u, v)] + r[h, (v, u)] >= t[h, uv] and, for every
//       vertex v, sum_u r[h, (u, v)] <= 1 - epsilon with epsilon = 1/(5 n).
//       A cycle of tree edges on s vertices would need an orientation with a
//       total weight >= s on its edges, but the total incoming weight of its
//       vertices is <= s (1 - epsilon) < s. So the tree edges form a forest
//       and with |B_h| - 1 edges inside B_h, they form a spanning tree of
//       B_h, which is therefore connected;
//   (e) realization of the edges of H: w[(h1, h2), (v1, v2)] <= rs[h1, v1],
//       w[(h1, h2), (v1, v2)] <= rs[h2, v2], and for every edge {h1, h2} of
//       H the sum of w over both orientations of {h1, h2} and all the edges
//       of G is >= 1;
//   (f) for induced minors only: rs[h1, v1] + rs[h2, v2] <= 1 for every
//       non-edge {h1, h2} of H, every edge {v1, v2} of G and both
//       orientations.
// The size is O(|V(H)| |E(G)| + |E(H)| |E(G)|) variables and constraints.
// The linear relaxation is weak (fractional rs spread over all of G satisfy
// it easily), which is why the solver needs a lot of branching, in
// particular when no model exists.

// clang-format off
#include "Temp_common.h"
#include "Timings.h"
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <optional>
#include <set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_GRAPH_MINOR
#endif

#ifdef TIMINGS
#define TIMINGS_GRAPH_MINOR
#endif

namespace graph_minor {

using Tmask = uint64_t;
static constexpr size_t MINOR_UNUSED = std::numeric_limits<size_t>::max();
static constexpr Tmask MASK_UNUSED = Tmask(1) << 63;
static constexpr size_t MAX_MINOR_VERT = 63;

// A simple undirected graph: sorted adjacency lists, no loops, no multiple
// edges.
struct SimpleGraph {
  size_t n;
  std::vector<std::vector<size_t>> adj;
  size_t nb_edge() const {
    size_t tot = 0;
    for (auto &l : adj)
      tot += l.size();
    return tot / 2;
  }
};

template <typename Tgr> SimpleGraph to_simple_graph(Tgr const &GR) {
  size_t n = GR.GetNbVert();
  std::vector<std::set<size_t>> l_set(n);
  for (size_t i = 0; i < n; i++) {
    for (auto &j : GR.Adjacency(i)) {
      if (j != i) {
        l_set[i].insert(j);
        l_set[j].insert(i);
      }
    }
  }
  SimpleGraph G{n, std::vector<std::vector<size_t>>(n)};
  for (size_t i = 0; i < n; i++)
    G.adj[i] = std::vector<size_t>(l_set[i].begin(), l_set[i].end());
  return G;
}

inline SimpleGraph induced_subgraph(SimpleGraph const &G,
                                    std::vector<size_t> const &l_vert) {
  std::vector<size_t> map(G.n, MINOR_UNUSED);
  for (size_t i = 0; i < l_vert.size(); i++)
    map[l_vert[i]] = i;
  size_t n2 = l_vert.size();
  SimpleGraph G2{n2, std::vector<std::vector<size_t>>(n2)};
  for (size_t i = 0; i < l_vert.size(); i++) {
    for (auto &u : G.adj[l_vert[i]]) {
      size_t j = map[u];
      if (j != MINOR_UNUSED)
        G2.adj[i].push_back(j);
    }
    std::sort(G2.adj[i].begin(), G2.adj[i].end());
  }
  return G2;
}

inline std::vector<std::vector<size_t>>
connected_components(SimpleGraph const &G) {
  std::vector<std::vector<size_t>> l_comp;
  std::vector<uint8_t> seen(G.n, 0);
  for (size_t s = 0; s < G.n; s++) {
    if (seen[s])
      continue;
    std::vector<size_t> comp{s};
    seen[s] = 1;
    for (size_t pos = 0; pos < comp.size(); pos++)
      for (auto &u : G.adj[comp[pos]])
        if (!seen[u]) {
          seen[u] = 1;
          comp.push_back(u);
        }
    std::sort(comp.begin(), comp.end());
    l_comp.push_back(comp);
  }
  return l_comp;
}

// The vertex sets of the blocks (biconnected components) of G. Isolated
// vertices give blocks of size 1, bridges give blocks of size 2.
// Iterative version of the Hopcroft-Tarjan algorithm.
inline std::vector<std::vector<size_t>> blocks(SimpleGraph const &G) {
  size_t n = G.n;
  std::vector<std::vector<size_t>> l_block;
  std::vector<size_t> disc(n, MINOR_UNUSED), low(n, 0);
  std::vector<std::pair<size_t, size_t>> edge_stack;
  size_t time = 0;
  struct Frame {
    size_t v;
    size_t parent;
    size_t idx;
  };
  for (size_t s = 0; s < n; s++) {
    if (disc[s] != MINOR_UNUSED)
      continue;
    if (G.adj[s].empty()) {
      l_block.push_back({s});
      disc[s] = time++;
      continue;
    }
    std::vector<Frame> stack{{s, MINOR_UNUSED, 0}};
    disc[s] = low[s] = time++;
    while (!stack.empty()) {
      Frame &f = stack.back();
      size_t v = f.v;
      if (f.idx < G.adj[v].size()) {
        size_t u = G.adj[v][f.idx];
        f.idx++;
        if (u == f.parent)
          continue;
        if (disc[u] == MINOR_UNUSED) {
          edge_stack.push_back({v, u});
          disc[u] = low[u] = time++;
          stack.push_back({u, v, 0});
        } else if (disc[u] < disc[v]) {
          edge_stack.push_back({v, u});
          low[v] = std::min(low[v], disc[u]);
        }
      } else {
        size_t parent = f.parent;
        stack.pop_back();
        if (parent == MINOR_UNUSED)
          continue;
        low[parent] = std::min(low[parent], low[v]);
        if (low[v] >= disc[parent]) {
          // parent is an articulation point (or the root): pop a block.
          std::vector<size_t> blk;
          while (true) {
            std::pair<size_t, size_t> e = edge_stack.back();
            edge_stack.pop_back();
            blk.push_back(e.first);
            blk.push_back(e.second);
            if (e.first == parent && e.second == v)
              break;
          }
          std::sort(blk.begin(), blk.end());
          blk.erase(std::unique(blk.begin(), blk.end()), blk.end());
          l_block.push_back(blk);
        }
      }
    }
  }
  return l_block;
}

inline bool is_connected(SimpleGraph const &G) {
  return connected_components(G).size() <= 1;
}

inline bool is_two_connected(SimpleGraph const &G) {
  if (G.n < 3)
    return false;
  if (!is_connected(G))
    return false;
  return blocks(G).size() == 1;
}

// Minor monotone invariants, used for quick rejection.

inline bool is_planar(SimpleGraph const &G) {
  using Tboost =
      boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
                            boost::property<boost::vertex_index_t, int>>;
  Tboost g(G.n);
  for (size_t v = 0; v < G.n; v++)
    for (auto &u : G.adj[v])
      if (v < u)
        boost::add_edge(v, u, g);
  return boost::boyer_myrvold_planarity_test(g);
}

// Upper bound on the treewidth by the greedy min-fill elimination ordering.
inline size_t treewidth_upper_bound(SimpleGraph const &G) {
  size_t n = G.n;
  std::vector<std::set<size_t>> adj(n);
  for (size_t v = 0; v < n; v++)
    adj[v] = std::set<size_t>(G.adj[v].begin(), G.adj[v].end());
  std::vector<uint8_t> alive(n, 1);
  size_t width = 0;
  for (size_t iter = 0; iter < n; iter++) {
    size_t best_v = MINOR_UNUSED;
    size_t best_fill = 0;
    for (size_t v = 0; v < n; v++) {
      if (!alive[v])
        continue;
      size_t fill = 0;
      for (auto it1 = adj[v].begin(); it1 != adj[v].end(); ++it1)
        for (auto it2 = std::next(it1); it2 != adj[v].end(); ++it2)
          if (adj[*it1].count(*it2) == 0)
            fill++;
      if (best_v == MINOR_UNUSED || fill < best_fill ||
          (fill == best_fill && adj[v].size() < adj[best_v].size())) {
        best_v = v;
        best_fill = fill;
      }
      if (best_fill == 0 && adj[v].size() <= 1)
        break;
    }
    size_t v = best_v;
    width = std::max(width, adj[v].size());
    std::vector<size_t> l_nb(adj[v].begin(), adj[v].end());
    for (size_t i = 0; i < l_nb.size(); i++) {
      adj[l_nb[i]].erase(v);
      for (size_t j = i + 1; j < l_nb.size(); j++) {
        adj[l_nb[i]].insert(l_nb[j]);
        adj[l_nb[j]].insert(l_nb[i]);
      }
    }
    adj[v].clear();
    alive[v] = 0;
  }
  return width;
}

// Lower bound on the treewidth: the "minor-min-width" (contraction
// degeneracy heuristic). A vertex of minimum degree is contracted into its
// neighbor of minimum degree, and the maximum of the minimum degrees
// encountered is a lower bound on the treewidth.
inline size_t treewidth_lower_bound(SimpleGraph const &G) {
  size_t n = G.n;
  std::vector<std::set<size_t>> adj(n);
  for (size_t v = 0; v < n; v++)
    adj[v] = std::set<size_t>(G.adj[v].begin(), G.adj[v].end());
  std::vector<uint8_t> alive(n, 1);
  size_t lb = 0;
  for (size_t iter = 0; iter + 1 < n; iter++) {
    size_t v = MINOR_UNUSED;
    for (size_t w = 0; w < n; w++)
      if (alive[w] && (v == MINOR_UNUSED || adj[w].size() < adj[v].size()))
        v = w;
    lb = std::max(lb, adj[v].size());
    alive[v] = 0;
    if (adj[v].empty())
      continue;
    size_t u = MINOR_UNUSED;
    for (auto &w : adj[v])
      if (u == MINOR_UNUSED || adj[w].size() < adj[u].size())
        u = w;
    for (auto &w : adj[v]) {
      adj[w].erase(v);
      if (w != u) {
        adj[w].insert(u);
        adj[u].insert(w);
      }
    }
    adj[v].clear();
  }
  return lb;
}

// The data on H used in the search.
struct MinorTarget {
  SimpleGraph H;
  size_t k;
  size_t nb_edge;
  size_t min_deg;
  bool connected;
  bool two_connected;
  bool planar;
  size_t tw_lower;
  std::vector<Tmask> adj_mask;
  // For induced minors: there must be no edge of G between B_h and B_h' if
  // h' is in non_adj_mask[h].
  bool induced;
  std::vector<Tmask> non_adj_mask;
  std::vector<std::pair<size_t, size_t>> l_edge;
  // pairs (a, b) such that min(B_a) < min(B_b) can be imposed.
  std::vector<std::pair<size_t, size_t>> twin_order;
};

inline MinorTarget build_target(SimpleGraph const &H, bool induced) {
  size_t k = H.n;
  if (k > MAX_MINOR_VERT) {
    std::cerr << "MINOR: The graph H has " << k << " vertices\n";
    std::cerr << "MINOR: The maximum allowed is " << MAX_MINOR_VERT << "\n";
    throw TerminalException{1};
  }
  MinorTarget T;
  T.H = H;
  T.k = k;
  T.nb_edge = H.nb_edge();
  T.min_deg = MINOR_UNUSED;
  for (size_t h = 0; h < k; h++)
    T.min_deg = std::min(T.min_deg, H.adj[h].size());
  if (k == 0)
    T.min_deg = 0;
  T.connected = is_connected(H);
  T.two_connected = is_two_connected(H);
  T.planar = is_planar(H);
  T.tw_lower = treewidth_lower_bound(H);
  T.adj_mask = std::vector<Tmask>(k, 0);
  for (size_t h = 0; h < k; h++)
    for (auto &u : H.adj[h]) {
      T.adj_mask[h] |= Tmask(1) << u;
      if (h < u)
        T.l_edge.push_back({h, u});
    }
  T.induced = induced;
  Tmask all_cls = (Tmask(1) << k) - 1;
  T.non_adj_mask = std::vector<Tmask>(k, 0);
  for (size_t h = 0; h < k; h++)
    T.non_adj_mask[h] = all_cls & ~T.adj_mask[h] & ~(Tmask(1) << h);
  // a and b are twins if N(a) \ {b} = N(b) \ {a}. The transposition (a, b)
  // is then an automorphism of H. In a class of pairwise twins any
  // permutation is an automorphism, so we can sort the minima of the branch
  // sets.
  auto is_twin = [&](size_t a, size_t b) -> bool {
    Tmask ma = T.adj_mask[a] & ~(Tmask(1) << b);
    Tmask mb = T.adj_mask[b] & ~(Tmask(1) << a);
    return ma == mb;
  };
  std::vector<uint8_t> done(k, 0);
  for (size_t a = 0; a < k; a++) {
    if (done[a])
      continue;
    std::vector<size_t> cls{a};
    done[a] = 1;
    for (size_t b = a + 1; b < k; b++) {
      if (done[b])
        continue;
      bool ok = true;
      for (auto &c : cls)
        if (!is_twin(c, b))
          ok = false;
      if (ok) {
        cls.push_back(b);
        done[b] = 1;
      }
    }
    for (size_t i = 0; i + 1 < cls.size(); i++)
      T.twin_order.push_back({cls[i], cls[i + 1]});
  }
  return T;
}

struct MinorStats {
  size_t n_node = 0;
  size_t n_csp = 0;
};

// The constraint search on a graph G that is not reduced further.
struct MinorCSP {
  SimpleGraph const &G;
  MinorTarget const &T;
  MinorStats &stats;
  // If false, every vertex of G is in a branch set. This is allowed if G and
  // H are connected: an unused vertex adjacent to a branch set can be added
  // to it, which keeps a minor model.
  bool allow_unused;
  size_t n;
  size_t k;
  size_t n_edge;
  // work arrays
  std::vector<size_t> bfs;
  std::vector<uint32_t> mark;
  uint32_t mark_val = 0;

  MinorCSP(SimpleGraph const &_G, MinorTarget const &_T, MinorStats &_stats,
           bool _allow_unused)
      : G(_G), T(_T), stats(_stats), allow_unused(_allow_unused), n(_G.n),
        k(_T.k), bfs(_G.n), mark(_G.n, 0), disc(_G.n), low(_G.n), sub(_G.n),
        cut(_G.n), it_pos(_G.n), parent(_G.n), is_root(_G.n, 0),
        is_target(_G.n, 0), uf(_G.n) {
    n_edge = G.nb_edge();
  }

  static Tmask bit(size_t h) { return Tmask(1) << h; }
  static bool is_single(Tmask m) { return m != 0 && (m & (m - 1)) == 0; }

  uint32_t new_mark() {
    mark_val++;
    if (mark_val == 0) {
      std::fill(mark.begin(), mark.end(), 0);
      mark_val = 1;
    }
    return mark_val;
  }

  bool remove_label(std::vector<Tmask> &D, size_t v, Tmask b, bool &changed) {
    if (D[v] & b) {
      D[v] &= ~b;
      changed = true;
      if (D[v] == 0)
        return false;
    }
    return true;
  }

  // Separators. We do a depth first search in the region {v : D(v) & region}
  // from a virtual root adjacent to the vertices v with is_root[v] = mv.
  // On return, cut[v] is the number of targets (is_target[v] = mv) that are
  // separated from the roots when v is removed. The function returns the
  // number of targets reached.
  std::vector<size_t> disc, low, sub, cut, it_pos, parent;
  std::vector<uint32_t> is_root, is_target;

  size_t separator_count(std::vector<Tmask> const &D, Tmask region,
                         std::vector<size_t> const &l_root, uint32_t mv) {
    for (size_t v = 0; v < n; v++) {
      disc[v] = 0;
      cut[v] = 0;
      sub[v] = 0;
    }
    size_t time = 1;
    size_t n_reached = 0;
    std::vector<size_t> &stack = bfs;
    for (auto &r : l_root) {
      if (disc[r] != 0)
        continue;
      size_t len = 0;
      stack[len++] = r;
      disc[r] = low[r] = time++;
      it_pos[r] = 0;
      parent[r] = MINOR_UNUSED;
      while (len > 0) {
        size_t v = stack[len - 1];
        if (it_pos[v] == 0) {
          if (is_root[v] == mv)
            low[v] = 0;
          if (is_target[v] == mv) {
            sub[v] = 1;
            n_reached++;
          }
        }
        if (it_pos[v] < G.adj[v].size()) {
          size_t u = G.adj[v][it_pos[v]];
          it_pos[v]++;
          if ((D[u] & region) == 0)
            continue;
          if (disc[u] == 0) {
            disc[u] = low[u] = time++;
            it_pos[u] = 0;
            parent[u] = v;
            stack[len++] = u;
          } else if (u != parent[v]) {
            low[v] = std::min(low[v], disc[u]);
          }
        } else {
          len--;
          size_t p = parent[v];
          if (p != MINOR_UNUSED) {
            low[p] = std::min(low[p], low[v]);
            sub[p] += sub[v];
            if (low[v] >= disc[p])
              cut[p] += sub[v];
          }
        }
      }
    }
    return n_reached;
  }

  // Forcing of vertices by separation arguments:
  // * if removing v disconnects the fixed vertices of class h within the
  //   region of h, then v is in B_h.
  // * if {h, h'} is an edge of H not yet realized and removing v separates
  //   the fixed vertices of h from the ones of h', then v is in B_h or B_h'.
  bool propagate_separators(std::vector<Tmask> &D, bool &changed) {
    std::vector<std::vector<size_t>> l_fixed(k);
    for (size_t v = 0; v < n; v++) {
      Tmask dv = D[v];
      if ((dv & MASK_UNUSED) == 0 && is_single(dv))
        l_fixed[std::countr_zero(dv)].push_back(v);
    }
    for (size_t h = 0; h < k; h++) {
      if (l_fixed[h].size() < 2)
        continue;
      Tmask b = bit(h);
      uint32_t mv = new_mark();
      is_root[l_fixed[h][0]] = mv;
      for (size_t i = 1; i < l_fixed[h].size(); i++)
        is_target[l_fixed[h][i]] = mv;
      size_t n_reached = separator_count(D, b, {l_fixed[h][0]}, mv);
      if (n_reached + 1 < l_fixed[h].size())
        return false;
      for (size_t v = 0; v < n; v++)
        if (cut[v] > 0 && D[v] != b) {
          D[v] = b;
          changed = true;
          l_fixed[h].push_back(v);
        }
    }
    std::vector<uint8_t> realized(k * k, 0);
    for (size_t v = 0; v < n; v++) {
      Tmask dv = D[v];
      if ((dv & MASK_UNUSED) != 0 || !is_single(dv))
        continue;
      size_t h = std::countr_zero(dv);
      for (auto &u : G.adj[v]) {
        Tmask du = D[u];
        if ((du & MASK_UNUSED) == 0 && is_single(du))
          realized[h * k + std::countr_zero(du)] = 1;
      }
    }
    for (auto &e : T.l_edge) {
      size_t h1 = e.first, h2 = e.second;
      if (l_fixed[h1].empty() || l_fixed[h2].empty())
        continue;
      if (realized[h1 * k + h2])
        continue;
      Tmask b12 = bit(h1) | bit(h2);
      uint32_t mv = new_mark();
      for (auto &v : l_fixed[h1])
        is_root[v] = mv;
      for (auto &v : l_fixed[h2])
        is_target[v] = mv;
      size_t n_reached = separator_count(D, b12, l_fixed[h1], mv);
      if (n_reached == 0)
        return false;
      for (size_t v = 0; v < n; v++)
        if (cut[v] == n_reached && is_target[v] != mv && is_root[v] != mv &&
            (D[v] & ~b12) != 0) {
          D[v] &= b12;
          if (D[v] == 0)
            return false;
          changed = true;
        }
    }
    return true;
  }

  // Returns false if a contradiction is found.
  bool propagate(std::vector<Tmask> &D) {
    while (true) {
      bool changed = false;
      // Induced minors: the neighbors of B_h cannot be in a branch set B_h'
      // with h' not adjacent to h.
      if (T.induced) {
        for (size_t v = 0; v < n; v++) {
          Tmask dv = D[v];
          if ((dv & MASK_UNUSED) != 0 || !is_single(dv))
            continue;
          Tmask forbid = T.non_adj_mask[std::countr_zero(dv)];
          for (auto &u : G.adj[v])
            if (!remove_label(D, u, forbid, changed))
              return false;
        }
      }
      // Maximal models. If an unused vertex v is adjacent to B_h, and adding
      // v to B_h creates no forbidden adjacency, then v can be added to B_h.
      // So we can assume that this does not happen: for a minor, an unused
      // vertex is not adjacent to any branch set. For an induced minor, an
      // unused vertex adjacent to B_h is adjacent to some B_h' with h' not
      // adjacent to h.
      if (allow_unused) {
        for (size_t v = 0; v < n; v++) {
          if ((D[v] & MASK_UNUSED) == 0)
            continue;
          Tmask adj_fixed = 0, adj_poss = 0;
          for (auto &u : G.adj[v]) {
            Tmask du = D[u] & ~MASK_UNUSED;
            adj_poss |= du;
            if (D[u] == du && is_single(du))
              adj_fixed |= du;
          }
          bool can_be_unused = true;
          Tmask w = adj_fixed;
          while (w) {
            size_t h = static_cast<size_t>(std::countr_zero(w));
            w &= w - 1;
            if (!T.induced || (T.non_adj_mask[h] & adj_poss) == 0)
              can_be_unused = false;
          }
          if (!can_be_unused)
            if (!remove_label(D, v, MASK_UNUSED, changed))
              return false;
        }
      }
      // Connectivity of the branch sets.
      for (size_t h = 0; h < k; h++) {
        Tmask b = bit(h);
        size_t first = MINOR_UNUSED;
        size_t n_fixed = 0;
        bool has_any = false;
        for (size_t v = 0; v < n; v++) {
          if (D[v] & b) {
            has_any = true;
            if (D[v] == b) {
              if (first == MINOR_UNUSED)
                first = v;
              n_fixed++;
            }
          }
        }
        if (!has_any)
          return false;
        if (first == MINOR_UNUSED)
          continue;
        uint32_t mv = new_mark();
        size_t len = 0;
        bfs[len++] = first;
        mark[first] = mv;
        size_t n_reach_fixed = 0;
        for (size_t pos = 0; pos < len; pos++) {
          size_t v = bfs[pos];
          if (D[v] == b)
            n_reach_fixed++;
          for (auto &u : G.adj[v])
            if (mark[u] != mv && (D[u] & b)) {
              mark[u] = mv;
              bfs[len++] = u;
            }
        }
        if (n_reach_fixed < n_fixed)
          return false;
        for (size_t v = 0; v < n; v++)
          if ((D[v] & b) && mark[v] != mv)
            if (!remove_label(D, v, b, changed))
              return false;
      }
      // Growth by degree: the vertices of H adjacent to h need distinct
      // vertices of G adjacent to B_h. If the fixed part S_h does not have
      // enough possible such neighbors, then B_h is larger than S_h and
      // contains a neighbor of S_h whose domain contains h. If there is
      // only one such vertex, it is in B_h.
      for (size_t h = 0; h < k; h++) {
        Tmask b = bit(h);
        size_t deg_h = T.H.adj[h].size();
        uint32_t mv = new_mark();
        bool has_fixed = false;
        size_t n_witness = 0;
        size_t n_front = 0;
        size_t front = MINOR_UNUSED;
        for (size_t v = 0; v < n; v++) {
          if (D[v] != b)
            continue;
          has_fixed = true;
          for (auto &u : G.adj[v]) {
            if (D[u] == b || mark[u] == mv)
              continue;
            mark[u] = mv;
            if (D[u] & T.adj_mask[h])
              n_witness++;
            if (D[u] & b) {
              n_front++;
              front = u;
            }
          }
        }
        if (!has_fixed || n_witness >= deg_h)
          continue;
        if (n_front == 0)
          return false;
        if (n_front == 1) {
          D[front] = b;
          changed = true;
        }
      }
      // Symmetry breaking for twins: min(B_a) < min(B_b)
      for (auto &pair : T.twin_order) {
        Tmask ba = bit(pair.first);
        Tmask bb = bit(pair.second);
        size_t lb_a = MINOR_UNUSED;
        for (size_t v = 0; v < n; v++)
          if (D[v] & ba) {
            lb_a = v;
            break;
          }
        if (lb_a == MINOR_UNUSED)
          return false;
        for (size_t v = 0; v <= lb_a; v++)
          if (!remove_label(D, v, bb, changed))
            return false;
        for (size_t v = 0; v < n; v++)
          if (D[v] == bb) {
            if (lb_a >= v)
              return false;
            break;
          }
      }
      if (changed)
        continue;
      if (!propagate_separators(D, changed))
        return false;
      if (changed)
        continue;
      // Edges of H: existence of possible witnesses.
      std::vector<Tmask> cover(k, 0);
      for (size_t v = 0; v < n; v++) {
        Tmask dv = D[v] & ~MASK_UNUSED;
        if (dv == 0)
          continue;
        Tmask nor = 0;
        for (auto &u : G.adj[v])
          nor |= D[u];
        Tmask w = dv;
        while (w) {
          size_t h = static_cast<size_t>(std::countr_zero(w));
          w &= w - 1;
          cover[h] |= nor;
        }
      }
      for (size_t h = 0; h < k; h++)
        if (T.adj_mask[h] & ~cover[h])
          return false;
      // Counting: the classes without a fixed vertex need distinct vertices.
      Tmask fixed_cls = 0;
      size_t n_free = 0;
      Tmask free_cls = 0;
      for (size_t v = 0; v < n; v++) {
        Tmask dv = D[v] & ~MASK_UNUSED;
        if (D[v] == dv && is_single(dv)) {
          fixed_cls |= dv;
        } else if (dv) {
          n_free++;
          free_cls |= dv;
        }
      }
      Tmask all_cls = (k == 64) ? ~Tmask(0) : (bit(k) - 1);
      Tmask unrooted = all_cls & ~fixed_cls;
      if ((unrooted & ~free_cls) != 0)
        return false;
      if (static_cast<size_t>(std::popcount(unrooted)) > n_free)
        return false;
      if (!allow_unused && !edge_budget(D))
        return false;
      return true;
    }
  }

  // Edge budget, when all vertices are used. A branch set B_h contains at
  // least |B_h| - 1 + r_h edges, where r_h is the cycle rank of the subgraph
  // induced by its fixed vertices. Edges between two fixed branch sets that
  // are not adjacent in H, or that repeat an already realized edge of H, do
  // not realize anything. The remaining edges have to realize all of E(H).
  std::vector<size_t> uf;
  size_t find_uf(size_t x) {
    while (uf[x] != x) {
      uf[x] = uf[uf[x]];
      x = uf[x];
    }
    return x;
  }
  bool edge_budget(std::vector<Tmask> const &D) {
    std::vector<size_t> lab(n, MINOR_UNUSED);
    for (size_t v = 0; v < n; v++) {
      uf[v] = v;
      if (is_single(D[v]) && (D[v] & MASK_UNUSED) == 0)
        lab[v] = static_cast<size_t>(std::countr_zero(D[v]));
    }
    std::vector<uint8_t> seen_pair(k * k, 0);
    size_t n_wasted = 0;
    size_t n_internal = 0;
    size_t n_merge = 0;
    for (size_t v = 0; v < n; v++) {
      size_t h = lab[v];
      if (h == MINOR_UNUSED)
        continue;
      for (auto &u : G.adj[v]) {
        size_t h2 = lab[u];
        if (u < v || h2 == MINOR_UNUSED)
          continue;
        if (h2 == h) {
          n_internal++;
          size_t r1 = find_uf(v), r2 = find_uf(u);
          if (r1 != r2) {
            uf[r1] = r2;
            n_merge++;
          }
        } else if ((T.adj_mask[h] & bit(h2)) == 0) {
          n_wasted++;
        } else {
          size_t idx = std::min(h, h2) * k + std::max(h, h2);
          if (seen_pair[idx])
            n_wasted++;
          seen_pair[idx] = 1;
        }
      }
    }
    // sum of the cycle ranks = internal edges - (fixed vertices - components)
    size_t sum_rank = n_internal - n_merge;
    size_t n_lost = (n - k) + sum_rank + n_wasted;
    return n_edge >= n_lost + T.nb_edge;
  }

  // Determines the labels, and which classes are satisfied: non-empty,
  // connected and with all their edges of H realized by fixed vertices.
  Tmask satisfied_classes(std::vector<Tmask> const &D,
                          std::vector<size_t> &lab) {
    for (size_t v = 0; v < n; v++) {
      Tmask dv = D[v];
      if ((dv & MASK_UNUSED) == 0 && is_single(dv))
        lab[v] = static_cast<size_t>(std::countr_zero(dv));
      else
        lab[v] = MINOR_UNUSED;
    }
    Tmask sat = 0;
    std::vector<Tmask> realized(k, 0);
    std::vector<size_t> first(k, MINOR_UNUSED);
    std::vector<size_t> count(k, 0);
    for (size_t v = 0; v < n; v++) {
      size_t h = lab[v];
      if (h == MINOR_UNUSED)
        continue;
      if (first[h] == MINOR_UNUSED)
        first[h] = v;
      count[h]++;
      for (auto &u : G.adj[v])
        if (lab[u] != MINOR_UNUSED && lab[u] != h)
          realized[h] |= bit(lab[u]);
    }
    for (size_t h = 0; h < k; h++) {
      if (first[h] == MINOR_UNUSED)
        continue;
      if ((T.adj_mask[h] & ~realized[h]) != 0)
        continue;
      uint32_t mv = new_mark();
      size_t len = 0;
      bfs[len++] = first[h];
      mark[first[h]] = mv;
      for (size_t pos = 0; pos < len; pos++)
        for (auto &u : G.adj[bfs[pos]])
          if (mark[u] != mv && lab[u] == h) {
            mark[u] = mv;
            bfs[len++] = u;
          }
      if (len == count[h])
        sat |= bit(h);
    }
    return sat;
  }

  std::optional<std::vector<size_t>> search(std::vector<Tmask> &D) {
    stats.n_node++;
    if (!propagate(D))
      return {};
    std::vector<size_t> lab(n);
    Tmask sat = satisfied_classes(D, lab);
    Tmask all_cls = (k == 64) ? ~Tmask(0) : (bit(k) - 1);
    if (sat == all_cls)
      return lab;
    // Choice 1: an undecided vertex adjacent to an unsatisfied branch set.
    size_t best_v = MINOR_UNUSED;
    int best_size = 0;
    int best_adj = 0;
    for (size_t v = 0; v < n; v++) {
      if (is_single(D[v]))
        continue;
      Tmask adj_cls = 0;
      for (auto &u : G.adj[v]) {
        size_t h = lab[u];
        if (h != MINOR_UNUSED && (sat & bit(h)) == 0)
          adj_cls |= bit(h);
      }
      if (adj_cls == 0)
        continue;
      int size = std::popcount(D[v]);
      int n_adj = std::popcount(adj_cls);
      if (best_v == MINOR_UNUSED || size < best_size ||
          (size == best_size && n_adj > best_adj)) {
        best_v = v;
        best_size = size;
        best_adj = n_adj;
      }
    }
    if (best_v != MINOR_UNUSED) {
      size_t v = best_v;
      Tmask adj_unsat = 0;
      for (auto &u : G.adj[v]) {
        size_t h = lab[u];
        if (h != MINOR_UNUSED && (sat & bit(h)) == 0)
          adj_unsat |= bit(h);
      }
      Tmask dv = D[v];
      std::vector<Tmask> l_val;
      auto push_bits = [&](Tmask m) -> void {
        while (m) {
          Tmask b = m & (~m + 1);
          m &= m - 1;
          l_val.push_back(b);
        }
      };
      // Value ordering, good for finding models: first the classes not yet
      // started, then the classes adjacent to v that are unsatisfied, then
      // the other ones, smaller classes first. "Unused" comes last.
      Tmask fixed_any = 0;
      std::vector<size_t> csize(k, 0);
      for (size_t w = 0; w < n; w++)
        if (lab[w] != MINOR_UNUSED) {
          fixed_any |= bit(lab[w]);
          csize[lab[w]]++;
        }
      Tmask unrooted_v = dv & ~fixed_any & ~MASK_UNUSED;
      push_bits(unrooted_v);
      std::vector<Tmask> l_rest;
      Tmask m_rest = dv & ~unrooted_v & ~MASK_UNUSED;
      while (m_rest) {
        Tmask b = m_rest & (~m_rest + 1);
        m_rest &= m_rest - 1;
        l_rest.push_back(b);
      }
      std::stable_sort(l_rest.begin(), l_rest.end(),
                       [&](Tmask x, Tmask y) -> bool {
                         bool ax = (adj_unsat & x) != 0;
                         bool ay = (adj_unsat & y) != 0;
                         if (ax != ay)
                           return ax;
                         return csize[std::countr_zero(x)] <
                                csize[std::countr_zero(y)];
                       });
      for (auto &b : l_rest)
        l_val.push_back(b);
      if (dv & MASK_UNUSED)
        l_val.push_back(MASK_UNUSED);
      for (auto &b : l_val) {
        std::vector<Tmask> D2 = D;
        D2[v] = b;
        std::optional<std::vector<size_t>> opt = search(D2);
        if (opt)
          return opt;
      }
      return {};
    }
    // Choice 2: a class without any vertex. We choose its minimal vertex.
    // If all the vertices are used, we instead branch on the first undecided
    // vertex (choice 3), which combines better with the twin ordering.
    Tmask fixed_cls = 0;
    for (size_t v = 0; v < n; v++)
      if (lab[v] != MINOR_UNUSED)
        fixed_cls |= bit(lab[v]);
    Tmask unrooted = all_cls & ~fixed_cls;
    if (unrooted && allow_unused) {
      size_t best_h = MINOR_UNUSED;
      size_t best_cnt = 0;
      Tmask w = unrooted;
      while (w) {
        size_t h = static_cast<size_t>(std::countr_zero(w));
        w &= w - 1;
        size_t cnt = 0;
        for (size_t v = 0; v < n; v++)
          if (D[v] & bit(h))
            cnt++;
        // Smallest region first, then largest degree in H.
        size_t deg = T.H.adj[h].size();
        if (best_h == MINOR_UNUSED || cnt < best_cnt ||
            (cnt == best_cnt && deg > T.H.adj[best_h].size())) {
          best_h = h;
          best_cnt = cnt;
        }
      }
      Tmask b = bit(best_h);
      for (size_t r = 0; r < n; r++) {
        if ((D[r] & b) == 0)
          continue;
        std::vector<Tmask> D2 = D;
        D2[r] = b;
        bool ok = true;
        for (size_t v = 0; v < r; v++) {
          D2[v] &= ~b;
          if (D2[v] == 0)
            ok = false;
        }
        if (!ok)
          break; // a vertex before r has to be in B_h, so larger r fail too.
        std::optional<std::vector<size_t>> opt = search(D2);
        if (opt)
          return opt;
      }
      return {};
    }
    // Choice 3: the first undecided vertex.
    for (size_t v = 0; v < n; v++) {
      if (is_single(D[v]))
        continue;
      Tmask m = D[v];
      while (m) {
        Tmask b = m & (~m + 1);
        m &= m - 1;
        std::vector<Tmask> D2 = D;
        D2[v] = b;
        std::optional<std::vector<size_t>> opt = search(D2);
        if (opt)
          return opt;
      }
      return {};
    }
    return {};
  }

  std::optional<std::vector<size_t>> solve() {
    stats.n_csp++;
    Tmask all_cls = (k == 64) ? ~Tmask(0) : (bit(k) - 1);
    Tmask init = allow_unused ? (all_cls | MASK_UNUSED) : all_cls;
    std::vector<Tmask> D(n, init);
    return search(D);
  }
};

// Reduction of G according to the minimum degree of H.
// The returned graph is on the vertices l_keep of G, and the contracted
// vertices are given as (v, a, b): v of degree 2 with neighbors a, b.
struct ReductionResult {
  bool changed;
  std::vector<size_t> l_keep;
  SimpleGraph G_red;
  std::vector<std::array<size_t, 3>> l_contr;
};

inline ReductionResult reduce_graph(SimpleGraph const &G, size_t min_deg_H,
                                    bool allow_contraction) {
  size_t n = G.n;
  std::vector<std::set<size_t>> adj(n);
  for (size_t v = 0; v < n; v++)
    adj[v] = std::set<size_t>(G.adj[v].begin(), G.adj[v].end());
  std::vector<uint8_t> alive(n, 1);
  std::vector<std::array<size_t, 3>> l_contr;
  bool changed = false;
  std::vector<size_t> work;
  for (size_t v = 0; v < n; v++)
    work.push_back(v);
  auto is_reducible = [&](size_t v) -> bool {
    size_t d = adj[v].size();
    if (d == 0 && min_deg_H >= 1)
      return true;
    if (d == 1 && min_deg_H >= 2)
      return true;
    if (d == 2 && min_deg_H >= 3 && allow_contraction)
      return true;
    return false;
  };
  while (!work.empty()) {
    size_t v = work.back();
    work.pop_back();
    if (!alive[v] || !is_reducible(v))
      continue;
    changed = true;
    alive[v] = 0;
    std::vector<size_t> l_nb(adj[v].begin(), adj[v].end());
    for (auto &u : l_nb)
      adj[u].erase(v);
    adj[v].clear();
    if (l_nb.size() == 2) {
      size_t a = l_nb[0], b = l_nb[1];
      adj[a].insert(b);
      adj[b].insert(a);
      l_contr.push_back({v, a, b});
    }
    for (auto &u : l_nb)
      work.push_back(u);
  }
  ReductionResult res;
  res.changed = changed;
  for (size_t v = 0; v < n; v++)
    if (alive[v])
      res.l_keep.push_back(v);
  std::vector<size_t> map(n, MINOR_UNUSED);
  for (size_t i = 0; i < res.l_keep.size(); i++)
    map[res.l_keep[i]] = i;
  res.G_red.n = res.l_keep.size();
  res.G_red.adj.resize(res.G_red.n);
  for (size_t i = 0; i < res.l_keep.size(); i++)
    for (auto &u : adj[res.l_keep[i]])
      res.G_red.adj[i].push_back(map[u]);
  res.l_contr = l_contr;
  return res;
}

inline std::optional<std::vector<size_t>>
find_model_rec(SimpleGraph const &G, MinorTarget const &T, MinorStats &stats,
               std::ostream &os) {
  size_t k = T.k;
  if (k == 0)
    return std::vector<size_t>(G.n, MINOR_UNUSED);
  if (G.n < k || G.nb_edge() < T.nb_edge)
    return {};
  // Reductions
  // For induced minors, the contraction of a vertex of degree 2 can create
  // a forbidden adjacency, so only the deletions are done.
  ReductionResult red = reduce_graph(G, T.min_deg, !T.induced);
  if (red.changed) {
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: reduction n=" << G.n << " -> " << red.G_red.n << "\n";
#endif
    std::optional<std::vector<size_t>> opt =
        find_model_rec(red.G_red, T, stats, os);
    if (!opt)
      return {};
    std::vector<size_t> const &lab_red = *opt;
    std::vector<size_t> lab(G.n, MINOR_UNUSED);
    for (size_t i = 0; i < red.l_keep.size(); i++)
      lab[red.l_keep[i]] = lab_red[i];
    // Undo the contractions in reverse order.
    for (size_t i = red.l_contr.size(); i-- > 0;) {
      size_t v = red.l_contr[i][0];
      size_t a = red.l_contr[i][1];
      size_t b = red.l_contr[i][2];
      lab[v] = (lab[a] != MINOR_UNUSED) ? lab[a] : lab[b];
    }
    return lab;
  }
  // Decomposition
  std::vector<std::vector<size_t>> l_piece;
  if (T.two_connected) {
    l_piece = blocks(G);
  } else if (T.connected) {
    l_piece = connected_components(G);
  }
  if (l_piece.size() > 1) {
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: decomposition of n=" << G.n << " into " << l_piece.size()
       << " pieces\n";
#endif
    // Larger pieces first.
    std::sort(l_piece.begin(), l_piece.end(),
              [](std::vector<size_t> const &x, std::vector<size_t> const &y) {
                return x.size() > y.size();
              });
    for (auto &piece : l_piece) {
      if (piece.size() < k)
        continue;
      SimpleGraph G_piece = induced_subgraph(G, piece);
      std::optional<std::vector<size_t>> opt =
          find_model_rec(G_piece, T, stats, os);
      if (opt) {
        std::vector<size_t> lab(G.n, MINOR_UNUSED);
        for (size_t i = 0; i < piece.size(); i++)
          lab[piece[i]] = (*opt)[i];
        return lab;
      }
    }
    return {};
  }
#ifdef DEBUG_GRAPH_MINOR
  os << "MINOR: constraint search on n=" << G.n << " m=" << G.nb_edge()
     << "\n";
#endif
  // For induced minors, the unused vertices are needed: adding them to a
  // branch set can create forbidden adjacencies.
  bool allow_unused = T.induced || !T.connected || !is_connected(G);
  // If G and H are connected, then G can be contracted to a graph with k
  // vertices containing H. This removes at least n - k edges.
  if (!allow_unused && G.nb_edge() + k < T.nb_edge + G.n)
    return {};
  if (T.tw_lower > treewidth_upper_bound(G)) {
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: rejection by treewidth\n";
#endif
    return {};
  }
  if (!T.planar && is_planar(G)) {
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: rejection by planarity\n";
#endif
    return {};
  }
  // Renumbering of the vertices of G by a breadth first search from a vertex
  // of maximal degree, so that the symmetry breaking on the minimal vertices
  // is efficient.
  size_t n = G.n;
  std::vector<size_t> order;
  std::vector<uint8_t> seen(n, 0);
  while (order.size() < n) {
    size_t start = MINOR_UNUSED;
    for (size_t v = 0; v < n; v++)
      if (!seen[v] &&
          (start == MINOR_UNUSED || G.adj[v].size() > G.adj[start].size()))
        start = v;
    seen[start] = 1;
    size_t pos = order.size();
    order.push_back(start);
    for (; pos < order.size(); pos++)
      for (auto &u : G.adj[order[pos]])
        if (!seen[u]) {
          seen[u] = 1;
          order.push_back(u);
        }
  }
  SimpleGraph G_ord = induced_subgraph(G, order);
  MinorCSP csp(G_ord, T, stats, allow_unused);
  std::optional<std::vector<size_t>> opt = csp.solve();
  if (!opt)
    return {};
  std::vector<size_t> lab(n, MINOR_UNUSED);
  for (size_t i = 0; i < n; i++)
    lab[order[i]] = (*opt)[i];
  return lab;
}

} // namespace graph_minor

namespace graph_minor {

template <typename Tgr>
bool is_model(Tgr const &G, Tgr const &H, std::vector<size_t> const &model,
              bool induced) {
  SimpleGraph sG = to_simple_graph(G);
  SimpleGraph sH = to_simple_graph(H);
  size_t k = sH.n;
  if (model.size() != sG.n)
    return false;
  std::vector<std::vector<size_t>> l_bs(k);
  for (size_t v = 0; v < sG.n; v++) {
    if (model[v] == MINOR_UNUSED)
      continue;
    if (model[v] >= k)
      return false;
    l_bs[model[v]].push_back(v);
  }
  for (size_t h = 0; h < k; h++) {
    if (l_bs[h].empty())
      return false;
    SimpleGraph G_bs = induced_subgraph(sG, l_bs[h]);
    if (!is_connected(G_bs))
      return false;
  }
  std::set<std::pair<size_t, size_t>> realized;
  for (size_t v = 0; v < sG.n; v++)
    for (auto &u : sG.adj[v])
      if (model[v] != MINOR_UNUSED && model[u] != MINOR_UNUSED &&
          model[v] != model[u])
        realized.insert({model[v], model[u]});
  std::set<std::pair<size_t, size_t>> edges_H;
  for (size_t h = 0; h < k; h++)
    for (auto &u : sH.adj[h])
      edges_H.insert({h, u});
  for (auto &e : edges_H)
    if (realized.count(e) == 0)
      return false;
  if (induced)
    for (auto &e : realized)
      if (edges_H.count(e) == 0)
        return false;
  return true;
}

template <typename Tgr>
std::optional<std::vector<size_t>>
find_model(Tgr const &G, Tgr const &H, bool induced, std::ostream &os) {
#ifdef TIMINGS_GRAPH_MINOR
  MicrosecondTime time;
#endif
  SimpleGraph sG = to_simple_graph(G);
  SimpleGraph sH = to_simple_graph(H);
  MinorStats stats;
  std::optional<std::vector<size_t>> opt;
  if (induced) {
    // An induced minor is a minor, and the search for minors is much
    // stronger. So we first search for a minor: if there is none, there is
    // no induced minor, and if the model found is induced, we are done.
    MinorTarget T_plain = build_target(sH, false);
    opt = find_model_rec(sG, T_plain, stats, os);
    if (opt && !is_model(G, H, *opt, true)) {
      MinorTarget T = build_target(sH, true);
      opt = find_model_rec(sG, T, stats, os);
    }
  } else {
    MinorTarget T = build_target(sH, false);
    opt = find_model_rec(sG, T, stats, os);
  }
#ifdef TIMINGS_GRAPH_MINOR
  os << "|MINOR: find_model|=" << time << " induced=" << induced
     << " n_node=" << stats.n_node << " n_csp=" << stats.n_csp << "\n";
#endif
#ifdef DEBUG_GRAPH_MINOR
  if (opt) {
    if (!is_model(G, H, *opt, induced)) {
      std::cerr << "MINOR: The model found is incorrect\n";
      throw TerminalException{1};
    }
  }
#endif
  return opt;
}

} // namespace graph_minor

// Checks that model is a minor model of H in G.
template <typename Tgr>
bool GRAPH_IsMinorModel(Tgr const &G, Tgr const &H,
                        std::vector<size_t> const &model) {
  return graph_minor::is_model(G, H, model, false);
}

// Checks that model is an induced minor model of H in G: a minor model with
// no edge of G between B_h and B_h' when h and h' are not adjacent in H.
template <typename Tgr>
bool GRAPH_IsInducedMinorModel(Tgr const &G, Tgr const &H,
                               std::vector<size_t> const &model) {
  return graph_minor::is_model(G, H, model, true);
}

// Returns a minor model of H in G if one exists.
template <typename Tgr>
std::optional<std::vector<size_t>>
GRAPH_FindMinorModel(Tgr const &G, Tgr const &H, std::ostream &os) {
  return graph_minor::find_model(G, H, false, os);
}

// Returns an induced minor model of H in G if one exists. H is an induced
// minor of G if H is obtained from an induced subgraph of G by contracting
// edges.
template <typename Tgr>
std::optional<std::vector<size_t>>
GRAPH_FindInducedMinorModel(Tgr const &G, Tgr const &H, std::ostream &os) {
  return graph_minor::find_model(G, H, true, os);
}

template <typename Tgr>
bool GRAPH_IsMinor(Tgr const &G, Tgr const &H, std::ostream &os) {
  return GRAPH_FindMinorModel(G, H, os).has_value();
}

template <typename Tgr>
bool GRAPH_IsInducedMinor(Tgr const &G, Tgr const &H, std::ostream &os) {
  return GRAPH_FindInducedMinorModel(G, H, os).has_value();
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_MINOR_H_
// clang-format on
