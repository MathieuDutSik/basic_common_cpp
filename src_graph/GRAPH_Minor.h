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
//   * H non-planar and G planar;
//   * H not outerplanar and G outerplanar (G plus a universal vertex is
//     planar);
//   * the apex number (the minimum size of a set S with G - S planar) of H
//     larger than the one of G, the latter tested for |S| <= 2 only (e.g. a
//     planar graph plus one vertex has no minor K_6 or Petersen graph).
//
// (2b) Shortcuts before the search:
//   * H as a subgraph of G, searched with a small node budget (a subgraph
//     is a minor and a topological minor, e.g. a grid in a larger grid);
//   * decomposition along a separator S of G of size s = 2 or 3 when H is
//     (s+1)-connected: then H is a minor of G only if it is a minor of the
//     torso G[C + S] + clique(S) of a component C of G - S, and this is
//     exact for s = 2 (e.g. clique-sums of planar graphs and V_8 have no
//     K_5 minor, Wagner).
//   The rejections by outerplanarity and apex number and the shortcuts can
//   be disabled with graph_minor::minor_shortcuts = false (for the tests).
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
//   * sizes: B_h has at least deg_H(h) edges leaving it, and a connected
//     set of s vertices has at most (sum of the s largest degrees of G)
//     - 2 (s - 1) such edges, which gives a minimal size of B_h. Since the
//     branch sets are disjoint, this bounds |B_h| from above, and if the
//     fixed part of B_h reaches the bound, B_h is closed (e.g. for K_8 in
//     a 6-regular graph on 16 vertices every branch set is an edge). The
//     minimal size is raised during the search by the fixed part F_h of
//     B_h: connecting F_h needs at least as many other vertices as the
//     least number of non-fixed vertices on paths between its parts, and
//     if F_h has fewer than deg_H(h) possible neighbors, each vertex added
//     to B_h gives at most Delta(G) - 1 new ones. For an edge {h, h'} of
//     H, B_h + B_h' is connected, which gives a lower bound on |B_h| +
//     |B_h'| in the same way, and these bounds add up over a matching of H;
//   * if all vertices are used, an edge budget: the edges inside the branch
//     sets (at least |B_h| - 1 plus the cycle rank of the fixed part) and
//     the edges between fixed branch sets that do not realize a new edge of
//     H must leave at least |E(H)| edges;
//   * the symmetries of H coming from twins (vertices with the same
//     neighborhood) are broken by requiring min(B_a) < min(B_b).
//   Two value orderings are used: starting new branch sets first (good for
//   complete graphs H), or growing the smallest adjacent unsatisfied branch
//   sets first (good e.g. for K_5 - e in grids). The two searches are run
//   alternately up to B and B/4 nodes, B multiplied by 4 at each round,
//   until one is finished. They are suspended and resumed (an explicit
//   stack), so no work is redone. The propagations work on sets of
//   vertices stored as bitsets (one word if G has at most 64 vertices) and
//   do not allocate memory.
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
// Topological minors.
// H is a topological minor of G if G contains a subdivision of H as a
// subgraph: distinct branch vertices b(h) in G for the vertices h of H, and
// for each edge {h, h'} of H a path from b(h) to b(h') in G, the interiors
// of the paths being pairwise disjoint and without branch vertices. A
// topological minor is a minor, and the converse holds if the maximum degree
// of H is at most 3 (the Petersen graph has a minor K_5 but no topological
// minor K_5). The algorithm:
//   * the degree sequence of H has to be dominated by the one of G;
//   * reductions of G: deletion of the vertices of degree 0 and 1 and
//     suppression of the vertices of degree 2 (if min deg(H) >= 3, they can
//     only be inside paths), split into connected components or blocks;
//   * a minor model is searched: if there is none, there is no topological
//     minor. Otherwise it is converted into a topological model, which
//     always succeeds if the maximum degree of H is at most 3 (median of the
//     ports in a spanning tree of the branch sets), and is tried with a max
//     flow in each branch set otherwise;
//   * if the conversion fails, a dedicated search: choice of the branch
//     vertices, then routing of chordless disjoint paths, with pruning by
//     reachability, neighbor counts, Menger (max flow) conditions and
//     counting: the path of {h, h'} needs at least d - 1 interior vertices,
//     d being the distance between b(h) and b(h') through the free
//     vertices, and the interiors are disjoint (e.g. K_{4,4} is not a
//     topological minor of the 5 x 5 toroidal grid, while it is a minor).
//
// The main functions are:
//   GRAPH_FindMinorModel(G, H, os)        : the model if it exists.
//   GRAPH_IsMinor(G, H, os)               : true if H is a minor of G.
//   GRAPH_IsMinorModel(G, H, model)       : checks a model.
//   GRAPH_FindInducedMinorModel(G, H, os) : the induced model if it exists.
//   GRAPH_IsInducedMinor(G, H, os)        : true if H is an induced minor.
//   GRAPH_IsInducedMinorModel(G, H, model): checks an induced model.
//   GRAPH_FindTopologicalMinorModel(G, H, os) : the topological model.
//   GRAPH_IsTopologicalMinor(G, H, os)    : true if H is a topological minor.
//   GRAPH_IsTopologicalMinorModel(G, H, model): checks a topological model.
// A model is a std::vector<size_t> of length |V(G)| giving for each vertex of
// G its vertex of H, or std::numeric_limits<size_t>::max() if unused. A
// topological model is a TopologicalMinorModel (branch vertices and paths).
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
//
// For topological minors, SageMath (Graph.topological_minor) uses a MILP
// with multicommodity flows, one commodity per edge of H:
//   * v_repr[h, g] in {0, 1}: g is the branch vertex of h. Exactly one per
//     h, at most one per g; is_repr[g] in {0, 1} with v_repr[h, g] <=
//     is_repr[g];
//   * flow[(h1, h2), (g1, g2)] in {0, 1} for each edge {h1, h2} of H and each
//     orientation (g1, g2) of an edge of G. Conservation: at every vertex g,
//     the incoming minus outgoing flow of the commodity {h1, h2} is
//     v_repr[h1, g] - v_repr[h2, g], so there is a path (plus possibly some
//     cycles) from the branch vertex of h1 to the one of h2;
//   * is_internal[C, g] in {0, 1}: incoming plus outgoing flow of the
//     commodity C at g is at most 1 + is_internal[C, g];
//   * disjointness: sum_C is_internal[C, g] + is_repr[g] <= 1;
//   * (not needed, but it helps the solvers) each edge of G carries at most
//     one unit of flow, all commodities and orientations together.
// Note: in the SageMath code (version of 2026-12), the labels of the branch
// vertices in the returned subgraph use v_repr[h, v] with a stale variable
// v instead of v_repr[h, g], so these labels are wrong; the subgraph itself
// is correct.

// clang-format off
#include "Temp_common.h"
#include "Timings.h"
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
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
// If false, the shortcuts before the constraint search (the search for H as
// a subgraph of G, the rejections by outerplanarity and by apex number) are
// skipped. This is used by the tests, so that the constraint search is also
// exercised on the instances that the shortcuts settle.
inline bool minor_shortcuts = true;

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

// G is outerplanar if and only if G plus a vertex adjacent to all the
// vertices is planar.
inline bool is_outerplanar(SimpleGraph const &G) {
  SimpleGraph G2{G.n + 1, G.adj};
  G2.adj.push_back({});
  for (size_t v = 0; v < G.n; v++) {
    G2.adj[v].push_back(G.n);
    G2.adj[G.n].push_back(v);
  }
  return is_planar(G2);
}

// Whether G - S is planar for some set S of exactly j vertices (j <= 2).
inline bool is_planar_minus(SimpleGraph const &G, size_t j) {
  size_t n = G.n;
  if (n <= j + 4)
    return true;
  std::vector<size_t> l_vert;
  size_t m = G.nb_edge();
  auto is_adj = [&](size_t x, size_t y) -> bool {
    return std::binary_search(G.adj[x].begin(), G.adj[x].end(), y);
  };
  auto test = [&](size_t a, size_t b) -> bool {
    // Euler: a planar graph on p >= 3 vertices has at most 3p - 6 edges.
    size_t m_rem = m - G.adj[a].size();
    if (b != MINOR_UNUSED)
      m_rem = m_rem - G.adj[b].size() + (is_adj(a, b) ? 1 : 0);
    if (m_rem + 6 > 3 * (n - j))
      return false;
    l_vert.clear();
    for (size_t v = 0; v < n; v++)
      if (v != a && v != b)
        l_vert.push_back(v);
    return is_planar(induced_subgraph(G, l_vert));
  };
  if (j == 0)
    return is_planar(G);
  for (size_t a = 0; a < n; a++) {
    if (j == 1) {
      if (test(a, MINOR_UNUSED))
        return true;
      continue;
    }
    for (size_t b = a + 1; b < n; b++)
      if (test(a, b))
        return true;
  }
  return false;
}

// The apex number of G, capped at 3.
inline size_t apex_number(SimpleGraph const &G) {
  for (size_t j = 0; j <= 2; j++)
    if (is_planar_minus(G, j))
      return j;
  return 3;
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
  bool outerplanar;
  size_t tw_lower;
  // The apex number of H (the minimum size of a set R with H - R planar),
  // computed when needed, with the values 0, 1, 2 or 3 meaning >= 3.
  mutable size_t apex_number = MINOR_UNUSED;
  // The vertex connectivity of H capped at 4, computed when needed.
  mutable size_t connectivity = MINOR_UNUSED;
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
  T.outerplanar = T.planar && is_outerplanar(H);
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
template <size_t W> struct MinorCSP {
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
  // Value ordering: 0 starts new branch sets first, 1 grows the adjacent
  // unsatisfied branch sets first. The search is suspended after
  // node_budget nodes (see run).
  int value_order = 0;
  size_t node_budget = std::numeric_limits<size_t>::max();
  size_t n_local = 0;
  // work arrays
  std::vector<Tmask> mask_work;
  std::vector<size_t> first_work, count_work;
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
    // Minimal sizes of the branch sets: B_h has an edge to each of the
    // deg_H(h) branch sets of the neighbors of h, and a connected set of s
    // vertices has at most (sum of its degrees) - 2 (s - 1) edges leaving
    // it, which is bounded with the s largest degrees of G.
    std::vector<size_t> l_deg;
    for (auto &l : G.adj)
      l_deg.push_back(l.size());
    std::sort(l_deg.rbegin(), l_deg.rend());
    min_size.assign(k, n + 1);
    for (size_t h = 0; h < k; h++) {
      size_t deg_h = T.H.adj[h].size();
      size_t sum = 0;
      for (size_t s = 1; s <= n; s++) {
        sum += l_deg[s - 1];
        if (sum >= deg_h + 2 * (s - 1)) {
          min_size[h] = s;
          break;
        }
      }
    }
    count_size.resize(k);
    if constexpr (W > 0) {
      if (64 * W < n) {
        std::cerr << "MINOR: MinorCSP<" << W << "> for n=" << n << "\n";
        throw TerminalException{1};
      }
    }
    nw_dyn = (W > 0) ? W : (n + 63) / 64;
    size_t nw = nw_dyn;
    adj_bits.assign(n * nw, 0);
    for (size_t v = 0; v < n; v++)
      for (auto &u : G.adj[v])
        set_bit(adjb(v), u);
    col_bits.assign(k * nw, 0);
    fix_bits.assign(k * nw, 0);
    set_a.assign(nw, 0);
    set_b.assign(nw, 0);
    set_c.assign(nw, 0);
    set_d.assign(nw, 0);
    lb_conn.assign(k, 0);
    max_deg = 0;
    for (auto &l : G.adj)
      max_deg = std::max(max_deg, l.size());
  }
  size_t max_deg;
  std::vector<size_t> min_size;
  std::vector<size_t> count_size;

  static Tmask bit(size_t h) { return Tmask(1) << h; }

  // Sets of vertices of G as bitsets of nwc() words: adjb(v) is N(v) and, for
  // the current domains and h < k, col(h) = {v : h in D(v)} and fix(h) =
  // {v : D(v) = {h}}. The rules that use col and fix keep them up to date.
  size_t nw_dyn = 0;
  // The number of words, a constant if W > 0.
  size_t nwc() const {
    if constexpr (W > 0)
      return W;
    else
      return nw_dyn;
  }
  void zero(uint64_t *x) const {
    for (size_t j = 0; j < nwc(); j++)
      x[j] = 0;
  }
  std::vector<uint64_t> adj_bits, col_bits, fix_bits;
  std::vector<uint64_t> set_a, set_b, set_c, set_d;
  // Pair bounds: for an edge {h1, h2} of H with F_h1 and F_h2 non-empty,
  // B_h1 + B_h2 is connected and contains F_h1 + F_h2 within col(h1) +
  // col(h2), so |B_h1| + |B_h2| >= |F_h1| + |F_h2| + (non-fixed vertices
  // needed to connect them). The excesses over lb_h1 + lb_h2 of a matching
  // of H add up. Returns false if F_h1 + F_h2 cannot be connected.
  std::vector<std::pair<size_t, size_t>> l_excess;
  bool pair_excess(size_t &tot) {
    tot = 0;
    l_excess.clear();
    for (auto &e : T.l_edge) {
      size_t h1 = e.first, h2 = e.second;
      uint64_t *f1 = fix(h1), *f2 = fix(h2), *c1 = col(h1), *c2 = col(h2);
      size_t first = MINOR_UNUSED;
      bool has2 = false;
      for (size_t j = 0; j < nwc(); j++) {
        if (first == MINOR_UNUSED && f1[j])
          first = j * 64 + std::countr_zero(f1[j]);
        if (f2[j])
          has2 = true;
      }
      if (first == MINOR_UNUSED || !has2)
        continue;
      // 0-1 search from first in col(h1) + col(h2), cost 1 for non-fixed.
      zero(set_a.data());
      zero(set_b.data());
      zero(set_d.data());
      set_bit(set_a.data(), first);
      set_bit(set_b.data(), first);
      size_t layer = 0;
      size_t extra = MINOR_UNUSED;
      while (true) {
        while (true) {
          zero(set_c.data());
          for (size_t i = 0; i < nwc(); i++) {
            uint64_t w = set_b[i];
            while (w) {
              uint64_t const *av = adjb(i * 64 + std::countr_zero(w));
              w &= w - 1;
              for (size_t j = 0; j < nwc(); j++)
                set_c[j] |= av[j];
            }
          }
          bool any = false;
          for (size_t j = 0; j < nwc(); j++) {
            uint64_t ff = f1[j] | f2[j];
            uint64_t nb = set_c[j] & (c1[j] | c2[j]) & ~set_a[j];
            set_d[j] |= nb & ~ff;
            set_c[j] = nb & ff;
            set_a[j] |= set_c[j];
            any |= set_c[j] != 0;
          }
          if (!any)
            break;
          std::swap(set_b, set_c);
        }
        bool all_fixed = true;
        for (size_t j = 0; j < nwc(); j++)
          if ((f1[j] | f2[j]) & ~set_a[j])
            all_fixed = false;
        if (all_fixed) {
          extra = layer;
          break;
        }
        bool any = false;
        for (size_t j = 0; j < nwc(); j++) {
          set_b[j] = set_d[j] & ~set_a[j];
          set_a[j] |= set_b[j];
          set_d[j] = 0;
          any |= set_b[j] != 0;
        }
        if (!any)
          break;
        layer++;
      }
      if (extra == MINOR_UNUSED)
        return false;
      size_t pair_lb = count_size[h1] + count_size[h2] + extra;
      size_t lb1 = std::max({min_size[h1], count_size[h1], lb_conn[h1]});
      size_t lb2 = std::max({min_size[h2], count_size[h2], lb_conn[h2]});
      if (pair_lb > lb1 + lb2)
        l_excess.push_back({pair_lb - lb1 - lb2, h1 * 64 + h2});
    }
    // A matching, chosen greedily by decreasing excess.
    std::sort(l_excess.rbegin(), l_excess.rend());
    Tmask used = 0;
    for (auto &p : l_excess) {
      size_t h1 = p.second / 64, h2 = p.second % 64;
      if ((used & bit(h1)) || (used & bit(h2)))
        continue;
      used |= bit(h1) | bit(h2);
      tot += p.first;
    }
    return true;
  }
  // Lower bounds on |B_h| from the connectivity and growth rules.
  std::vector<size_t> lb_conn;
  // The classes h whose fixed part is connected (valid after the
  // connectivity rule, updated by remove_label_cf; assign_cf keeps it
  // connected). The separators are not needed for these classes.
  Tmask fixed_connected = 0;
  uint64_t *adjb(size_t v) { return adj_bits.data() + v * nwc(); }
  uint64_t *col(size_t h) { return col_bits.data() + h * nwc(); }
  uint64_t *fix(size_t h) { return fix_bits.data() + h * nwc(); }
  static void set_bit(uint64_t *s, size_t v) {
    s[v >> 6] |= uint64_t(1) << (v & 63);
  }
  static void clear_bit(uint64_t *s, size_t v) {
    s[v >> 6] &= ~(uint64_t(1) << (v & 63));
  }
  void compute_cols(std::vector<Tmask> const &D) {
    std::fill(col_bits.begin(), col_bits.end(), 0);
    std::fill(fix_bits.begin(), fix_bits.end(), 0);
    for (size_t v = 0; v < n; v++) {
      Tmask dv = D[v];
      Tmask m = dv & ~MASK_UNUSED;
      if (m == dv && is_single(m))
        set_bit(fix(std::countr_zero(m)), v);
      while (m) {
        set_bit(col(std::countr_zero(m)), v);
        m &= m - 1;
      }
    }
  }
  // Removes the label h < k from D(v), keeping col and fix up to date.
  bool remove_label_cf(std::vector<Tmask> &D, size_t v, size_t h,
                       bool &changed) {
    Tmask b = bit(h);
    if ((D[v] & b) == 0)
      return true;
    D[v] &= ~b;
    changed = true;
    clear_bit(col(h), v);
    Tmask dv = D[v];
    if (dv == 0)
      return false;
    if ((dv & MASK_UNUSED) == 0 && is_single(dv)) {
      set_bit(fix(std::countr_zero(dv)), v);
      fixed_connected &= ~dv;
    }
    return true;
  }
  // Sets D(v) = {h}, with h in D(v), keeping col and fix up to date.
  void assign_cf(std::vector<Tmask> &D, size_t v, size_t h, bool &changed) {
    Tmask m = D[v] & ~MASK_UNUSED & ~bit(h);
    while (m) {
      clear_bit(col(std::countr_zero(m)), v);
      m &= m - 1;
    }
    D[v] = bit(h);
    set_bit(fix(h), v);
    changed = true;
  }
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
                         size_t const *l_root, size_t n_root, uint32_t mv) {
    for (size_t v = 0; v < n; v++) {
      disc[v] = 0;
      cut[v] = 0;
      sub[v] = 0;
    }
    size_t time = 1;
    size_t n_reached = 0;
    std::vector<size_t> &stack = bfs;
    for (size_t i_root = 0; i_root < n_root; i_root++) {
      size_t r = l_root[i_root];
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
  std::vector<std::vector<size_t>> l_fixed;
  std::vector<uint8_t> realized_pair;
  bool propagate_separators(std::vector<Tmask> &D, bool &changed) {
    l_fixed.resize(k);
    for (auto &l : l_fixed)
      l.clear();
    for (size_t v = 0; v < n; v++) {
      Tmask dv = D[v];
      if ((dv & MASK_UNUSED) == 0 && is_single(dv))
        l_fixed[std::countr_zero(dv)].push_back(v);
    }
    for (size_t h = 0; h < k; h++) {
      if (l_fixed[h].size() < 2 || (fixed_connected & bit(h)))
        continue;
      Tmask b = bit(h);
      uint32_t mv = new_mark();
      is_root[l_fixed[h][0]] = mv;
      for (size_t i = 1; i < l_fixed[h].size(); i++)
        is_target[l_fixed[h][i]] = mv;
      size_t n_reached = separator_count(D, b, &l_fixed[h][0], 1, mv);
      if (n_reached + 1 < l_fixed[h].size())
        return false;
      for (size_t v = 0; v < n; v++)
        if (cut[v] > 0 && D[v] != b) {
          D[v] = b;
          changed = true;
          fixed_connected &= ~D[v];
          l_fixed[h].push_back(v);
        }
    }
    std::vector<uint8_t> &realized = realized_pair;
    realized.assign(k * k, 0);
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
      size_t n_reached =
          separator_count(D, b12, l_fixed[h1].data(), l_fixed[h1].size(), mv);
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
      // Connectivity of the branch sets: the vertices of col(h) that are
      // not connected to the fixed ones within col(h) lose the label h.
      compute_cols(D);
      std::fill(lb_conn.begin(), lb_conn.end(), 0);
      fixed_connected = 0;
      for (size_t h = 0; h < k; h++) {
        uint64_t *ch = col(h), *fh = fix(h);
        size_t first = MINOR_UNUSED;
        bool has_any = false;
        for (size_t i = 0; i < nwc(); i++) {
          if (ch[i])
            has_any = true;
          if (first == MINOR_UNUSED && fh[i])
            first = i * 64 + std::countr_zero(fh[i]);
        }
        if (!has_any)
          return false;
        if (first == MINOR_UNUSED)
          continue;
        // Search from first within col(h), by layers: the layer of a vertex
        // is the least number of non-fixed vertices on a path from first.
        // The reached set is in set_a, the vertices to expand in set_b and
        // the non-fixed vertices of the next layer in set_d.
        zero(set_a.data());
        zero(set_b.data());
        zero(set_d.data());
        set_bit(set_a.data(), first);
        set_bit(set_b.data(), first);
        size_t layer = 0;
        size_t extra = MINOR_UNUSED;
        while (true) {
          while (true) {
            zero(set_c.data());
            for (size_t i = 0; i < nwc(); i++) {
              uint64_t w = set_b[i];
              while (w) {
                uint64_t const *av = adjb(i * 64 + std::countr_zero(w));
                w &= w - 1;
                for (size_t j = 0; j < nwc(); j++)
                  set_c[j] |= av[j];
              }
            }
            bool any = false;
            for (size_t j = 0; j < nwc(); j++) {
              uint64_t nb = set_c[j] & ch[j] & ~set_a[j];
              set_d[j] |= nb & ~fh[j];
              set_c[j] = nb & fh[j];
              set_a[j] |= set_c[j];
              any |= set_c[j] != 0;
            }
            if (!any)
              break;
            std::swap(set_b, set_c);
          }
          if (extra == MINOR_UNUSED) {
            bool all_fixed = true;
            for (size_t j = 0; j < nwc(); j++)
              if (fh[j] & ~set_a[j])
                all_fixed = false;
            if (all_fixed)
              extra = layer;
          }
          bool any = false;
          for (size_t j = 0; j < nwc(); j++) {
            set_b[j] = set_d[j] & ~set_a[j];
            set_a[j] |= set_b[j];
            set_d[j] = 0;
            any |= set_b[j] != 0;
          }
          if (!any)
            break;
          layer++;
        }
        if (extra == 0)
          fixed_connected |= bit(h);
        if (extra != MINOR_UNUSED) {
          size_t cnt = 0;
          for (size_t j = 0; j < nwc(); j++)
            cnt += std::popcount(fh[j]);
          lb_conn[h] = cnt + extra;
        }
        for (size_t i = 0; i < nwc(); i++)
          if (fh[i] & ~set_a[i])
            return false;
        for (size_t i = 0; i < nwc(); i++) {
          uint64_t w = ch[i] & ~set_a[i];
          while (w) {
            size_t v = i * 64 + std::countr_zero(w);
            w &= w - 1;
            if (!remove_label_cf(D, v, h, changed))
              return false;
          }
        }
      }
      // Growth by degree: the vertices of H adjacent to h need distinct
      // vertices of G adjacent to B_h. If the fixed part F_h does not have
      // enough possible such neighbors, then B_h is larger than F_h and
      // contains a neighbor of F_h whose domain contains h. If there is
      // only one such vertex, it is in B_h.
      for (size_t h = 0; h < k; h++) {
        uint64_t *ch = col(h), *fh = fix(h);
        size_t deg_h = T.H.adj[h].size();
        // N(F_h) \ F_h in set_a
        zero(set_a.data());
        bool has_fixed = false;
        for (size_t i = 0; i < nwc(); i++) {
          uint64_t w = fh[i];
          if (w)
            has_fixed = true;
          while (w) {
            uint64_t const *av = adjb(i * 64 + std::countr_zero(w));
            w &= w - 1;
            for (size_t j = 0; j < nwc(); j++)
              set_a[j] |= av[j];
          }
        }
        if (!has_fixed)
          continue;
        // The possible witnesses: union of the col(h') for h' adjacent to h.
        zero(set_b.data());
        Tmask m = T.adj_mask[h];
        while (m) {
          uint64_t const *c2 = col(std::countr_zero(m));
          m &= m - 1;
          for (size_t j = 0; j < nwc(); j++)
            set_b[j] |= c2[j];
        }
        size_t n_witness = 0;
        for (size_t j = 0; j < nwc(); j++) {
          set_a[j] &= ~fh[j];
          n_witness += std::popcount(set_a[j] & set_b[j]);
        }
        if (n_witness >= deg_h)
          continue;
        {
          // Each vertex added to B_h gives at most max_deg - 1 new
          // neighbors.
          size_t cnt = 0;
          for (size_t j = 0; j < nwc(); j++)
            cnt += std::popcount(fh[j]);
          size_t need = deg_h - n_witness;
          size_t extra =
              max_deg > 1 ? (need + max_deg - 2) / (max_deg - 1) : need;
          lb_conn[h] = std::max(lb_conn[h], cnt + extra);
        }
        size_t n_front = 0;
        size_t front = MINOR_UNUSED;
        for (size_t j = 0; j < nwc(); j++) {
          uint64_t w = set_a[j] & ch[j];
          if (w) {
            n_front += std::popcount(w);
            front = j * 64 + std::countr_zero(w);
          }
        }
        if (n_front == 0)
          return false;
        if (n_front == 1)
          assign_cf(D, front, h, changed);
      }
      // Sizes. Let F_h be the fixed part of B_h and lb_h = max(min_size[h],
      // |F_h|, lb_conn[h]) <= |B_h|, lb_conn[h] being the bounds from the
      // connectivity and growth rules. The branch sets are disjoint in the
      // n_avail vertices that can be used, so |B_h| <= ub_h = n_avail - sum
      // of the lb_h' for h' != h. If |F_h| = ub_h, then B_h = F_h: the label
      // h is removed from the other vertices.
      {
        size_t n_avail = n;
        if (allow_unused)
          for (size_t v = 0; v < n; v++)
            if (D[v] == MASK_UNUSED)
              n_avail--;
        size_t sum_lb = 0;
        for (size_t h = 0; h < k; h++) {
          size_t cnt = 0;
          uint64_t *fh = fix(h);
          for (size_t j = 0; j < nwc(); j++)
            cnt += std::popcount(fh[j]);
          count_size[h] = cnt;
          sum_lb += std::max({min_size[h], cnt, lb_conn[h]});
        }
        if (sum_lb > n_avail)
          return false;
        size_t excess;
        if (!pair_excess(excess) || sum_lb + excess > n_avail)
          return false;
        for (size_t h = 0; h < k; h++) {
          size_t lb_h = std::max({min_size[h], count_size[h], lb_conn[h]});
          size_t ub_h = n_avail - (sum_lb - lb_h);
          if (count_size[h] < ub_h)
            continue;
          uint64_t *ch = col(h), *fh = fix(h);
          for (size_t j = 0; j < nwc(); j++) {
            uint64_t w = ch[j] & ~fh[j];
            while (w) {
              size_t v = j * 64 + std::countr_zero(w);
              w &= w - 1;
              if (!remove_label_cf(D, v, h, changed))
                return false;
            }
          }
        }
      }
      // Symmetry breaking for twins: min(B_a) < min(B_b)
      for (auto &pair : T.twin_order) {
        size_t a = pair.first, b = pair.second;
        uint64_t *ca = col(a), *cb = col(b), *fb = fix(b);
        size_t lb_a = MINOR_UNUSED;
        for (size_t j = 0; j < nwc(); j++)
          if (ca[j]) {
            lb_a = j * 64 + std::countr_zero(ca[j]);
            break;
          }
        if (lb_a == MINOR_UNUSED)
          return false;
        for (size_t j = 0; j <= (lb_a >> 6); j++) {
          uint64_t w = cb[j];
          if (j == (lb_a >> 6) && (lb_a & 63) != 63)
            w &= (uint64_t(1) << ((lb_a & 63) + 1)) - 1;
          while (w) {
            size_t v = j * 64 + std::countr_zero(w);
            w &= w - 1;
            if (!remove_label_cf(D, v, b, changed))
              return false;
          }
        }
        for (size_t j = 0; j < nwc(); j++)
          if (fb[j]) {
            if (lb_a >= j * 64 + std::countr_zero(fb[j]))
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
      std::vector<Tmask> &cover = mask_work;
      cover.assign(k, 0);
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
  std::vector<size_t> lab_budget;
  bool edge_budget(std::vector<Tmask> const &D) {
    std::vector<size_t> &lab = lab_budget;
    lab.assign(n, MINOR_UNUSED);
    for (size_t v = 0; v < n; v++) {
      uf[v] = v;
      if (is_single(D[v]) && (D[v] & MASK_UNUSED) == 0)
        lab[v] = static_cast<size_t>(std::countr_zero(D[v]));
    }
    std::vector<uint8_t> &seen_pair = realized_pair;
    seen_pair.assign(k * k, 0);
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
    std::vector<Tmask> &realized = mask_work;
    realized.assign(k, 0);
    std::vector<size_t> &first = first_work;
    first.assign(k, MINOR_UNUSED);
    std::vector<size_t> &count = count_work;
    count.assign(k, 0);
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

  // A child of a node of the search: D2 = D with D2[v] = b. If
  // clear_before, the label b is also removed from the vertices before v
  // (choice of the minimal vertex of B_h); if this empties a domain, this
  // child and the following ones fail.
  struct Child {
    size_t v;
    Tmask b;
    bool clear_before;
  };
  // A node of the search, after the propagation, with its children.
  struct Frame {
    std::vector<Tmask> D;
    std::vector<Child> children;
    size_t idx;
  };
  // The frames stack[0..depth-1]; the frames above are kept for reuse.
  std::vector<Frame> stack;
  size_t depth = 0;
  bool started = false;
  bool finished = false;
  std::optional<std::vector<size_t>> result;
  std::vector<size_t> lab_work;
  std::vector<size_t> csize;

  // Processes one node: propagation, then either a contradiction (0), a
  // model (1, in result), or the list of children (2).
  int expand(std::vector<Tmask> &D, std::vector<Child> &children) {
    stats.n_node++;
    n_local++;
    if (!propagate(D))
      return 0;
    std::vector<size_t> &lab = lab_work;
    Tmask sat = satisfied_classes(D, lab);
    Tmask all_cls = (k == 64) ? ~Tmask(0) : (bit(k) - 1);
    if (sat == all_cls) {
      result = lab;
      return 1;
    }
    children.clear();
    // Choice 1: an undecided vertex adjacent to an unsatisfied branch set.
    size_t best_v = MINOR_UNUSED;
    int best_size = 0;
    int best_adj = 0;
    Tmask best_adj_cls = 0;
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
        best_adj_cls = adj_cls;
      }
    }
    if (best_v != MINOR_UNUSED) {
      size_t v = best_v;
      Tmask adj_unsat = best_adj_cls;
      Tmask dv = D[v];
      auto push_bits = [&](Tmask m) -> void {
        while (m) {
          Tmask b = m & (~m + 1);
          m &= m - 1;
          children.push_back({v, b, false});
        }
      };
      // Value ordering, good for finding models: first the classes not yet
      // started, then the classes adjacent to v that are unsatisfied, then
      // the other ones, smaller classes first. "Unused" comes last.
      Tmask fixed_any = 0;
      std::fill(csize.begin(), csize.end(), 0);
      for (size_t w = 0; w < n; w++)
        if (lab[w] != MINOR_UNUSED) {
          fixed_any |= bit(lab[w]);
          csize[lab[w]]++;
        }
      Tmask unrooted_v = dv & ~fixed_any & ~MASK_UNUSED;
      if (value_order == 0)
        push_bits(unrooted_v);
      std::array<Tmask, 64> l_rest;
      size_t n_rest = 0;
      Tmask m_rest = dv & ~unrooted_v & ~MASK_UNUSED;
      while (m_rest) {
        Tmask b = m_rest & (~m_rest + 1);
        m_rest &= m_rest - 1;
        l_rest[n_rest++] = b;
      }
      std::stable_sort(l_rest.begin(), l_rest.begin() + n_rest,
                       [&](Tmask x, Tmask y) -> bool {
                         bool ax = (adj_unsat & x) != 0;
                         bool ay = (adj_unsat & y) != 0;
                         if (ax != ay)
                           return ax;
                         return csize[std::countr_zero(x)] <
                                csize[std::countr_zero(y)];
                       });
      if (value_order == 0) {
        for (size_t i = 0; i < n_rest; i++)
          children.push_back({v, l_rest[i], false});
      } else {
        for (size_t i = 0; i < n_rest; i++)
          if (adj_unsat & l_rest[i])
            children.push_back({v, l_rest[i], false});
        push_bits(unrooted_v);
        for (size_t i = 0; i < n_rest; i++)
          if ((adj_unsat & l_rest[i]) == 0)
            children.push_back({v, l_rest[i], false});
      }
      if (dv & MASK_UNUSED)
        children.push_back({v, MASK_UNUSED, false});
      return 2;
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
      for (size_t r = 0; r < n; r++)
        if (D[r] & b)
          children.push_back({r, b, true});
      return 2;
    }
    // Choice 3: the first undecided vertex.
    for (size_t v = 0; v < n; v++) {
      if (is_single(D[v]))
        continue;
      Tmask m = D[v];
      while (m) {
        Tmask b = m & (~m + 1);
        m &= m - 1;
        children.push_back({v, b, false});
      }
      return 2;
    }
    return 0;
  }

  // Runs the search until it is finished (then finished = true and result
  // is the model, if any) or until n_local >= node_budget. The search can
  // be resumed by calling run again with a larger budget: since it is
  // deterministic, this is equivalent to a restart with the larger budget,
  // without redoing the nodes already explored.
  void run() {
    if (finished)
      return;
    if (!started) {
      started = true;
      stats.n_csp++;
      lab_work.resize(n);
      csize.resize(k);
      Tmask all_cls = (k == 64) ? ~Tmask(0) : (bit(k) - 1);
      Tmask init = allow_unused ? (all_cls | MASK_UNUSED) : all_cls;
      Frame root{std::vector<Tmask>(n, init), {}, 0};
      int ret = expand(root.D, root.children);
      if (ret != 2) {
        finished = true;
        return;
      }
      stack.push_back(std::move(root));
      depth = 1;
    }
    std::vector<Tmask> D2;
    std::vector<Child> children;
    while (depth > 0) {
      if (n_local >= node_budget)
        return;
      Frame &f = stack[depth - 1];
      if (f.idx == f.children.size()) {
        depth--;
        continue;
      }
      Child c = f.children[f.idx++];
      D2 = f.D;
      D2[c.v] = c.b;
      if (c.clear_before) {
        bool ok = true;
        for (size_t v = 0; v < c.v; v++) {
          D2[v] &= ~c.b;
          if (D2[v] == 0)
            ok = false;
        }
        if (!ok) {
          // a vertex before c.v has to be in B_h, so the later children
          // fail too.
          f.idx = f.children.size();
          continue;
        }
      }
      int ret = expand(D2, children);
      if (ret == 1) {
        finished = true;
        stack.clear();
        depth = 0;
        return;
      }
      if (ret == 2) {
        if (depth == stack.size())
          stack.push_back(Frame{D2, {}, 0});
        else
          stack[depth].D = D2;
        std::swap(stack[depth].children, children);
        stack[depth].idx = 0;
        depth++;
      }
    }
    finished = true;
  }
};

// Portfolio: no value ordering is good for all the cases (starting new
// branch sets first is good for complete graphs H, growing the existing
// ones first is good for K_5 - e in grids). So both orderings are run
// alternately, up to B and B/4 nodes, B being multiplied by 4 at each
// round. Each search is complete, so the first one that finishes gives
// the answer. The searches are suspended and resumed, not restarted, so
// no node is explored twice by the same ordering. W is the number of words
// of the bitsets of vertices (0 if not fixed at compile time).
template <size_t W>
std::optional<std::vector<size_t>>
run_portfolio(SimpleGraph const &G_ord, MinorTarget const &T, MinorStats &stats,
              bool allow_unused) {
  std::optional<std::vector<size_t>> opt;
  MinorCSP<W> csp0(G_ord, T, stats, allow_unused);
  MinorCSP<W> csp1(G_ord, T, stats, allow_unused);
  csp0.value_order = 0;
  csp1.value_order = 1;
  size_t budget = 10000;
  while (true) {
    csp0.node_budget = budget;
    csp0.run();
    if (csp0.finished) {
      opt = csp0.result;
      break;
    }
    // The second ordering gets a smaller budget, so that the overhead on
    // the cases without minor (where it explores the same tree) is limited.
    csp1.node_budget = budget / 4;
    csp1.run();
    if (csp1.finished) {
      opt = csp1.result;
      break;
    }
    budget *= 4;
  }
  return opt;
}

// Search for H as a subgraph of G: an injective map phi from V(H) to V(G)
// such that phi(h) phi(h') is an edge of G for every edge h h' of H. This
// gives a minor model (and a topological one) with branch sets of size 1.
// It is a cheap first try, since H is often a subgraph of G when it is a
// minor (e.g. a grid in a larger grid, for which the search by branch sets
// is slow). The search is stopped after node_budget nodes, and the result
// is then nothing, as when there is no such map.
// The vertices of H are mapped in a breadth first order, so that the
// candidates for phi(h) are the neighbors of phi(p) for p an already mapped
// neighbor of h.
inline std::optional<std::vector<size_t>>
find_subgraph(SimpleGraph const &G, MinorTarget const &T, size_t node_budget) {
  size_t n = G.n, k = T.k;
  SimpleGraph const &H = T.H;
  std::vector<size_t> order;
  std::vector<size_t> anchor(k, MINOR_UNUSED);
  std::vector<uint8_t> seen(k, 0);
  while (order.size() < k) {
    size_t start = MINOR_UNUSED;
    for (size_t h = 0; h < k; h++)
      if (!seen[h] &&
          (start == MINOR_UNUSED || H.adj[h].size() > H.adj[start].size()))
        start = h;
    seen[start] = 1;
    size_t pos = order.size();
    order.push_back(start);
    // Among the neighbors of the mapped vertices, the next one is the one
    // with the most mapped neighbors, then the largest degree.
    while (true) {
      size_t best = MINOR_UNUSED, best_nb = 0;
      for (size_t i = pos; i < order.size(); i++)
        for (auto &h : H.adj[order[i]]) {
          if (seen[h])
            continue;
          size_t nb = 0;
          for (auto &u : H.adj[h])
            if (seen[u])
              nb++;
          if (best == MINOR_UNUSED || nb > best_nb ||
              (nb == best_nb && H.adj[h].size() > H.adj[best].size())) {
            best = h;
            best_nb = nb;
          }
        }
      if (best == MINOR_UNUSED)
        break;
      for (auto &u : H.adj[best])
        if (seen[u]) {
          anchor[best] = u;
          break;
        }
      seen[best] = 1;
      order.push_back(best);
    }
  }
  std::vector<size_t> phi(k, MINOR_UNUSED);
  std::vector<uint8_t> used(n, 0);
  size_t n_node = 0;
  auto is_adj = [&](size_t x, size_t y) -> bool {
    return std::binary_search(G.adj[x].begin(), G.adj[x].end(), y);
  };
  auto compatible = [&](size_t h, size_t v) -> bool {
    if (used[v] || G.adj[v].size() < H.adj[h].size())
      return false;
    for (auto &u : H.adj[h])
      if (phi[u] != MINOR_UNUSED && !is_adj(phi[u], v))
        return false;
    return true;
  };
  // Returns 1 if found, 0 if not, 2 if the budget is exhausted.
  std::function<int(size_t)> rec = [&](size_t pos) -> int {
    if (pos == k)
      return 1;
    if (++n_node > node_budget)
      return 2;
    size_t h = order[pos];
    auto try_vertex = [&](size_t v) -> int {
      if (!compatible(h, v))
        return 0;
      phi[h] = v;
      used[v] = 1;
      int ret = rec(pos + 1);
      if (ret != 0)
        return ret;
      phi[h] = MINOR_UNUSED;
      used[v] = 0;
      return 0;
    };
    if (anchor[h] == MINOR_UNUSED) {
      for (size_t v = 0; v < n; v++) {
        int ret = try_vertex(v);
        if (ret != 0)
          return ret;
      }
    } else {
      for (auto &v : G.adj[phi[anchor[h]]]) {
        int ret = try_vertex(v);
        if (ret != 0)
          return ret;
      }
    }
    return 0;
  };
  if (rec(0) != 1)
    return {};
  std::vector<size_t> lab(n, MINOR_UNUSED);
  for (size_t h = 0; h < k; h++)
    lab[phi[h]] = h;
  return lab;
}

// Whether lab is a minor model of H in G (on the simple graphs).
inline bool is_model_simple(SimpleGraph const &G, MinorTarget const &T,
                            std::vector<size_t> const &lab) {
  size_t n = G.n, k = T.k;
  std::vector<size_t> first(k, MINOR_UNUSED), count(k, 0);
  std::vector<Tmask> realized(k, 0);
  for (size_t v = 0; v < n; v++) {
    size_t h = lab[v];
    if (h == MINOR_UNUSED)
      continue;
    if (first[h] == MINOR_UNUSED)
      first[h] = v;
    count[h]++;
    for (auto &u : G.adj[v])
      if (lab[u] != MINOR_UNUSED && lab[u] != h)
        realized[h] |= Tmask(1) << lab[u];
  }
  std::vector<uint8_t> seen(n, 0);
  for (size_t h = 0; h < k; h++) {
    if (first[h] == MINOR_UNUSED || (T.adj_mask[h] & ~realized[h]) != 0)
      return false;
    std::vector<size_t> queue{first[h]};
    seen[first[h]] = 1;
    for (size_t pos = 0; pos < queue.size(); pos++)
      for (auto &u : G.adj[queue[pos]])
        if (!seen[u] && lab[u] == h) {
          seen[u] = 1;
          queue.push_back(u);
        }
    if (queue.size() != count[h])
      return false;
  }
  return true;
}

// The connected components of G - S, as lists of vertices.
inline std::vector<std::vector<size_t>>
components_without(SimpleGraph const &G, std::vector<size_t> const &S) {
  std::vector<uint8_t> seen(G.n, 0);
  for (auto &x : S)
    seen[x] = 1;
  std::vector<std::vector<size_t>> l_comp;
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
    l_comp.push_back(comp);
  }
  return l_comp;
}

// Calls f on every subset of {0, ..., n-1} of size s (s <= 3), as a sorted
// vector, until f returns true.
template <typename F> void for_each_subset(size_t n, size_t s, F f) {
  std::vector<size_t> S(s);
  if (s == 0) {
    f(S);
    return;
  }
  for (size_t a = 0; a < n; a++) {
    S[0] = a;
    if (s == 1) {
      if (f(S))
        return;
      continue;
    }
    for (size_t b = a + 1; b < n; b++) {
      S[1] = b;
      if (s == 2) {
        if (f(S))
          return;
        continue;
      }
      for (size_t c = b + 1; c < n; c++) {
        S[2] = c;
        if (f(S))
          return;
      }
    }
  }
}

// The vertex connectivity of H, capped at cap <= 4: the largest c <= cap
// such that H has at least c + 1 vertices and H - R is connected for every
// set R of fewer than c vertices.
inline size_t vertex_connectivity_capped(SimpleGraph const &H, size_t cap) {
  for (size_t c = 1; c <= cap; c++) {
    if (H.n < c + 1)
      return c - 1;
    bool ok = true;
    for_each_subset(H.n, c - 1, [&](std::vector<size_t> const &R) -> bool {
      if (components_without(H, R).size() > 1)
        ok = false;
      return !ok;
    });
    if (!ok)
      return c - 1;
  }
  return cap;
}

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
               std::ostream &os);

// Decomposition along a small separator. Let S be a set of s vertices of G
// such that G - S is disconnected, and let H be (s+1)-connected. In a model
// of H, at most s branch sets meet S, and removing their vertices from H
// leaves a connected graph. So the other branch sets are all in one
// component C of G - S, and H is a minor of the torso of C: the graph
// G[C + S] plus all the edges between the vertices of S. Indeed every part
// of a branch set inside C + S contains a vertex of S, and the edges of H
// between branch sets meeting S are realized by the clique on S.
// So if H is a minor of no torso, it is not a minor of G. Conversely, if
// s <= 2, S is a minimal separator (G has no smaller one, see below), and
// contracting another component C' of G - S, all of whose vertices are
// adjacent to S, into a vertex of S realizes the clique on S. So the
// decomposition is exact. For s = 3 the model in the torso is checked in G,
// also after adding C' to the branch set of a vertex of S. If this fails,
// nothing is concluded.
// The separators of size s are searched for s = 2, 3 and s + 1 at most the
// connectivity of H. Since G is 2-connected here (H is then 2-connected and
// G is a block), and the search is done in increasing s, the separator
// found is minimal, and each component of G - S is adjacent to all of S.
// Among the separators of the smallest size, the most balanced is chosen.
// The search costs O(n^s) traversals of G, so it is limited to moderate n.
// Returns nothing if no decision is reached, and else the answer.
inline std::optional<std::optional<std::vector<size_t>>>
split_separator(SimpleGraph const &G, MinorTarget const &T, MinorStats &stats,
                std::ostream &os) {
  size_t n = G.n, k = T.k;
  if (T.connectivity == MINOR_UNUSED)
    T.connectivity = vertex_connectivity_capped(T.H, 4);
  for (size_t s = 2; s <= 3 && s + 1 <= T.connectivity; s++) {
    if ((s == 2 && n > 300) || (s == 3 && n > 80))
      break;
    std::vector<size_t> best_S;
    size_t best_score = 0;
    for_each_subset(n, s, [&](std::vector<size_t> const &S) -> bool {
      std::vector<std::vector<size_t>> l_comp = components_without(G, S);
      if (l_comp.size() < 2)
        return false;
      size_t largest = 0;
      for (auto &comp : l_comp)
        largest = std::max(largest, comp.size());
      size_t score = n - s - largest;
      if (score > best_score) {
        best_score = score;
        best_S = S;
      }
      return 3 * score >= n - s; // balanced enough
    });
    if (best_S.empty())
      continue;
    std::vector<size_t> const &S = best_S;
    std::vector<std::vector<size_t>> l_comp = components_without(G, S);
    std::sort(l_comp.begin(), l_comp.end(),
              [](std::vector<size_t> const &x, std::vector<size_t> const &y) {
                return x.size() > y.size();
              });
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: separator of size " << s << " in n=" << n << " into "
       << l_comp.size() << " components\n";
#endif
    bool undecided = false;
    for (size_t ic = 0; ic < l_comp.size(); ic++) {
      std::vector<size_t> const &C = l_comp[ic];
      if (C.size() + s < k)
        continue;
      std::vector<size_t> l_vert = C;
      l_vert.insert(l_vert.end(), S.begin(), S.end());
      SimpleGraph G_t = induced_subgraph(G, l_vert);
      size_t n_t = l_vert.size();
      for (size_t i = n_t - s; i < n_t; i++)
        for (size_t j = n_t - s; j < n_t; j++)
          if (i != j && !std::binary_search(G_t.adj[i].begin(),
                                            G_t.adj[i].end(), j)) {
            G_t.adj[i].push_back(j);
            std::sort(G_t.adj[i].begin(), G_t.adj[i].end());
          }
      std::optional<std::vector<size_t>> opt =
          find_model_rec(G_t, T, stats, os);
      if (!opt)
        continue;
      std::vector<size_t> lab(n, MINOR_UNUSED);
      for (size_t i = 0; i < n_t; i++)
        lab[l_vert[i]] = (*opt)[i];
      if (is_model_simple(G, T, lab))
        return lab;
      // The edges of the clique on S are realized through another
      // component, added to the branch set of a vertex of S.
      for (size_t jc = 0; jc < l_comp.size(); jc++) {
        if (jc == ic)
          continue;
        for (auto &x : S) {
          if (lab[x] == MINOR_UNUSED)
            continue;
          std::vector<size_t> lab2 = lab;
          for (auto &v : l_comp[jc])
            lab2[v] = lab[x];
          if (is_model_simple(G, T, lab2))
            return lab2;
        }
      }
#ifdef DEBUG_GRAPH_MINOR
      if (s <= 2) {
        std::cerr << "MINOR: the lift through a 2-separator failed\n";
        throw TerminalException{1};
      }
#endif
      undecided = true;
      break;
    }
    if (undecided)
      return {};
    // No torso contains H.
    return std::optional<std::vector<size_t>>();
  }
  return {};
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
  if (minor_shortcuts && !T.outerplanar && is_outerplanar(G)) {
#ifdef DEBUG_GRAPH_MINOR
    os << "MINOR: rejection by outerplanarity\n";
#endif
    return {};
  }
  // H as a subgraph of G, with a small budget. Not for induced minors (the
  // subgraph need not be induced).
  if (minor_shortcuts && !T.induced) {
    std::optional<std::vector<size_t>> opt_sub =
        find_subgraph(G, T, 1000 + 10 * G.n * k);
    if (opt_sub) {
#ifdef DEBUG_GRAPH_MINOR
      os << "MINOR: H is a subgraph of G\n";
#endif
      return opt_sub;
    }
  }
  // Apex number: if G - S is planar, then the branch sets meeting S are at
  // most |S|, and removing them from H gives a planar graph. So the apex
  // number of H is at most the one of G. Since the test on G costs O(n^j)
  // planarity tests, it is done for j <= 2 and moderate sizes only.
  if (minor_shortcuts && !T.planar) {
    if (T.apex_number == MINOR_UNUSED)
      T.apex_number = apex_number(T.H);
    for (size_t j = 1; j < T.apex_number; j++) {
      if (j == 2 && G.n > 60)
        break;
      if (is_planar_minus(G, j)) {
#ifdef DEBUG_GRAPH_MINOR
        os << "MINOR: rejection by apex number\n";
#endif
        return {};
      }
    }
  }
  if (minor_shortcuts && !T.induced) {
    std::optional<std::optional<std::vector<size_t>>> res =
        split_separator(G, T, stats, os);
    if (res)
      return *res;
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
  // The search, by a portfolio of two value orderings (see run_portfolio).
  std::optional<std::vector<size_t>> opt;
  if (n <= 64)
    opt = run_portfolio<1>(G_ord, T, stats, allow_unused);
  else if (n <= 128)
    opt = run_portfolio<2>(G_ord, T, stats, allow_unused);
  else
    opt = run_portfolio<0>(G_ord, T, stats, allow_unused);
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

// Topological minors.
namespace graph_minor {

// A topological model: branch[h] is the vertex of G representing h, and
// paths[i] is the path of G from branch[h1] to branch[h2] (both included)
// for the edge T.l_edge[i] = {h1, h2} of H.
struct TopoModel {
  std::vector<size_t> branch;
  std::vector<std::vector<size_t>> paths;
};

inline bool is_topo_model(SimpleGraph const &G, MinorTarget const &T,
                          TopoModel const &M) {
  size_t n = G.n, k = T.k;
  if (M.branch.size() != k || M.paths.size() != T.l_edge.size())
    return false;
  std::vector<size_t> owner(n, MINOR_UNUSED);
  for (size_t h = 0; h < k; h++) {
    size_t v = M.branch[h];
    if (v >= n || owner[v] != MINOR_UNUSED)
      return false;
    owner[v] = h;
  }
  auto is_adj = [&](size_t x, size_t y) -> bool {
    return std::binary_search(G.adj[x].begin(), G.adj[x].end(), y);
  };
  for (size_t ie = 0; ie < T.l_edge.size(); ie++) {
    std::vector<size_t> const &path = M.paths[ie];
    if (path.size() < 2)
      return false;
    if (path.front() != M.branch[T.l_edge[ie].first] ||
        path.back() != M.branch[T.l_edge[ie].second])
      return false;
    for (size_t i = 0; i + 1 < path.size(); i++)
      if (path[i + 1] >= n || !is_adj(path[i], path[i + 1]))
        return false;
    for (size_t i = 1; i + 1 < path.size(); i++) {
      size_t v = path[i];
      if (owner[v] != MINOR_UNUSED)
        return false;
      owner[v] = k + ie;
    }
  }
  return true;
}

// Necessary condition: the i-th largest degree of H is at most the i-th
// largest degree of G (the branch vertices are distinct and a branch vertex
// has degree at least the one of its vertex of H).
inline bool degree_sequence_dominated(SimpleGraph const &G,
                                      MinorTarget const &T) {
  if (T.k > G.n)
    return false;
  std::vector<size_t> deg_G, deg_H;
  for (auto &l : G.adj)
    deg_G.push_back(l.size());
  for (auto &l : T.H.adj)
    deg_H.push_back(l.size());
  std::sort(deg_G.rbegin(), deg_G.rend());
  std::sort(deg_H.rbegin(), deg_H.rend());
  for (size_t i = 0; i < deg_H.size(); i++)
    if (deg_H[i] > deg_G[i])
      return false;
  return true;
}

// Menger fan: paths from src to each of the distinct vertices of l_target,
// pairwise disjoint except at src, whose interior vertices v satisfy
// allowed[v]. Unit capacity max flow on the graph with the vertices split in
// two. Returns the paths (from src to l_target[i]) if want_paths is true, an
// empty list otherwise, or nothing if the paths do not exist.
inline std::optional<std::vector<std::vector<size_t>>>
disjoint_fan(SimpleGraph const &G, size_t src,
             std::vector<size_t> const &l_target,
             std::vector<uint8_t> const &allowed, bool want_paths) {
  size_t n = G.n;
  size_t need = l_target.size();
  std::vector<std::vector<size_t>> l_path;
  if (need == 0)
    return l_path;
  size_t n_node = 2 * n + 1;
  size_t sink = 2 * n;
  // Work arrays, reused between the calls (this function is called at
  // every node of the topological search).
  struct FanWork {
    std::vector<size_t> head, next, first, pred, queue;
    std::vector<uint8_t> cap, is_target;
  };
  static thread_local FanWork ws;
  std::vector<size_t> &head = ws.head, &next = ws.next, &first = ws.first;
  std::vector<uint8_t> &cap = ws.cap;
  head.clear();
  next.clear();
  cap.clear();
  first.assign(n_node, MINOR_UNUSED);
  auto add_arc = [&](size_t a, size_t b) -> void {
    head.push_back(b);
    cap.push_back(1);
    next.push_back(first[a]);
    first[a] = head.size() - 1;
    head.push_back(a);
    cap.push_back(0);
    next.push_back(first[b]);
    first[b] = head.size() - 1;
  };
  std::vector<uint8_t> &is_target = ws.is_target;
  is_target.assign(n, 0);
  for (auto &t : l_target)
    is_target[t] = 1;
  // node 2v: entry of v, node 2v+1: exit of v
  for (size_t v = 0; v < n; v++) {
    bool is_inner = allowed[v] && v != src && !is_target[v];
    if (is_inner)
      add_arc(2 * v, 2 * v + 1);
    if (is_target[v] && v != src)
      add_arc(2 * v, sink);
    if (!is_inner && v != src)
      continue;
    for (auto &u : G.adj[v])
      if (u != src && ((allowed[u] && !is_target[u]) || is_target[u]))
        add_arc(2 * v + 1, 2 * u);
  }
  size_t s_node = 2 * src + 1;
  std::vector<size_t> &pred = ws.pred;
  pred.resize(n_node);
  std::vector<size_t> &queue = ws.queue;
  for (size_t flow = 0; flow < need; flow++) {
    std::fill(pred.begin(), pred.end(), MINOR_UNUSED);
    queue.clear();
    queue.push_back(s_node);
    pred[s_node] = MINOR_UNUSED - 1;
    bool found = false;
    for (size_t pos = 0; pos < queue.size() && !found; pos++) {
      size_t a = queue[pos];
      for (size_t e = first[a]; e != MINOR_UNUSED; e = next[e]) {
        size_t b = head[e];
        if (cap[e] == 0 || pred[b] != MINOR_UNUSED)
          continue;
        pred[b] = e;
        if (b == sink) {
          found = true;
          break;
        }
        queue.push_back(b);
      }
    }
    if (!found)
      return {};
    size_t b = sink;
    while (b != s_node) {
      size_t e = pred[b];
      cap[e] = 0;
      cap[e ^ 1] = 1;
      b = head[e ^ 1];
    }
  }
  if (!want_paths)
    return l_path;
  // Extraction: follow the saturated forward arcs from the source.
  std::vector<std::vector<size_t>> path_of_target(n);
  for (size_t i = 0; i < need; i++) {
    std::vector<size_t> path{src};
    size_t a = s_node;
    while (true) {
      size_t e_next = MINOR_UNUSED;
      for (size_t e = first[a]; e != MINOR_UNUSED; e = next[e])
        if ((e % 2) == 0 && cap[e] == 0) {
          e_next = e;
          break;
        }
      cap[e_next] = 1; // consumed
      size_t b = head[e_next];
      if (b == sink)
        break;
      if (b % 2 == 0) {
        path.push_back(b / 2);
        if (is_target[b / 2]) {
          // the arc to the sink is the next one
          a = b;
          continue;
        }
      }
      a = b;
    }
    path_of_target[path.back()] = path;
  }
  for (auto &t : l_target)
    l_path.push_back(path_of_target[t]);
  return l_path;
}

// Conversion of a minor model into a topological model. For each edge
// {h, h'} of H, one edge {x, y} of G with x in B_h and y in B_h' is chosen,
// x and y are the "ports". Then in each B_h a branch vertex b is chosen with
// internally disjoint paths in B_h from b to its ports.
// * If deg_H(h) <= 3, this is always possible: in a spanning tree of B_h,
//   take for b the median of the (at most 3) ports.
// * If deg_H(h) >= 4, we try every b in B_h and look for disjoint paths
//   from b to the ports inside B_h (a max flow). This can fail, since the
//   ports are fixed and a Menger fan inside B_h need not exist.
// So the conversion always succeeds if the maximum degree of H is at most
// 3, which shows that H is then a minor of G if and only if it is a
// topological minor of G.
inline std::optional<TopoModel>
minor_to_topological(SimpleGraph const &G, MinorTarget const &T,
                     std::vector<size_t> const &lab) {
  size_t n = G.n, k = T.k;
  size_t m_H = T.l_edge.size();
  std::vector<std::vector<size_t>> l_bs(k);
  for (size_t v = 0; v < n; v++)
    if (lab[v] != MINOR_UNUSED)
      l_bs[lab[v]].push_back(v);
  // ports: we prefer edges whose ends are not yet ports.
  std::vector<size_t> port1(m_H), port2(m_H);
  std::vector<size_t> n_port(n, 0);
  for (size_t ie = 0; ie < m_H; ie++) {
    size_t h1 = T.l_edge[ie].first, h2 = T.l_edge[ie].second;
    size_t best_cost = MINOR_UNUSED;
    for (auto &x : l_bs[h1])
      for (auto &y : G.adj[x])
        if (lab[y] == h2) {
          size_t cost = n_port[x] + n_port[y];
          if (cost < best_cost) {
            best_cost = cost;
            port1[ie] = x;
            port2[ie] = y;
          }
        }
    if (best_cost == MINOR_UNUSED)
      return {};
    n_port[port1[ie]]++;
    n_port[port2[ie]]++;
  }
  // For each h: the list of (edge index, port).
  std::vector<std::vector<std::pair<size_t, size_t>>> l_port(k);
  for (size_t ie = 0; ie < m_H; ie++) {
    l_port[T.l_edge[ie].first].push_back({ie, port1[ie]});
    l_port[T.l_edge[ie].second].push_back({ie, port2[ie]});
  }
  std::vector<size_t> parent(n), depth(n);
  // BFS tree of G[B_h] rooted at root.
  auto bfs_tree = [&](size_t h, size_t root) -> void {
    std::vector<size_t> queue{root};
    parent[root] = MINOR_UNUSED;
    depth[root] = 0;
    std::vector<uint8_t> seen_loc(n, 0);
    seen_loc[root] = 1;
    for (size_t pos = 0; pos < queue.size(); pos++) {
      size_t v = queue[pos];
      for (auto &u : G.adj[v])
        if (lab[u] == h && !seen_loc[u]) {
          seen_loc[u] = 1;
          parent[u] = v;
          depth[u] = depth[v] + 1;
          queue.push_back(u);
        }
    }
  };
  // Path from x to y in the current tree.
  auto tree_path = [&](size_t x, size_t y) -> std::vector<size_t> {
    std::vector<size_t> up_x, up_y;
    while (depth[x] > depth[y]) {
      up_x.push_back(x);
      x = parent[x];
    }
    while (depth[y] > depth[x]) {
      up_y.push_back(y);
      y = parent[y];
    }
    while (x != y) {
      up_x.push_back(x);
      up_y.push_back(y);
      x = parent[x];
      y = parent[y];
    }
    up_x.push_back(x);
    up_x.insert(up_x.end(), up_y.rbegin(), up_y.rend());
    return up_x;
  };
  TopoModel M;
  M.branch.resize(k);
  // half_path[ie][0]: from branch of h1 to port1; [1]: from branch of h2 to
  // port2.
  std::vector<std::array<std::vector<size_t>, 2>> half_path(m_H);
  for (size_t h = 0; h < k; h++) {
    if (l_bs[h].empty())
      return {};
    std::vector<std::pair<size_t, size_t>> const &ports = l_port[h];
    size_t d = ports.size();
    size_t b = MINOR_UNUSED;
    if (d == 0) {
      b = l_bs[h][0];
    } else if (d <= 3) {
      bfs_tree(h, ports[0].second);
      if (d <= 2) {
        b = ports[0].second;
      } else {
        // median of the three ports
        std::vector<uint8_t> on_p1(n, 0);
        for (size_t x = ports[1].second; x != MINOR_UNUSED; x = parent[x])
          on_p1[x] = 1;
        size_t x = ports[2].second;
        while (!on_p1[x])
          x = parent[x];
        b = x;
      }
    } else {
      // Exact for the chosen ports: a Menger fan inside B_h.
      std::vector<uint8_t> allowed(n, 0);
      for (auto &v : l_bs[h])
        allowed[v] = 1;
      for (auto &cand : l_bs[h]) {
        std::vector<size_t> l_target;
        bool ok = true;
        for (auto &pr : ports) {
          if (pr.second == cand)
            continue;
          if (std::find(l_target.begin(), l_target.end(), pr.second) !=
              l_target.end())
            ok = false;
          l_target.push_back(pr.second);
        }
        if (!ok)
          continue;
        std::optional<std::vector<std::vector<size_t>>> opt =
            disjoint_fan(G, cand, l_target, allowed, true);
        if (!opt)
          continue;
        M.branch[h] = cand;
        for (auto &pr : ports) {
          size_t ie = pr.first;
          size_t side = (T.l_edge[ie].first == h) ? 0 : 1;
          if (pr.second == cand) {
            half_path[ie][side] = {cand};
          } else {
            size_t pos = std::find(l_target.begin(), l_target.end(),
                                   pr.second) -
                         l_target.begin();
            half_path[ie][side] = (*opt)[pos];
          }
        }
        b = cand;
        break;
      }
      if (b == MINOR_UNUSED)
        return {};
      continue;
    }
    M.branch[h] = b;
    for (auto &pr : ports) {
      size_t ie = pr.first;
      size_t side = (T.l_edge[ie].first == h) ? 0 : 1;
      half_path[ie][side] = tree_path(b, pr.second);
    }
  }
  M.paths.resize(m_H);
  for (size_t ie = 0; ie < m_H; ie++) {
    std::vector<size_t> path = half_path[ie][0];
    path.insert(path.end(), half_path[ie][1].rbegin(),
                half_path[ie][1].rend());
    M.paths[ie] = path;
  }
  if (!is_topo_model(G, T, M))
    return {};
  return M;
}

// The search for a topological model on a reduced graph.
// Phase A: the branch vertices are chosen, in a breadth first order of H,
// among the vertices of large enough degree. The twins of H are ordered.
// After each choice:
//   * each branch vertex b(h) needs deg_H(h) neighbors that are free or are
//     branch vertices of neighbors of h;
//   * for each edge {h, h'} of H with both branch vertices chosen, there is
//     a path between them avoiding the other branch vertices;
//   * Menger: there are disjoint paths (except at b(h)) from b(h) to the
//     chosen branch vertices of the neighbors of h (a max flow).
// Phase B: the paths are routed one after the other, the most constrained
// first (longest shortest path), each one grown from one end. We can assume
// that the paths are chordless (a chord gives a shortcut), so the next
// vertex of a path is not adjacent to its previous vertices, and if the
// current end is adjacent to the target, the path ends there. After each
// step, all the remaining paths must still be possible in the free
// vertices, and every branch vertex must have enough free neighbors for its
// remaining paths. Between two paths, the Menger condition is checked for
// every branch vertex towards the other ends of its remaining paths.
// The isolated vertices of H get free vertices at the end.
struct TopoSearch {
  SimpleGraph const &G;
  MinorTarget const &T;
  MinorStats &stats;
  size_t n, k, m_H;
  std::vector<size_t> order_H;
  size_t n_isolated;
  std::vector<size_t> branch;
  // owner[v]: MINOR_UNUSED if free, h < k for a branch vertex, k + ie for
  // an interior vertex of the path of edge ie.
  std::vector<size_t> owner;
  std::vector<std::vector<size_t>> paths;
  std::vector<uint8_t> done;
  std::vector<std::vector<size_t>> inc_edges;
  std::vector<size_t> dist;
  std::vector<size_t> queue;
  std::vector<uint32_t> mark;
  uint32_t mark_val = 0;
  size_t cur_edge = MINOR_UNUSED;
  // Candidate order for the branch vertices: if l_pref[h] is not empty, its
  // vertices are tried first (from a minor model).
  std::vector<std::vector<size_t>> l_pref;
  // The routing of one choice of branch vertices is stopped after
  // route_budget nodes. Then that choice is skipped and incomplete is set:
  // the search has to be redone with a larger budget.
  // The whole search is stopped (aborted = true) after node_cap nodes.
  size_t route_budget = std::numeric_limits<size_t>::max();
  size_t node_cap = std::numeric_limits<size_t>::max();
  size_t n_route = 0;
  size_t n_total = 0;
  bool in_routing = false;
  bool route_aborted = false;
  bool aborted = false;
  bool incomplete = false;
  bool count_node() {
    stats.n_node++;
    n_total++;
    if (n_total > node_cap)
      aborted = true;
    if (in_routing) {
      n_route++;
      if (n_route > route_budget)
        route_aborted = true;
    }
    return !route_aborted && !aborted;
  }

  TopoSearch(SimpleGraph const &_G, MinorTarget const &_T, MinorStats &_stats)
      : G(_G), T(_T), stats(_stats), n(_G.n), k(_T.k),
        m_H(_T.l_edge.size()), branch(_T.k, MINOR_UNUSED),
        owner(_G.n, MINOR_UNUSED), paths(_T.l_edge.size()),
        done(_T.l_edge.size(), 0), inc_edges(_T.k), dist(_G.n),
        queue(_G.n), mark(_G.n, 0) {
    for (size_t ie = 0; ie < m_H; ie++) {
      inc_edges[T.l_edge[ie].first].push_back(ie);
      inc_edges[T.l_edge[ie].second].push_back(ie);
    }
    // Breadth first order of the non-isolated vertices of H, starting from
    // the ones of largest degree.
    n_isolated = 0;
    std::vector<uint8_t> seen(k, 0);
    std::vector<size_t> l_h(k);
    for (size_t h = 0; h < k; h++)
      l_h[h] = h;
    std::stable_sort(l_h.begin(), l_h.end(), [&](size_t a, size_t b) {
      return T.H.adj[a].size() > T.H.adj[b].size();
    });
    for (auto &s : l_h) {
      if (seen[s])
        continue;
      if (T.H.adj[s].empty()) {
        n_isolated++;
        continue;
      }
      size_t pos = order_H.size();
      order_H.push_back(s);
      seen[s] = 1;
      for (; pos < order_H.size(); pos++)
        for (auto &u : T.H.adj[order_H[pos]])
          if (!seen[u]) {
            seen[u] = 1;
            order_H.push_back(u);
          }
    }
  }

  uint32_t new_mark() {
    mark_val++;
    if (mark_val == 0) {
      std::fill(mark.begin(), mark.end(), 0);
      mark_val = 1;
    }
    return mark_val;
  }

  bool is_branch_of(size_t u, size_t h) const { return owner[u] == h; }

  // Breadth first search from src through the free vertices. Fills dist
  // for the vertices reached (marked). Returns the distance to target, or
  // MINOR_UNUSED.
  size_t bfs_free(size_t src, size_t target) {
    uint32_t mv = new_mark();
    size_t len = 0;
    queue[len++] = src;
    mark[src] = mv;
    dist[src] = 0;
    for (size_t pos = 0; pos < len; pos++) {
      size_t v = queue[pos];
      for (auto &u : G.adj[v]) {
        if (mark[u] == mv)
          continue;
        if (u == target)
          return dist[v] + 1;
        if (owner[u] != MINOR_UNUSED)
          continue;
        mark[u] = mv;
        dist[u] = dist[v] + 1;
        queue[len++] = u;
      }
    }
    return MINOR_UNUSED;
  }

  // Each branch vertex needs enough neighbors for its remaining paths.
  // tip: the current end of the path of cur_edge (if any).
  bool fan_ok(size_t tip) {
    for (size_t h = 0; h < k; h++) {
      size_t b = branch[h];
      if (b == MINOR_UNUSED)
        continue;
      size_t need = 0;
      Tmask open_nb = 0;
      for (auto &ie : inc_edges[h]) {
        if (done[ie])
          continue;
        size_t h_other = T.l_edge[ie].first == h ? T.l_edge[ie].second
                                                 : T.l_edge[ie].first;
        if (ie == cur_edge) {
          if (T.l_edge[ie].second == h)
            need++;
          continue;
        }
        need++;
        open_nb |= Tmask(1) << h_other;
      }
      if (need == 0)
        continue;
      size_t avail = 0;
      for (auto &u : G.adj[b]) {
        size_t o = owner[u];
        if (o == MINOR_UNUSED) {
          avail++;
        } else if (o < k && (open_nb & (Tmask(1) << o))) {
          avail++;
        } else if (u == tip && cur_edge != MINOR_UNUSED &&
                   T.l_edge[cur_edge].second == h) {
          avail++;
        }
      }
      if (avail < need)
        return false;
    }
    return true;
  }

  // Menger: are there |l_target| paths from src to the distinct vertices
  // of l_target, disjoint except at src, whose interior vertices are free?
  std::vector<uint8_t> free_vert;
  bool fan_flow(size_t src, std::vector<size_t> const &l_target) {
    free_vert.resize(n);
    for (size_t v = 0; v < n; v++)
      free_vert[v] = owner[v] == MINOR_UNUSED;
    return disjoint_fan(G, src, l_target, free_vert, false).has_value();
  }

  // Counting: the paths have disjoint interiors made of free vertices, and
  // the path of edge ie needs at least d_ie - 1 of them, d_ie being the
  // distance between its ends through free vertices. The branch vertices
  // not yet placed need free vertices too.
  size_t n_free_avail() const {
    size_t cnt = 0;
    for (size_t v = 0; v < n; v++)
      if (owner[v] == MINOR_UNUSED)
        cnt++;
    for (size_t h = 0; h < k; h++)
      if (branch[h] == MINOR_UNUSED)
        cnt = cnt > 0 ? cnt - 1 : 0;
    return cnt;
  }

  // Phase A pruning.
  std::vector<size_t> l_target_work;
  bool branch_ok() {
    if (!fan_ok(MINOR_UNUSED))
      return false;
    size_t need = 0;
    for (size_t ie = 0; ie < m_H; ie++) {
      size_t b1 = branch[T.l_edge[ie].first];
      size_t b2 = branch[T.l_edge[ie].second];
      if (b1 == MINOR_UNUSED || b2 == MINOR_UNUSED)
        continue;
      size_t d = bfs_free(b1, b2);
      if (d == MINOR_UNUSED)
        return false;
      need += d - 1;
    }
    if (need > n_free_avail())
      return false;
    // Menger for every placed branch vertex towards its placed neighbors.
    for (size_t h1 = 0; h1 < k; h1++) {
      if (branch[h1] == MINOR_UNUSED)
        continue;
      std::vector<size_t> &l_target = l_target_work;
      l_target.clear();
      for (auto &h2 : T.H.adj[h1])
        if (branch[h2] != MINOR_UNUSED)
          l_target.push_back(branch[h2]);
      if (l_target.size() >= 2 && !fan_flow(branch[h1], l_target))
        return false;
    }
    return true;
  }

  bool twin_ok(size_t h, size_t v) const {
    for (auto &pr : T.twin_order) {
      if (pr.second == h && branch[pr.first] != MINOR_UNUSED &&
          v < branch[pr.first])
        return false;
      if (pr.first == h && branch[pr.second] != MINOR_UNUSED &&
          v > branch[pr.second])
        return false;
    }
    return true;
  }

  bool place_branch(size_t pos) {
    if (pos == order_H.size()) {
      in_routing = true;
      n_route = 0;
      bool result = route_next();
      in_routing = false;
      if (route_aborted) {
        route_aborted = false;
        incomplete = true;
      }
      return result;
    }
    size_t h = order_H[pos];
    size_t deg_h = T.H.adj[h].size();
    std::vector<size_t> l_cand;
    std::vector<uint8_t> in_pref(n, 0);
    if (!l_pref.empty())
      for (auto &v : l_pref[h]) {
        l_cand.push_back(v);
        in_pref[v] = 1;
      }
    for (size_t v = 0; v < n; v++)
      if (!in_pref[v])
        l_cand.push_back(v);
    for (auto &v : l_cand) {
      if (owner[v] != MINOR_UNUSED || G.adj[v].size() < deg_h ||
          !twin_ok(h, v))
        continue;
      if (!count_node())
        return false;
      owner[v] = h;
      branch[h] = v;
      if (branch_ok() && place_branch(pos + 1))
        return true;
      owner[v] = MINOR_UNUSED;
      branch[h] = MINOR_UNUSED;
      if (aborted)
        return false;
    }
    return false;
  }

  // Phase B pruning: all the remaining paths are possible. The Menger
  // check (with_flow) is more expensive and is done only between two paths.
  bool routing_ok(size_t tip, bool with_flow) {
    size_t need = 0;
    for (size_t ie = 0; ie < m_H; ie++) {
      if (done[ie])
        continue;
      size_t src = (ie == cur_edge) ? tip : branch[T.l_edge[ie].first];
      size_t d = bfs_free(src, branch[T.l_edge[ie].second]);
      if (d == MINOR_UNUSED)
        return false;
      need += d - 1;
    }
    if (need > n_free_avail())
      return false;
    if (!fan_ok(tip))
      return false;
    if (!with_flow)
      return true;
    // Menger for every branch vertex towards the other ends of its
    // remaining paths.
    for (size_t h = 0; h < k; h++) {
      size_t b = branch[h];
      if (b == MINOR_UNUSED)
        continue;
      std::vector<size_t> l_target;
      for (auto &ie : inc_edges[h]) {
        if (done[ie])
          continue;
        if (ie == cur_edge) {
          if (T.l_edge[ie].second == h && tip != b)
            l_target.push_back(tip);
          continue;
        }
        size_t h_other = T.l_edge[ie].first == h ? T.l_edge[ie].second
                                                 : T.l_edge[ie].first;
        l_target.push_back(branch[h_other]);
      }
      if (l_target.size() >= 2 && !fan_flow(b, l_target))
        return false;
    }
    return true;
  }

  bool route_next() {
    if (!routing_ok(MINOR_UNUSED, true))
      return false;
    // Choose the remaining edge whose shortest possible path is the
    // longest: it is the most constrained.
    size_t best_ie = MINOR_UNUSED, best_d = 0;
    for (size_t ie = 0; ie < m_H; ie++) {
      if (done[ie])
        continue;
      size_t d =
          bfs_free(branch[T.l_edge[ie].first], branch[T.l_edge[ie].second]);
      if (d == MINOR_UNUSED)
        return false;
      if (best_ie == MINOR_UNUSED || d > best_d) {
        best_ie = ie;
        best_d = d;
      }
    }
    if (best_ie == MINOR_UNUSED) {
      // All paths routed. The isolated vertices of H take free vertices.
      size_t n_free = 0;
      for (size_t v = 0; v < n; v++)
        if (owner[v] == MINOR_UNUSED)
          n_free++;
      if (n_free < n_isolated)
        return false;
      for (size_t h = 0; h < k; h++) {
        if (!T.H.adj[h].empty())
          continue;
        for (size_t v = 0; v < n; v++)
          if (owner[v] == MINOR_UNUSED) {
            owner[v] = h;
            branch[h] = v;
            break;
          }
      }
      return true;
    }
    cur_edge = best_ie;
    paths[best_ie] = {branch[T.l_edge[best_ie].first]};
    if (extend())
      return true;
    paths[best_ie].clear();
    cur_edge = MINOR_UNUSED;
    return false;
  }

  bool extend() {
    if (!count_node())
      return false;
    size_t ie = cur_edge;
    std::vector<size_t> &path = paths[ie];
    size_t tip = path.back();
    size_t target = branch[T.l_edge[ie].second];
    auto finish_and_continue = [&]() -> bool {
      path.push_back(target);
      done[ie] = 1;
      cur_edge = MINOR_UNUSED;
      if (route_next())
        return true;
      done[ie] = 0;
      cur_edge = ie;
      path.pop_back();
      return false;
    };
    // Chordless: if the end is adjacent to the target, the path ends.
    if (std::binary_search(G.adj[tip].begin(), G.adj[tip].end(), target))
      return finish_and_continue();
    // Candidates, closest to the target first.
    std::vector<std::pair<size_t, size_t>> l_cand;
    {
      // distances from the target through free vertices
      uint32_t mv = new_mark();
      size_t len = 0;
      queue[len++] = target;
      mark[target] = mv;
      dist[target] = 0;
      for (size_t pos = 0; pos < len; pos++) {
        size_t v = queue[pos];
        for (auto &u : G.adj[v])
          if (mark[u] != mv && owner[u] == MINOR_UNUSED) {
            mark[u] = mv;
            dist[u] = dist[v] + 1;
            queue[len++] = u;
          }
      }
      for (auto &u : G.adj[tip]) {
        if (owner[u] != MINOR_UNUSED || mark[u] != mv)
          continue;
        // chordless: u is not adjacent to the previous vertices
        bool ok = true;
        for (size_t i = 0; i + 1 < path.size(); i++)
          if (std::binary_search(G.adj[u].begin(), G.adj[u].end(), path[i]))
            ok = false;
        if (ok)
          l_cand.push_back({dist[u], u});
      }
    }
    std::sort(l_cand.begin(), l_cand.end());
    for (auto &pr : l_cand) {
      size_t u = pr.second;
      owner[u] = k + ie;
      path.push_back(u);
      if (routing_ok(u, false) && extend())
        return true;
      path.pop_back();
      owner[u] = MINOR_UNUSED;
      if (route_aborted || aborted)
        return false;
    }
    return false;
  }

  std::optional<TopoModel> solve() {
    stats.n_csp++;
    if (!place_branch(0))
      return {};
    TopoModel M;
    M.branch = branch;
    M.paths = paths;
    return M;
  }
};

// Reduction for topological minors. The suppressed vertices of degree 2
// are stored as the expansion of the new edges: exp[{a, b}] with a < b is
// the list of the vertices between a and b.
struct TopoReduction {
  bool changed;
  std::vector<size_t> l_keep;
  SimpleGraph G_red;
  std::map<std::pair<size_t, size_t>, std::vector<size_t>> exp;
};

inline TopoReduction reduce_graph_topo(SimpleGraph const &G,
                                       size_t min_deg_H) {
  size_t n = G.n;
  std::vector<std::set<size_t>> adj(n);
  for (size_t v = 0; v < n; v++)
    adj[v] = std::set<size_t>(G.adj[v].begin(), G.adj[v].end());
  std::map<std::pair<size_t, size_t>, std::vector<size_t>> exp;
  // The vertices strictly between x and y on the expanded edge.
  auto get_exp = [&](size_t x, size_t y) -> std::vector<size_t> {
    auto iter = exp.find({std::min(x, y), std::max(x, y)});
    if (iter == exp.end())
      return {};
    std::vector<size_t> l = iter->second;
    if (x > y)
      std::reverse(l.begin(), l.end());
    return l;
  };
  std::vector<uint8_t> alive(n, 1);
  bool changed = false;
  std::vector<size_t> work;
  for (size_t v = 0; v < n; v++)
    work.push_back(v);
  while (!work.empty()) {
    size_t v = work.back();
    work.pop_back();
    if (!alive[v])
      continue;
    size_t d = adj[v].size();
    bool reducible = (d == 0 && min_deg_H >= 1) ||
                     (d == 1 && min_deg_H >= 2) ||
                     (d == 2 && min_deg_H >= 3);
    if (!reducible)
      continue;
    changed = true;
    alive[v] = 0;
    std::vector<size_t> l_nb(adj[v].begin(), adj[v].end());
    if (d == 2) {
      size_t a = l_nb[0], b = l_nb[1];
      if (adj[a].count(b) == 0) {
        // The edge {a, b} replaces the path a - v - b. If {a, b} is
        // already an edge, at most one of the two can be used by a model.
        std::vector<size_t> l = get_exp(a, v);
        l.push_back(v);
        std::vector<size_t> l2 = get_exp(v, b);
        l.insert(l.end(), l2.begin(), l2.end());
        exp[{a, b}] = l;
        adj[a].insert(b);
        adj[b].insert(a);
      }
    }
    for (auto &u : l_nb) {
      adj[u].erase(v);
      exp.erase({std::min(u, v), std::max(u, v)});
      work.push_back(u);
    }
    adj[v].clear();
  }
  TopoReduction res;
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
  res.exp = exp;
  return res;
}

inline std::optional<TopoModel> find_topo_rec(SimpleGraph const &G,
                                              MinorTarget const &T,
                                              MinorStats &stats,
                                              std::ostream &os) {
  size_t k = T.k;
  if (k == 0)
    return TopoModel{{}, {}};
  if (G.n < k || G.nb_edge() < T.nb_edge)
    return {};
  if (!degree_sequence_dominated(G, T))
    return {};
  // Reductions
  TopoReduction red = reduce_graph_topo(G, T.min_deg);
  if (red.changed) {
    std::optional<TopoModel> opt = find_topo_rec(red.G_red, T, stats, os);
    if (!opt)
      return {};
    TopoModel M;
    for (auto &b : opt->branch)
      M.branch.push_back(red.l_keep[b]);
    for (auto &path_red : opt->paths) {
      std::vector<size_t> path;
      for (size_t i = 0; i < path_red.size(); i++) {
        size_t x = red.l_keep[path_red[i]];
        path.push_back(x);
        if (i + 1 < path_red.size()) {
          size_t y = red.l_keep[path_red[i + 1]];
          auto iter = red.exp.find({std::min(x, y), std::max(x, y)});
          if (iter != red.exp.end()) {
            std::vector<size_t> l = iter->second;
            if (x > y)
              std::reverse(l.begin(), l.end());
            path.insert(path.end(), l.begin(), l.end());
          }
        }
      }
      M.paths.push_back(path);
    }
    return M;
  }
  // Decomposition. A subdivision of a connected (resp. 2-connected) graph
  // is connected (resp. 2-connected).
  std::vector<std::vector<size_t>> l_piece;
  if (T.two_connected) {
    l_piece = blocks(G);
  } else if (T.connected) {
    l_piece = connected_components(G);
  }
  if (l_piece.size() > 1) {
    std::sort(l_piece.begin(), l_piece.end(),
              [](std::vector<size_t> const &x, std::vector<size_t> const &y) {
                return x.size() > y.size();
              });
    for (auto &piece : l_piece) {
      if (piece.size() < k)
        continue;
      SimpleGraph G_piece = induced_subgraph(G, piece);
      std::optional<TopoModel> opt = find_topo_rec(G_piece, T, stats, os);
      if (opt) {
        TopoModel M;
        for (auto &b : opt->branch)
          M.branch.push_back(piece[b]);
        for (auto &path : opt->paths) {
          std::vector<size_t> path_G;
          for (auto &x : path)
            path_G.push_back(piece[x]);
          M.paths.push_back(path_G);
        }
        return M;
      }
    }
    return {};
  }
  // A topological minor is a minor.
  std::optional<std::vector<size_t>> opt_minor =
      find_model_rec(G, T, stats, os);
  if (!opt_minor)
    return {};
  std::optional<TopoModel> opt_conv = minor_to_topological(G, T, *opt_minor);
  if (opt_conv)
    return opt_conv;
#ifdef DEBUG_GRAPH_MINOR
  os << "MINOR: topological search on n=" << G.n << " m=" << G.nb_edge()
     << "\n";
#endif
  // The branch vertices are tried first in the branch sets of the minor
  // model. No order is good for all the cases, so both are run alternately
  // (a portfolio). Each run has a total node cap, and the routing of each
  // choice of branch vertices has a node budget; the choices that exceed it
  // are skipped. A run that is not stopped by the cap and skipped nothing is
  // complete. At each round the cap is multiplied by 4 and the budget by 2.
  // Two orders of the candidates inside B_h: by decreasing degree, or by
  // increasing sum of the distances (inside B_h) to the ports of B_h, i.e.
  // the vertices of B_h adjacent to the branch sets of the neighbors of h (a
  // central vertex is a natural branch vertex).
  std::vector<size_t> const &lab = *opt_minor;
  std::vector<std::vector<size_t>> l_pref(k), l_pref_central(k);
  for (size_t v = 0; v < G.n; v++)
    if (lab[v] != MINOR_UNUSED)
      l_pref[lab[v]].push_back(v);
  {
    std::vector<size_t> sum_dist(G.n, 0), dist_loc(G.n);
    for (size_t h = 0; h < k; h++) {
      for (auto &p : l_pref[h]) {
        bool is_port = false;
        for (auto &u : G.adj[p])
          if (lab[u] != MINOR_UNUSED && lab[u] != h &&
              (T.adj_mask[h] & (Tmask(1) << lab[u])))
            is_port = true;
        if (!is_port)
          continue;
        for (auto &v : l_pref[h])
          dist_loc[v] = MINOR_UNUSED;
        std::vector<size_t> queue{p};
        dist_loc[p] = 0;
        for (size_t pos = 0; pos < queue.size(); pos++) {
          size_t v = queue[pos];
          for (auto &u : G.adj[v])
            if (lab[u] == h && dist_loc[u] == MINOR_UNUSED) {
              dist_loc[u] = dist_loc[v] + 1;
              queue.push_back(u);
            }
        }
        for (auto &v : l_pref[h])
          sum_dist[v] += dist_loc[v];
      }
      l_pref_central[h] = l_pref[h];
      std::stable_sort(l_pref_central[h].begin(), l_pref_central[h].end(),
                       [&](size_t x, size_t y) {
                         return sum_dist[x] < sum_dist[y];
                       });
      std::stable_sort(l_pref[h].begin(), l_pref[h].end(),
                       [&](size_t x, size_t y) {
                         return G.adj[x].size() > G.adj[y].size();
                       });
    }
  }
  size_t budget = 100;
  size_t cap = 10000;
  while (true) {
    for (int strategy : {0, 1}) {
      TopoSearch search(G, T, stats);
      search.l_pref = (strategy == 0) ? l_pref : l_pref_central;
      search.route_budget = budget;
      search.node_cap = cap;
      std::optional<TopoModel> opt = search.solve();
      if (opt)
        return opt;
      if (!search.aborted && !search.incomplete)
        return {};
    }
    budget *= 2;
    cap *= 4;
  }
}

template <typename Tgr>
std::optional<TopoModel> find_topo_model(Tgr const &G, Tgr const &H,
                                         std::ostream &os) {
#ifdef TIMINGS_GRAPH_MINOR
  MicrosecondTime time;
#endif
  SimpleGraph sG = to_simple_graph(G);
  SimpleGraph sH = to_simple_graph(H);
  MinorTarget T = build_target(sH, false);
  MinorStats stats;
  std::optional<TopoModel> opt = find_topo_rec(sG, T, stats, os);
#ifdef TIMINGS_GRAPH_MINOR
  os << "|MINOR: find_topo_model|=" << time << " n_node=" << stats.n_node
     << " n_csp=" << stats.n_csp << "\n";
#endif
  if (opt && !is_topo_model(sG, T, *opt)) {
    std::cerr << "MINOR: The topological model found is incorrect\n";
    throw TerminalException{1};
  }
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


// A topological minor model of H in G: a subdivision of H in G.
// branch_vertices[h] is the vertex of G representing the vertex h of H, and
// for each edge edges[i] = {h1, h2} of H, paths[i] is a path of G from
// branch_vertices[h1] to branch_vertices[h2]. The interiors of the paths are
// pairwise disjoint and contain no branch vertex.
struct TopologicalMinorModel {
  std::vector<size_t> branch_vertices;
  std::vector<std::pair<size_t, size_t>> edges;
  std::vector<std::vector<size_t>> paths;
};

// Checks a topological minor model.
template <typename Tgr>
bool GRAPH_IsTopologicalMinorModel(Tgr const &G, Tgr const &H,
                                   TopologicalMinorModel const &model) {
  using namespace graph_minor;
  SimpleGraph sG = to_simple_graph(G);
  SimpleGraph sH = to_simple_graph(H);
  if (sH.n > MAX_MINOR_VERT)
    return false;
  MinorTarget T = build_target(sH, false);
  if (model.edges.size() != T.l_edge.size() ||
      model.paths.size() != T.l_edge.size())
    return false;
  // Reorder the paths according to T.l_edge.
  std::map<std::pair<size_t, size_t>, size_t> map_edge;
  for (size_t ie = 0; ie < T.l_edge.size(); ie++)
    map_edge[T.l_edge[ie]] = ie;
  TopoModel M;
  M.branch = model.branch_vertices;
  M.paths.resize(T.l_edge.size());
  std::vector<uint8_t> seen(T.l_edge.size(), 0);
  for (size_t i = 0; i < model.edges.size(); i++) {
    size_t h1 = model.edges[i].first, h2 = model.edges[i].second;
    std::vector<size_t> path = model.paths[i];
    if (h1 > h2) {
      std::swap(h1, h2);
      std::reverse(path.begin(), path.end());
    }
    auto iter = map_edge.find({h1, h2});
    if (iter == map_edge.end() || seen[iter->second])
      return false;
    seen[iter->second] = 1;
    M.paths[iter->second] = path;
  }
  return is_topo_model(sG, T, M);
}

// Returns a topological minor model of H in G if one exists. H is a
// topological minor of G if G contains a subdivision of H as a subgraph.
template <typename Tgr>
std::optional<TopologicalMinorModel>
GRAPH_FindTopologicalMinorModel(Tgr const &G, Tgr const &H, std::ostream &os) {
  using namespace graph_minor;
  std::optional<TopoModel> opt = find_topo_model(G, H, os);
  if (!opt)
    return {};
  SimpleGraph sH = to_simple_graph(H);
  MinorTarget T = build_target(sH, false);
  TopologicalMinorModel model{opt->branch, T.l_edge, opt->paths};
  return model;
}

template <typename Tgr>
bool GRAPH_IsTopologicalMinor(Tgr const &G, Tgr const &H, std::ostream &os) {
  return GRAPH_FindTopologicalMinorModel(G, H, os).has_value();
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_MINOR_H_
// clang-format on
