// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_STABILITY_H_
#define SRC_GRAPH_GRAPH_STABILITY_H_

// Maximum stable sets of graphs.
//
// A stable (independent) set of a graph G is a set S of pairwise
// non-adjacent vertices. The stability number alpha(G) is the maximum size
// of a stable set. Computing it is NP-hard.
//
// S is stable if and only if its complement V(G) - S is a vertex cover,
// that is meets every edge. So alpha(G) = |V(G)| - tau(G) with tau(G) the
// minimum size of a vertex cover, and a minimum vertex cover is a minimum
// set cover: the universe is the set of edges, and each vertex v gives the
// set of the edges incident to v. It is solved by the branch and bound of
// GRAPH_Domination.h (graph_domination::minimum_set_cover), with its
// reductions (a vertex of degree 1 can be replaced by its neighbor in the
// cover, etc.) and its lower bounds from the LP relaxation.
//
// A vertex with a loop is adjacent to itself, so it is in no stable set: its
// loop is an element of the universe contained in its set only, which forces
// the vertex into the cover.
//
// The LP relaxation of the vertex cover is weak for dense graphs: x_v = 1/2
// is always feasible, so the bound is at most |V(G)|/2 while tau(G) is close
// to |V(G)| when alpha(G) is small. The method is therefore best when
// alpha(G) is a sizable fraction of |V(G)|, for example the sparse graphs.
// The instances of the copositivity programs (alpha(G) through the
// copositivity of t (I + A_G) - J, de Klerk and Pasechnik) have a few tens
// of vertices, which is well within its range.
//
// Main functions:
//   GRAPH_MaximumStableSet(G, os)  a maximum stable set, sorted
//   GRAPH_StabilityNumber(G, os)   alpha(G)
//   GRAPH_IsStableSet(G, S)        check of a set

// clang-format off
#include "GRAPH_Domination.h"
#include <algorithm>
#include <cstdint>
#include <optional>
#include <ostream>
#include <utility>
#include <vector>
// clang-format on

namespace graph_stability {

// The set cover instance of the vertex covers of G: the elements are the
// edges {u, v} with u <= v (a loop has u = v), the set of a vertex is the
// list of its edges.
template <typename Tgr>
graph_domination::SetCoverInstance vertex_cover_instance(Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<std::pair<size_t, size_t>> l_edge;
  for (size_t v = 0; v < n; v++)
    for (auto &u : G.Adjacency(v)) {
      size_t a = std::min(u, v), b = std::max(u, v);
      l_edge.push_back({a, b});
    }
  std::sort(l_edge.begin(), l_edge.end());
  l_edge.erase(std::unique(l_edge.begin(), l_edge.end()), l_edge.end());
  std::vector<std::vector<size_t>> set_elems(n);
  for (size_t e = 0; e < l_edge.size(); e++) {
    set_elems[l_edge[e].first].push_back(e);
    if (l_edge[e].second != l_edge[e].first)
      set_elems[l_edge[e].second].push_back(e);
  }
  return graph_domination::make_set_cover(l_edge.size(), std::move(set_elems));
}

} // namespace graph_stability

template <typename Tgr>
bool GRAPH_IsStableSet(Tgr const &G, std::vector<size_t> const &S) {
  size_t n = G.GetNbVert();
  std::vector<uint8_t> in_set(n, 0);
  for (auto &v : S) {
    if (v >= n || in_set[v] == 1)
      return false;
    in_set[v] = 1;
  }
  for (auto &v : S)
    for (auto &u : G.Adjacency(v))
      if (in_set[u] == 1)
        return false;
  return true;
}

template <typename Tgr>
std::vector<size_t> GRAPH_MaximumStableSet(Tgr const &G, std::ostream &os) {
  size_t n = G.GetNbVert();
  graph_domination::SetCoverInstance I =
      graph_stability::vertex_cover_instance(G);
  // Every edge is in the set of its end points, so the instance has a cover
  // (all the vertices) and the optional is always filled.
  std::optional<std::vector<size_t>> opt =
      graph_domination::minimum_set_cover(I, os);
  std::vector<uint8_t> in_cover(n, 0);
  for (auto &v : *opt)
    in_cover[v] = 1;
  std::vector<size_t> S;
  for (size_t v = 0; v < n; v++)
    if (in_cover[v] == 0)
      S.push_back(v);
  return S;
}

template <typename Tgr>
size_t GRAPH_StabilityNumber(Tgr const &G, std::ostream &os) {
  return GRAPH_MaximumStableSet(G, os).size();
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_STABILITY_H_
// clang-format on
