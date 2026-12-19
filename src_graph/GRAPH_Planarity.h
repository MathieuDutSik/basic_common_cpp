// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_PLANARITY_H_
#define SRC_GRAPH_GRAPH_PLANARITY_H_

// Planarity of a graph, with a certificate in both cases.
//
// The graph type Tgr only needs GetNbVert() and Adjacency(v); the graph
// should be simple (no loops, no multiple edges).
//
// The test is the Boyer-Myrvold algorithm of boost graph (linear time). It
// gives:
//  --- for a planar graph, a planar embedding as a rotation system: for every
//      vertex v, the cyclic order of its neighbors around v;
//  --- for a non-planar graph, a Kuratowski subgraph: a subgraph that is a
//      subdivision of K_5 or of K_{3,3}. The subgraph of boost is non-planar
//      but not always minimal, it is then reduced by minimize_kuratowski.
//
// Both certificates can be checked independently of boost:
//  --- GRAPH_IsPlanarEmbedding: the rotation system defines an embedding of
//      every connected component in an orientable surface, whose faces are
//      the orbits of the darts under (v -> u) => (u -> w), w the successor of
//      v in the rotation at u. The embedding is planar if and only if Euler's
//      formula V - E + F = 2 holds for every component with an edge; since
//      V - E + F = 2 - 2g <= 2, it suffices to check the sum.
//  --- GRAPH_KuratowskiType: whether a set of edges of G is a subdivision of
//      K_5 or K_{3,3}. By Kuratowski's theorem, this proves non-planarity.
//
// The faces of an embedding are returned by GRAPH_PlanarFaces, as the
// cyclic sequences of the vertices met along their boundary walks.

// clang-format off
#include "Temp_common.h"
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <iterator>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>
// clang-format on

struct PlanarityCertificate {
  bool is_planar;
  // For a planar graph: the rotation system, rotation[v] being the cyclic
  // order of the neighbors of v.
  std::vector<std::vector<size_t>> rotation;
  // For a non-planar graph: the edges of a subdivision of K_5 or K_{3,3}.
  std::vector<std::pair<size_t, size_t>> kuratowski_edges;
};

// If the edges l_edge (edges of GR) form a subdivision of K_5 or K_{3,3},
// returns "K5" or "K33".
template <typename Tgr>
std::optional<std::string>
GRAPH_KuratowskiType(Tgr const &GR,
                     std::vector<std::pair<size_t, size_t>> const &l_edge) {
  size_t n = GR.GetNbVert();
  std::vector<std::vector<size_t>> adj(n);
  for (auto &e : l_edge) {
    size_t a = e.first, b = e.second;
    if (a >= n || b >= n || a == b)
      return {};
    auto const &l_adj = GR.Adjacency(a);
    if (std::find(l_adj.begin(), l_adj.end(), b) == l_adj.end())
      return {};
    if (std::find(adj[a].begin(), adj[a].end(), b) != adj[a].end())
      return {};
    adj[a].push_back(b);
    adj[b].push_back(a);
  }
  std::vector<size_t> l_branch;
  size_t n_deg2 = 0;
  for (size_t v = 0; v < n; v++) {
    size_t d = adj[v].size();
    if (d == 1)
      return {};
    if (d == 2)
      n_deg2++;
    if (d >= 3)
      l_branch.push_back(v);
  }
  size_t nb = l_branch.size();
  size_t deg_branch = (nb == 5) ? 4 : ((nb == 6) ? 3 : 0);
  if (deg_branch == 0)
    return {};
  std::vector<size_t> idx(n, nb);
  for (size_t i = 0; i < nb; i++) {
    if (adj[l_branch[i]].size() != deg_branch)
      return {};
    idx[l_branch[i]] = i;
  }
  // Follow the paths of degree 2 vertices between the branch vertices.
  std::vector<std::vector<size_t>> count(nb, std::vector<size_t>(nb, 0));
  std::vector<uint8_t> visited(n, 0);
  size_t n_visited = 0;
  for (size_t i = 0; i < nb; i++) {
    size_t b = l_branch[i];
    for (auto &u0 : adj[b]) {
      size_t prev = b, cur = u0;
      while (idx[cur] == nb) {
        if (!visited[cur]) {
          visited[cur] = 1;
          n_visited++;
        }
        size_t next = adj[cur][0] == prev ? adj[cur][1] : adj[cur][0];
        prev = cur;
        cur = next;
      }
      if (cur == b)
        return {};
      count[i][idx[cur]]++;
    }
  }
  // A cycle of degree 2 vertices, disjoint from the branch vertices.
  if (n_visited != n_deg2)
    return {};
  for (size_t i = 0; i < nb; i++)
    for (size_t j = 0; j < nb; j++)
      if (count[i][j] > 1)
        return {};
  if (nb == 5) // 5 vertices of degree 4, no multiple edge: K_5.
    return std::string("K5");
  // 6 vertices of degree 3, no multiple edge, bipartite: K_{3,3}.
  std::vector<int> color(nb, -1);
  color[0] = 0;
  std::vector<size_t> stack{0};
  while (!stack.empty()) {
    size_t i = stack.back();
    stack.pop_back();
    for (size_t j = 0; j < nb; j++)
      if (count[i][j] == 1) {
        if (color[j] == -1) {
          color[j] = 1 - color[i];
          stack.push_back(j);
        } else if (color[j] == color[i]) {
          return {};
        }
      }
  }
  for (size_t i = 0; i < nb; i++)
    if (color[i] == -1)
      return {};
  return std::string("K33");
}

// The Boyer-Myrvold test on the graph with n vertices and the edges l_edge.
inline bool planarity_test_edges(
    size_t n, std::vector<std::pair<size_t, size_t>> const &l_edge) {
  using Tboost =
      boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
                            boost::property<boost::vertex_index_t, int>>;
  Tboost g(n);
  for (auto &e : l_edge)
    boost::add_edge(e.first, e.second, g);
  return boost::boyer_myrvold_planarity_test(g);
}

// Removes the pendant vertices (degree 1) iteratively. It does not change
// the planarity.
inline std::vector<std::pair<size_t, size_t>>
prune_pendant(size_t n, std::vector<std::pair<size_t, size_t>> l_edge) {
  while (true) {
    std::vector<size_t> deg(n, 0);
    for (auto &e : l_edge) {
      deg[e.first]++;
      deg[e.second]++;
    }
    std::vector<std::pair<size_t, size_t>> l_keep;
    for (auto &e : l_edge)
      if (deg[e.first] > 1 && deg[e.second] > 1)
        l_keep.push_back(e);
    if (l_keep.size() == l_edge.size())
      return l_edge;
    l_edge = std::move(l_keep);
  }
}

// The subgraph returned by boost is non-planar but not always minimal (it
// may have pendant edges, or more branch vertices). A minimal non-planar
// subgraph is, by Kuratowski's theorem, a subdivision of K_5 or K_{3,3}. It
// is obtained so:
//  --- the pendant vertices are removed;
//  --- the paths whose interior vertices have degree 2 (the units) are
//      smoothed into single edges between the branch vertices (degree >= 3).
//      This does not change the planarity, nor do the units forming a loop
//      or parallel to a shorter one, which are dropped;
//  --- the units are removed while the smoothed graph stays non-planar, by
//      chunks of decreasing size, the last pass being unit by unit. Since
//      non-planarity is monotone, a unit needed once stays needed, so the
//      result is minimal. The tests are done on the smoothed graph with the
//      branch vertices only.
inline std::vector<std::pair<size_t, size_t>>
minimize_kuratowski(size_t n, std::vector<std::pair<size_t, size_t>> l_edge) {
  l_edge = prune_pendant(n, l_edge);
  std::vector<std::vector<std::pair<size_t, size_t>>> adj(n);
  for (size_t i = 0; i < l_edge.size(); i++) {
    adj[l_edge[i].first].push_back({l_edge[i].second, i});
    adj[l_edge[i].second].push_back({l_edge[i].first, i});
  }
  size_t miss = std::numeric_limits<size_t>::max();
  std::vector<size_t> idx(n, miss);
  size_t nb = 0;
  for (size_t v = 0; v < n; v++)
    if (adj[v].size() >= 3)
      idx[v] = nb++;
  // The units: (branch index, branch index, edges of the path).
  struct Unit {
    size_t a, b;
    std::vector<size_t> l_e;
  };
  std::vector<Unit> l_unit;
  std::vector<uint8_t> used(l_edge.size(), 0);
  for (size_t v = 0; v < n; v++) {
    if (idx[v] == miss)
      continue;
    for (auto &pr : adj[v]) {
      if (used[pr.second])
        continue;
      Unit u{idx[v], miss, {}};
      size_t cur = pr.first, e = pr.second;
      while (true) {
        used[e] = 1;
        u.l_e.push_back(e);
        if (idx[cur] != miss)
          break;
        auto const &l = adj[cur];
        size_t k = (l[0].second == e) ? 1 : 0;
        e = l[k].second;
        cur = l[k].first;
      }
      u.b = idx[cur];
      if (u.a == u.b)
        continue;
      if (u.a > u.b)
        std::swap(u.a, u.b);
      l_unit.push_back(std::move(u));
    }
  }
  // Keep the shortest unit for every pair of branch vertices.
  std::sort(l_unit.begin(), l_unit.end(), [](Unit const &x, Unit const &y) {
    if (x.a != y.a)
      return x.a < y.a;
    if (x.b != y.b)
      return x.b < y.b;
    return x.l_e.size() < y.l_e.size();
  });
  std::vector<Unit> l_simple;
  for (auto &u : l_unit)
    if (l_simple.empty() || l_simple.back().a != u.a ||
        l_simple.back().b != u.b)
      l_simple.push_back(std::move(u));
  std::vector<size_t> l_keep(l_simple.size());
  for (size_t i = 0; i < l_keep.size(); i++)
    l_keep[i] = i;
  auto is_nonplanar = [&](std::vector<size_t> const &l_u) -> bool {
    std::vector<std::pair<size_t, size_t>> l_red;
    for (auto &i : l_u)
      l_red.push_back({l_simple[i].a, l_simple[i].b});
    return !planarity_test_edges(nb, l_red);
  };
  size_t chunk = l_keep.size() / 2;
  while (true) {
    if (chunk == 0)
      chunk = 1;
    size_t pos = 0;
    while (pos < l_keep.size()) {
      size_t len = std::min(chunk, l_keep.size() - pos);
      std::vector<size_t> l_test(l_keep.begin(), l_keep.begin() + pos);
      l_test.insert(l_test.end(), l_keep.begin() + pos + len, l_keep.end());
      if (is_nonplanar(l_test))
        l_keep = std::move(l_test);
      else
        pos += len;
    }
    if (chunk == 1)
      break;
    chunk /= 2;
  }
  std::vector<std::pair<size_t, size_t>> l_ret;
  for (auto &i : l_keep)
    for (auto &e : l_simple[i].l_e)
      l_ret.push_back(l_edge[e]);
  std::sort(l_ret.begin(), l_ret.end());
  return l_ret;
}

template <typename Tgr>
PlanarityCertificate GRAPH_PlanarityCertificate(Tgr const &GR) {
  using Tboost =
      boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
                            boost::property<boost::vertex_index_t, int>,
                            boost::property<boost::edge_index_t, int>>;
  using Tedge = typename boost::graph_traits<Tboost>::edge_descriptor;
  size_t n = GR.GetNbVert();
  PlanarityCertificate cert{true, std::vector<std::vector<size_t>>(n), {}};
  if (n == 0)
    return cert;
  Tboost g(n);
  for (size_t v = 0; v < n; v++)
    for (auto &u : GR.Adjacency(v))
      if (v < u)
        boost::add_edge(v, u, g);
  auto e_index = boost::get(boost::edge_index, g);
  int e_count = 0;
  typename boost::graph_traits<Tboost>::edge_iterator ei, ei_end;
  for (boost::tie(ei, ei_end) = boost::edges(g); ei != ei_end; ++ei)
    boost::put(e_index, *ei, e_count++);
  std::vector<std::vector<Tedge>> embedding_storage(n);
  auto embedding = boost::make_iterator_property_map(
      embedding_storage.begin(), boost::get(boost::vertex_index, g));
  std::vector<Tedge> l_kuratowski;
  cert.is_planar = boost::boyer_myrvold_planarity_test(
      boost::boyer_myrvold_params::graph = g,
      boost::boyer_myrvold_params::embedding = embedding,
      boost::boyer_myrvold_params::kuratowski_subgraph =
          std::back_inserter(l_kuratowski));
  if (cert.is_planar) {
    for (size_t v = 0; v < n; v++)
      for (auto &e : embedding_storage[v]) {
        size_t a = boost::source(e, g), b = boost::target(e, g);
        cert.rotation[v].push_back(a == v ? b : a);
      }
  } else {
    cert.rotation.clear();
    for (auto &e : l_kuratowski) {
      size_t a = boost::source(e, g), b = boost::target(e, g);
      cert.kuratowski_edges.push_back({std::min(a, b), std::max(a, b)});
    }
    if (!GRAPH_KuratowskiType(GR, cert.kuratowski_edges))
      cert.kuratowski_edges = minimize_kuratowski(n, cert.kuratowski_edges);
  }
  return cert;
}

template <typename Tgr> bool GRAPH_IsPlanar(Tgr const &GR) {
  return GRAPH_PlanarityCertificate(GR).is_planar;
}

// The rotation system of a planar embedding, if the graph is planar.
template <typename Tgr>
std::optional<std::vector<std::vector<size_t>>>
GRAPH_FindPlanarEmbedding(Tgr const &GR) {
  PlanarityCertificate cert = GRAPH_PlanarityCertificate(GR);
  if (!cert.is_planar)
    return {};
  return cert.rotation;
}

// Whether rotation[v] is an ordering of the neighbors of v, for all v.
template <typename Tgr>
bool GRAPH_IsRotationSystem(Tgr const &GR,
                            std::vector<std::vector<size_t>> const &rotation) {
  size_t n = GR.GetNbVert();
  if (rotation.size() != n)
    return false;
  for (size_t v = 0; v < n; v++) {
    // Adjacency may return a copy: keep it before taking the iterators.
    auto const l_adj = GR.Adjacency(v);
    std::vector<size_t> l1(l_adj.begin(), l_adj.end());
    std::vector<size_t> l2 = rotation[v];
    std::sort(l1.begin(), l1.end());
    std::sort(l2.begin(), l2.end());
    if (l1 != l2)
      return false;
  }
  return true;
}

// The faces of the embedding given by a rotation system (checked by
// GRAPH_IsRotationSystem). The dart (v -> rotation[v][i]) is followed by the
// dart (u -> w), u = rotation[v][i] and w the successor of v in rotation[u].
// Each face is given by the sequence of the tails of its darts.
template <typename Tgr>
std::vector<std::vector<size_t>>
GRAPH_PlanarFaces(Tgr const &GR,
                  std::vector<std::vector<size_t>> const &rotation) {
  size_t n = GR.GetNbVert();
  std::vector<size_t> offset(n + 1, 0);
  for (size_t v = 0; v < n; v++)
    offset[v + 1] = offset[v] + rotation[v].size();
  // For every vertex u, the pairs (neighbor, position in rotation[u]),
  // sorted for the search of the position of v in rotation[u].
  std::vector<std::vector<std::pair<size_t, size_t>>> l_pos(n);
  for (size_t u = 0; u < n; u++) {
    for (size_t i = 0; i < rotation[u].size(); i++)
      l_pos[u].push_back({rotation[u][i], i});
    std::sort(l_pos[u].begin(), l_pos[u].end());
  }
  auto position = [&](size_t u, size_t v) -> size_t {
    auto it = std::lower_bound(
        l_pos[u].begin(), l_pos[u].end(),
        std::pair<size_t, size_t>{v, 0});
    return it->second;
  };
  std::vector<uint8_t> visited(offset[n], 0);
  std::vector<std::vector<size_t>> l_face;
  for (size_t v0 = 0; v0 < n; v0++)
    for (size_t i0 = 0; i0 < rotation[v0].size(); i0++) {
      if (visited[offset[v0] + i0])
        continue;
      std::vector<size_t> face;
      size_t v = v0, i = i0;
      while (!visited[offset[v] + i]) {
        visited[offset[v] + i] = 1;
        face.push_back(v);
        size_t u = rotation[v][i];
        size_t j = position(u, v);
        v = u;
        i = (j + 1) % rotation[u].size();
      }
      l_face.push_back(face);
    }
  return l_face;
}

// Whether the rotation system is a planar embedding of GR: the Euler formula
// V - E + F = 2 for every connected component having an edge.
template <typename Tgr>
bool GRAPH_IsPlanarEmbedding(Tgr const &GR,
                             std::vector<std::vector<size_t>> const &rotation) {
  if (!GRAPH_IsRotationSystem(GR, rotation))
    return false;
  size_t n = GR.GetNbVert();
  // The connected components with at least one edge.
  std::vector<uint8_t> seen(n, 0);
  size_t n_comp = 0, n_vert = 0, n_dart = 0;
  for (size_t s = 0; s < n; s++) {
    if (seen[s] || GR.Adjacency(s).size() == 0)
      continue;
    n_comp++;
    std::vector<size_t> stack{s};
    seen[s] = 1;
    while (!stack.empty()) {
      size_t v = stack.back();
      stack.pop_back();
      n_vert++;
      n_dart += GR.Adjacency(v).size();
      for (auto &u : GR.Adjacency(v))
        if (!seen[u]) {
          seen[u] = 1;
          stack.push_back(u);
        }
    }
  }
  size_t n_face = GRAPH_PlanarFaces(GR, rotation).size();
  // sum over the components of V - E + F, compared to 2 n_comp.
  return n_vert + n_face == 2 * n_comp + n_dart / 2;
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_PLANARITY_H_
// clang-format on
