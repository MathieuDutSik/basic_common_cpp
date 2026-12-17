// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_MINORFAMILIES_H_
#define SRC_GRAPH_GRAPH_MINORFAMILIES_H_

// Families of graphs used to test and benchmark GRAPH_Minor.h.
//
// The graphs are of type GraphListAdj. The constructions are the classical
// ones of the books on graph minors and topological graph theory, see the
// test program GRAPH_TestMinorCorrectness.cpp (mode "literature") for the
// facts that they illustrate.

// clang-format off
#include "GRAPH_GraphicalBasic.h"
#include <algorithm>
#include <random>
#include <set>
#include <utility>
#include <vector>
// clang-format on

namespace graph_minor_families {

using Tgr = GraphListAdj;
using Tedges = std::vector<std::pair<size_t, size_t>>;

inline Tedges get_edges(Tgr const &G) {
  Tedges l_edge;
  for (size_t v = 0; v < G.GetNbVert(); v++)
    for (auto &u : G.Adjacency(v))
      if (v < u)
        l_edge.push_back({v, u});
  return l_edge;
}

// The loops are dropped and the multiple edges are merged.
inline Tgr from_edges(size_t n, Tedges const &l_edge) {
  std::set<std::pair<size_t, size_t>> set_edge;
  for (auto &e : l_edge)
    if (e.first != e.second)
      set_edge.insert(
          {std::min(e.first, e.second), std::max(e.first, e.second)});
  Tgr G(n);
  for (auto &e : set_edge) {
    G.AddAdjacent(e.first, e.second);
    G.AddAdjacent(e.second, e.first);
  }
  return G;
}

inline size_t nb_edge(Tgr const &G) { return get_edges(G).size(); }

inline Tgr path_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i + 1 < n; i++)
    l_edge.push_back({i, i + 1});
  return from_edges(n, l_edge);
}

inline Tgr cycle_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    l_edge.push_back({i, (i + 1) % n});
  return from_edges(n, l_edge);
}

inline Tgr complete_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      l_edge.push_back({i, j});
  return from_edges(n, l_edge);
}

inline Tgr complete_bipartite_graph(size_t a, size_t b) {
  Tedges l_edge;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++)
      l_edge.push_back({i, a + j});
  return from_edges(a + b, l_edge);
}

// The complete multipartite graph with parts of the given sizes.
inline Tgr complete_multipartite_graph(std::vector<size_t> const &l_size) {
  std::vector<size_t> part;
  for (size_t i = 0; i < l_size.size(); i++)
    for (size_t j = 0; j < l_size[i]; j++)
      part.push_back(i);
  Tedges l_edge;
  for (size_t u = 0; u < part.size(); u++)
    for (size_t v = u + 1; v < part.size(); v++)
      if (part[u] != part[v])
        l_edge.push_back({u, v});
  return from_edges(part.size(), l_edge);
}

inline Tgr grid_graph(size_t a, size_t b) {
  Tedges l_edge;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++) {
      size_t v = i * b + j;
      if (i + 1 < a)
        l_edge.push_back({v, v + b});
      if (j + 1 < b)
        l_edge.push_back({v, v + 1});
    }
  return from_edges(a * b, l_edge);
}

// The a x b grid with a diagonal in each square, its direction chosen at
// random. It is a planar triangulation of the rectangle.
inline Tgr triangulated_grid(size_t a, size_t b, std::mt19937 &rng) {
  Tedges l_edge = get_edges(grid_graph(a, b));
  for (size_t i = 0; i + 1 < a; i++)
    for (size_t j = 0; j + 1 < b; j++) {
      size_t v = i * b + j;
      if (rng() % 2 == 0)
        l_edge.push_back({v, v + b + 1});
      else
        l_edge.push_back({v + 1, v + b});
    }
  return from_edges(a * b, l_edge);
}

// The toroidal grid C_a x C_b (a, b >= 3). It is embedded in the torus.
inline Tgr toroidal_grid(size_t a, size_t b) {
  Tedges l_edge;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++) {
      size_t v = i * b + j;
      l_edge.push_back({v, ((i + 1) % a) * b + j});
      l_edge.push_back({v, i * b + (j + 1) % b});
    }
  return from_edges(a * b, l_edge);
}

// The quotient of the triangular lattice by a Z^2 of index a b: the
// toroidal grid with the diagonals (i, j) - (i + 1, j + 1). It is a
// triangulation of the torus, 6-regular for a, b >= 4.
inline Tgr triangulated_torus(size_t a, size_t b) {
  Tedges l_edge = get_edges(toroidal_grid(a, b));
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++)
      l_edge.push_back({i * b + j, ((i + 1) % a) * b + (j + 1) % b});
  return from_edges(a * b, l_edge);
}

inline Tgr hypercube_graph(size_t d) {
  size_t n = size_t(1) << d;
  Tedges l_edge;
  for (size_t v = 0; v < n; v++)
    for (size_t i = 0; i < d; i++) {
      size_t u = v ^ (size_t(1) << i);
      if (v < u)
        l_edge.push_back({v, u});
    }
  return from_edges(n, l_edge);
}

inline Tgr petersen_graph() {
  Tedges l_edge;
  for (size_t i = 0; i < 5; i++) {
    l_edge.push_back({i, (i + 1) % 5});
    l_edge.push_back({5 + i, 5 + (i + 2) % 5});
    l_edge.push_back({i, i + 5});
  }
  return from_edges(10, l_edge);
}

// The Moebius ladder on 2k vertices: the cycle C_{2k} with the k long
// diagonals. M_8 (k = 4) is the Wagner graph V_8.
inline Tgr mobius_ladder(size_t k) {
  Tedges l_edge = get_edges(cycle_graph(2 * k));
  for (size_t i = 0; i < k; i++)
    l_edge.push_back({i, i + k});
  return from_edges(2 * k, l_edge);
}

inline Tgr wagner_graph() { return mobius_ladder(4); }

// The prism C_n x K_2.
inline Tgr prism_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++) {
    l_edge.push_back({i, (i + 1) % n});
    l_edge.push_back({n + i, n + (i + 1) % n});
    l_edge.push_back({i, n + i});
  }
  return from_edges(2 * n, l_edge);
}

// The Heawood graph, incidence graph of the Fano plane: the cubic graph of
// girth 6 on 14 vertices, dual of the embedding of K_7 in the torus.
inline Tgr heawood_graph() {
  Tedges l_edge = get_edges(cycle_graph(14));
  for (size_t i = 0; i < 14; i += 2)
    l_edge.push_back({i, (i + 5) % 14});
  return from_edges(14, l_edge);
}

// The tree obtained by subdividing once every edge of the star K_{1,k}.
inline Tgr subdivided_star(size_t k) {
  Tedges l_edge;
  for (size_t i = 0; i < k; i++) {
    l_edge.push_back({0, 1 + 2 * i});
    l_edge.push_back({1 + 2 * i, 2 + 2 * i});
  }
  return from_edges(1 + 2 * k, l_edge);
}

// The Kneser graph K(n, k): the k-subsets of {0, ..., n-1}, adjacent if
// disjoint. Its chromatic number is n - 2k + 2 (Lovasz, 1978).
inline Tgr kneser_graph(size_t n, size_t k) {
  std::vector<size_t> l_mask;
  for (size_t m = 0; m < (size_t(1) << n); m++)
    if (static_cast<size_t>(__builtin_popcountll(m)) == k)
      l_mask.push_back(m);
  Tedges l_edge;
  for (size_t i = 0; i < l_mask.size(); i++)
    for (size_t j = i + 1; j < l_mask.size(); j++)
      if ((l_mask[i] & l_mask[j]) == 0)
        l_edge.push_back({i, j});
  return from_edges(l_mask.size(), l_edge);
}

// The Mycielskian of G: it has chromatic number chi(G) + 1 and the same
// clique number (if G has at least one edge).
inline Tgr mycielskian(Tgr const &G) {
  size_t n = G.GetNbVert();
  Tedges l_edge;
  for (auto &e : get_edges(G)) {
    l_edge.push_back(e);
    l_edge.push_back({e.first, n + e.second});
    l_edge.push_back({n + e.first, e.second});
  }
  for (size_t i = 0; i < n; i++)
    l_edge.push_back({n + i, 2 * n});
  return from_edges(2 * n + 1, l_edge);
}

// The Mycielski graph M_t: M_2 = K_2, M_3 = C_5, M_4 = Groetzsch graph. It
// is triangle-free of chromatic number t.
inline Tgr mycielski_graph(size_t t) {
  Tgr G = complete_graph(2);
  for (size_t i = 2; i < t; i++)
    G = mycielskian(G);
  return G;
}

// The lexicographic product G[H]: (g, h) ~ (g', h') if g ~ g', or g = g'
// and h ~ h'. The Catlin graph is C_5[K_3].
inline Tgr lexicographic_product(Tgr const &G, Tgr const &H) {
  size_t nH = H.GetNbVert();
  Tedges l_edge;
  for (size_t g = 0; g < G.GetNbVert(); g++)
    for (auto &e : get_edges(H))
      l_edge.push_back({g * nH + e.first, g * nH + e.second});
  for (auto &e : get_edges(G))
    for (size_t h1 = 0; h1 < nH; h1++)
      for (size_t h2 = 0; h2 < nH; h2++)
        l_edge.push_back({e.first * nH + h1, e.second * nH + h2});
  return from_edges(G.GetNbVert() * nH, l_edge);
}

// The cycle C_n in which every edge is replaced by two paths of length 2.
// The vertices 0, ..., n-1 have degree 4, the others degree 2.
inline Tgr doubled_cycle(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++) {
    size_t j = (i + 1) % n;
    l_edge.push_back({i, n + 2 * i});
    l_edge.push_back({n + 2 * i, j});
    l_edge.push_back({i, n + 2 * i + 1});
    l_edge.push_back({n + 2 * i + 1, j});
  }
  return from_edges(3 * n, l_edge);
}

// G with k new vertices adjacent to all the vertices and to each other.
inline Tgr add_apices(Tgr const &G, size_t k) {
  size_t n = G.GetNbVert();
  Tedges l_edge = get_edges(G);
  for (size_t a = n; a < n + k; a++) {
    for (size_t v = 0; v < a; v++)
      l_edge.push_back({v, a});
  }
  return from_edges(n + k, l_edge);
}

// The graph with every edge subdivided once.
inline Tgr subdivide_all(Tgr const &G) {
  size_t n = G.GetNbVert();
  Tedges l_edge;
  for (auto &e : get_edges(G)) {
    l_edge.push_back({e.first, n});
    l_edge.push_back({n, e.second});
    n++;
  }
  return from_edges(n, l_edge);
}

inline Tgr relabel(Tgr const &G, std::mt19937 &rng) {
  size_t n = G.GetNbVert();
  std::vector<size_t> sigma(n);
  for (size_t i = 0; i < n; i++)
    sigma[i] = i;
  std::shuffle(sigma.begin(), sigma.end(), rng);
  Tedges l_edge;
  for (auto &e : get_edges(G))
    l_edge.push_back({sigma[e.first], sigma[e.second]});
  return from_edges(n, l_edge);
}

inline Tgr random_graph(size_t n, double p, std::mt19937 &rng) {
  std::uniform_real_distribution<double> unif(0, 1);
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      if (unif(rng) < p)
        l_edge.push_back({i, j});
  return from_edges(n, l_edge);
}

// A random maximal outerplanar graph on n >= 3 vertices: starting from a
// triangle, a new vertex is repeatedly attached to the two ends of an edge
// of the outer cycle. All the maximal outerplanar graphs are obtained so.
inline Tgr random_maximal_outerplanar(size_t n, std::mt19937 &rng) {
  std::vector<size_t> outer{0, 1, 2};
  Tedges l_edge{{0, 1}, {1, 2}, {0, 2}};
  for (size_t v = 3; v < n; v++) {
    size_t pos = rng() % outer.size();
    size_t a = outer[pos], b = outer[(pos + 1) % outer.size()];
    l_edge.push_back({a, v});
    l_edge.push_back({b, v});
    outer.insert(outer.begin() + pos + 1, v);
  }
  return from_edges(n, l_edge);
}

// A random clique of size s (s <= 3) of G: a vertex, an edge or a
// triangle. Returns an empty vector if there is none.
inline std::vector<size_t> random_clique(Tgr const &G, size_t s,
                                         std::mt19937 &rng) {
  size_t n = G.GetNbVert();
  if (s == 1)
    return {static_cast<size_t>(rng() % n)};
  Tedges l_edge = get_edges(G);
  std::shuffle(l_edge.begin(), l_edge.end(), rng);
  for (auto &e : l_edge) {
    if (s == 2)
      return {e.first, e.second};
    std::vector<size_t> l_common;
    for (auto &u : G.Adjacency(e.first))
      for (auto &w : G.Adjacency(e.second))
        if (u == w)
          l_common.push_back(u);
    if (!l_common.empty())
      return {e.first, e.second, l_common[rng() % l_common.size()]};
  }
  return {};
}

// The clique-sum of G1 and G2 along the cliques c1 of G1 and c2 of G2 (of
// the same size): the vertex c2[i] of G2 is identified with the vertex c1[i]
// of G1. The edges of the clique are kept.
inline Tgr clique_sum(Tgr const &G1, Tgr const &G2,
                      std::vector<size_t> const &c1,
                      std::vector<size_t> const &c2) {
  size_t n1 = G1.GetNbVert(), n2 = G2.GetNbVert();
  std::vector<size_t> map(n2, n2 + n1);
  for (size_t i = 0; i < c2.size(); i++)
    map[c2[i]] = c1[i];
  size_t pos = n1;
  for (size_t v = 0; v < n2; v++)
    if (map[v] == n2 + n1)
      map[v] = pos++;
  Tedges l_edge = get_edges(G1);
  for (auto &e : get_edges(G2))
    l_edge.push_back({map[e.first], map[e.second]});
  return from_edges(pos, l_edge);
}

// A random clique-sum of the pieces: the pieces are glued one after the
// other, along a random clique of size min(s_max, size of the cliques
// available) of the current graph and of the new piece.
inline Tgr random_clique_sum(std::vector<Tgr> const &l_piece,
                             std::vector<size_t> const &l_size,
                             std::mt19937 &rng) {
  Tgr G = l_piece[0];
  for (size_t i = 1; i < l_piece.size(); i++) {
    size_t s = l_size[i];
    std::vector<size_t> c1 = random_clique(G, s, rng);
    std::vector<size_t> c2 = random_clique(l_piece[i], s, rng);
    while (c1.empty() || c2.empty()) {
      s--;
      c1 = random_clique(G, s, rng);
      c2 = random_clique(l_piece[i], s, rng);
    }
    G = clique_sum(G, l_piece[i], c1, c2);
  }
  return G;
}

// A random graph without K_5 minor: clique-sums along cliques of size <= 3
// of triangulated grids and of copies of the Wagner graph (Wagner, 1937).
// With n_wagner >= 1 it is not planar.
inline Tgr random_k5_minor_free(size_t n_grid, size_t n_wagner, size_t side,
                                std::mt19937 &rng) {
  std::vector<Tgr> l_piece;
  std::vector<size_t> l_size;
  for (size_t i = 0; i < n_grid + n_wagner; i++) {
    if (i < n_grid)
      l_piece.push_back(triangulated_grid(side, side, rng));
    else
      l_piece.push_back(wagner_graph());
    l_size.push_back(1 + rng() % 3);
  }
  std::shuffle(l_piece.begin() + 1, l_piece.end(), rng);
  return relabel(random_clique_sum(l_piece, l_size, rng), rng);
}

// A random graph without K_{3,3} minor: clique-sums along cliques of size
// <= 2 of triangulated grids and of copies of K_5 (Wagner, Hall). With
// n_k5 >= 1 it is not planar.
inline Tgr random_k33_minor_free(size_t n_grid, size_t n_k5, size_t side,
                                 std::mt19937 &rng) {
  std::vector<Tgr> l_piece;
  std::vector<size_t> l_size;
  for (size_t i = 0; i < n_grid + n_k5; i++) {
    if (i < n_grid)
      l_piece.push_back(triangulated_grid(side, side, rng));
    else
      l_piece.push_back(complete_graph(5));
    l_size.push_back(1 + rng() % 2);
  }
  std::shuffle(l_piece.begin() + 1, l_piece.end(), rng);
  return relabel(random_clique_sum(l_piece, l_size, rng), rng);
}

} // namespace graph_minor_families

// clang-format off
#endif  // SRC_GRAPH_GRAPH_MINORFAMILIES_H_
// clang-format on
