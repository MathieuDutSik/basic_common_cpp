// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_PFAFFIANORIENTATION_H_
#define SRC_GRAPH_GRAPH_PFAFFIANORIENTATION_H_

// Pfaffian orientations of planar graphs and the counting of their perfect
// matchings (e.g. the domino tilings) by a Pfaffian or a determinant.
//
// For an orientation D of G, let A_D be the skew-symmetric matrix with
// A_D(u, v) = 1 if u -> v is an arc, -1 if v -> u is an arc, 0 otherwise.
// Every perfect matching contributes +1 or -1 to Pf(A_D). The orientation is
// Pfaffian if all of them have the same sign, and then
//     #perfect matchings = |Pf(A_D)|.
//
// Kasteleyn's theorem: if, in a planar embedding, every bounded face has an
// odd number of edges oriented clockwise, the orientation is Pfaffian. The
// construction (GRAPH_PlanarPfaffianOrientation), per connected component:
//  --- a spanning tree is oriented arbitrarily;
//  --- the other edges form a spanning tree of the dual graph. One face is
//      chosen as the outer face (the root). A leaf face of the remaining
//      dual tree has a single edge not yet oriented, which is oriented so
//      that the face is odd, and the face is removed.
// The faces are the boundary walks of GRAPH_PlanarFaces, all traversed in
// the same rotational sense, and "clockwise" is "along the walk". An edge
// met twice by a walk (a bridge) counts once, as in the proof of the
// theorem. If the walks were counterclockwise, the orientation is the one
// of Kasteleyn for the mirror embedding, so it is Pfaffian too.
//
// For a bipartite graph with parts X and Y, A_D is, after reordering,
// [[0, B], [-B^T, 0]] with B(x, y) = A_D(x, y), and Pf(A_D) = +-det(B). So
// the count is |det(B)| (GRAPH_CountPerfectMatchingsPlanar), a determinant
// of half the size; this is the case of the domino tilings, the perfect
// matchings of the grid graph of a region (GRAPH_GridRegionGraph).

// clang-format off
#include "GRAPH_GraphicalBasic.h"
#include "GRAPH_Planarity.h"
#include "MAT_Matrix.h"
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>
// clang-format on

// The arcs (tail, head) of a Pfaffian orientation, one for every edge, if
// the graph is planar.
template <typename Tgr>
std::optional<std::vector<std::pair<size_t, size_t>>>
GRAPH_PlanarPfaffianOrientation(Tgr const &GR) {
  std::optional<std::vector<std::vector<size_t>>> opt =
      GRAPH_FindPlanarEmbedding(GR);
  if (!opt)
    return {};
  std::vector<std::vector<size_t>> const &rotation = *opt;
  size_t n = GR.GetNbVert();
  size_t miss = std::numeric_limits<size_t>::max();
  // The edges {a, b}, a < b.
  std::map<std::pair<size_t, size_t>, size_t> map_edge;
  std::vector<std::pair<size_t, size_t>> l_edge;
  for (size_t v = 0; v < n; v++)
    for (auto &u : rotation[v])
      if (v < u) {
        map_edge[{v, u}] = l_edge.size();
        l_edge.push_back({v, u});
      }
  auto get_edge = [&](size_t v, size_t u) -> size_t {
    return map_edge.at({std::min(v, u), std::max(v, u)});
  };
  size_t m = l_edge.size();
  // dir[e]: 0 not oriented, 1 for a -> b, 2 for b -> a.
  std::vector<int> dir(m, 0);
  // The spanning forest, oriented a -> b, and the components.
  std::vector<size_t> comp(n, miss);
  size_t n_comp = 0;
  for (size_t s = 0; s < n; s++) {
    if (comp[s] != miss)
      continue;
    comp[s] = n_comp;
    std::vector<size_t> l_stack{s};
    while (!l_stack.empty()) {
      size_t v = l_stack.back();
      l_stack.pop_back();
      for (auto &u : rotation[v])
        if (comp[u] == miss) {
          comp[u] = n_comp;
          dir[get_edge(v, u)] = 1;
          l_stack.push_back(u);
        }
    }
    n_comp++;
  }
  // The faces, with the two faces of every edge (from its two darts).
  std::vector<std::vector<size_t>> l_face = GRAPH_PlanarFaces(GR, rotation);
  size_t nf = l_face.size();
  std::vector<size_t> face_ab(m, miss), face_ba(m, miss);
  std::vector<size_t> n_unset(nf, 0);
  for (size_t f = 0; f < nf; f++) {
    std::vector<size_t> const &face = l_face[f];
    for (size_t i = 0; i < face.size(); i++) {
      size_t v = face[i], u = face[(i + 1) % face.size()];
      size_t e = get_edge(v, u);
      if (v < u)
        face_ab[e] = f;
      else
        face_ba[e] = f;
      if (dir[e] == 0)
        n_unset[f]++;
    }
  }
  // The root (outer) face of every component: the first one.
  std::vector<uint8_t> is_root(nf, 0);
  std::vector<uint8_t> comp_has_root(n_comp, 0);
  for (size_t f = 0; f < nf; f++) {
    size_t c = comp[l_face[f][0]];
    if (!comp_has_root[c]) {
      comp_has_root[c] = 1;
      is_root[f] = 1;
    }
  }
  std::vector<size_t> l_queue;
  for (size_t f = 0; f < nf; f++)
    if (!is_root[f] && n_unset[f] == 1)
      l_queue.push_back(f);
  while (!l_queue.empty()) {
    size_t f = l_queue.back();
    l_queue.pop_back();
    if (n_unset[f] != 1)
      continue;
    std::vector<size_t> const &face = l_face[f];
    size_t n_agree = 0;
    size_t v_unset = miss, u_unset = miss;
    for (size_t i = 0; i < face.size(); i++) {
      size_t v = face[i], u = face[(i + 1) % face.size()];
      size_t e = get_edge(v, u);
      if (dir[e] == 0) {
        v_unset = v;
        u_unset = u;
      } else {
        // The dart v -> u is along the arc.
        bool along = (v < u) ? (dir[e] == 1) : (dir[e] == 2);
        if (along)
          n_agree++;
      }
    }
    size_t e = get_edge(v_unset, u_unset);
    // The new arc is along the dart if and only if n_agree is even.
    bool along = n_agree % 2 == 0;
    if (v_unset < u_unset)
      dir[e] = along ? 1 : 2;
    else
      dir[e] = along ? 2 : 1;
    n_unset[f] = 0;
    size_t g = (face_ab[e] == f) ? face_ba[e] : face_ab[e];
    n_unset[g]--;
    if (!is_root[g] && n_unset[g] == 1)
      l_queue.push_back(g);
  }
  std::vector<std::pair<size_t, size_t>> l_arc;
  for (size_t e = 0; e < m; e++) {
    if (dir[e] == 0) {
      std::cerr << "GRAPH_PlanarPfaffianOrientation: an edge is not oriented\n";
      throw TerminalException{1};
    }
    if (dir[e] == 1)
      l_arc.push_back(l_edge[e]);
    else
      l_arc.push_back({l_edge[e].second, l_edge[e].first});
  }
  return l_arc;
}

// The skew-symmetric matrix A_D of an orientation.
template <typename T>
MyMatrix<T>
GRAPH_SkewAdjacencyMatrix(size_t n,
                          std::vector<std::pair<size_t, size_t>> const &l_arc) {
  MyMatrix<T> A = ZeroMatrix<T>(n, n);
  for (auto &arc : l_arc) {
    A(arc.first, arc.second) = T(1);
    A(arc.second, arc.first) = T(-1);
  }
  return A;
}

// A 2-coloring of the graph, if it is bipartite.
template <typename Tgr>
std::optional<std::vector<int>> GRAPH_Bipartition(Tgr const &GR) {
  size_t n = GR.GetNbVert();
  std::vector<int> color(n, -1);
  for (size_t s = 0; s < n; s++) {
    if (color[s] != -1)
      continue;
    color[s] = 0;
    std::vector<size_t> l_stack{s};
    while (!l_stack.empty()) {
      size_t v = l_stack.back();
      l_stack.pop_back();
      for (auto &u : GR.Adjacency(v)) {
        if (color[u] == -1) {
          color[u] = 1 - color[v];
          l_stack.push_back(u);
        } else if (color[u] == color[v]) {
          return {};
        }
      }
    }
  }
  return color;
}

// For a bipartite planar graph with parts of equal size, the matrix B of
// the header comment (rows: the color 0, columns: the color 1, in the order
// of the vertices) for the Pfaffian orientation l_arc: Pf(A_D) = +-det(B).
template <typename T, typename Tgr>
MyMatrix<T>
GRAPH_KasteleynBipartiteMatrix(Tgr const &GR, std::vector<int> const &color,
                               std::vector<std::pair<size_t, size_t>> const &l_arc) {
  size_t n = GR.GetNbVert();
  std::vector<size_t> pos(n);
  size_t n_x = 0, n_y = 0;
  for (size_t v = 0; v < n; v++)
    pos[v] = (color[v] == 0) ? n_x++ : n_y++;
  if (n_x != n_y) {
    std::cerr << "GRAPH_KasteleynBipartiteMatrix: the parts have different "
                 "sizes\n";
    throw TerminalException{1};
  }
  MyMatrix<T> B = ZeroMatrix<T>(n_x, n_x);
  for (auto &arc : l_arc) {
    size_t t = arc.first, h = arc.second;
    if (color[t] == 0)
      B(pos[t], pos[h]) = T(1);
    else
      B(pos[h], pos[t]) = T(-1);
  }
  return B;
}

// The number of perfect matchings of a planar graph, computed as |det(B)|
// for a bipartite graph and as |Pf(A_D)| otherwise. Returns nothing if the
// graph is not planar.
template <typename T, typename Tgr>
std::optional<T> GRAPH_CountPerfectMatchingsPlanar(Tgr const &GR) {
  std::optional<std::vector<std::pair<size_t, size_t>>> opt =
      GRAPH_PlanarPfaffianOrientation(GR);
  if (!opt)
    return {};
  size_t n = GR.GetNbVert();
  if (n % 2 == 1)
    return T(0);
  std::optional<std::vector<int>> opt_color = GRAPH_Bipartition(GR);
  T result;
  if (opt_color) {
    size_t n_x = 0;
    for (auto &c : *opt_color)
      if (c == 0)
        n_x++;
    if (2 * n_x != n)
      return T(0);
    result = DeterminantMat(GRAPH_KasteleynBipartiteMatrix<T>(GR, *opt_color, *opt));
  } else {
    MyMatrix<T> A = GRAPH_SkewAdjacencyMatrix<T>(n, *opt);
    result = PfaffianMat(A);
  }
  if (result < 0)
    result = -result;
  return result;
}

// The grid graph of a region: the vertices are the cells (the true entries
// of l_row, row by row), adjacent when they share a side. Its perfect
// matchings are the domino tilings of the region.
inline GraphListAdj
GRAPH_GridRegionGraph(std::vector<std::vector<uint8_t>> const &l_row) {
  size_t miss = std::numeric_limits<size_t>::max();
  std::vector<std::vector<size_t>> idx;
  size_t n = 0;
  for (auto &row : l_row) {
    std::vector<size_t> l_idx(row.size(), miss);
    for (size_t j = 0; j < row.size(); j++)
      if (row[j])
        l_idx[j] = n++;
    idx.push_back(l_idx);
  }
  std::vector<std::pair<size_t, size_t>> l_edge;
  for (size_t i = 0; i < idx.size(); i++)
    for (size_t j = 0; j < idx[i].size(); j++) {
      if (idx[i][j] == miss)
        continue;
      if (j + 1 < idx[i].size() && idx[i][j + 1] != miss)
        l_edge.push_back({idx[i][j], idx[i][j + 1]});
      if (i + 1 < idx.size() && j < idx[i + 1].size() &&
          idx[i + 1][j] != miss)
        l_edge.push_back({idx[i][j], idx[i + 1][j]});
    }
  return GraphListAdj(l_edge, n);
}

// The a x b rectangle.
inline GraphListAdj GRAPH_RectangleGridGraph(size_t a, size_t b) {
  std::vector<std::vector<uint8_t>> l_row(a, std::vector<uint8_t>(b, 1));
  return GRAPH_GridRegionGraph(l_row);
}

// The region drawn by lines of characters: '#', 'X', 'x' or '1' is a cell,
// any other character is not.
inline std::vector<std::vector<uint8_t>>
GRAPH_ReadRegion(std::istream &is) {
  std::vector<std::vector<uint8_t>> l_row;
  std::string line;
  while (std::getline(is, line)) {
    std::vector<uint8_t> row;
    for (char c : line)
      row.push_back((c == '#' || c == 'X' || c == 'x' || c == '1') ? 1 : 0);
    l_row.push_back(row);
  }
  return l_row;
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_PFAFFIANORIENTATION_H_
// clang-format on
