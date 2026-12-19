// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
#include "GRAPH_MinorFamilies.h"
#include "GRAPH_Planarity.h"
// clang-format on

// Correctness tests of GRAPH_Planarity.h. Every answer comes with its
// certificate, checked independently of boost: a planar embedding by Euler's
// formula (GRAPH_IsPlanarEmbedding), a non-planar graph by a subdivision of
// K_5 or K_{3,3} (GRAPH_KuratowskiType). Moreover:
//  --- examples: graphs whose planarity is known;
//  --- random: small random graphs, compared with Wagner's theorem (planar
//      if and only if no minor K_5 or K_{3,3}), computed by GRAPH_Minor.h;
//  --- large: large planar graphs (relabeled triangulated grids, with some
//      edges removed), checked to be planar, with the triangulations having
//      the expected faces, and the triangulations of the sphere obtained by
//      closing the outer face, which plus any edge are not planar (a
//      triangulation is a maximal planar graph).

using namespace graph_minor_families;

int n_error = 0;

void check(bool ok, std::string const &name) {
  if (!ok) {
    std::cerr << "FAIL " << name << "\n";
    n_error++;
  }
}

// Computes the certificate, checks it and returns the planarity.
bool certified_planarity(Tgr const &G, std::string const &name) {
  PlanarityCertificate cert = GRAPH_PlanarityCertificate(G);
  if (cert.is_planar) {
    check(GRAPH_IsPlanarEmbedding(G, cert.rotation),
          name + ": the embedding is not planar");
    check(GRAPH_FindPlanarEmbedding(G).has_value(),
          name + ": GRAPH_FindPlanarEmbedding");
  } else {
    check(GRAPH_KuratowskiType(G, cert.kuratowski_edges).has_value(),
          name + ": not a Kuratowski subgraph");
    check(!GRAPH_FindPlanarEmbedding(G).has_value(),
          name + ": GRAPH_FindPlanarEmbedding");
  }
  check(GRAPH_IsPlanar(G) == cert.is_planar, name + ": GRAPH_IsPlanar");
  return cert.is_planar;
}

void expect(Tgr const &G, bool planar, std::string const &name) {
  bool res = certified_planarity(G, name);
  check(res == planar, name + ": wrong planarity");
  std::cerr << (res == planar ? "ok   " : "FAIL ") << name
            << " planar=" << res << "\n";
}

Tgr disjoint_union(Tgr const &G1, Tgr const &G2) {
  size_t n1 = G1.GetNbVert();
  Tedges l_edge = get_edges(G1);
  for (auto &e : get_edges(G2))
    l_edge.push_back({e.first + n1, e.second + n1});
  return from_edges(n1 + G2.GetNbVert(), l_edge);
}

void test_examples() {
  std::mt19937 rng(1);
  expect(Tgr(0), true, "empty graph");
  expect(Tgr(1), true, "K1");
  expect(Tgr(5), true, "5 isolated vertices");
  expect(complete_graph(2), true, "K2");
  expect(complete_graph(4), true, "K4");
  expect(complete_graph(5), false, "K5");
  expect(complete_graph(6), false, "K6");
  expect(complete_bipartite_graph(2, 10), true, "K2,10");
  expect(complete_bipartite_graph(3, 3), false, "K3,3");
  expect(complete_multipartite_graph({1, 1, 2, 2}), false, "K1,1,2,2");
  expect(complete_multipartite_graph({1, 1, 1, 3}), false, "K1,1,1,3");
  expect(complete_multipartite_graph({2, 2, 2}), true, "octahedron K2,2,2");
  expect(cycle_graph(10), true, "C10");
  expect(path_graph(10), true, "P10");
  expect(grid_graph(6, 7), true, "grid 6x7");
  expect(triangulated_grid(8, 9, rng), true, "triangulated grid 8x9");
  expect(hypercube_graph(3), true, "cube Q3");
  expect(hypercube_graph(4), false, "Q4");
  expect(prism_graph(7), true, "prism C7 x K2");
  expect(petersen_graph(), false, "Petersen");
  expect(wagner_graph(), false, "Wagner graph V8");
  expect(heawood_graph(), false, "Heawood");
  expect(toroidal_grid(5, 5), false, "toroidal grid 5x5");
  expect(random_maximal_outerplanar(30, rng), true, "maximal outerplanar");
  expect(add_apices(random_maximal_outerplanar(30, rng), 1), true,
         "maximal outerplanar plus an apex");
  expect(add_apices(cycle_graph(6), 2), false, "C6 plus two apices");
  expect(subdivide_all(complete_graph(5)), false, "subdivided K5");
  expect(subdivide_all(complete_bipartite_graph(3, 3)), false,
         "subdivided K3,3");
  expect(disjoint_union(complete_graph(4), cycle_graph(5)), true,
         "K4 + C5, disconnected");
  expect(disjoint_union(grid_graph(3, 3), complete_graph(5)), false,
         "grid 3x3 + K5, disconnected");
  expect(random_k5_minor_free(3, 1, 4, rng), false,
         "clique-sums with a Wagner graph");
  // The faces of the octahedron: 8 triangles.
  {
    Tgr G = complete_multipartite_graph({2, 2, 2});
    auto opt = GRAPH_FindPlanarEmbedding(G);
    bool ok = opt.has_value();
    if (ok) {
      auto l_face = GRAPH_PlanarFaces(G, *opt);
      ok = l_face.size() == 8;
      for (auto &face : l_face)
        if (face.size() != 3)
          ok = false;
    }
    check(ok, "octahedron: 8 triangular faces");
    std::cerr << (ok ? "ok   " : "FAIL ") << "octahedron: 8 triangular faces\n";
  }
  // A non-planar rotation system of K4 (genus 1) is rejected.
  {
    Tgr G = complete_graph(4);
    std::vector<std::vector<size_t>> rot{{1, 2, 3}, {0, 2, 3}, {0, 1, 3},
                                         {0, 1, 2}};
    bool ok = GRAPH_IsRotationSystem(G, rot) && !GRAPH_IsPlanarEmbedding(G, rot);
    check(ok, "K4: a toroidal rotation system is rejected");
    std::cerr << (ok ? "ok   " : "FAIL ")
              << "K4: a toroidal rotation system is rejected\n";
  }
  // Kuratowski subgraphs that are wrong are rejected.
  {
    Tgr G = complete_graph(6);
    Tedges l_k5 = get_edges(complete_graph(5));
    Tedges l_k5_minus = l_k5;
    l_k5_minus.pop_back();
    Tedges l_k6 = get_edges(G);
    Tedges l_k33 = get_edges(complete_bipartite_graph(3, 3));
    Tedges l_k33_minus = l_k33;
    l_k33_minus.pop_back();
    bool ok = GRAPH_KuratowskiType(G, l_k5) == std::string("K5") &&
              GRAPH_KuratowskiType(G, l_k33) == std::string("K33") &&
              !GRAPH_KuratowskiType(G, l_k5_minus) &&
              !GRAPH_KuratowskiType(G, l_k33_minus) &&
              !GRAPH_KuratowskiType(G, l_k6);
    check(ok, "Kuratowski subgraphs of K6");
    std::cerr << (ok ? "ok   " : "FAIL ") << "Kuratowski subgraphs of K6\n";
  }
}

void test_random(size_t seed, size_t n_iter) {
  std::mt19937 rng(seed);
  Tgr K5 = complete_graph(5);
  Tgr K33 = complete_bipartite_graph(3, 3);
  std::stringstream null_os;
  size_t n_planar = 0;
  for (size_t iter = 0; iter < n_iter; iter++) {
    size_t n = 1 + rng() % 11;
    double p = 0.15 + 0.6 * (rng() % 1000) / 1000.0;
    Tgr G = random_graph(n, p, rng);
    std::string name = "random seed=" + std::to_string(seed) +
                       " iter=" + std::to_string(iter);
    bool planar = certified_planarity(G, name);
    bool wagner = !GRAPH_FindMinorModel(G, K5, null_os).has_value() &&
                  !GRAPH_FindMinorModel(G, K33, null_os).has_value();
    null_os.str("");
    check(planar == wagner, name + ": disagreement with Wagner's theorem");
    if (planar)
      n_planar++;
  }
  std::cerr << "random seed=" << seed << ": " << n_iter << " graphs, "
            << n_planar << " planar\n";
}

void test_large(size_t seed, size_t n_iter) {
  std::mt19937 rng(seed);
  for (size_t iter = 0; iter < n_iter; iter++) {
    size_t a = 5 + rng() % 40, b = 5 + rng() % 40;
    Tgr T0 = triangulated_grid(a, b, rng);
    Tgr T = relabel(T0, rng);
    std::string name = "large seed=" + std::to_string(seed) +
                       " iter=" + std::to_string(iter) + " " +
                       std::to_string(a) + "x" + std::to_string(b);
    size_t n = T.GetNbVert();
    // The triangulated rectangle has 2(a-1)(b-1) triangles plus the outer
    // face (its embedding is not unique: the corners of degree 2 can move).
    {
      auto opt = GRAPH_FindPlanarEmbedding(T);
      bool ok = opt.has_value() && GRAPH_IsPlanarEmbedding(T, *opt) &&
                GRAPH_PlanarFaces(T, *opt).size() == 2 * (a - 1) * (b - 1) + 1;
      check(ok, name + ": faces of the triangulated grid");
    }
    // Removing edges keeps the planarity.
    Tedges l_edge = get_edges(T);
    Tedges l_sub;
    for (auto &e : l_edge)
      if (rng() % 3 != 0)
        l_sub.push_back(e);
    check(certified_planarity(from_edges(n, l_sub), name + " minus edges"),
          name + " minus edges: not planar");
    // Closing the outer face by a new vertex adjacent to the boundary of
    // the grid (vertex i * b + j) gives a triangulation of the sphere, which
    // is maximal planar: adding any edge makes it non-planar.
    Tedges l_closed = get_edges(T0);
    for (size_t i = 0; i < a; i++)
      for (size_t j = 0; j < b; j++)
        if (i == 0 || j == 0 || i + 1 == a || j + 1 == b)
          l_closed.push_back({i * b + j, n});
    l_closed = get_edges(relabel(from_edges(n + 1, l_closed), rng));
    Tgr S = from_edges(n + 1, l_closed);
    bool s_planar = certified_planarity(S, name + " closed");
    check(s_planar, name + " closed: not planar");
    if (s_planar) {
      size_t n_edge = l_closed.size();
      check(n_edge == 3 * (n + 1) - 6, name + " closed: not a triangulation");
      // A triangulation of the sphere is 3-connected, so its embedding is
      // unique and all its faces are triangles.
      auto opt = GRAPH_FindPlanarEmbedding(S);
      bool ok = opt.has_value();
      if (ok)
        for (auto &face : GRAPH_PlanarFaces(S, *opt))
          if (face.size() != 3)
            ok = false;
      check(ok, name + " closed: a face is not a triangle");
    }
    std::vector<std::vector<size_t>> adj(n + 1);
    for (auto &e : l_closed) {
      adj[e.first].push_back(e.second);
      adj[e.second].push_back(e.first);
    }
    size_t u = rng() % (n + 1), w = rng() % (n + 1);
    std::vector<size_t> l_adj = adj[u];
    if (u != w && std::find(l_adj.begin(), l_adj.end(), w) == l_adj.end()) {
      Tedges l_plus = l_closed;
      l_plus.push_back({u, w});
      check(!certified_planarity(from_edges(n + 1, l_plus), name + " plus"),
            name + " plus an edge: planar");
    }
  }
  std::cerr << "large seed=" << seed << ": " << n_iter << " instances\n";
}

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "This program is used as\n";
      std::cerr << "GRAPH_TestPlanarity examples\n";
      std::cerr << "GRAPH_TestPlanarity random [seed] [n_iter]\n";
      std::cerr << "GRAPH_TestPlanarity large [seed] [n_iter]\n";
      return -1;
    }
    std::string mode = argv[1];
    if (mode == "examples") {
      test_examples();
    } else if ((mode == "random" || mode == "large") && argc == 4) {
      size_t seed = ParseScalar<size_t>(argv[2]);
      size_t n_iter = ParseScalar<size_t>(argv[3]);
      if (mode == "random")
        test_random(seed, n_iter);
      else
        test_large(seed, n_iter);
    } else {
      std::cerr << "Wrong arguments\n";
      return -1;
    }
    if (n_error > 0) {
      std::cerr << n_error << " planarity test(s) FAILED\n";
      return 1;
    }
    std::cerr << "All the planarity tests passed\n";
  } catch (TerminalException const &e) {
    exit(e.eVal);
  }
}
