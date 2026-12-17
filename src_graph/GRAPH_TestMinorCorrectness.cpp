// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// Correctness tests of GRAPH_Minor.h (minors, induced minors and
// topological minors).
//
// GRAPH_TestMinorCorrectness examples
//   Small instances with known answers, among them the doctests of
//   Graph.minor and Graph.topological_minor in SageMath and facts on cycles,
//   chordal graphs, subdivisions and stars.
//
// GRAPH_TestMinorCorrectness random [seed] [n_test]
//   Random small graphs, compared with a brute force enumeration (of all the
//   labelings for minors, of the branch vertices and paths for topological
//   minors). Also checks the invariance under relabeling, that an induced
//   or topological minor is a minor, and that topological minors and minors
//   coincide when the maximum degree of H is at most 3.
//
// GRAPH_TestMinorCorrectness families [File1] ... [FileN]
//   The graphs X_1, ..., X_N are a family of minor-minimal graphs for a
//   minor-closed property (e.g. the 35 forbidden minors of the projective
//   plane). Then:
//   * X_i is a minor, an induced minor and a topological minor of a
//     relabeling of X_i and of the graph X_i with all the edges subdivided;
//   * X_i is not a minor of X_j for i != j;
//   * X_i - e and X_i / e do not contain any X_j as a minor.
//
// GRAPH_TestMinorCorrectness literature
//   Instances whose answers come from theorems of the books and papers on
//   graph minors: Kuratowski and Wagner, the K_5-minor-free and
//   K_{3,3}-minor-free clique-sums, Hadwiger numbers of K_{a,b}, Hadwiger
//   and Hajos for small t (Mycielski, Kneser and Catlin graphs), apex
//   graphs, graphs on the torus, outerplanar graphs, grids, the antichain
//   of doubled cycles for topological minors, and the excluded minors of
//   treewidth 3, of outerplanarity and of pathwidth 1.
//
// With the last argument --no-shortcuts, the shortcuts of GRAPH_Minor.h
// before the constraint search (subgraph search, rejections by
// outerplanarity and by apex number) are disabled, so that the constraint
// search itself is tested.
//
// Every model returned is checked. The program exits with a non-zero
// status if any test fails.

// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
#include "GRAPH_MinorFamilies.h"
#include <chrono>
#include <random>
// clang-format on

using namespace graph_minor_families;

Tgr delete_edge(Tgr const &G, size_t i_edge) {
  Tedges l_edge = get_edges(G);
  l_edge.erase(l_edge.begin() + i_edge);
  return from_edges(G.GetNbVert(), l_edge);
}

Tgr contract_edge(Tgr const &G, size_t i_edge) {
  Tedges l_edge = get_edges(G);
  size_t a = l_edge[i_edge].first, b = l_edge[i_edge].second;
  auto f = [&](size_t x) -> size_t {
    size_t y = (x == b) ? a : x;
    return (y > b) ? y - 1 : y;
  };
  std::set<std::pair<size_t, size_t>> set_edge;
  for (auto &e : l_edge) {
    size_t x = f(e.first), y = f(e.second);
    if (x != y)
      set_edge.insert({std::min(x, y), std::max(x, y)});
  }
  Tedges l_edge_contr(set_edge.begin(), set_edge.end());
  return from_edges(G.GetNbVert() - 1, l_edge_contr);
}

// Random chordal graph: each new vertex is joined to a clique of the
// previous ones (a perfect elimination ordering in reverse).
Tgr random_chordal_graph(size_t n, std::mt19937 &rng) {
  std::vector<std::set<size_t>> adj(n);
  Tedges l_edge;
  for (size_t v = 1; v < n; v++) {
    size_t a = rng() % v;
    std::vector<size_t> clique{a};
    for (auto &u : adj[a])
      if (rng() % 2 == 0) {
        bool ok = true;
        for (auto &w : clique)
          if (adj[u].count(w) == 0)
            ok = false;
        if (ok)
          clique.push_back(u);
      }
    for (auto &u : clique) {
      adj[u].insert(v);
      adj[v].insert(u);
      l_edge.push_back({u, v});
    }
  }
  return from_edges(n, l_edge);
}

struct Tester {
  std::ostringstream os;
  size_t n_call = 0;
  size_t n_fail = 0;

  // Returns the answer, and checks it against expected (-1: no check).
  bool check(Tgr const &G, Tgr const &H, bool induced, int expected,
             std::string const &what) {
    n_call++;
    std::optional<std::vector<size_t>> opt =
        induced ? GRAPH_FindInducedMinorModel(G, H, os)
                : GRAPH_FindMinorModel(G, H, os);
    if (opt) {
      bool is_correct = induced ? GRAPH_IsInducedMinorModel(G, H, *opt)
                                : GRAPH_IsMinorModel(G, H, *opt);
      if (!is_correct) {
        std::cerr << "FAIL: incorrect model for " << what
                  << " induced=" << induced << "\n";
        n_fail++;
      }
    }
    bool result = opt.has_value();
    if (expected != -1 && result != static_cast<bool>(expected)) {
      std::cerr << "FAIL: " << what << " induced=" << induced
                << " result=" << result << " expected=" << expected << "\n";
      n_fail++;
    }
    return result;
  }

  bool check_topo(Tgr const &G, Tgr const &H, int expected,
                  std::string const &what) {
    n_call++;
    std::optional<TopologicalMinorModel> opt =
        GRAPH_FindTopologicalMinorModel(G, H, os);
    if (opt && !GRAPH_IsTopologicalMinorModel(G, H, *opt)) {
      std::cerr << "FAIL: incorrect topological model for " << what << "\n";
      n_fail++;
    }
    bool result = opt.has_value();
    if (expected != -1 && result != static_cast<bool>(expected)) {
      std::cerr << "FAIL: " << what << " topological result=" << result
                << " expected=" << expected << "\n";
      n_fail++;
    }
    return result;
  }
};

size_t max_degree(Tgr const &G) {
  size_t d = 0;
  for (size_t v = 0; v < G.GetNbVert(); v++)
    d = std::max(d, G.Adjacency(v).size());
  return d;
}

// Brute force for topological minors: all the injective maps of V(H) into
// V(G), then all the simple paths for the edges of H, one after the other.
bool brute_force_topo(Tgr const &G, Tgr const &H) {
  size_t n = G.GetNbVert(), k = H.GetNbVert();
  if (k > n)
    return false;
  Tedges l_edge_H = get_edges(H);
  std::vector<size_t> phi(k);
  std::vector<uint8_t> used(n, 0);
  std::function<bool(size_t)> route = [&](size_t ie) -> bool {
    if (ie == l_edge_H.size())
      return true;
    size_t src = phi[l_edge_H[ie].first], dst = phi[l_edge_H[ie].second];
    std::function<bool(size_t)> dfs = [&](size_t v) -> bool {
      for (auto &u : G.Adjacency(v)) {
        if (u == dst && route(ie + 1))
          return true;
        if (used[u])
          continue;
        used[u] = 1;
        if (dfs(u))
          return true;
        used[u] = 0;
      }
      return false;
    };
    return dfs(src);
  };
  std::function<bool(size_t)> place = [&](size_t h) -> bool {
    if (h == k)
      return route(0);
    for (size_t v = 0; v < n; v++) {
      if (used[v])
        continue;
      used[v] = 1;
      phi[h] = v;
      if (place(h + 1))
        return true;
      used[v] = 0;
    }
    return false;
  };
  return place(0);
}

bool brute_force(Tgr const &G, Tgr const &H, bool induced) {
  size_t n = G.GetNbVert(), k = H.GetNbVert();
  std::vector<size_t> lab(n, 0); // the value k means unused
  std::vector<size_t> model(n);
  while (true) {
    for (size_t i = 0; i < n; i++)
      model[i] = (lab[i] == k) ? graph_minor::MINOR_UNUSED : lab[i];
    bool is_model = induced ? GRAPH_IsInducedMinorModel(G, H, model)
                            : GRAPH_IsMinorModel(G, H, model);
    if (is_model)
      return true;
    size_t i = 0;
    while (i < n && lab[i] == k) {
      lab[i] = 0;
      i++;
    }
    if (i == n)
      return false;
    lab[i]++;
  }
}

void test_examples(Tester &tester) {
  std::mt19937 rng(42);
  Tgr K3 = complete_graph(3), K4 = complete_graph(4), K5 = complete_graph(5);
  Tedges l_k33;
  for (size_t i = 0; i < 3; i++)
    for (size_t j = 3; j < 6; j++)
      l_k33.push_back({i, j});
  Tgr K33 = from_edges(6, l_k33);
  Tedges l_pet;
  for (size_t i = 0; i < 5; i++) {
    l_pet.push_back({i, (i + 1) % 5});
    l_pet.push_back({5 + i, 5 + (i + 2) % 5});
    l_pet.push_back({i, i + 5});
  }
  Tgr Petersen = from_edges(10, l_pet);
  // SageMath doctests of Graph.minor
  tester.check(grid_graph(4, 4), K4, false, 1, "K4 in grid 4x4");
  tester.check(Petersen, K5, false, 1, "K5 in Petersen");
  tester.check(Petersen, K33, false, 1, "K33 in Petersen");
  Tedges l_tree;
  for (size_t v = 1; v < 20; v++)
    l_tree.push_back({rng() % v, v});
  tester.check(from_edges(20, l_tree), K3, false, 0, "K3 in a tree");
  for (size_t iter = 0; iter < 10; iter++) {
    Tedges l_edge = get_edges(cycle_graph(6));
    size_t n = 6;
    size_t n_add = 10 + rng() % 21;
    for (size_t i = 0; i < n_add; i++) {
      l_edge.push_back({rng() % 6, n});
      n++;
    }
    tester.check(from_edges(n, l_edge), cycle_graph(5), true, 1,
                 "induced C5 in C6 with pendant vertices");
  }
  Tgr G1 = from_edges(
      7, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}, {3, 5}, {4, 5}, {6, 5}});
  Tgr star = from_edges(5, {{0, 1}, {0, 2}, {0, 3}, {0, 4}});
  Tgr path5 = from_edges(5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}});
  tester.check(G1, star, false, 1, "K_{1,4} in G1");
  tester.check(G1, star, true, 0, "K_{1,4} in G1");
  tester.check(G1, path5, true, 1, "P5 in G1");
  // Cycles: C_a is an (induced) minor of C_b iff a <= b.
  for (size_t a = 3; a <= 8; a++)
    for (size_t b = 3; b <= 8; b++)
      for (bool induced : {false, true})
        tester.check(cycle_graph(b), cycle_graph(a), induced, a <= b,
                     "C" + std::to_string(a) + " in C" + std::to_string(b));
  // Chordal graphs have no induced minor C_4 (induced subgraphs and
  // contractions of chordal graphs are chordal), while most of them have
  // C_4 as a minor.
  size_t n_c4_minor = 0;
  for (size_t iter = 0; iter < 20; iter++) {
    Tgr G = random_chordal_graph(12 + iter / 2, rng);
    tester.check(G, cycle_graph(4), true, 0, "induced C4 in chordal");
    if (tester.check(G, cycle_graph(4), false, -1, "C4 in chordal"))
      n_c4_minor++;
  }
  std::cerr << "chordal graphs with a C4 minor: " << n_c4_minor << " / 20\n";
  // SageMath doctests of Graph.topological_minor
  tester.check_topo(Petersen, K4, 1, "topological K4 in Petersen");
  tester.check_topo(Petersen, K33, 1, "topological K33 in Petersen");
  tester.check_topo(from_edges(20, l_tree), K3, 0, "topological K3 in tree");
  // Petersen has a minor K5 but no topological minor K5 (it is cubic).
  tester.check_topo(Petersen, K5, 0, "topological K5 in Petersen");
  for (size_t kk = 4; kk <= 7; kk++) {
    Tgr Kk = complete_graph(kk);
    tester.check_topo(subdivide_all(Kk), Kk, 1,
                      "topological K" + std::to_string(kk) + " in subdivision");
    tester.check_topo(delete_edge(subdivide_all(Kk), 0), Kk, 0,
                      "topological K" + std::to_string(kk) +
                          " in subdivision minus an edge");
  }
  // K_{1,4} is a topological minor iff there is a vertex of degree >= 4.
  for (size_t iter = 0; iter < 30; iter++) {
    Tgr G = random_graph(8 + iter % 10, 0.1 + 0.02 * (iter % 10), rng);
    tester.check_topo(G, star, max_degree(G) >= 4, "topological K_{1,4}");
  }
  // K_n: minors and induced minors coincide.
  tester.check(Petersen, K5, true, 1, "induced K5 in Petersen");
  tester.check(grid_graph(4, 4), K4, true, 1, "induced K4 in grid 4x4");
  tester.check(grid_graph(6, 6), K5, true, 0, "induced K5 in grid 6x6");
}

void test_random(Tester &tester, size_t seed, size_t n_test) {
  std::mt19937 rng(seed);
  for (size_t i_test = 0; i_test < n_test; i_test++) {
    size_t n = 1 + rng() % 6;
    size_t k = rng() % 5;
    double p = (rng() % 100) / 100.0, q = (rng() % 100) / 100.0;
    Tgr G = random_graph(n, p, rng);
    Tgr H = random_graph(k, q, rng);
    std::string what = "random test " + std::to_string(i_test);
    bool res_minor = false, res_induced = false;
    for (bool induced : {false, true}) {
      bool expected = brute_force(G, H, induced);
      tester.check(G, H, induced, expected, what);
      tester.check(relabel(G, rng), relabel(H, rng), induced, expected,
                   what + " (relabeled)");
      (induced ? res_induced : res_minor) = expected;
    }
    if (res_induced && !res_minor) {
      std::cerr << "FAIL: induced minor but not minor in " << what << "\n";
      tester.n_fail++;
    }
    bool expected_topo = brute_force_topo(G, H);
    tester.check_topo(G, H, expected_topo, what);
    tester.check_topo(relabel(G, rng), relabel(H, rng), expected_topo,
                      what + " (relabeled)");
    if (expected_topo && !res_minor) {
      std::cerr << "FAIL: topological minor but not minor in " << what << "\n";
      tester.n_fail++;
    }
  }
  // Topological minors with a vertex of degree 4 in H, where the conversion
  // from a minor model can fail and the dedicated search is used.
  for (size_t i_test = 0; i_test < n_test / 4; i_test++) {
    size_t n = 5 + rng() % 4;
    Tgr G = random_graph(n, 0.4 + (rng() % 50) / 100.0, rng);
    Tedges l_edge_H{{0, 1}, {0, 2}, {0, 3}, {0, 4}};
    for (size_t i = 1; i < 5; i++)
      for (size_t j = i + 1; j < 5; j++)
        if (rng() % 2 == 0)
          l_edge_H.push_back({i, j});
    Tgr H = from_edges(5, l_edge_H);
    std::string what = "random degree 4 test " + std::to_string(i_test);
    bool expected = brute_force_topo(G, H);
    tester.check_topo(G, H, expected, what);
    tester.check_topo(relabel(G, rng), relabel(H, rng), expected,
                      what + " (relabeled)");
  }
  // Larger graphs: only the invariance under relabeling, and the fact that
  // for complete graphs H the two notions coincide.
  for (size_t i_test = 0; i_test < n_test / 5; i_test++) {
    size_t n = 8 + rng() % 8;
    size_t k = 3 + rng() % 4;
    Tgr G = random_graph(n, 0.15 + (rng() % 40) / 100.0, rng);
    Tgr H = random_graph(k, 0.3 + (rng() % 70) / 100.0, rng);
    std::string what = "larger random test " + std::to_string(i_test);
    for (bool induced : {false, true}) {
      bool res = tester.check(G, H, induced, -1, what);
      tester.check(relabel(G, rng), relabel(H, rng), induced, res,
                   what + " (relabeled)");
    }
    Tgr Kk = complete_graph(k);
    bool res = tester.check(G, Kk, false, -1, what + " complete");
    tester.check(G, Kk, true, res, what + " complete");
    // Topological minors: invariance, a topological minor is a minor, and
    // the two notions coincide if the maximum degree of H is at most 3.
    bool res_minor = tester.check(G, H, false, -1, what);
    bool res_topo = tester.check_topo(G, H, -1, what);
    tester.check_topo(relabel(G, rng), relabel(H, rng), res_topo,
                      what + " (relabeled)");
    if (res_topo && !res_minor) {
      std::cerr << "FAIL: topological minor but not minor in " << what << "\n";
      tester.n_fail++;
    }
    if (max_degree(H) <= 3 && res_topo != res_minor) {
      std::cerr << "FAIL: max degree 3 but topological != minor in " << what
                << "\n";
      tester.n_fail++;
    }
  }
}

void test_families(Tester &tester, std::vector<Tgr> const &l_graph) {
  std::mt19937 rng(1);
  size_t n_graph = l_graph.size();
  for (size_t i = 0; i < n_graph; i++) {
    std::string si = std::to_string(i);
    for (bool induced : {false, true}) {
      tester.check(relabel(l_graph[i], rng), l_graph[i], induced, 1,
                   "X" + si + " in relabeled X" + si);
      tester.check(subdivide_all(l_graph[i]), l_graph[i], induced, 1,
                   "X" + si + " in subdivided X" + si);
    }
    tester.check_topo(relabel(l_graph[i], rng), l_graph[i], 1,
                      "X" + si + " in relabeled X" + si);
    tester.check_topo(subdivide_all(l_graph[i]), l_graph[i], 1,
                      "X" + si + " in subdivided X" + si);
  }
  for (size_t i = 0; i < n_graph; i++)
    for (size_t j = 0; j < n_graph; j++)
      if (i != j)
        tester.check(l_graph[j], l_graph[i], false, 0,
                     "X" + std::to_string(i) + " in X" + std::to_string(j));
  for (size_t i = 0; i < n_graph; i++) {
    size_t n_edge = get_edges(l_graph[i]).size();
    for (size_t i_edge = 0; i_edge < n_edge; i_edge++) {
      Tgr G_del = delete_edge(l_graph[i], i_edge);
      Tgr G_con = contract_edge(l_graph[i], i_edge);
      for (size_t j = 0; j < n_graph; j++) {
        std::string what = "X" + std::to_string(j) + " in X" +
                           std::to_string(i) + " edge " +
                           std::to_string(i_edge);
        tester.check(G_del, l_graph[j], false, 0, what + " deleted");
        tester.check(G_con, l_graph[j], false, 0, what + " contracted");
      }
    }
  }
}

bool is_planar(Tgr const &G) {
  return graph_minor::is_planar(graph_minor::to_simple_graph(G));
}

// Tests whose answers come from theorems of the literature on graph minors
// and topological graph theory. The references are the books
//   [D]   Z. Dvorak, Graph minors: theory and applications, 2025,
//   [NO]  J. Nesetril, P. Ossona de Mendez, Sparsity, 2012,
//   [CFK] M. Cygan et al., Parameterized algorithms, 2015,
//   [GT]  J. L. Gross, T. W. Tucker, Topological graph theory, 1987,
// and the papers cited below. The sizes are chosen so that the whole runs
// in a few seconds. Harder instances of the same families are in the
// benchmark GRAPH_BenchMinor.
void test_literature(Tester &tester) {
  std::mt19937 rng(7);
  auto time_start = std::chrono::steady_clock::now();
  auto end_section = [&](std::string const &name) -> void {
    auto time_end = std::chrono::steady_clock::now();
    std::chrono::duration<double> dur = time_end - time_start;
    std::cerr << "literature: " << name << " time=" << dur.count() << "s\n";
    time_start = time_end;
  };
  Tgr K33 = complete_bipartite_graph(3, 3), K5 = complete_graph(5);
  // (1) Kuratowski and Wagner [GT, Section 1.4], [D, Chapter 1]: G is
  // planar iff it has no minor K_5, K_{3,3}, iff it has no topological
  // minor K_5, K_{3,3}.
  for (size_t a = 3; a <= 6; a++)
    for (size_t b = a; b <= 6; b++) {
      Tgr G = relabel(triangulated_grid(a, b, rng), rng);
      std::string what = "triangulated grid " + std::to_string(a) + "x" +
                         std::to_string(b);
      tester.check(G, K5, false, 0, "K5 in planar " + what);
      tester.check(G, K33, false, 0, "K33 in planar " + what);
    }
  size_t n_nonplanar = 0;
  for (size_t iter = 0; iter < 60; iter++) {
    Tgr G = random_graph(7 + iter % 6, 0.3 + 0.03 * (iter % 7), rng);
    bool planar = is_planar(G);
    std::string what = "Kuratowski random " + std::to_string(iter);
    bool m5 = tester.check(G, K5, false, -1, what + " K5");
    bool m33 = tester.check(G, K33, false, -1, what + " K33");
    bool t5 = tester.check_topo(G, K5, -1, what + " K5");
    bool t33 = tester.check_topo(G, K33, -1, what + " K33");
    if (!planar)
      n_nonplanar++;
    if ((m5 || m33) == planar || (t5 || t33) == planar) {
      std::cerr << "FAIL: Wagner or Kuratowski theorem for " << what
                << " planar=" << planar << "\n";
      tester.n_fail++;
    }
  }
  std::cerr << "Kuratowski: non-planar random graphs: " << n_nonplanar
            << " / 60\n";
  // Cubic non-planar graphs contain a subdivision of K_{3,3} but none of
  // K_5 (all branch vertices of K_5 have degree 4).
  std::vector<std::pair<std::string, Tgr>> l_cubic{
      {"Petersen", petersen_graph()},
      {"Heawood", heawood_graph()},
      {"Wagner V8", wagner_graph()}};
  for (size_t k = 3; k <= 7; k++)
    l_cubic.push_back(
        {"Moebius ladder M" + std::to_string(2 * k), mobius_ladder(k)});
  for (auto &[name, G] : l_cubic) {
    tester.check_topo(G, K33, 1, "topological K33 in " + name);
    tester.check_topo(G, K5, 0, "topological K5 in " + name);
  }
  end_section("Kuratowski and Wagner");
  // (2) Wagner (1937): the graphs without K_5 minor are the clique-sums
  // along cliques of size <= 3 of planar graphs and of V_8. Hall (1943):
  // the graphs without K_{3,3} minor are the clique-sums along cliques of
  // size <= 2 of planar graphs and of K_5. In both cases, a clique-sum G of
  // G_1 and G_2 along a clique S contains H as a minor only if G_1 or G_2
  // does: the branch sets avoiding S are all on the same side since H - S'
  // is connected for |S'| <= |S|, and the parts on the other side can be
  // replaced by the edges of S. A non-planar graph without K_5 minor has a
  // K_{3,3} minor, and conversely.
  tester.check(wagner_graph(), K5, false, 0, "K5 in V8");
  for (size_t iter = 0; iter < 6; iter++) {
    std::string what = " clique-sum " + std::to_string(iter);
    Tgr G5 = random_k5_minor_free(1 + iter % 3, 1 + iter % 2, 3, rng);
    tester.check(G5, K5, false, 0, "K5 in K5-minor-free" + what);
    tester.check(G5, K33, false, 1, "K33 in K5-minor-free" + what);
    Tgr G33 = random_k33_minor_free(1 + iter % 2, 1, 3, rng);
    tester.check(G33, K33, false, 0, "K33 in K33-minor-free" + what);
    tester.check(G33, K5, false, 1, "K5 in K33-minor-free" + what);
  }
  end_section("clique-sums");
  // (3) The Hadwiger number of K_{a,b} with a <= b is a + 1. A K_{a+1}
  // model: a - 1 edges a_i b_i, and the vertices a_a and b_a. Upper bound:
  // a branch set with at least 2 vertices contains a vertex of each side,
  // and two branch sets {x}, {y} with x, y on the same side are not
  // adjacent. So there are at most a - s_A branch sets of size >= 2 (s_A
  // the number of singletons in the side of size a) and s_A + s_B <= 2.
  for (size_t a = 1; a <= 5; a++)
    for (size_t b = a; b <= a + 3; b++) {
      Tgr G = complete_bipartite_graph(a, b);
      std::string what =
          "in K_{" + std::to_string(a) + "," + std::to_string(b) + "}";
      tester.check(G, complete_graph(a + 1), false, 1,
                   "K" + std::to_string(a + 1) + " " + what);
      tester.check(G, complete_graph(a + 2), false, 0,
                   "K" + std::to_string(a + 2) + " " + what);
    }
  end_section("Hadwiger numbers of K_{a,b}");
  // (4) Hadwiger's conjecture holds for t <= 6: a graph of chromatic
  // number >= t has a K_t minor (Wagner 1937 for t = 5, Robertson, Seymour
  // and Thomas 1993 for t = 6). Hajos' conjecture holds for t <= 4 (Dirac
  // 1952): chromatic number >= 4 implies a topological K_4. It fails for
  // t >= 7 (Catlin 1979): C_5[K_3] has chromatic number 8 (15 vertices,
  // independence number 2) but no topological minor K_8.
  // The Mycielski graphs M_t are triangle-free of chromatic number t, and
  // the Kneser graph K(n, k) has chromatic number n - 2k + 2 (Lovasz).
  tester.check(mycielski_graph(4), complete_graph(4), false, 1, "K4 in M4");
  tester.check_topo(mycielski_graph(4), complete_graph(4), 1,
                    "topological K4 in Groetzsch graph M4");
  tester.check(mycielski_graph(5), complete_graph(5), false, 1, "K5 in M5");
  tester.check(mycielski_graph(6), complete_graph(6), false, 1, "K6 in M6");
  tester.check(kneser_graph(7, 2), complete_graph(5), false, 1,
               "K5 in Kneser K(7,2)");
  tester.check(kneser_graph(8, 2), complete_graph(6), false, 1,
               "K6 in Kneser K(8,2)");
  tester.check(kneser_graph(9, 3), complete_graph(5), false, 1,
               "K5 in Kneser K(9,3)");
  Tgr Catlin = lexicographic_product(cycle_graph(5), complete_graph(3));
  tester.check(Catlin, complete_graph(6), false, 1, "K6 in Catlin graph");
  tester.check_topo(Catlin, complete_graph(8), 0,
                    "topological K8 in Catlin graph");
  end_section("Hadwiger and Hajos");
  // (5) Apex graphs. If G is planar and A is a set of k apices, then G + A
  // has no K_{5+k} minor (removing the at most k branch sets meeting A
  // leaves a K_5 model in G). It has a K_{4+k} minor if the treewidth of
  // G is at least 3 (the graphs of treewidth <= 2 are the graphs without
  // K_4 minor), e.g. for G containing the 3x3 grid. The apex graphs are
  // linklessly embeddable, so they contain no graph of the Petersen family
  // (Robertson, Seymour and Thomas 1995), among them K_6 and K_{3,3,1}.
  for (size_t k = 1; k <= 2; k++) {
    Tgr G = relabel(add_apices(triangulated_grid(3, 3, rng), k), rng);
    std::string what = " in " + std::to_string(k) + "-apex grid 3x3";
    tester.check(G, complete_graph(4 + k), false, 1,
                 "K" + std::to_string(4 + k) + what);
    tester.check(G, complete_graph(5 + k), false, 0,
                 "K" + std::to_string(5 + k) + what);
  }
  tester.check(add_apices(triangulated_grid(3, 3, rng), 1),
               complete_multipartite_graph({3, 3, 1}), false, 0,
               "K_{3,3,1} in apex grid 3x3");
  end_section("apex graphs");
  // (6) Graphs on the torus [GT, Chapter 4]. The genus is minor monotone,
  // and genus(K_n) = ceil((n-3)(n-4)/12) (Ringel and Youngs), genus(K_{m,n})
  // = ceil((m-2)(n-2)/4) (Ringel). So K_8, K_{3,7} and K_{4,5}, of genus 2,
  // are not minors of the toroidal grids C_a x C_b, nor of the
  // triangulations of the torus. The toroidal grids are not planar for a,
  // b >= 3, so they have a K_5 or K_{3,3} minor.
  for (size_t a = 3; a <= 4; a++) {
    Tgr G = toroidal_grid(3, a);
    std::string what = " in toroidal grid 3x" + std::to_string(a);
    tester.check(G, complete_graph(8), false, 0, "K8" + what);
    tester.check(G, complete_bipartite_graph(3, 7), false, 0, "K37" + what);
    bool m5 = tester.check(G, K5, false, -1, "K5" + what);
    bool m33 = tester.check(G, K33, false, -1, "K33" + what);
    if (!m5 && !m33) {
      std::cerr << "FAIL: no K5 nor K33 minor" << what << "\n";
      tester.n_fail++;
    }
  }
  tester.check(toroidal_grid(3, 3), complete_bipartite_graph(4, 5), false, 0,
               "K45 in toroidal grid 3x3");
  end_section("torus");
  // (7) Outerplanar graphs (Chartrand and Harary 1967): G is outerplanar
  // iff it has no K_4 and no K_{2,3} minor. Adding an edge to a maximal
  // outerplanar graph gives a graph that is not outerplanar.
  Tgr K4 = complete_graph(4), K23 = complete_bipartite_graph(2, 3);
  for (size_t n = 6; n <= 14; n++) {
    Tgr G = random_maximal_outerplanar(n, rng);
    std::string what = " in maximal outerplanar " + std::to_string(n);
    tester.check(G, K4, false, 0, "K4" + what);
    tester.check(G, K23, false, 0, "K23" + what);
    Tedges l_edge = get_edges(G);
    std::pair<size_t, size_t> e_new;
    do {
      size_t u = rng() % n, v = rng() % n;
      e_new = {std::min(u, v), std::max(u, v)};
    } while (e_new.first == e_new.second ||
             std::count(l_edge.begin(), l_edge.end(), e_new) > 0);
    l_edge.push_back(e_new);
    Tgr G2 = from_edges(n, l_edge);
    bool m4 = tester.check(G2, K4, false, -1, "K4" + what + " plus an edge");
    bool m23 =
        tester.check(G2, K23, false, -1, "K23" + what + " plus an edge");
    if (!m4 && !m23) {
      std::cerr << "FAIL: no K4 nor K23 minor" << what << " plus an edge\n";
      tester.n_fail++;
    }
  }
  end_section("outerplanar");
  // (8) Grids [CFK, Chapter 7], [D, Chapter 2]: the k x k grid has
  // treewidth k, so it is a minor (or a topological minor) of the m x m
  // grid iff k <= m. The positive cases are subgraphs, but they are not
  // easy for the search: the 4x4 grid in the 5x5 grid, and the topological
  // 3x3 grid in the 5x5 grid are in the benchmark.
  for (size_t k = 2; k <= 5; k++)
    for (size_t m = 2; m <= 5; m++) {
      if (k <= m && m == 5 && k >= 3)
        continue;
      std::string what =
          "grid " + std::to_string(k) + " in grid " + std::to_string(m);
      tester.check(grid_graph(m, m), grid_graph(k, k), false, k <= m, what);
      tester.check_topo(grid_graph(m, m), grid_graph(k, k), k <= m, what);
    }
  end_section("grids");
  // (9) The topological minor relation is not a well-quasi-order: the
  // doubled cycles D_n (C_n with every edge replaced by two paths of length
  // 2) form an antichain. D_n is a minor of D_m iff n <= m. It is a
  // topological minor iff n = m: the n branch vertices of degree 4 are
  // vertices of degree 4 of D_m and cut its cycle into n arcs. Each of the
  // 2n paths lies in one arc, an arc carries at most 2 paths, and at most 1
  // if it contains a vertex of degree 4 that is not a branch vertex, which
  // happens for n < m.
  for (size_t n = 3; n <= 5; n++)
    for (size_t m = 3; m <= 5; m++) {
      std::string what =
          "doubled cycle " + std::to_string(n) + " in " + std::to_string(m);
      tester.check(doubled_cycle(m), doubled_cycle(n), false, n <= m, what);
      tester.check_topo(doubled_cycle(m), doubled_cycle(n), n == m, what);
    }
  end_section("doubled cycles");
  // (10) Families of minor-minimal excluded minors:
  //   * treewidth <= 3: K_5, the octahedron K_{2,2,2}, the pentagonal prism
  //     and V_8 (Arnborg, Proskurowski and Corneil 1990; Satyanarayana and
  //     Tung 1990);
  //   * outerplanar: K_4 and K_{2,3};
  //   * planar: K_5 and K_{3,3};
  //   * pathwidth <= 1 (the forests of caterpillars): K_3 and the
  //     subdivision of K_{1,3}.
  test_families(tester, {K5, complete_multipartite_graph({2, 2, 2}),
                         prism_graph(5), wagner_graph()});
  test_families(tester, {K4, K23});
  test_families(tester, {K5, K33});
  test_families(tester, {complete_graph(3), subdivided_star(3)});
  end_section("excluded minor families");
}

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "GRAPH_TestMinorCorrectness examples\n";
      std::cerr << "GRAPH_TestMinorCorrectness random [seed] [n_test]\n";
      std::cerr << "GRAPH_TestMinorCorrectness families [File1] ... [FileN]\n";
      std::cerr << "GRAPH_TestMinorCorrectness literature\n";
      std::cerr << "with an optional last argument --no-shortcuts\n";
      return -1;
    }
    if (std::string(argv[argc - 1]) == "--no-shortcuts") {
      graph_minor::minor_shortcuts = false;
      argc--;
      std::cerr << "The shortcuts before the constraint search are disabled\n";
    }
    std::string mode = argv[1];
    Tester tester;
    if (mode == "examples") {
      test_examples(tester);
    } else if (mode == "random") {
      if (argc != 4) {
        std::cerr << "GRAPH_TestMinorCorrectness random [seed] [n_test]\n";
        return -1;
      }
      size_t seed = ParseScalar<size_t>(argv[2]);
      size_t n_test = ParseScalar<size_t>(argv[3]);
      test_random(tester, seed, n_test);
    } else if (mode == "families") {
      std::vector<Tgr> l_graph;
      for (int i = 2; i < argc; i++)
        l_graph.push_back(GRAPH_ReadFile<Tgr>(argv[i]));
      test_families(tester, l_graph);
    } else if (mode == "literature") {
      test_literature(tester);
    } else {
      std::cerr << "Unknown mode " << mode << "\n";
      return -1;
    }
    std::cerr << "mode=" << mode << " n_call=" << tester.n_call
              << " n_fail=" << tester.n_fail << "\n";
    if (tester.n_fail > 0) {
      std::cerr << "Some tests failed\n";
      return 1;
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
