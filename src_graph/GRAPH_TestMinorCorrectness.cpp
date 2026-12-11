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
// Every model returned is checked. The program exits with a non-zero
// status if any test fails.

// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
#include <random>
// clang-format on

using Tgr = GraphListAdj;
using Tedges = std::vector<std::pair<size_t, size_t>>;

Tedges get_edges(Tgr const &G) {
  Tedges l_edge;
  for (size_t v = 0; v < G.GetNbVert(); v++)
    for (auto &u : G.Adjacency(v))
      if (v < u)
        l_edge.push_back({v, u});
  return l_edge;
}

Tgr from_edges(size_t n, Tedges const &l_edge) {
  Tgr G(n);
  for (auto &e : l_edge) {
    G.AddAdjacent(e.first, e.second);
    G.AddAdjacent(e.second, e.first);
  }
  return G;
}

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

Tgr subdivide_all(Tgr const &G) {
  size_t n = G.GetNbVert();
  Tedges l_edge;
  for (auto &e : get_edges(G)) {
    l_edge.push_back({e.first, n});
    l_edge.push_back({n, e.second});
    n++;
  }
  return from_edges(n, l_edge);
}

Tgr relabel(Tgr const &G, std::mt19937 &rng) {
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

Tgr random_graph(size_t n, double p, std::mt19937 &rng) {
  std::uniform_real_distribution<double> unif(0, 1);
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      if (unif(rng) < p)
        l_edge.push_back({i, j});
  return from_edges(n, l_edge);
}

Tgr cycle_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    l_edge.push_back({i, (i + 1) % n});
  return from_edges(n, l_edge);
}

Tgr complete_graph(size_t n) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      l_edge.push_back({i, j});
  return from_edges(n, l_edge);
}

Tgr grid_graph(size_t a, size_t b) {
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

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "GRAPH_TestMinorCorrectness examples\n";
      std::cerr << "GRAPH_TestMinorCorrectness random [seed] [n_test]\n";
      std::cerr << "GRAPH_TestMinorCorrectness families [File1] ... [FileN]\n";
      return -1;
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
