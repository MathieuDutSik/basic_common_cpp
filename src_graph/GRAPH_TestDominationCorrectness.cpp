// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// Correctness tests of GRAPH_Domination.h (minimum dominating sets).
//
// GRAPH_TestDominationCorrectness examples
//   Graphs with known domination numbers: the doctests of
//   Graph.dominating_set in SageMath, paths, cycles, grids, hypercubes,
//   complete (bipartite) graphs, total and distance-k domination.
//
// GRAPH_TestDominationCorrectness random [seed] [n_test]
//   Random small graphs and random set cover instances, compared with a
//   brute force enumeration of the subsets, for the usual, total and
//   distance-k dominations. Also checks the invariance under relabeling and
//   the additivity on disjoint unions.
//
// Every solution returned is checked. The program exits with a non-zero
// status if any test fails.

// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Domination.h"
#include <random>
// clang-format on

using Tgr = GraphListAdj;
using Tedges = std::vector<std::pair<size_t, size_t>>;

Tgr from_edges(size_t n, Tedges const &l_edge) {
  Tgr G(n);
  for (auto &e : l_edge) {
    G.AddAdjacent(e.first, e.second);
    G.AddAdjacent(e.second, e.first);
  }
  return G;
}

Tedges get_edges(Tgr const &G) {
  Tedges l_edge;
  for (size_t v = 0; v < G.GetNbVert(); v++)
    for (auto &u : G.Adjacency(v))
      if (v < u)
        l_edge.push_back({v, u});
  return l_edge;
}

Tgr path_graph(size_t n) {
  Tedges l;
  for (size_t i = 0; i + 1 < n; i++)
    l.push_back({i, i + 1});
  return from_edges(n, l);
}

Tgr cycle_graph(size_t n) {
  Tedges l;
  for (size_t i = 0; i < n; i++)
    l.push_back({i, (i + 1) % n});
  return from_edges(n, l);
}

Tgr complete_graph(size_t n) {
  Tedges l;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      l.push_back({i, j});
  return from_edges(n, l);
}

Tgr complete_bipartite(size_t a, size_t b) {
  Tedges l;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++)
      l.push_back({i, a + j});
  return from_edges(a + b, l);
}

Tgr grid_graph(size_t a, size_t b) {
  Tedges l;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++) {
      size_t v = i * b + j;
      if (i + 1 < a)
        l.push_back({v, v + b});
      if (j + 1 < b)
        l.push_back({v, v + 1});
    }
  return from_edges(a * b, l);
}

Tgr hypercube(size_t d) {
  size_t n = size_t(1) << d;
  Tedges l;
  for (size_t v = 0; v < n; v++)
    for (size_t b = 0; b < d; b++)
      if (v < (v ^ (size_t(1) << b)))
        l.push_back({v, v ^ (size_t(1) << b)});
  return from_edges(n, l);
}

// Cubic graph from its LCF notation: a Hamiltonian cycle plus the chords
// i -- i + l[i mod |l|].
Tgr lcf_graph(size_t n, std::vector<int> const &l) {
  Tedges l_edge;
  for (size_t i = 0; i < n; i++) {
    l_edge.push_back({i, (i + 1) % n});
    int j = (static_cast<int>(i) + l[i % l.size()] + static_cast<int>(n)) %
            static_cast<int>(n);
    if (static_cast<int>(i) < j)
      l_edge.push_back({i, static_cast<size_t>(j)});
  }
  return from_edges(n, l_edge);
}

Tgr petersen_graph() {
  Tedges l;
  for (size_t i = 0; i < 5; i++) {
    l.push_back({i, (i + 1) % 5});
    l.push_back({5 + i, 5 + (i + 2) % 5});
    l.push_back({i, i + 5});
  }
  return from_edges(10, l);
}

Tgr disjoint_union(Tgr const &A, Tgr const &B) {
  size_t na = A.GetNbVert();
  Tedges l = get_edges(A);
  for (auto &e : get_edges(B))
    l.push_back({na + e.first, na + e.second});
  return from_edges(na + B.GetNbVert(), l);
}

// Minimum set cover by enumeration of the subsets (n_set <= 20).
std::optional<size_t>
brute_force_set_cover(graph_domination::SetCoverInstance const &I) {
  size_t n_set = I.n_set;
  std::vector<uint64_t> mask(n_set, 0);
  for (size_t s = 0; s < n_set; s++)
    for (auto &e : I.set_elems[s])
      mask[s] |= uint64_t(1) << e;
  uint64_t full = I.n_elem == 64 ? ~uint64_t(0)
                                 : (uint64_t(1) << I.n_elem) - 1;
  std::optional<size_t> best;
  for (uint64_t sub = 0; sub < (uint64_t(1) << n_set); sub++) {
    size_t sz = std::popcount(sub);
    if (best && sz >= *best)
      continue;
    uint64_t cov = 0;
    for (size_t s = 0; s < n_set; s++)
      if (sub & (uint64_t(1) << s))
        cov |= mask[s];
    if (cov == full)
      best = sz;
  }
  return best;
}

struct Tester {
  size_t n_test = 0;
  size_t n_fail = 0;

  // Computes the minimum dominating set, checks it, and returns its size
  // (std::nullopt if there is none).
  std::optional<size_t> compute(Tgr const &G, DominationType const &type,
                                std::string const &name) {
    std::optional<std::vector<size_t>> opt =
        GRAPH_MinimumDominatingSet(G, type, std::cerr);
    if (opt && !GRAPH_IsDominatingSet(G, *opt, type)) {
      std::cerr << "FAIL: " << name << " the set is not dominating\n";
      n_fail++;
    }
    if (!opt)
      return {};
    return opt->size();
  }
  void check(Tgr const &G, DominationType const &type,
             std::optional<size_t> const &expected, std::string const &name) {
    n_test++;
    std::optional<size_t> res = compute(G, type, name);
    if (res != expected) {
      std::cerr << "FAIL: " << name << " distance=" << type.distance
                << " total=" << type.total << " expected=";
      if (expected)
        std::cerr << *expected;
      else
        std::cerr << "none";
      std::cerr << " got=";
      if (res)
        std::cerr << *res;
      else
        std::cerr << "none";
      std::cerr << "\n";
      n_fail++;
    }
  }
  void check(Tgr const &G, size_t expected, std::string const &name) {
    check(G, DominationType(), expected, name);
  }
};

DominationType dom_type(size_t distance, bool total) {
  DominationType type;
  type.distance = distance;
  type.total = total;
  return type;
}

size_t ceil_div(size_t a, size_t b) { return (a + b - 1) / b; }

// Total domination number of the paths and cycles with n >= 3 vertices.
size_t total_path_cycle(size_t n) { return n / 2 + ceil_div(n, 4) - n / 4; }

void test_examples(Tester &T) {
  // Doctests of SageMath.
  T.check(lcf_graph(18, {5, 7, -7, 7, -7, -5}), 5, "Pappus");
  {
    Tgr stars = disjoint_union(complete_bipartite(1, 5),
                               complete_bipartite(1, 5));
    Tedges l = get_edges(stars);
    l.push_back({0, 6});
    T.check(from_edges(12, l), 2, "two stars");
  }
  Tgr P = petersen_graph();
  T.check(P, dom_type(1, true), 4, "Petersen total");
  T.check(path_graph(3), 1, "P3");
  T.check(P, dom_type(0, false), 10, "Petersen distance 0");
  T.check(P, dom_type(1, false), 3, "Petersen distance 1");
  T.check(P, dom_type(2, false), 1, "Petersen distance 2");
  T.check(path_graph(5), dom_type(0, false), 5, "P5 distance 0");
  T.check(path_graph(5), dom_type(1, false), 2, "P5 distance 1");
  T.check(path_graph(5), dom_type(2, false), 1, "P5 distance 2");
  // Heawood graph.
  T.check(lcf_graph(14, {5, -5}), 4, "Heawood");
  // Paths and cycles.
  for (size_t n = 1; n <= 40; n++) {
    for (size_t k = 1; k <= 4; k++) {
      T.check(path_graph(n), dom_type(k, false), ceil_div(n, 2 * k + 1),
              "path " + std::to_string(n));
      if (n >= 3)
        T.check(cycle_graph(n), dom_type(k, false), ceil_div(n, 2 * k + 1),
                "cycle " + std::to_string(n));
    }
    if (n >= 3) {
      T.check(path_graph(n), dom_type(1, true), total_path_cycle(n),
              "path total " + std::to_string(n));
      T.check(cycle_graph(n), dom_type(1, true), total_path_cycle(n),
              "cycle total " + std::to_string(n));
    }
  }
  // Complete graphs and complete bipartite graphs.
  for (size_t n = 1; n <= 8; n++) {
    T.check(complete_graph(n), 1, "K_" + std::to_string(n));
    T.check(complete_graph(n), dom_type(1, true),
            n == 1 ? std::optional<size_t>() : std::optional<size_t>(2),
            "K_" + std::to_string(n) + " total");
    for (size_t m = 1; m <= n; m++) {
      std::string name =
          "K_{" + std::to_string(m) + "," + std::to_string(n) + "}";
      T.check(complete_bipartite(m, n), m == 1 ? 1 : 2, name);
      T.check(complete_bipartite(m, n), dom_type(1, true), 2, name + " total");
    }
  }
  // Grids (Goncalves, Pinlou, Rao, Thomasse, 2011, OEIS A104519).
  std::vector<size_t> l_grid{1, 2, 3, 4, 7, 10, 12, 16, 20, 24};
  for (size_t a = 1; a <= l_grid.size(); a++)
    T.check(grid_graph(a, a), l_grid[a - 1], "grid " + std::to_string(a));
  // Grids 2 x n: floor((n + 2) / 2).
  for (size_t n = 1; n <= 20; n++)
    T.check(grid_graph(2, n), (n + 2) / 2, "grid 2x" + std::to_string(n));
  // Hypercubes (OEIS A000983).
  std::vector<size_t> l_cube{1, 2, 2, 4, 7, 12, 16};
  for (size_t d = 1; d <= l_cube.size(); d++)
    T.check(hypercube(d), l_cube[d - 1], "Q_" + std::to_string(d));
  // Isolated vertices: no total dominating set.
  T.check(Tgr(3), dom_type(1, true), {}, "empty graph total");
  T.check(Tgr(3), 3, "empty graph");
  T.check(Tgr(0), 0, "null graph");
  T.check(disjoint_union(P, Tgr(1)), dom_type(1, true), {},
          "Petersen + K1 total");
}

Tgr random_graph(std::mt19937 &rng, size_t n, double p) {
  std::uniform_real_distribution<double> dist(0, 1);
  Tedges l;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      if (dist(rng) < p)
        l.push_back({i, j});
  return from_edges(n, l);
}

Tgr relabel(std::mt19937 &rng, Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<size_t> perm(n);
  for (size_t i = 0; i < n; i++)
    perm[i] = i;
  std::shuffle(perm.begin(), perm.end(), rng);
  Tedges l;
  for (auto &e : get_edges(G))
    l.push_back({perm[e.first], perm[e.second]});
  return from_edges(n, l);
}

void test_random(Tester &T, size_t seed, size_t n_test) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unif(0, 1);
  for (size_t i_test = 0; i_test < n_test; i_test++) {
    size_t n = 1 + rng() % 16;
    double p = 0.05 + 0.6 * unif(rng);
    Tgr G = random_graph(rng, n, p);
    std::string name = "random seed=" + std::to_string(seed) +
                       " i=" + std::to_string(i_test);
    for (auto &type : {dom_type(1, false), dom_type(1, true),
                       dom_type(2, false), dom_type(2, true),
                       dom_type(0, false)}) {
      graph_domination::SetCoverInstance I =
          graph_domination::domination_instance(G, type);
      std::optional<size_t> expected = brute_force_set_cover(I);
      T.check(G, type, expected, name);
      T.check(relabel(rng, G), type, expected, name + " relabeled");
    }
    // Additivity on disjoint unions.
    if (n <= 10) {
      Tgr G2 = random_graph(rng, 1 + rng() % 10, p);
      std::optional<size_t> a = T.compute(G, DominationType(), name);
      std::optional<size_t> b = T.compute(G2, DominationType(), name);
      T.check(relabel(rng, disjoint_union(G, G2)), DominationType(),
              *a + *b, name + " union");
    }
    // Random set cover instances, with a structure different from the
    // domination ones.
    size_t n_elem = 1 + rng() % 20;
    size_t n_set = 1 + rng() % 16;
    double q = 0.05 + 0.4 * unif(rng);
    std::vector<std::vector<size_t>> set_elems(n_set);
    for (size_t s = 0; s < n_set; s++)
      for (size_t e = 0; e < n_elem; e++)
        if (unif(rng) < q)
          set_elems[s].push_back(e);
    graph_domination::SetCoverInstance I =
        graph_domination::make_set_cover(n_elem, set_elems);
    std::optional<size_t> expected = brute_force_set_cover(I);
    std::optional<std::vector<size_t>> opt =
        graph_domination::minimum_set_cover(I, std::cerr);
    T.n_test++;
    bool ok = opt.has_value() == expected.has_value();
    if (ok && opt)
      ok = opt->size() == *expected && graph_domination::is_set_cover(I, *opt);
    if (!ok) {
      std::cerr << "FAIL: " << name << " set cover\n";
      T.n_fail++;
    }
  }
}

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "GRAPH_TestDominationCorrectness examples\n";
      std::cerr << "GRAPH_TestDominationCorrectness random [seed] [n_test]\n";
      return -1;
    }
    std::string mode = argv[1];
    Tester T;
    if (mode == "examples") {
      test_examples(T);
    } else if (mode == "random") {
      size_t seed = argc > 2 ? ParseScalar<size_t>(argv[2]) : 1;
      size_t n_test = argc > 3 ? ParseScalar<size_t>(argv[3]) : 1000;
      test_random(T, seed, n_test);
    } else {
      std::cerr << "Unknown mode " << mode << "\n";
      throw TerminalException{1};
    }
    std::cerr << "n_test=" << T.n_test << " n_fail=" << T.n_fail << "\n";
    if (T.n_fail > 0) {
      std::cerr << "Some tests failed\n";
      throw TerminalException{1};
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
