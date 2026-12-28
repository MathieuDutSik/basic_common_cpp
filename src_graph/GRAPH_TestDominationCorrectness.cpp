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
// GRAPH_TestDominationCorrectness stability_examples
//   Maximum stable sets (GRAPH_Stability.h, which uses the set cover solver
//   through the vertex covers) of graphs with known stability numbers:
//   paths, cycles and their complements, complete (bipartite) graphs, grids,
//   hypercubes, Petersen, Pappus, Kneser and Paley graphs, loops.
//
// GRAPH_TestDominationCorrectness stability_random [seed] [n_test]
//   Random small graphs, sparse and dense, compared with a brute force
//   enumeration of the subsets. Also checks the invariance under relabeling
//   and the additivity on disjoint unions.
//
// GRAPH_TestDominationCorrectness weighted_stability_examples
//   Maximum weight stable sets (GRAPH_Stability.h, the weighted branch and
//   bound): unit weights against the stability numbers above, stars,
//   complete bipartite graphs and disjoint unions of cliques with chosen
//   weights, and the number of maximum stable sets of cycles, Kneser graphs
//   (Erdos-Ko-Rado and Hilton-Milner: the n stars) and disjoint triangles.
//
// GRAPH_TestDominationCorrectness weighted_stability_random [seed] [n_test]
//   Random small graphs with random integral (int64_t, cpp_int) and
//   rational (cpp_rational) weights, compared with a brute force enumeration
//   of the subsets: the maximum weight, the list of all the optimal sets
//   and the threshold search below and at the maximum.
//
// Every solution returned is checked. The program exits with a non-zero
// status if any test fails.

// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Domination.h"
#include "GRAPH_Stability.h"
#include <boost/multiprecision/cpp_int.hpp>
#include <random>
#include <sstream>
// clang-format on

using Tgr = GraphListAdj;
using Tz = boost::multiprecision::cpp_int;
using Tq = boost::multiprecision::cpp_rational;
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

// Kneser graph K(n, k): the k-subsets of {0, ..., n-1}, adjacent when
// disjoint. For n >= 2k its stability number is binomial(n-1, k-1)
// (Erdos-Ko-Rado).
Tgr kneser_graph(size_t n, size_t k) {
  std::vector<uint64_t> l_sub;
  for (uint64_t sub = 0; sub < (uint64_t(1) << n); sub++)
    if (static_cast<size_t>(std::popcount(sub)) == k)
      l_sub.push_back(sub);
  Tedges l;
  for (size_t i = 0; i < l_sub.size(); i++)
    for (size_t j = i + 1; j < l_sub.size(); j++)
      if ((l_sub[i] & l_sub[j]) == 0)
        l.push_back({i, j});
  return from_edges(l_sub.size(), l);
}

// Paley graph of a prime q = 1 mod 4: x and y adjacent when x - y is a
// non-zero square.
Tgr paley_graph(size_t q) {
  std::vector<uint8_t> is_square(q, 0);
  for (size_t x = 1; x < q; x++)
    is_square[(x * x) % q] = 1;
  Tedges l;
  for (size_t x = 0; x < q; x++)
    for (size_t y = x + 1; y < q; y++)
      if (is_square[y - x] == 1)
        l.push_back({x, y});
  return from_edges(q, l);
}

Tgr complement_graph(Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<std::vector<uint8_t>> adj(n, std::vector<uint8_t>(n, 0));
  for (auto &e : get_edges(G))
    adj[e.first][e.second] = 1;
  Tedges l;
  for (size_t i = 0; i < n; i++)
    for (size_t j = i + 1; j < n; j++)
      if (adj[i][j] == 0)
        l.push_back({i, j});
  return from_edges(n, l);
}

// Stability number by enumeration of the subsets (n <= 20).
size_t brute_force_stability(Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<uint64_t> mask(n, 0);
  for (size_t v = 0; v < n; v++)
    for (auto &u : G.Adjacency(v))
      mask[v] |= uint64_t(1) << u;
  size_t best = 0;
  for (uint64_t sub = 0; sub < (uint64_t(1) << n); sub++) {
    size_t sz = std::popcount(sub);
    if (sz <= best)
      continue;
    bool stable = true;
    for (size_t v = 0; v < n && stable; v++)
      if ((sub & (uint64_t(1) << v)) && (mask[v] & sub))
        stable = false;
    if (stable)
      best = sz;
  }
  return best;
}

struct StabilityTester {
  size_t n_test = 0;
  size_t n_fail = 0;

  // Computes a maximum stable set, checks it, and returns its size.
  size_t compute(Tgr const &G, std::string const &name) {
    std::vector<size_t> S = GRAPH_MaximumStableSet(G, std::cerr);
    if (!GRAPH_IsStableSet(G, S)) {
      std::cerr << "FAIL: " << name << " the set is not stable\n";
      n_fail++;
    }
    return S.size();
  }
  void check(Tgr const &G, size_t expected, std::string const &name) {
    n_test++;
    size_t res = compute(G, name);
    if (res != expected) {
      std::cerr << "FAIL: " << name << " stability expected=" << expected
                << " got=" << res << "\n";
      n_fail++;
    }
  }
};

void test_stability_examples(StabilityTester &T) {
  T.check(Tgr(0), 0, "null graph");
  T.check(Tgr(5), 5, "empty graph");
  for (size_t n = 1; n <= 40; n++) {
    T.check(path_graph(n), ceil_div(n, 2), "path " + std::to_string(n));
    if (n >= 3)
      T.check(cycle_graph(n), n / 2, "cycle " + std::to_string(n));
    // The stable sets of the complement of C_n are the cliques of C_n, so
    // for n >= 4 its stability number is 2. These graphs are dense, the
    // hard case of the vertex cover bound.
    if (n >= 4 && n <= 30)
      T.check(complement_graph(cycle_graph(n)), 2,
              "complement of cycle " + std::to_string(n));
  }
  for (size_t n = 1; n <= 12; n++) {
    T.check(complete_graph(n), 1, "K_" + std::to_string(n));
    for (size_t m = 1; m <= n; m++)
      T.check(complete_bipartite(m, n), n,
              "K_{" + std::to_string(m) + "," + std::to_string(n) + "}");
  }
  // Grids and hypercubes are bipartite with a perfect matching or nearly.
  for (size_t a = 1; a <= 10; a++)
    for (size_t b = a; b <= 10; b++)
      T.check(grid_graph(a, b), ceil_div(a * b, 2),
              "grid " + std::to_string(a) + "x" + std::to_string(b));
  for (size_t d = 1; d <= 7; d++)
    T.check(hypercube(d), size_t(1) << (d - 1), "Q_" + std::to_string(d));
  Tgr P = petersen_graph();
  T.check(P, 4, "Petersen");
  T.check(disjoint_union(P, Tgr(1)), 5, "Petersen + K1");
  T.check(lcf_graph(18, {5, 7, -7, 7, -7, -5}), 9, "Pappus");
  T.check(lcf_graph(14, {5, -5}), 7, "Heawood");
  // Kneser graphs (Erdos-Ko-Rado), K(5,2) is the Petersen graph.
  T.check(kneser_graph(5, 2), 4, "Kneser(5,2)");
  T.check(kneser_graph(6, 2), 5, "Kneser(6,2)");
  T.check(kneser_graph(7, 2), 6, "Kneser(7,2)");
  T.check(kneser_graph(7, 3), 15, "Kneser(7,3)");
  T.check(kneser_graph(8, 3), 21, "Kneser(8,3)");
  // Paley graphs: alpha(P_5) = 2, alpha(P_13) = alpha(P_17) = 3,
  // alpha(P_29) = 4 (OEIS A077426).
  T.check(paley_graph(5), 2, "Paley(5)");
  T.check(paley_graph(13), 3, "Paley(13)");
  T.check(paley_graph(17), 3, "Paley(17)");
  T.check(paley_graph(29), 4, "Paley(29)");
  // A vertex with a loop is in no stable set.
  {
    Tgr G = path_graph(3);
    G.AddAdjacent(1, 1);
    T.check(G, 2, "P3 with a loop at the middle");
    Tgr H = path_graph(3);
    H.AddAdjacent(0, 0);
    T.check(H, 1, "P3 with a loop at an end");
  }
}

void test_stability_random(StabilityTester &T, size_t seed, size_t n_test) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unif(0, 1);
  for (size_t i_test = 0; i_test < n_test; i_test++) {
    size_t n = 1 + rng() % 18;
    double p = 0.05 + 0.9 * unif(rng);
    Tgr G = random_graph(rng, n, p);
    std::string name = "random seed=" + std::to_string(seed) +
                       " i=" + std::to_string(i_test);
    size_t expected = brute_force_stability(G);
    T.check(G, expected, name);
    T.check(relabel(rng, G), expected, name + " relabeled");
    if (n <= 10) {
      Tgr G2 = random_graph(rng, 1 + rng() % 10, p);
      size_t a = T.compute(G, name);
      size_t b = T.compute(G2, name);
      T.check(relabel(rng, disjoint_union(G, G2)), a + b, name + " union");
    }
  }
}

// The maximum weight and all the stable sets of maximum weight, by
// enumeration of the subsets (n <= 20).
template <typename T>
AllMaximumWeightStableSets<T> brute_force_weighted(Tgr const &G,
                                                   std::vector<T> const &w) {
  size_t n = G.GetNbVert();
  std::vector<uint64_t> mask(n, 0);
  for (size_t v = 0; v < n; v++)
    for (auto &u : G.Adjacency(v))
      mask[v] |= uint64_t(1) << u;
  AllMaximumWeightStableSets<T> res{T(0), {}};
  bool has_best = false;
  for (uint64_t sub = 0; sub < (uint64_t(1) << n); sub++) {
    bool stable = true;
    for (size_t v = 0; v < n && stable; v++)
      if ((sub & (uint64_t(1) << v)) && (mask[v] & sub))
        stable = false;
    if (!stable)
      continue;
    T tot(0);
    std::vector<size_t> S;
    for (size_t v = 0; v < n; v++)
      if (sub & (uint64_t(1) << v)) {
        tot += w[v];
        S.push_back(v);
      }
    if (!has_best || res.weight < tot) {
      has_best = true;
      res.weight = tot;
      res.sets.clear();
    }
    if (tot == res.weight)
      res.sets.push_back(S);
  }
  std::sort(res.sets.begin(), res.sets.end());
  return res;
}

struct WeightedStabilityTester {
  size_t n_test = 0;
  size_t n_fail = 0;

  void fail(std::string const &name, std::string const &msg) {
    std::cerr << "FAIL: " << name << " " << msg << "\n";
    n_fail++;
  }
  template <typename T>
  T set_weight(std::vector<T> const &w, std::vector<size_t> const &S) {
    T tot(0);
    for (auto &v : S)
      tot += w[v];
    return tot;
  }
  // Checks the maximum weight, the optimal sets if given, and the threshold
  // search at the maximum and below it.
  template <typename T>
  void check(Tgr const &G, std::vector<T> const &w, T const &expected,
             std::optional<size_t> n_opt, std::string const &name) {
    n_test++;
    WeightedStableSet<T> res = GRAPH_MaximumWeightStableSet(G, w, std::cerr);
    if (!GRAPH_IsStableSet(G, res.set))
      fail(name, "the maximum set is not stable");
    if (set_weight(w, res.set) != res.weight)
      fail(name, "wrong weight of the maximum set");
    if (res.weight != expected) {
      std::stringstream ss;
      ss << "weight expected=" << expected << " got=" << res.weight;
      fail(name, ss.str());
    }
    AllMaximumWeightStableSets<T> all =
        GRAPH_AllMaximumWeightStableSets(G, w, std::cerr);
    if (all.weight != expected)
      fail(name, "wrong weight of the enumeration");
    for (size_t i = 0; i < all.sets.size(); i++) {
      if (!GRAPH_IsStableSet(G, all.sets[i]) ||
          set_weight(w, all.sets[i]) != expected)
        fail(name, "a set of the enumeration is not optimal");
      if (i > 0 && !(all.sets[i - 1] < all.sets[i]))
        fail(name, "the enumeration is not sorted or has repetitions");
    }
    if (n_opt && all.sets.size() != *n_opt) {
      fail(name, "expected " + std::to_string(*n_opt) + " optimal sets, got " +
                     std::to_string(all.sets.size()));
    }
    if (GRAPH_StableSetOfWeightAbove(G, w, expected, std::cerr))
      fail(name, "a stable set above the maximum");
    // Half a unit below for the rationals, a unit below for the integers.
    T half = T(1) / T(2);
    T below = (half == T(0)) ? expected - T(1) : expected - half;
    std::optional<WeightedStableSet<T>> opt =
        GRAPH_StableSetOfWeightAbove(G, w, below, std::cerr);
    if (!opt) {
      fail(name, "no stable set above the maximum minus 1/2");
    } else if (!GRAPH_IsStableSet(G, opt->set) ||
               set_weight(w, opt->set) != opt->weight ||
               !(below < opt->weight)) {
      fail(name, "wrong set of the threshold search");
    }
  }
  // Against the brute force, including the list of the optimal sets.
  template <typename T>
  void check_brute(Tgr const &G, std::vector<T> const &w,
                   std::string const &name) {
    AllMaximumWeightStableSets<T> exp = brute_force_weighted(G, w);
    check(G, w, exp.weight, exp.sets.size(), name);
    AllMaximumWeightStableSets<T> all =
        GRAPH_AllMaximumWeightStableSets(G, w, std::cerr);
    if (all.sets != exp.sets)
      fail(name, "the optimal sets differ from the brute force");
  }
};

void test_weighted_stability_examples(WeightedStabilityTester &T) {
  auto unit = [](size_t n) -> std::vector<Tq> {
    return std::vector<Tq>(n, Tq(1));
  };
  T.check(Tgr(0), unit(0), Tq(0), size_t(1), "null graph");
  T.check(Tgr(5), unit(5), Tq(5), size_t(1), "empty graph");
  // Unit weights: the stability numbers, and the numbers of maximum stable
  // sets, 2 for the even cycles and n for the odd ones.
  for (size_t n = 3; n <= 30; n++)
    T.check(cycle_graph(n), unit(n), Tq(n / 2),
            size_t(n % 2 == 0 ? 2 : n), "cycle " + std::to_string(n));
  for (size_t a = 1; a <= 8; a++)
    for (size_t b = a; b <= 8; b++)
      T.check(grid_graph(a, b), unit(a * b), Tq(ceil_div(a * b, 2)), {},
              "grid " + std::to_string(a) + "x" + std::to_string(b));
  T.check(petersen_graph(), unit(10), Tq(4), size_t(5), "Petersen");
  // For n > 2k the maximum stable sets of the Kneser graph K(n,k) are the
  // n stars (Erdos-Ko-Rado, with Hilton-Milner for the uniqueness).
  T.check(kneser_graph(6, 2), unit(15), Tq(5), size_t(6), "Kneser(6,2)");
  T.check(kneser_graph(7, 2), unit(21), Tq(6), size_t(7), "Kneser(7,2)");
  T.check(kneser_graph(7, 3), unit(35), Tq(15), size_t(7), "Kneser(7,3)");
  T.check(kneser_graph(8, 3), unit(56), Tq(21), size_t(8), "Kneser(8,3)");
  T.check(paley_graph(13), unit(13), Tq(3), {}, "Paley(13)");
  T.check(paley_graph(29), unit(29), Tq(4), {}, "Paley(29)");
  // A star K_{1,m} with the center of weight c: max(c, m).
  for (size_t m = 1; m <= 8; m++)
    for (int c = 1; c <= 10; c++) {
      std::vector<Tq> w(m + 1, Tq(1));
      w[0] = Tq(c);
      size_t n_opt = (Tq(c) == Tq(m)) ? 2 : 1;
      T.check(complete_bipartite(1, m), w, std::max(Tq(c), Tq(m)), n_opt,
              "star " + std::to_string(m) + " center " + std::to_string(c));
    }
  // K_{a,b} with weights x on one side and y on the other: max(a x, b y).
  for (size_t a = 1; a <= 5; a++)
    for (size_t b = 1; b <= 5; b++) {
      Tq x(Tz(2), Tz(3)), y(Tz(3), Tz(5));
      std::vector<Tq> w(a + b, x);
      for (size_t i = a; i < a + b; i++)
        w[i] = y;
      T.check(complete_bipartite(a, b), w, std::max(Tq(Tq(a) * x), Tq(Tq(b) * y)),
              {}, "K_{" + std::to_string(a) + "," + std::to_string(b) + "}");
    }
  // m disjoint triangles with weights 1, 1, 1: 3^m maximum stable sets
  // (the Moon-Moser graphs), and with weights 1, 2, 3: a unique one.
  for (size_t m = 1; m <= 8; m++) {
    Tgr G(0);
    for (size_t i = 0; i < m; i++)
      G = disjoint_union(G, complete_graph(3));
    size_t pow3 = 1;
    for (size_t i = 0; i < m; i++)
      pow3 *= 3;
    T.check(G, unit(3 * m), Tq(m), pow3,
            "disjoint triangles " + std::to_string(m));
    std::vector<Tq> w;
    for (size_t i = 0; i < m; i++)
      for (int c = 1; c <= 3; c++)
        w.push_back(Tq(c));
    T.check(G, w, Tq(3 * m), size_t(1),
            "weighted disjoint triangles " + std::to_string(m));
  }
  // A vertex with a loop is in no stable set, whatever its weight.
  {
    Tgr G = path_graph(3);
    G.AddAdjacent(1, 1);
    T.check(G, std::vector<Tq>{Tq(1), Tq(100), Tq(1)}, Tq(2), size_t(1),
            "P3 with a heavy loop at the middle");
  }
}

void test_weighted_stability_random(WeightedStabilityTester &T, size_t seed,
                                    size_t n_test) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unif(0, 1);
  for (size_t i_test = 0; i_test < n_test; i_test++) {
    size_t n = 1 + rng() % 16;
    double p = 0.05 + 0.9 * unif(rng);
    Tgr G = random_graph(rng, n, p);
    std::string name = "random seed=" + std::to_string(seed) +
                       " i=" + std::to_string(i_test);
    // Small integral weights give many ties, hence many optimal sets.
    int w_max = (i_test % 2 == 0) ? 3 : 1000;
    std::vector<int64_t> w_int;
    std::vector<Tz> w_z;
    std::vector<Tq> w_q;
    for (size_t v = 0; v < n; v++) {
      int64_t x = 1 + rng() % w_max;
      int64_t d = 1 + rng() % 7;
      w_int.push_back(x);
      w_z.push_back(Tz(x));
      w_q.push_back(Tq(Tz(x), Tz(d)));
    }
    T.check_brute(G, w_int, name + " int64");
    T.check_brute(G, w_z, name + " cpp_int");
    T.check_brute(G, w_q, name + " cpp_rational");
    // Unit weights give the stability number of the set cover solver.
    std::vector<Tq> w_unit(n, Tq(1));
    Tq alpha(GRAPH_StabilityNumber(G, std::cerr));
    T.check(G, w_unit, alpha, {}, name + " unit");
  }
}

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "GRAPH_TestDominationCorrectness examples\n";
      std::cerr << "GRAPH_TestDominationCorrectness random [seed] [n_test]\n";
      std::cerr << "GRAPH_TestDominationCorrectness stability_examples\n";
      std::cerr << "GRAPH_TestDominationCorrectness stability_random [seed] "
                   "[n_test]\n";
      std::cerr << "GRAPH_TestDominationCorrectness "
                   "weighted_stability_examples\n";
      std::cerr << "GRAPH_TestDominationCorrectness "
                   "weighted_stability_random [seed] [n_test]\n";
      return -1;
    }
    std::string mode = argv[1];
    Tester T;
    StabilityTester TS;
    WeightedStabilityTester TW;
    if (mode == "weighted_stability_examples") {
      test_weighted_stability_examples(TW);
    } else if (mode == "weighted_stability_random") {
      size_t seed = argc > 2 ? ParseScalar<size_t>(argv[2]) : 1;
      size_t n_test = argc > 3 ? ParseScalar<size_t>(argv[3]) : 1000;
      test_weighted_stability_random(TW, seed, n_test);
    } else if (mode == "stability_examples") {
      test_stability_examples(TS);
    } else if (mode == "stability_random") {
      size_t seed = argc > 2 ? ParseScalar<size_t>(argv[2]) : 1;
      size_t n_test = argc > 3 ? ParseScalar<size_t>(argv[3]) : 1000;
      test_stability_random(TS, seed, n_test);
    } else if (mode == "examples") {
      test_examples(T);
    } else if (mode == "random") {
      size_t seed = argc > 2 ? ParseScalar<size_t>(argv[2]) : 1;
      size_t n_test = argc > 3 ? ParseScalar<size_t>(argv[3]) : 1000;
      test_random(T, seed, n_test);
    } else {
      std::cerr << "Unknown mode " << mode << "\n";
      throw TerminalException{1};
    }
    T.n_test += TS.n_test + TW.n_test;
    T.n_fail += TS.n_fail + TW.n_fail;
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
