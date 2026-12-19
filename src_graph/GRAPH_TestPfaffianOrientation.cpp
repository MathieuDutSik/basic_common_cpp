// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_MinorFamilies.h"
#include "GRAPH_PfaffianOrientation.h"
#include "MAT_MatrixModReconstruction.h"
// clang-format on

// Correctness tests of GRAPH_PfaffianOrientation.h, against independent
// counts of the perfect matchings:
//  --- random: small random planar graphs (subgraphs of triangulated grids
//      and of maximal outerplanar graphs, relabeled, bipartite or not) and
//      their count by a brute force enumeration. Both the determinant (for
//      the bipartite ones) and the Pfaffian |Pf(A_D)| are compared, and
//      Pf(A_D)^2 = det(A_D);
//  --- rectangles: the domino tilings of the a x b rectangles, compared
//      with a transfer matrix computation, and some known values;
//  --- Aztec diamonds: 2^(n(n+1)/2) domino tilings (Elkies, Kuperberg,
//      Larsen, Propp);
//  --- other cases: disconnected graphs, odd order, a non-planar graph.

using namespace graph_minor_families;
using Tint = mpz_class;

int n_error = 0;

void check(bool ok, std::string const &name) {
  if (!ok) {
    std::cerr << "FAIL " << name << "\n";
    n_error++;
  }
}

// The number of perfect matchings by matching the lowest unmatched vertex.
Tint brute_force_count(Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<uint8_t> matched(n, 0);
  std::function<Tint()> rec = [&]() -> Tint {
    size_t v = 0;
    while (v < n && matched[v])
      v++;
    if (v == n)
      return Tint(1);
    Tint sum(0);
    matched[v] = 1;
    for (auto &u : G.Adjacency(v))
      if (!matched[u]) {
        matched[u] = 1;
        sum += rec();
        matched[u] = 0;
      }
    matched[v] = 0;
    return sum;
  };
  return rec();
}

// The domino tilings of the a x b rectangle by the broken profile transfer
// matrix: bit j of the mask tells that the cell of the column j of the
// current row is already covered by a vertical domino from above.
Tint transfer_matrix_count(size_t a, size_t b) {
  size_t n_mask = size_t(1) << b;
  std::vector<Tint> dp(n_mask, Tint(0)), dp_new(n_mask);
  dp[0] = 1;
  for (size_t i = 0; i < a; i++)
    for (size_t j = 0; j < b; j++) {
      for (auto &x : dp_new)
        x = 0;
      size_t bit = size_t(1) << j;
      for (size_t mask = 0; mask < n_mask; mask++) {
        if (dp[mask] == 0)
          continue;
        if (mask & bit) {
          dp_new[mask & ~bit] += dp[mask];
          continue;
        }
        if (i + 1 < a)
          dp_new[mask | bit] += dp[mask];
        if (j + 1 < b && !(mask & (bit << 1)))
          dp_new[mask | (bit << 1)] += dp[mask];
      }
      std::swap(dp, dp_new);
    }
  return dp[0];
}

Tint absolute(Tint const &x) { return x < 0 ? Tint(-x) : x; }

void check_graph(Tgr const &G, std::string const &name) {
  Tint count = brute_force_count(G);
  std::optional<Tint> opt = GRAPH_CountPerfectMatchingsPlanar<Tint>(G);
  check(opt.has_value(), name + ": not planar");
  if (!opt)
    return;
  check(*opt == count, name + ": wrong count");
  // The Pfaffian of A_D, also for the bipartite graphs.
  auto opt_arc = GRAPH_PlanarPfaffianOrientation(G);
  size_t n = G.GetNbVert();
  check(opt_arc->size() == nb_edge(G), name + ": number of arcs");
  MyMatrix<Tint> A = GRAPH_SkewAdjacencyMatrix<Tint>(n, *opt_arc);
  Tint pf = PfaffianMat(A);
  check(absolute(pf) == count, name + ": |Pf(A_D)| is not the count");
  check(pf * pf == DeterminantMat(A), name + ": Pf^2 != det");
}

void test_random(size_t seed, size_t n_iter) {
  std::mt19937 rng(seed);
  size_t n_bip = 0, n_match = 0;
  for (size_t iter = 0; iter < n_iter; iter++) {
    Tgr G0(1);
    if (iter % 2 == 0) {
      size_t a = 2 + rng() % 4, b = 2 + rng() % 4;
      G0 = (iter % 4 == 0) ? grid_graph(a, b) : triangulated_grid(a, b, rng);
    } else {
      G0 = random_maximal_outerplanar(4 + rng() % 13, rng);
    }
    Tedges l_edge;
    size_t keep = 50 + rng() % 51;
    for (auto &e : get_edges(G0))
      if (rng() % 100 < keep)
        l_edge.push_back(e);
    Tgr G = relabel(from_edges(G0.GetNbVert(), l_edge), rng);
    std::string name = "random seed=" + std::to_string(seed) +
                       " iter=" + std::to_string(iter);
    check_graph(G, name);
    if (GRAPH_Bipartition(G))
      n_bip++;
    if (brute_force_count(G) > 0)
      n_match++;
  }
  std::cerr << "random seed=" << seed << ": " << n_iter << " graphs, " << n_bip
            << " bipartite, " << n_match << " with a perfect matching\n";
}

void test_rectangles() {
  for (size_t a = 1; a <= 8; a++)
    for (size_t b = 1; b <= 12; b++) {
      std::optional<Tint> opt =
          GRAPH_CountPerfectMatchingsPlanar<Tint>(GRAPH_RectangleGridGraph(a, b));
      std::string name = "rectangle " + std::to_string(a) + "x" +
                         std::to_string(b);
      check(opt && *opt == transfer_matrix_count(a, b), name);
    }
  // Known values (OEIS A004003 for the squares).
  auto value = [](size_t a, size_t b) -> Tint {
    return *GRAPH_CountPerfectMatchingsPlanar<Tint>(GRAPH_RectangleGridGraph(a, b));
  };
  check(value(8, 8) == Tint(12988816), "8x8 = 12988816");
  check(value(10, 10) == Tint("258584046368"), "10x10 = 258584046368");
  check(value(12, 12) == Tint("53060477521960000"),
        "12x12 = 53060477521960000");
  check(value(2, 20) == Tint(10946), "2x20 = F(21) = 10946");
  check(transfer_matrix_count(16, 12) == value(16, 12), "16x12");
  // The determinant of the Kasteleyn matrix by the modular method (primes,
  // Hadamard bound and Chinese remainders).
  {
    Tgr G = GRAPH_RectangleGridGraph(10, 10);
    MyMatrix<Tint> B = GRAPH_KasteleynBipartiteMatrix<Tint>(
        G, *GRAPH_Bipartition(G), *GRAPH_PlanarPfaffianOrientation(G));
    check(absolute(DeterminantMatHadamard(B)) == Tint("258584046368"),
          "10x10 by DeterminantMatHadamard");
  }
  std::cerr << "rectangles done\n";
}

void test_aztec() {
  for (size_t m = 1; m <= 10; m++) {
    // Row k (0 <= k < 2m) has 2 min(k+1, 2m-k) cells, centered.
    std::vector<std::vector<uint8_t>> l_row;
    for (size_t k = 0; k < 2 * m; k++) {
      size_t w = 2 * std::min(k + 1, 2 * m - k);
      size_t off = m - w / 2;
      std::vector<uint8_t> row(2 * m, 0);
      for (size_t j = 0; j < w; j++)
        row[off + j] = 1;
      l_row.push_back(row);
    }
    std::optional<Tint> opt =
        GRAPH_CountPerfectMatchingsPlanar<Tint>(GRAPH_GridRegionGraph(l_row));
    Tint expected(1);
    for (size_t i = 0; i < m * (m + 1) / 2; i++)
      expected *= 2;
    check(opt && *opt == expected,
          "Aztec diamond of order " + std::to_string(m));
  }
  std::cerr << "Aztec diamonds done\n";
}

void test_others() {
  auto count = [](Tgr const &G) -> std::optional<Tint> {
    return GRAPH_CountPerfectMatchingsPlanar<Tint>(G);
  };
  check(count(complete_graph(4)) == Tint(3), "K4: 3");
  check(count(complete_multipartite_graph({2, 2, 2})) == Tint(8),
        "octahedron: 8");
  check(count(hypercube_graph(3)) == Tint(9), "cube: 9");
  check(count(cycle_graph(7)) == Tint(0), "C7: 0");
  check(count(Tgr(0)) == Tint(1), "empty graph: 1");
  // Two disjoint 2 x 3 rectangles: 3 * 3.
  {
    Tedges l_edge = get_edges(grid_graph(2, 3));
    for (auto &e : get_edges(grid_graph(2, 3)))
      l_edge.push_back({e.first + 6, e.second + 6});
    check(count(from_edges(12, l_edge)) == Tint(9), "2 x (2x3): 9");
  }
  // A region with a hole: the 4x4 square minus its 2 central cells of a
  // row; the 8x8 board minus two opposite corners has no tiling.
  {
    std::vector<std::vector<uint8_t>> l_row(8, std::vector<uint8_t>(8, 1));
    l_row[0][0] = 0;
    l_row[7][7] = 0;
    check(count(GRAPH_GridRegionGraph(l_row)) == Tint(0),
          "mutilated chessboard: 0");
    std::vector<std::vector<uint8_t>> l_hole(4, std::vector<uint8_t>(4, 1));
    l_hole[1][1] = 0;
    l_hole[1][2] = 0;
    Tgr G = GRAPH_GridRegionGraph(l_hole);
    check(count(G) == brute_force_count(G), "4x4 with a hole");
  }
  check(!count(complete_bipartite_graph(3, 3)).has_value(),
        "K3,3: not planar");
  std::cerr << "other cases done\n";
}

int main(int argc, char *argv[]) {
  try {
    if (argc != 2 && argc != 4) {
      std::cerr << "This program is used as\n";
      std::cerr << "GRAPH_TestPfaffianOrientation examples\n";
      std::cerr << "GRAPH_TestPfaffianOrientation random [seed] [n_iter]\n";
      return -1;
    }
    std::string mode = argv[1];
    if (mode == "examples" && argc == 2) {
      test_rectangles();
      test_aztec();
      test_others();
    } else if (mode == "random" && argc == 4) {
      test_random(ParseScalar<size_t>(argv[2]), ParseScalar<size_t>(argv[3]));
    } else {
      std::cerr << "Wrong arguments\n";
      return -1;
    }
    if (n_error > 0) {
      std::cerr << n_error << " test(s) FAILED\n";
      return 1;
    }
    std::cerr << "All the Pfaffian orientation tests passed\n";
  } catch (TerminalException const &e) {
    exit(e.eVal);
  }
}
