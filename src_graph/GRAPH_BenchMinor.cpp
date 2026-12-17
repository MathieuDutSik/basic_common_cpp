// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// Benchmark of GRAPH_Minor.h on minors and topological minors.
//
// GRAPH_BenchMinor list
//   Prints the instances, one per line: name, level and the expected answer
//   (1: yes, 0: no, -1: unknown).
//
// GRAPH_BenchMinor run [name]
//   Runs one instance and prints one line:
//     name nG mG nH mH type result expected time status
//   with status OK, or WRONG if the result contradicts the expected answer.
//   A model found is always checked (status BADMODEL if incorrect).
//   With a last argument --no-shortcuts, the shortcuts before the constraint
//   search (subgraph search, rejections by outerplanarity and apex number)
//   are disabled, which measures the constraint search itself.
//
// The levels are "quick" (well below 1s), "medium" (up to about 30s) and
// "hard" (more than 30s, or unknown, at the time of writing). The search has
// no time limit, so the driver CI_tests/GraphMinor/run_benchmark.sh runs
// every instance in its own process with a timeout.
//
// The expected answers come from theorems, see the "literature" mode of
// GRAPH_TestMinorCorrectness for the justifications:
//   * planar graphs have no K_5 and no K_{3,3} minor (Wagner);
//   * a planar graph plus k apices has no K_{5+k} minor and, for k = 1, no
//     graph of the Petersen family as a minor (linkless embeddings);
//   * maximal outerplanar graphs have no K_{2,3} minor;
//   * graphs on the torus have no K_8, K_{3,7}, K_{4,5} minor (genus);
//   * clique-sums of planar graphs and V_8 (along cliques of size <= 3) have
//     no K_5 minor, those of planar graphs and K_5 (along cliques of size
//     <= 2) have no K_{3,3} minor (Wagner, Hall);
//   * the doubled cycle D_n is a topological minor of D_m iff n = m;
//   * the Catlin graph C_5[K_3] has no topological K_8 (Catlin);
//   * chromatic number >= t implies a K_t minor for t <= 6 (Kneser and
//     Mycielski graphs);
//   * the a x b grid is a subgraph of the c x d grid for a <= c, b <= d.

// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
#include "GRAPH_MinorFamilies.h"
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>
// clang-format on

using namespace graph_minor_families;

struct BenchInstance {
  std::string name;
  std::string level;
  std::function<Tgr()> f_G;
  std::function<Tgr()> f_H;
  bool topological;
  int expected;
};

// The random graphs use a fixed seed, so the instances are reproducible.
std::function<Tgr()> seeded(std::function<Tgr(std::mt19937 &)> f,
                            size_t seed) {
  return [f, seed]() -> Tgr {
    std::mt19937 rng(seed);
    return f(rng);
  };
}

std::vector<BenchInstance> get_instances() {
  std::vector<BenchInstance> l;
  auto add = [&](std::string const &name, std::string const &level,
                 std::function<Tgr()> f_G, std::function<Tgr()> f_H,
                 bool topological, int expected) -> void {
    l.push_back({name, level, f_G, f_H, topological, expected});
  };
  auto K = [](size_t n) -> std::function<Tgr()> {
    return [n]() -> Tgr { return complete_graph(n); };
  };
  auto Kab = [](size_t a, size_t b) -> std::function<Tgr()> {
    return [a, b]() -> Tgr { return complete_bipartite_graph(a, b); };
  };
  auto trigrid_apex = [](size_t k, size_t a, size_t b) {
    return seeded(
        [k, a, b](std::mt19937 &rng) -> Tgr {
          return relabel(add_apices(triangulated_grid(a, b, rng), k), rng);
        },
        a * 100 + b * 10 + k);
  };
  auto petersen = []() -> Tgr { return petersen_graph(); };
  auto K331 = []() -> Tgr { return complete_multipartite_graph({3, 3, 1}); };
  // SageMath examples (doctests and the timings of the MILP approach).
  add("Petersen_K5", "quick", petersen, K(5), false, 1);
  add("Petersen_K6", "quick", petersen, K(6), false, 0);
  add("Petersen_TK5", "quick", petersen, K(5), true, 0);
  add("Q5_K7", "quick", []() { return hypercube_graph(5); }, K(7), false,
      -1);
  add("Q5_K8", "medium", []() { return hypercube_graph(5); }, K(8), false,
      -1);
  add("Q4_K7", "quick", []() { return hypercube_graph(4); }, K(7), false,
      -1);
  // Chromatic number and Hadwiger's conjecture for t <= 6.
  add("Mycielski6_K6", "quick", []() { return mycielski_graph(6); }, K(6),
      false, 1);
  add("Mycielski7_K7", "quick", []() { return mycielski_graph(7); }, K(7),
      false, -1);
  add("Kneser8_2_K6", "quick", []() { return kneser_graph(8, 2); }, K(6),
      false, 1);
  add("Kneser9_3_K5", "quick", []() { return kneser_graph(9, 3); }, K(5),
      false, 1);
  // The Catlin graph: K_8 minor, but no topological K_8.
  auto catlin = []() -> Tgr {
    return lexicographic_product(cycle_graph(5), complete_graph(3));
  };
  add("Catlin_K8", "quick", catlin, K(8), false, -1);
  add("Catlin_TK7", "quick", catlin, K(7), true, -1);
  add("Catlin_TK8", "medium", catlin, K(8), true, 0);
  // Apex graphs.
  add("Apex1_trigrid3x4_K6", "quick", trigrid_apex(1, 3, 4), K(6), false, 0);
  add("Apex1_trigrid4x4_K6", "medium", trigrid_apex(1, 4, 4), K(6), false,
      0);
  add("Apex1_trigrid5x5_K6", "hard", trigrid_apex(1, 5, 5), K(6), false, 0);
  add("Apex1_grid4x4_K6", "medium",
      []() { return add_apices(grid_graph(4, 4), 1); }, K(6), false, 0);
  add("Apex1_grid5x5_K6", "hard",
      []() { return add_apices(grid_graph(5, 5), 1); }, K(6), false, 0);
  add("Apex1_trigrid3x3_Petersen", "quick", trigrid_apex(1, 3, 3), petersen,
      false, 0);
  add("Apex1_trigrid3x4_Petersen", "medium", trigrid_apex(1, 3, 4), petersen,
      false, 0);
  add("Apex1_trigrid3x4_K331", "medium", trigrid_apex(1, 3, 4), K331, false,
      0);
  add("Apex1_trigrid4x4_K331", "hard", trigrid_apex(1, 4, 4), K331, false,
      0);
  add("Apex2_trigrid4x4_K7", "hard", trigrid_apex(2, 4, 4), K(7), false, 0);
  add("Apex2_trigrid4x4_K6", "quick", trigrid_apex(2, 4, 4), K(6), false, 1);
  // Planar graphs.
  add("Trigrid10x10_K5", "quick",
      seeded([](std::mt19937 &rng) { return triangulated_grid(10, 10, rng); },
             1),
      K(5), false, 0);
  add("Trigrid10x10_K33", "quick",
      seeded([](std::mt19937 &rng) { return triangulated_grid(10, 10, rng); },
             1),
      Kab(3, 3), false, 0);
  // Maximal outerplanar graphs.
  for (size_t n : {20, 25, 30, 40, 60}) {
    std::string level = n <= 20 ? "quick" : (n <= 40 ? "medium" : "hard");
    add("MaxOuterplanar" + std::to_string(n) + "_K23", level,
        seeded(
            [n](std::mt19937 &rng) {
              return random_maximal_outerplanar(n, rng);
            },
            n),
        Kab(2, 3), false, 0);
  }
  // Graphs on the torus.
  add("ToroidalGrid4x4_K37", "medium", []() { return toroidal_grid(4, 4); },
      Kab(3, 7), false, 0);
  add("ToroidalGrid4x4_K45", "medium", []() { return toroidal_grid(4, 4); },
      Kab(4, 5), false, 0);
  add("ToroidalGrid5x5_K45", "hard", []() { return toroidal_grid(5, 5); },
      Kab(4, 5), false, 0);
  add("ToroidalGrid5x5_K35", "quick", []() { return toroidal_grid(5, 5); },
      Kab(3, 5), false, 1);
  add("ToroidalGrid5x5_K44", "medium", []() { return toroidal_grid(5, 5); },
      Kab(4, 4), false, 1);
  add("ToroidalGrid5x5_TK44", "hard", []() { return toroidal_grid(5, 5); },
      Kab(4, 4), true, -1);
  add("ToroidalGrid5x5_TK5", "medium", []() { return toroidal_grid(5, 5); },
      K(5), true, -1);
  add("TriangulatedTorus4x4_K7", "quick",
      []() { return triangulated_torus(4, 4); }, K(7), false, -1);
  add("TriangulatedTorus4x4_K8", "medium",
      []() { return triangulated_torus(4, 4); }, K(8), false, 0);
  add("TriangulatedTorus4x4_K45", "hard",
      []() { return triangulated_torus(4, 4); }, Kab(4, 5), false, 0);
  add("TriangulatedTorus4x4_K37", "hard",
      []() { return triangulated_torus(4, 4); }, Kab(3, 7), false, 0);
  // Clique-sums.
  add("K5free_2_2_3_K5", "quick",
      seeded(
          [](std::mt19937 &rng) { return random_k5_minor_free(2, 2, 3, rng); },
          1),
      K(5), false, 0);
  add("K5free_3_3_4_K5", "hard",
      seeded(
          [](std::mt19937 &rng) { return random_k5_minor_free(3, 3, 4, rng); },
          1),
      K(5), false, 0);
  add("K33free_1_2_3_K33", "quick",
      seeded(
          [](std::mt19937 &rng) {
            return random_k33_minor_free(1, 2, 3, rng);
          },
          1),
      Kab(3, 3), false, 0);
  add("K33free_2_3_4_K33", "medium",
      seeded(
          [](std::mt19937 &rng) {
            return random_k33_minor_free(2, 3, 4, rng);
          },
          1),
      Kab(3, 3), false, 0);
  // Grids in grids: subgraphs, but not easy for the search.
  for (size_t k = 3; k <= 4; k++)
    for (bool topo : {false, true}) {
      std::string level = (k == 3 && !topo) ? "quick" : "medium";
      if (k == 3 && topo)
        level = "hard";
      add(std::string(topo ? "T" : "") + "Grid" + std::to_string(k) +
              "_in_Grid5",
          level, []() { return grid_graph(5, 5); },
          [k]() { return grid_graph(k, k); }, topo, 1);
    }
  // Doubled cycles: the antichain of topological minors.
  for (size_t m = 5; m <= 8; m++) {
    std::string level = m <= 5 ? "quick" : (m <= 7 ? "medium" : "hard");
    add("DoubledCycle" + std::to_string(m - 1) + "_in_" + std::to_string(m),
        level, [m]() { return doubled_cycle(m); },
        [m]() { return doubled_cycle(m - 1); }, true, 0);
  }
  add("DoubledCycle3_in_6", "medium", []() { return doubled_cycle(6); },
      []() { return doubled_cycle(3); }, true, 0);
  return l;
}

int main(int argc, char *argv[]) {
  try {
    if (argc < 2) {
      std::cerr << "GRAPH_BenchMinor list\n";
      std::cerr << "GRAPH_BenchMinor run [name] [--no-shortcuts]\n";
      return -1;
    }
    if (std::string(argv[argc - 1]) == "--no-shortcuts") {
      graph_minor::minor_shortcuts = false;
      argc--;
    }
    std::string mode = argv[1];
    std::vector<BenchInstance> l_inst = get_instances();
    if (mode == "list") {
      for (auto &inst : l_inst)
        std::cout << inst.name << " " << inst.level << " " << inst.expected
                  << "\n";
      return 0;
    }
    if (mode != "run" || argc != 3) {
      std::cerr << "GRAPH_BenchMinor run [name] [--no-shortcuts]\n";
      return -1;
    }
    std::string name = argv[2];
    for (auto &inst : l_inst) {
      if (inst.name != name)
        continue;
      Tgr G = inst.f_G(), H = inst.f_H();
      std::ostringstream os;
      auto time_start = std::chrono::steady_clock::now();
      bool result = false, model_ok = true;
      if (inst.topological) {
        std::optional<TopologicalMinorModel> opt =
            GRAPH_FindTopologicalMinorModel(G, H, os);
        result = opt.has_value();
        if (opt)
          model_ok = GRAPH_IsTopologicalMinorModel(G, H, *opt);
      } else {
        std::optional<std::vector<size_t>> opt =
            GRAPH_FindMinorModel(G, H, os);
        result = opt.has_value();
        if (opt)
          model_ok = GRAPH_IsMinorModel(G, H, *opt);
      }
      std::chrono::duration<double> dur =
          std::chrono::steady_clock::now() - time_start;
      std::string status = "OK";
      if (inst.expected != -1 && static_cast<int>(result) != inst.expected)
        status = "WRONG";
      if (!model_ok)
        status = "BADMODEL";
      std::printf("%-28s %4zu %5zu %3zu %4zu %-5s %d %2d %10.4f %s\n",
                  inst.name.c_str(), G.GetNbVert(), nb_edge(G), H.GetNbVert(),
                  nb_edge(H), inst.topological ? "topo" : "minor",
                  static_cast<int>(result), inst.expected, dur.count(),
                  status.c_str());
      return status == "OK" ? 0 : 1;
    }
    std::cerr << "No instance named " << name << "\n";
    return -1;
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
