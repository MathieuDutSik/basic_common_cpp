// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_PfaffianOrientation.h"
// clang-format on

// The number of domino tilings of a region, or more generally the number
// of perfect matchings of a planar graph, by a Pfaffian orientation of
// Kasteleyn and a determinant (bipartite graph) or a Pfaffian.

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    if (argc != 3 && argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "CountDominoTilings rectangle [a] [b]\n";
      std::cerr << "CountDominoTilings region [FileRegion]\n";
      std::cerr << "CountDominoTilings graph [FileGraph]\n";
      std::cerr << "\n";
      std::cerr << "rectangle : the domino tilings of the a x b rectangle\n";
      std::cerr << "region    : the domino tilings of the region drawn in "
                   "FileRegion, a cell being\n";
      std::cerr << "            one of the characters #, X, x, 1 (any other "
                   "character is empty)\n";
      std::cerr << "graph     : the perfect matchings of a planar graph, in "
                   "the format of GRAPH_Read\n";
      std::cerr << "The count is printed on stdout.\n";
      return -1;
    }
    std::string mode = argv[1];
    std::optional<GraphListAdj> opt_gr;
    if (mode == "rectangle" && argc == 4) {
      size_t a = ParseScalar<size_t>(argv[2]);
      size_t b = ParseScalar<size_t>(argv[3]);
      opt_gr = GRAPH_RectangleGridGraph(a, b);
    } else if (mode == "region" && argc == 3) {
      std::string FileRegion = argv[2];
      if (!FILE_IsExistingFile(FileRegion)) {
        std::cerr << "The file " << FileRegion << " is missing\n";
        throw TerminalException{1};
      }
      std::ifstream is(FileRegion);
      opt_gr = GRAPH_GridRegionGraph(GRAPH_ReadRegion(is));
    } else if (mode == "graph" && argc == 3) {
      opt_gr = GRAPH_ReadFile<GraphListAdj>(argv[2]);
    } else {
      std::cerr << "Wrong arguments\n";
      throw TerminalException{1};
    }
    GraphListAdj const &GR = *opt_gr;
    std::cerr << "n=" << GR.GetNbVert()
              << " bipartite=" << GRAPH_Bipartition(GR).has_value() << "\n";
    std::optional<mpz_class> opt = GRAPH_CountPerfectMatchingsPlanar<mpz_class>(GR);
    if (!opt) {
      std::cerr << "The graph is not planar: Kasteleyn's method does not "
                   "apply\n";
      throw TerminalException{1};
    }
    std::cout << *opt << "\n";
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of the program\n";
    exit(e.eVal);
  }
  runtime(time);
}
