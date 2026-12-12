// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Domination.h"
// clang-format on

int main(int argc, char *argv[]) {
  try {
    if (argc < 2 || argc > 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "GRAPH_TestDomination [FileG]\n";
      std::cerr << "or\n";
      std::cerr << "GRAPH_TestDomination [FileG] [distance]\n";
      std::cerr << "or\n";
      std::cerr << "GRAPH_TestDomination [FileG] [distance] total\n";
      std::cerr << "\n";
      std::cerr << "It computes a minimum dominating set of G: every vertex "
                   "is at distance at most [distance] (default 1) of the "
                   "set.\n";
      std::cerr << "With total, every vertex has to be at distance between "
                   "1 and [distance] of the set (total domination).\n";
      return -1;
    }
    std::string FileG = argv[1];
    DominationType type;
    if (argc >= 3)
      type.distance = ParseScalar<size_t>(argv[2]);
    if (argc == 4) {
      std::string opt = argv[3];
      if (opt != "total") {
        std::cerr << "The third argument should be \"total\"\n";
        throw TerminalException{1};
      }
      type.total = true;
    }
    GraphListAdj G = GRAPH_ReadFile<GraphListAdj>(FileG);
    std::cerr << "|V(G)|=" << G.GetNbVert() << "\n";
    std::optional<std::vector<size_t>> opt =
        GRAPH_MinimumDominatingSet(G, type, std::cerr);
    if (opt) {
      if (!GRAPH_IsDominatingSet(G, *opt, type)) {
        std::cerr << "The set is not dominating, that is a bug\n";
        throw TerminalException{1};
      }
      std::cout << "domination number = " << opt->size() << "\n";
      std::cout << "dominating set =";
      for (auto &v : *opt)
        std::cout << " " << v;
      std::cout << "\n";
    } else {
      std::cout << "There is no dominating set\n";
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
