// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
// clang-format on

int main(int argc, char *argv[]) {
  try {
    if (argc != 3) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "GRAPH_TestMinor [FileG] [FileH]\n";
      std::cerr << "\n";
      std::cerr << "It tests whether the graph H is a minor of the graph G.\n";
      std::cerr << "If yes, the branch sets of H in G are printed.\n";
      return -1;
    }
    std::string FileG = argv[1];
    std::string FileH = argv[2];
    GraphListAdj G = GRAPH_ReadFile<GraphListAdj>(FileG);
    GraphListAdj H = GRAPH_ReadFile<GraphListAdj>(FileH);
    std::cerr << "|V(G)|=" << G.GetNbVert() << " |V(H)|=" << H.GetNbVert()
              << "\n";
    std::optional<std::vector<size_t>> opt =
        GRAPH_FindMinorModel(G, H, std::cerr);
    if (opt) {
      std::vector<size_t> const &model = *opt;
      if (!GRAPH_IsMinorModel(G, H, model)) {
        std::cerr << "The model is incorrect, that is a bug\n";
        throw TerminalException{1};
      }
      std::cout << "H is a minor of G\n";
      for (size_t h = 0; h < H.GetNbVert(); h++) {
        std::cout << "B_" << h << " =";
        for (size_t v = 0; v < G.GetNbVert(); v++)
          if (model[v] == h)
            std::cout << " " << v;
        std::cout << "\n";
      }
    } else {
      std::cout << "H is not a minor of G\n";
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
