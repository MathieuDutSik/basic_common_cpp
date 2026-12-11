// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Minor.h"
// clang-format on

int main(int argc, char *argv[]) {
  try {
    if (argc != 3 && argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "GRAPH_TestMinor [FileG] [FileH]\n";
      std::cerr << "or\n";
      std::cerr << "GRAPH_TestMinor [FileG] [FileH] [induced|topological]\n";
      std::cerr << "\n";
      std::cerr << "It tests whether the graph H is a minor (or an induced "
                   "minor, or a topological minor) of the graph G.\n";
      std::cerr << "If yes, the branch sets of H in G are printed (for a "
                   "topological minor: the branch vertices and the paths).\n";
      return -1;
    }
    std::string FileG = argv[1];
    std::string FileH = argv[2];
    std::string type = "minor";
    if (argc == 4) {
      type = argv[3];
      if (type != "induced" && type != "topological") {
        std::cerr << "The third argument should be \"induced\" or "
                     "\"topological\"\n";
        throw TerminalException{1};
      }
    }
    GraphListAdj G = GRAPH_ReadFile<GraphListAdj>(FileG);
    GraphListAdj H = GRAPH_ReadFile<GraphListAdj>(FileH);
    std::cerr << "|V(G)|=" << G.GetNbVert() << " |V(H)|=" << H.GetNbVert()
              << "\n";
    if (type == "topological") {
      std::optional<TopologicalMinorModel> opt =
          GRAPH_FindTopologicalMinorModel(G, H, std::cerr);
      if (opt) {
        if (!GRAPH_IsTopologicalMinorModel(G, H, *opt)) {
          std::cerr << "The model is incorrect, that is a bug\n";
          throw TerminalException{1};
        }
        std::cout << "H is a topological minor of G\n";
        for (size_t h = 0; h < H.GetNbVert(); h++)
          std::cout << "b_" << h << " = " << opt->branch_vertices[h] << "\n";
        for (size_t i = 0; i < opt->edges.size(); i++) {
          std::cout << "path " << opt->edges[i].first << "-"
                    << opt->edges[i].second << " :";
          for (auto &v : opt->paths[i])
            std::cout << " " << v;
          std::cout << "\n";
        }
      } else {
        std::cout << "H is not a topological minor of G\n";
      }
    } else {
      bool induced = type == "induced";
      std::string name = induced ? "an induced minor" : "a minor";
      std::optional<std::vector<size_t>> opt =
          induced ? GRAPH_FindInducedMinorModel(G, H, std::cerr)
                  : GRAPH_FindMinorModel(G, H, std::cerr);
      if (opt) {
        std::vector<size_t> const &model = *opt;
        bool is_correct = induced ? GRAPH_IsInducedMinorModel(G, H, model)
                                  : GRAPH_IsMinorModel(G, H, model);
        if (!is_correct) {
          std::cerr << "The model is incorrect, that is a bug\n";
          throw TerminalException{1};
        }
        std::cout << "H is " << name << " of G\n";
        for (size_t h = 0; h < H.GetNbVert(); h++) {
          std::cout << "B_" << h << " =";
          for (size_t v = 0; v < G.GetNbVert(); v++)
            if (model[v] == h)
              std::cout << " " << v;
          std::cout << "\n";
        }
      } else {
        std::cout << "H is not " << name << " of G\n";
      }
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the code\n";
    exit(e.eVal);
  }
}
