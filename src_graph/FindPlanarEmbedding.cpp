// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "GRAPH_GraphicalFunctions.h"
#include "GRAPH_Planarity.h"
// clang-format on

// Tests whether a graph is planar. If it is, prints a planar embedding (the
// rotation system and the faces), otherwise a Kuratowski subgraph (a
// subdivision of K_5 or K_{3,3}). The certificate is checked before being
// printed.

void write_list(std::ostream &os, std::vector<size_t> const &l, int shift) {
  for (size_t i = 0; i < l.size(); i++) {
    if (i > 0)
      os << ",";
    os << (l[i] + shift);
  }
}

void write_text(std::ostream &os, GraphListAdj const &GR,
                PlanarityCertificate const &cert,
                std::vector<std::vector<size_t>> const &l_face,
                std::string const &k_type) {
  if (cert.is_planar) {
    os << "planar\n";
    size_t n = GR.GetNbVert();
    os << "rotation system (the cyclic order of the neighbors):\n";
    for (size_t v = 0; v < n; v++) {
      os << v << " :";
      for (auto &u : cert.rotation[v])
        os << " " << u;
      os << "\n";
    }
    os << l_face.size() << " faces (the vertices along the boundary):\n";
    for (auto &face : l_face) {
      for (size_t i = 0; i < face.size(); i++)
        os << (i > 0 ? " " : "") << face[i];
      os << "\n";
    }
  } else {
    os << "not planar\n";
    os << "Kuratowski subgraph, a subdivision of " << k_type << ", "
       << cert.kuratowski_edges.size() << " edges:\n";
    for (auto &e : cert.kuratowski_edges)
      os << e.first << " " << e.second << "\n";
  }
}

// GAP output, with the vertices numbered from 1.
void write_gap(std::ostream &os, PlanarityCertificate const &cert,
               std::vector<std::vector<size_t>> const &l_face,
               std::string const &k_type) {
  auto write_ll = [&](std::vector<std::vector<size_t>> const &ll) -> void {
    os << "[";
    for (size_t i = 0; i < ll.size(); i++) {
      if (i > 0)
        os << ",";
      os << "[";
      write_list(os, ll[i], 1);
      os << "]";
    }
    os << "]";
  };
  if (cert.is_planar) {
    os << "return rec(isPlanar:=true, rotation:=";
    write_ll(cert.rotation);
    os << ", faces:=";
    write_ll(l_face);
    os << ");\n";
  } else {
    std::vector<std::vector<size_t>> ll;
    for (auto &e : cert.kuratowski_edges)
      ll.push_back({e.first, e.second});
    os << "return rec(isPlanar:=false, kuratowskiType:=\"" << k_type
       << "\", kuratowskiEdges:=";
    write_ll(ll);
    os << ");\n";
  }
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    if (argc != 2 && argc != 4) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "FindPlanarEmbedding [FileGraph]\n";
      std::cerr << "or\n";
      std::cerr << "FindPlanarEmbedding [FileGraph] [OutFormat] [FileOut]\n";
      std::cerr << "\n";
      std::cerr << "FileGraph : the graph, in the format of GRAPH_Read\n";
      std::cerr << "OutFormat : text or GAP (the GAP output numbers the "
                   "vertices from 1)\n";
      std::cerr << "FileOut   : the output file, or stdout or stderr\n";
      std::cerr << "\n";
      std::cerr << "If the graph is planar, it prints a planar embedding: the "
                   "cyclic order of the\n";
      std::cerr << "neighbors around every vertex, and the faces. Otherwise "
                   "it prints a Kuratowski\n";
      std::cerr << "subgraph, a subdivision of K5 or K33.\n";
      return -1;
    }
    std::string FileGraph = argv[1];
    std::string OutFormat = "text";
    std::string FileOut = "stdout";
    if (argc == 4) {
      OutFormat = argv[2];
      FileOut = argv[3];
    }
    if (OutFormat != "text" && OutFormat != "GAP") {
      std::cerr << "OutFormat should be text or GAP\n";
      throw TerminalException{1};
    }
    GraphListAdj GR = GRAPH_ReadFile<GraphListAdj>(FileGraph);
    size_t n = GR.GetNbVert();
    for (size_t v = 0; v < n; v++)
      for (auto &u : GR.Adjacency(v))
        if (u == v || u >= n) {
          std::cerr << "The graph should be simple, with vertices in 0.."
                    << (n - 1) << "\n";
          throw TerminalException{1};
        }
    PlanarityCertificate cert = GRAPH_PlanarityCertificate(GR);
    std::vector<std::vector<size_t>> l_face;
    std::string k_type;
    if (cert.is_planar) {
      if (!GRAPH_IsPlanarEmbedding(GR, cert.rotation)) {
        std::cerr << "The embedding is not planar, a bug\n";
        throw TerminalException{1};
      }
      l_face = GRAPH_PlanarFaces(GR, cert.rotation);
    } else {
      std::optional<std::string> opt =
          GRAPH_KuratowskiType(GR, cert.kuratowski_edges);
      if (!opt) {
        std::cerr << "The Kuratowski subgraph is not correct, a bug\n";
        throw TerminalException{1};
      }
      k_type = *opt;
    }
    std::cerr << "n=" << n << " planar=" << cert.is_planar << "\n";
    auto f_print = [&](std::ostream &os) -> void {
      if (OutFormat == "text")
        write_text(os, GR, cert, l_face, k_type);
      else
        write_gap(os, cert, l_face, k_type);
    };
    FILE_PrintStderrStdoutFile(FileOut, f_print);
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of the program\n";
    exit(e.eVal);
  }
  runtime(time);
}
