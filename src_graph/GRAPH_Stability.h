// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_STABILITY_H_
#define SRC_GRAPH_GRAPH_STABILITY_H_

// Maximum stable sets of graphs.
//
// A stable (independent) set of a graph G is a set S of pairwise
// non-adjacent vertices. The stability number alpha(G) is the maximum size
// of a stable set. Computing it is NP-hard.
//
// S is stable if and only if its complement V(G) - S is a vertex cover,
// that is meets every edge. So alpha(G) = |V(G)| - tau(G) with tau(G) the
// minimum size of a vertex cover, and a minimum vertex cover is a minimum
// set cover: the universe is the set of edges, and each vertex v gives the
// set of the edges incident to v. It is solved by the branch and bound of
// GRAPH_Domination.h (graph_domination::minimum_set_cover), with its
// reductions (a vertex of degree 1 can be replaced by its neighbor in the
// cover, etc.) and its lower bounds from the LP relaxation.
//
// A vertex with a loop is adjacent to itself, so it is in no stable set: its
// loop is an element of the universe contained in its set only, which forces
// the vertex into the cover.
//
// The LP relaxation of the vertex cover is weak for dense graphs: x_v = 1/2
// is always feasible, so the bound is at most |V(G)|/2 while tau(G) is close
// to |V(G)| when alpha(G) is small. The method is therefore best when
// alpha(G) is a sizable fraction of |V(G)|, for example the sparse graphs.
// The instances of the copositivity programs (alpha(G) through the
// copositivity of t (I + A_G) - J, de Klerk and Pasechnik) have a few tens
// of vertices, which is well within its range.
//
// Weighted stable sets. For positive weights w_v the weighted stability
// number alpha_w(G) is the maximum of w(S) = sum_{v in S} w_v over the stable
// sets S. The vertex cover reduction does not carry over well (the LP bound
// is weighted, the set cover solver is not), so it has its own branch and
// bound, the weighted version of the clique algorithms of Carraghan-Pardalos
// and Tomita (MCQ) applied to the stable sets:
//   * At a node, with the current stable set C and the candidates P (the
//     vertices not adjacent to C), P is covered greedily by cliques of G
//     Q_1, ..., Q_r. A stable set meets every clique at most once, so the
//     stable sets in Q_1 u ... u Q_k have weight at most
//     max w(Q_1) + ... + max w(Q_k).
//   * The candidates are taken in the reverse order of this cover, and the
//     branch stops as soon as w(C) plus the bound of the remaining
//     candidates cannot beat the best set found.
// The vertices are first sorted by decreasing weight, so that the heavy
// vertices open the cliques of the cover.
//
// The clique cover bound is good for the dense graphs and weak for the
// sparse ones, where the cliques are small: the opposite of the vertex cover
// method above. For random weighted graphs with edge density 0.3 or more the
// search takes a few milliseconds up to 80 vertices; at density 0.1 it takes
// 0.1 s for 80 vertices and is out of reach (minutes) for 120.
//
// The weights have a type T with an exact addition and comparison: integers
// (int, int64_t, mpz_class) or rationals (mpq_class, the boost rationals).
// They must be positive (checked under SANITY_CHECK_WEIGHTED_STABILITY): a
// vertex of weight <= 0 can be removed beforehand, it never improves a
// stable set. With an inexact type (double) the
// comparisons, in particular the equalities used by the enumeration of all
// the optimal sets, are unreliable.
//
// Main functions:
//   GRAPH_MaximumStableSet(G, os)  a maximum stable set, sorted
//   GRAPH_StabilityNumber(G, os)   alpha(G)
//   GRAPH_IsStableSet(G, S)        check of a set
//   GRAPH_MaximumWeightStableSet(G, w, os)     a maximum weight stable set
//   GRAPH_WeightedStabilityNumber(G, w, os)    alpha_w(G)
//   GRAPH_AllMaximumWeightStableSets(G, w, os) all of them
//   GRAPH_StableSetOfWeightAbove(G, w, c, os)  a stable set of weight > c,
//                                              if any (alpha_w(G) > c)

// clang-format off
#include "Boost_bitset.h"
#include "GRAPH_Domination.h"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <optional>
#include <ostream>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_WEIGHTED_STABILITY
#endif

namespace graph_stability {

// The set cover instance of the vertex covers of G: the elements are the
// edges {u, v} with u <= v (a loop has u = v), the set of a vertex is the
// list of its edges.
template <typename Tgr>
graph_domination::SetCoverInstance vertex_cover_instance(Tgr const &G) {
  size_t n = G.GetNbVert();
  std::vector<std::pair<size_t, size_t>> l_edge;
  for (size_t v = 0; v < n; v++)
    for (auto &u : G.Adjacency(v)) {
      size_t a = std::min(u, v), b = std::max(u, v);
      l_edge.push_back({a, b});
    }
  std::sort(l_edge.begin(), l_edge.end());
  l_edge.erase(std::unique(l_edge.begin(), l_edge.end()), l_edge.end());
  std::vector<std::vector<size_t>> set_elems(n);
  for (size_t e = 0; e < l_edge.size(); e++) {
    set_elems[l_edge[e].first].push_back(e);
    if (l_edge[e].second != l_edge[e].first)
      set_elems[l_edge[e].second].push_back(e);
  }
  return graph_domination::make_set_cover(l_edge.size(), std::move(set_elems));
}


// The branch and bound of the weighted stable sets, see the comment at the
// top of the file. The vertices are renumbered by decreasing weight; the
// sets returned use the original numbering.
template <typename T> struct WeightedStableSetSearch {
  enum class Mode { maximum, all_maximum, above_threshold };

  size_t n;
  Mode mode;
  std::vector<T> weight;          // in the internal numbering
  std::vector<size_t> to_orig;    // internal vertex -> original vertex
  std::vector<boost::dynamic_bitset<>> adj;     // adjacency, no loops
  std::vector<boost::dynamic_bitset<>> non_adj; // non adjacency, no self
  boost::dynamic_bitset<> initial; // the vertices without a loop
  bool has_best = false;
  T best;
  std::vector<std::vector<size_t>> best_sets;
  bool stop = false;
  std::vector<size_t> current;
  size_t n_node = 0;

  template <typename Tgr>
  WeightedStableSetSearch(Tgr const &G, std::vector<T> const &w, Mode mode)
      : n(G.GetNbVert()), mode(mode), best(0) {
    T zero(0);
#ifdef SANITY_CHECK_WEIGHTED_STABILITY
    if (w.size() != n) {
      std::cerr << "STAB: the number of weights " << w.size()
                << " differs from the number of vertices " << n << "\n";
      throw TerminalException{1};
    }
    for (size_t v = 0; v < n; v++) {
      if (w[v] <= zero) {
        std::cerr << "STAB: the weight of the vertex " << v
                  << " is not positive\n";
        throw TerminalException{1};
      }
    }
#endif
    std::vector<size_t> degree(n, 0);
    for (size_t v = 0; v < n; v++)
      degree[v] = G.Adjacency(v).size();
    to_orig.resize(n);
    std::iota(to_orig.begin(), to_orig.end(), 0);
    std::stable_sort(to_orig.begin(), to_orig.end(),
                     [&](size_t a, size_t b) -> bool {
                       if (w[a] != w[b])
                         return w[b] < w[a];
                       return degree[a] > degree[b];
                     });
    std::vector<size_t> to_int(n);
    for (size_t i = 0; i < n; i++)
      to_int[to_orig[i]] = i;
    weight.resize(n, zero);
    for (size_t i = 0; i < n; i++)
      weight[i] = w[to_orig[i]];
    adj.assign(n, boost::dynamic_bitset<>(n));
    initial = boost::dynamic_bitset<>(n);
    initial.set();
    for (size_t v = 0; v < n; v++)
      for (auto &u : G.Adjacency(v)) {
        size_t a = to_int[v], b = to_int[u];
        if (a == b) {
          initial.reset(a);
        } else {
          adj[a].set(b);
          adj[b].set(a);
        }
      }
    non_adj.assign(n, boost::dynamic_bitset<>(n));
    for (size_t a = 0; a < n; a++) {
      non_adj[a] = ~adj[a];
      non_adj[a].reset(a);
    }
  }

  void record(T const &w_cur) {
    std::vector<size_t> S;
    for (auto &v : current)
      S.push_back(to_orig[v]);
    std::sort(S.begin(), S.end());
    if (mode == Mode::all_maximum) {
      if (!has_best || best < w_cur) {
        has_best = true;
        best = w_cur;
        best_sets.clear();
      }
      if (w_cur == best)
        best_sets.push_back(S);
      return;
    }
    if (mode == Mode::above_threshold) {
      if (best < w_cur) {
        best = w_cur;
        best_sets = {S};
        stop = true;
      }
      return;
    }
    if (!has_best || best < w_cur) {
      has_best = true;
      best = w_cur;
      best_sets = {S};
    }
  }

  // Whether no stable set of weight at most w_bound needs to be considered.
  bool prune(T const &w_bound) const {
    if (!has_best)
      return false;
    if (mode == Mode::all_maximum)
      return w_bound < best;
    return w_bound <= best;
  }

  void expand(boost::dynamic_bitset<> P, T const &w_cur) {
    n_node++;
    if (mode == Mode::above_threshold && best < w_cur) {
      record(w_cur);
      return;
    }
    if (P.none()) {
      record(w_cur);
      return;
    }
    // The greedy cover of P by cliques and the bounds of its prefixes.
    std::vector<size_t> order;
    std::vector<T> bound;
    boost::dynamic_bitset<> U = P;
    T cumul(0);
    while (U.any()) {
      boost::dynamic_bitset<> Q = U;
      size_t n_before = order.size();
      // The vertices are sorted by decreasing weight, so the first one of
      // the clique has the maximum weight.
      T w_max = weight[Q.find_first()];
      while (Q.any()) {
        size_t v = Q.find_first();
        U.reset(v);
        Q.reset(v);
        Q &= adj[v];
        order.push_back(v);
      }
      cumul += w_max;
      for (size_t i = n_before; i < order.size(); i++)
        bound.push_back(cumul);
    }
    for (size_t i = order.size(); i-- > 0;) {
      if (prune(w_cur + bound[i]))
        return;
      size_t v = order[i];
      current.push_back(v);
      expand(P & non_adj[v], w_cur + weight[v]);
      current.pop_back();
      if (stop)
        return;
      P.reset(v);
    }
  }

  void run([[maybe_unused]] std::ostream &os) {
    expand(initial, T(0));
#ifdef DEBUG_WEIGHTED_STABILITY
    os << "STAB: n=" << n << " n_node=" << n_node
       << " |best_sets|=" << best_sets.size() << "\n";
#endif
  }
};

} // namespace graph_stability

template <typename Tgr>
bool GRAPH_IsStableSet(Tgr const &G, std::vector<size_t> const &S) {
  size_t n = G.GetNbVert();
  std::vector<uint8_t> in_set(n, 0);
  for (auto &v : S) {
    if (v >= n || in_set[v] == 1)
      return false;
    in_set[v] = 1;
  }
  for (auto &v : S)
    for (auto &u : G.Adjacency(v))
      if (in_set[u] == 1)
        return false;
  return true;
}

template <typename Tgr>
std::vector<size_t> GRAPH_MaximumStableSet(Tgr const &G, std::ostream &os) {
  size_t n = G.GetNbVert();
  graph_domination::SetCoverInstance I =
      graph_stability::vertex_cover_instance(G);
  // Every edge is in the set of its end points, so the instance has a cover
  // (all the vertices) and the optional is always filled.
  std::optional<std::vector<size_t>> opt =
      graph_domination::minimum_set_cover(I, os);
  std::vector<uint8_t> in_cover(n, 0);
  for (auto &v : *opt)
    in_cover[v] = 1;
  std::vector<size_t> S;
  for (size_t v = 0; v < n; v++)
    if (in_cover[v] == 0)
      S.push_back(v);
  return S;
}

template <typename Tgr>
size_t GRAPH_StabilityNumber(Tgr const &G, std::ostream &os) {
  return GRAPH_MaximumStableSet(G, os).size();
}

template <typename T> struct WeightedStableSet {
  T weight;
  std::vector<size_t> set;
};

template <typename T> struct AllMaximumWeightStableSets {
  T weight;
  std::vector<std::vector<size_t>> sets;
};

// A stable set of maximum weight, sorted. The weights are positive.
template <typename T, typename Tgr>
WeightedStableSet<T> GRAPH_MaximumWeightStableSet(Tgr const &G,
                                                  std::vector<T> const &w,
                                                  std::ostream &os) {
  using Search = graph_stability::WeightedStableSetSearch<T>;
  Search search(G, w, Search::Mode::maximum);
  search.run(os);
  return {search.best, search.best_sets[0]};
}

template <typename T, typename Tgr>
T GRAPH_WeightedStabilityNumber(Tgr const &G, std::vector<T> const &w,
                                std::ostream &os) {
  return GRAPH_MaximumWeightStableSet(G, w, os).weight;
}

// All the stable sets of maximum weight, each sorted, in lexicographic
// order. Since the weights are positive, they are maximal for the
// inclusion. Their number can be exponential in the number of vertices.
template <typename T, typename Tgr>
AllMaximumWeightStableSets<T>
GRAPH_AllMaximumWeightStableSets(Tgr const &G, std::vector<T> const &w,
                                 std::ostream &os) {
  using Search = graph_stability::WeightedStableSetSearch<T>;
  Search search(G, w, Search::Mode::all_maximum);
  search.run(os);
  std::sort(search.best_sets.begin(), search.best_sets.end());
  return {search.best, search.best_sets};
}

// A stable set of weight > c if there is one, that is if alpha_w(G) > c.
// The search stops at the first one found, and the bound c prunes from the
// start, so it is faster than the computation of alpha_w(G).
template <typename T, typename Tgr>
std::optional<WeightedStableSet<T>>
GRAPH_StableSetOfWeightAbove(Tgr const &G, std::vector<T> const &w,
                             T const &c, std::ostream &os) {
  using Search = graph_stability::WeightedStableSetSearch<T>;
  Search search(G, w, Search::Mode::above_threshold);
  search.has_best = true;
  search.best = c;
  search.run(os);
  if (!search.stop)
    return {};
  return WeightedStableSet<T>{search.best, search.best_sets[0]};
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_STABILITY_H_
// clang-format on
