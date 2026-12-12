// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GRAPH_GRAPH_DOMINATION_H_
#define SRC_GRAPH_GRAPH_DOMINATION_H_

// Minimum dominating sets of graphs.
//
// A dominating set of a graph G is a set D of vertices such that every
// vertex of G is in D or adjacent to a vertex of D. The domination number
// gamma(G) is the minimum size of a dominating set. Computing it is NP-hard,
// the code below is an exact branch and bound which is practical for graphs
// with up to a few hundred vertices (depending on the structure).
//
// Variants (DominationType):
// * distance-k domination: every vertex is at distance at most k from D
//   (k = 1 is the usual domination, k = 0 forces D = V(G)).
// * total domination: every vertex is at distance between 1 and k from a
//   vertex of D, that is for k = 1 every vertex (including the ones of D)
//   is adjacent to a vertex of D. It exists if and only if G has no
//   isolated vertex (for k >= 1).
//
// All the variants are instances of the minimum set cover problem: the
// universe is V(G), and each vertex v gives the set S_v of vertices it
// dominates (the closed ball of radius k, minus v for total domination).
// The solver works on general set cover instances (minimum_set_cover) and
// proceeds as follows:
//
// 1. Reductions, applied until nothing changes:
//    * an element contained in a single set forces that set;
//    * element dominance: if every set containing e2 contains e, then e is
//      covered as soon as e2 is, so e is removed (for domination: a leaf
//      dominates its neighbor);
//    * set dominance: if S_s is included in S_t (restricted to the
//      remaining elements), then s can be replaced by t in any solution, so
//      s is removed.
// 2. The remaining instance is split into connected components, which are
//    solved independently.
// 3. Each component is solved by a branch and bound:
//    * initial upper bound by the greedy algorithm (largest number of new
//      elements covered) followed by the removal of redundant sets;
//    * branching on an uncovered element e with the fewest remaining sets
//      S_1, ..., S_r: the i-th branch selects S_i and forbids S_1, ...,
//      S_{i-1}, so that each solution is found once;
//    * propagation: an uncovered element with a single remaining set forces
//      it;
//    * cheap lower bounds: feasible solutions y of the dual of the LP
//      relaxation (maximize sum y_e subject to sum_{e in S} y_e <= 1 for
//      each set S): a packing (uncovered elements whose remaining sets are
//      pairwise disjoint, y_e = 1), and the fractional solution
//      y_e = 1 / max_{S contains e} |S cap U| (U the uncovered elements)
//      completed greedily;
//    * Lagrangian lower bound: with multipliers u_e >= 0,
//        L(u) = sum_e u_e + sum_S min(0, 1 - sum_{e in S} u_e)
//      is a lower bound, maximized by subgradient steps, warm started from
//      the previous node. It is close to the LP relaxation bound (e.g.
//      31.42 for 31.57 on the 12 x 12 grid) and divides the number of
//      nodes by 100 to 1000 compared with the cheap bounds alone;
//    * reduced cost fixing: with c_S = 1 - sum_{e in S} u_e, if
//      L(u) + c_S (resp. L(u) - c_S) exceeds the number of sets allowed,
//      then S is forbidden (resp. selected);
//    * if the uncovered elements split into several components, these are
//      reduced (step 1) and solved independently.
//
// SageMath (src/sage/graphs/domination.py) solves the same problem with a
// Mixed Integer Linear Program: binary variables b_v and the constraints
// sum_{u in S_v} b_u >= 1, minimizing sum b_v. Our lower bounds come from
// the relaxation of the same program. SageMath also has independent and
// connected domination, which are not set cover problems and are not
// treated here.
//
// The problem is hard in general, and the integrality gap is the main
// difficulty: for the n x n grids, the LP bound is about n^2/5 + O(1)
// while gamma = floor((n+2)^2/5) - 4 for n >= 16; for dense random graphs
// the gap is larger still.
//
// Main functions:
//   GRAPH_MinimumDominatingSet(G, os)          minimum dominating set
//   GRAPH_MinimumDominatingSet(G, type, os)    with a DominationType,
//                                              std::nullopt if none exists
//   GRAPH_DominationNumber(G, os)              gamma(G)
//   GRAPH_IsDominatingSet(G, D[, type])        check of a set
//   graph_domination::minimum_set_cover(I, os) minimum set cover of a
//                                              general instance

// clang-format off
#include "Temp_common.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <queue>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_GRAPH_DOMINATION
#endif

namespace graph_domination {
// Number of subgradient iterations at the root and at the other nodes
// (warm started from the previous node). More iterations give fewer
// nodes but each node is slower: 15 was the best in our tests.
inline constexpr size_t ITER_ROOT = 300;
inline constexpr size_t ITER_NODE = 15;

// A set cover instance. set_elems[s] is the sorted list of the elements of
// the set s, elem_sets[e] the sorted list of the sets containing e.
struct SetCoverInstance {
  size_t n_elem;
  size_t n_set;
  std::vector<std::vector<size_t>> set_elems;
  std::vector<std::vector<size_t>> elem_sets;
};

inline SetCoverInstance
make_set_cover(size_t n_elem, std::vector<std::vector<size_t>> set_elems) {
  size_t n_set = set_elems.size();
  std::vector<std::vector<size_t>> elem_sets(n_elem);
  for (size_t s = 0; s < n_set; s++) {
    std::vector<size_t> &l = set_elems[s];
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
    for (auto &e : l)
      elem_sets[e].push_back(s);
  }
  return {n_elem, n_set, std::move(set_elems), std::move(elem_sets)};
}

inline bool is_set_cover(SetCoverInstance const &I,
                         std::vector<size_t> const &l_set) {
  std::vector<uint8_t> covered(I.n_elem, 0);
  for (auto &s : l_set) {
    if (s >= I.n_set)
      return false;
    for (auto &e : I.set_elems[s])
      covered[e] = 1;
  }
  for (size_t e = 0; e < I.n_elem; e++)
    if (covered[e] == 0)
      return false;
  return true;
}

// Greedy cover followed by the removal of the redundant sets. The instance
// is assumed to be coverable.
inline std::vector<size_t> greedy_set_cover(SetCoverInstance const &I) {
  std::vector<size_t> gain(I.n_set);
  for (size_t s = 0; s < I.n_set; s++)
    gain[s] = I.set_elems[s].size();
  std::vector<uint8_t> covered(I.n_elem, 0);
  std::priority_queue<std::pair<size_t, size_t>> pq;
  for (size_t s = 0; s < I.n_set; s++)
    if (gain[s] > 0)
      pq.push({gain[s], s});
  std::vector<size_t> sol;
  while (!pq.empty()) {
    auto [g, s] = pq.top();
    pq.pop();
    if (g != gain[s] || g == 0)
      continue;
    sol.push_back(s);
    for (auto &e : I.set_elems[s]) {
      if (covered[e] == 0) {
        covered[e] = 1;
        for (auto &s2 : I.elem_sets[e]) {
          gain[s2]--;
          if (s2 != s && gain[s2] > 0)
            pq.push({gain[s2], s2});
        }
      }
    }
  }
  // Removal of the redundant sets, the latest (smallest) first.
  std::vector<size_t> mult(I.n_elem, 0);
  for (auto &s : sol)
    for (auto &e : I.set_elems[s])
      mult[e]++;
  std::vector<size_t> ret;
  for (size_t i = sol.size(); i-- > 0;) {
    size_t s = sol[i];
    bool redundant = true;
    for (auto &e : I.set_elems[s])
      if (mult[e] == 1)
        redundant = false;
    if (redundant) {
      for (auto &e : I.set_elems[s])
        mult[e]--;
    } else {
      ret.push_back(s);
    }
  }
  return ret;
}

// The result of the reductions: the sets forced in any solution (in the
// numbering of the input), and the reduced instance split into connected
// components, with for each component the original indices of its sets.
struct ReducedSetCover {
  bool feasible;
  std::vector<size_t> forced;
  std::vector<SetCoverInstance> components;
  std::vector<std::vector<size_t>> comp_set_orig;
};

inline ReducedSetCover reduce_set_cover(SetCoverInstance const &I) {
  size_t n_elem = I.n_elem, n_set = I.n_set;
  ReducedSetCover R;
  R.feasible = true;
  std::vector<uint8_t> alive_elem(n_elem, 1), alive_set(n_set, 1);
  // Number of alive sets containing an element, and number of alive
  // elements of a set.
  std::vector<size_t> deg_elem(n_elem), deg_set(n_set);
  for (size_t e = 0; e < n_elem; e++)
    deg_elem[e] = I.elem_sets[e].size();
  for (size_t s = 0; s < n_set; s++)
    deg_set[s] = I.set_elems[s].size();
  auto kill_elem = [&](size_t e) -> void {
    alive_elem[e] = 0;
    for (auto &s : I.elem_sets[e])
      deg_set[s]--;
  };
  auto kill_set = [&](size_t s) -> void {
    alive_set[s] = 0;
    for (auto &e : I.set_elems[s])
      deg_elem[e]--;
  };
  auto select_set = [&](size_t s) -> void {
    R.forced.push_back(s);
    for (auto &e : I.set_elems[s])
      if (alive_elem[e])
        kill_elem(e);
    kill_set(s);
  };
  std::vector<size_t> stamp_set(n_set, 0), stamp_elem(n_elem, 0);
  std::vector<size_t> count_set(n_set, 0);
  size_t stamp = 0;
  bool changed = true;
  while (changed) {
    changed = false;
    // Elements with zero or one alive set.
    for (size_t e = 0; e < n_elem; e++) {
      if (!alive_elem[e])
        continue;
      if (deg_elem[e] == 0) {
        R.feasible = false;
        return R;
      }
      if (deg_elem[e] == 1) {
        for (auto &s : I.elem_sets[e])
          if (alive_set[s]) {
            select_set(s);
            break;
          }
        changed = true;
      }
    }
    // Sets without alive elements.
    for (size_t s = 0; s < n_set; s++)
      if (alive_set[s] && deg_set[s] == 0)
        kill_set(s);
    // Element dominance: e is removed if there is e2 whose alive sets are
    // all sets of e (for equal families, the largest index is removed).
    for (size_t e = 0; e < n_elem; e++) {
      if (!alive_elem[e])
        continue;
      stamp++;
      for (auto &s : I.elem_sets[e])
        if (alive_set[s])
          stamp_set[s] = stamp;
      bool dominated = false;
      for (auto &s : I.elem_sets[e]) {
        if (!alive_set[s] || dominated)
          continue;
        for (auto &e2 : I.set_elems[s]) {
          if (e2 == e || !alive_elem[e2] || stamp_elem[e2] == stamp)
            continue;
          stamp_elem[e2] = stamp;
          if (deg_elem[e2] > deg_elem[e])
            continue;
          if (deg_elem[e2] == deg_elem[e] && e2 > e)
            continue;
          bool incl = true;
          for (auto &s2 : I.elem_sets[e2])
            if (alive_set[s2] && stamp_set[s2] != stamp) {
              incl = false;
              break;
            }
          if (incl) {
            dominated = true;
            break;
          }
        }
      }
      if (dominated) {
        kill_elem(e);
        changed = true;
      }
    }
    // Set dominance: s is removed if there is t containing all the alive
    // elements of s (for equal sets, the largest index is removed).
    for (size_t s = 0; s < n_set; s++) {
      if (!alive_set[s])
        continue;
      if (deg_set[s] == 0) {
        kill_set(s);
        continue;
      }
      // The alive element of s in the fewest alive sets.
      size_t e_min = std::numeric_limits<size_t>::max();
      for (auto &e : I.set_elems[s])
        if (alive_elem[e] &&
            (e_min == std::numeric_limits<size_t>::max() ||
             deg_elem[e] < deg_elem[e_min]))
          e_min = e;
      stamp++;
      for (auto &t : I.elem_sets[e_min])
        if (alive_set[t] && t != s) {
          stamp_set[t] = stamp;
          count_set[t] = 0;
        }
      for (auto &e : I.set_elems[s]) {
        if (!alive_elem[e])
          continue;
        for (auto &t : I.elem_sets[e])
          if (stamp_set[t] == stamp)
            count_set[t]++;
      }
      bool dominated = false;
      for (auto &t : I.elem_sets[e_min]) {
        if (stamp_set[t] != stamp || count_set[t] != deg_set[s])
          continue;
        if (deg_set[t] > deg_set[s] || t < s) {
          dominated = true;
          break;
        }
      }
      if (dominated) {
        kill_set(s);
        changed = true;
      }
    }
  }
  // Connected components of the remaining instance.
  std::vector<size_t> comp_elem(n_elem, std::numeric_limits<size_t>::max());
  std::vector<size_t> new_elem(n_elem), new_set(n_set);
  for (size_t e0 = 0; e0 < n_elem; e0++) {
    if (!alive_elem[e0] || comp_elem[e0] != std::numeric_limits<size_t>::max())
      continue;
    size_t i_comp = R.components.size();
    std::vector<size_t> l_elem{e0}, l_set;
    comp_elem[e0] = i_comp;
    stamp++;
    for (size_t pos = 0; pos < l_elem.size(); pos++) {
      size_t e = l_elem[pos];
      for (auto &s : I.elem_sets[e]) {
        if (!alive_set[s] || stamp_set[s] == stamp)
          continue;
        stamp_set[s] = stamp;
        l_set.push_back(s);
        for (auto &e2 : I.set_elems[s])
          if (alive_elem[e2] &&
              comp_elem[e2] == std::numeric_limits<size_t>::max()) {
            comp_elem[e2] = i_comp;
            l_elem.push_back(e2);
          }
      }
    }
    for (size_t i = 0; i < l_elem.size(); i++)
      new_elem[l_elem[i]] = i;
    for (size_t i = 0; i < l_set.size(); i++)
      new_set[l_set[i]] = i;
    std::vector<std::vector<size_t>> set_elems(l_set.size());
    for (size_t i = 0; i < l_set.size(); i++)
      for (auto &e : I.set_elems[l_set[i]])
        if (alive_elem[e])
          set_elems[i].push_back(new_elem[e]);
    R.components.push_back(make_set_cover(l_elem.size(), set_elems));
    R.comp_set_orig.push_back(l_set);
  }
  return R;
}

// A minimum set cover of size at most cap, std::nullopt if there is none.
inline std::optional<std::vector<size_t>>
solve_set_cover_capped(SetCoverInstance const &I, size_t cap,
                       uint64_t &nb_node);

// Branch and bound for a coverable instance.
struct SetCoverBB {
  SetCoverInstance const &I;
  // cov[e]: number of selected sets containing e.
  // cand[e]: number of non-forbidden, non-selected sets containing e.
  // gain[s]: number of uncovered elements of s.
  std::vector<size_t> cov, cand, gain;
  // 0: free, 1: selected, 2: forbidden.
  std::vector<uint8_t> state;
  size_t nb_uncov;
  std::vector<size_t> selected;
  std::vector<std::pair<size_t, uint8_t>> trail;
  std::vector<size_t> queue_unit;
  // The best solution found, of size best_size, if found is true.
  // Otherwise best_size - 1 is the largest size allowed.
  std::vector<size_t> best;
  size_t best_size;
  bool found = false;
  uint64_t nb_node = 0;
  // Work arrays for the lower bounds.
  std::vector<double> resid, y;
  std::vector<size_t> stamp_set;
  size_t stamp = 0;
  std::vector<std::vector<size_t>> buckets;

  explicit SetCoverBB(SetCoverInstance const &_I)
      : I(_I), cov(I.n_elem, 0), cand(I.n_elem), gain(I.n_set),
        state(I.n_set, 0), nb_uncov(I.n_elem), resid(I.n_set), y(I.n_elem),
        stamp_set(I.n_set, 0), u(I.n_elem, 0), rc(I.n_set, 0),
        u_best(I.n_elem, 0), rc_best(I.n_set, 0), subg(I.n_elem, 0) {
    for (size_t e = 0; e < I.n_elem; e++)
      cand[e] = I.elem_sets[e].size();
    for (size_t s = 0; s < I.n_set; s++)
      gain[s] = I.set_elems[s].size();
  }

  void select(size_t s) {
    state[s] = 1;
    selected.push_back(s);
    trail.push_back({s, 1});
    for (auto &e : I.set_elems[s]) {
      cand[e]--;
      if (cov[e] == 0) {
        nb_uncov--;
        for (auto &s2 : I.elem_sets[e])
          gain[s2]--;
      }
      cov[e]++;
    }
  }
  // Returns false if an uncovered element has no remaining set.
  bool forbid(size_t s) {
    state[s] = 2;
    trail.push_back({s, 2});
    bool ok = true;
    for (auto &e : I.set_elems[s]) {
      cand[e]--;
      if (cov[e] == 0) {
        if (cand[e] == 0)
          ok = false;
        if (cand[e] == 1)
          queue_unit.push_back(e);
      }
    }
    return ok;
  }
  void undo_to(size_t pos) {
    while (trail.size() > pos) {
      auto [s, t] = trail.back();
      trail.pop_back();
      if (t == 1) {
        selected.pop_back();
        for (auto &e : I.set_elems[s]) {
          cov[e]--;
          if (cov[e] == 0) {
            nb_uncov++;
            for (auto &s2 : I.elem_sets[e])
              gain[s2]++;
          }
          cand[e]++;
        }
      } else {
        for (auto &e : I.set_elems[s])
          cand[e]++;
      }
      state[s] = 0;
    }
  }
  // Selects the sets forced by uncovered elements with a single
  // remaining set.
  void propagate() {
    while (!queue_unit.empty()) {
      size_t e = queue_unit.back();
      queue_unit.pop_back();
      if (cov[e] != 0 || cand[e] != 1)
        continue;
      for (auto &s : I.elem_sets[e])
        if (state[s] == 0) {
          select(s);
          break;
        }
    }
  }

  // Lower bound on the number of sets needed to cover the uncovered
  // elements, from two feasible solutions of the dual LP.
  size_t lower_bound() {
    if (nb_uncov == 0)
      return 0;
    // Buckets of the uncovered elements by number of remaining sets.
    size_t max_cand = 0;
    for (size_t e = 0; e < I.n_elem; e++)
      if (cov[e] == 0)
        max_cand = std::max(max_cand, cand[e]);
    if (buckets.size() <= max_cand)
      buckets.resize(max_cand + 1);
    for (auto &b : buckets)
      b.clear();
    for (size_t e = 0; e < I.n_elem; e++)
      if (cov[e] == 0)
        buckets[cand[e]].push_back(e);
    // Packing: elements with pairwise disjoint families of sets.
    size_t packing = 0;
    stamp++;
    for (auto &b : buckets) {
      for (auto &e : b) {
        bool ok = true;
        for (auto &s : I.elem_sets[e])
          if (state[s] == 0 && stamp_set[s] == stamp) {
            ok = false;
            break;
          }
        if (ok) {
          packing++;
          for (auto &s : I.elem_sets[e])
            if (state[s] == 0)
              stamp_set[s] = stamp;
        }
      }
    }
    // Fractional: y_e = 1 / max gain, then greedy increase.
    double tot = 0;
    for (size_t e = 0; e < I.n_elem; e++) {
      if (cov[e] != 0)
        continue;
      size_t mg = 0;
      for (auto &s : I.elem_sets[e])
        if (state[s] == 0) {
          mg = std::max(mg, gain[s]);
          resid[s] = 1.0;
        }
      y[e] = 1.0 / static_cast<double>(mg);
    }
    for (size_t e = 0; e < I.n_elem; e++) {
      if (cov[e] != 0)
        continue;
      tot += y[e];
      for (auto &s : I.elem_sets[e])
        if (state[s] == 0)
          resid[s] -= y[e];
    }
    for (auto &b : buckets) {
      for (auto &e : b) {
        double delta = 1.0;
        for (auto &s : I.elem_sets[e])
          if (state[s] == 0)
            delta = std::min(delta, resid[s]);
        if (delta > 1e-9) {
          y[e] += delta;
          tot += delta;
          for (auto &s : I.elem_sets[e])
            if (state[s] == 0)
              resid[s] -= delta;
        }
      }
    }
    size_t frac = static_cast<size_t>(std::ceil(tot - 1e-6));
    return std::max(packing, frac);
  }

  // Lagrangian relaxation of the covering constraints, with multipliers
  // u_e >= 0 for the uncovered elements:
  //   L(u) = sum_e u_e + sum_{S free} min(0, 1 - sum_{e in S} u_e)
  // is a lower bound for the number of sets still needed. The multipliers
  // are improved by subgradient steps (warm started from the previous
  // node). allow is the number of sets that can still be added for a
  // solution better than the best one. Returns false if L(u) > allow.
  // Otherwise applies the reduced cost fixing: if selecting (resp. not
  // selecting) the set S raises L(u) above allow, then S is forbidden
  // (resp. selected).
  std::vector<double> u, rc, u_best, rc_best, subg;
  std::vector<size_t> l_unc, l_free;
  bool u_init = false;
  bool lagrangian(size_t allow, size_t n_iter) {
    l_unc.clear();
    l_free.clear();
    stamp++;
    for (size_t e = 0; e < I.n_elem; e++) {
      if (cov[e] != 0)
        continue;
      l_unc.push_back(e);
      for (auto &s : I.elem_sets[e])
        if (state[s] == 0 && stamp_set[s] != stamp) {
          stamp_set[s] = stamp;
          l_free.push_back(s);
        }
    }
    double target = static_cast<double>(allow) + 1.0;
    double lambda = 1.0;
    double L_best = -1.0;
    size_t no_improve = 0;
    for (size_t iter = 0; iter < n_iter; iter++) {
      for (auto &s : l_free)
        rc[s] = 1.0;
      double L = 0;
      for (auto &e : l_unc) {
        L += u[e];
        for (auto &s : I.elem_sets[e])
          if (state[s] == 0)
            rc[s] -= u[e];
      }
      for (auto &s : l_free)
        if (rc[s] < 0)
          L += rc[s];
      if (L > L_best + 1e-9) {
        L_best = L;
        for (auto &e : l_unc)
          u_best[e] = u[e];
        for (auto &s : l_free)
          rc_best[s] = rc[s];
        no_improve = 0;
        if (std::ceil(L_best - 1e-6) > static_cast<double>(allow))
          return false;
      } else {
        no_improve++;
        if (no_improve >= 4) {
          lambda /= 2;
          no_improve = 0;
        }
      }
      double norm = 0;
      for (auto &e : l_unc) {
        double g = 1.0;
        for (auto &s : I.elem_sets[e])
          if (state[s] == 0 && rc[s] < 0)
            g -= 1.0;
        subg[e] = g;
        if (g > 0 || u[e] > 0)
          norm += g * g;
      }
      if (norm < 1e-12)
        break;
      double step = lambda * (target - L) / norm;
      for (auto &e : l_unc)
        u[e] = std::max(0.0, u[e] + step * subg[e]);
    }
    for (auto &e : l_unc)
      u[e] = u_best[e];
    // Reduced cost fixing.
    double lim = static_cast<double>(allow) + 1e-6;
    for (auto &s : l_free)
      if (state[s] == 0 && rc_best[s] < 0 && L_best - rc_best[s] > lim)
        select(s);
    bool ok = true;
    for (auto &s : l_free)
      if (state[s] == 0 && rc_best[s] >= 0 && L_best + rc_best[s] > lim)
        if (!forbid(s))
          ok = false;
    return ok;
  }

  void search() {
    nb_node++;
    size_t mark = trail.size();
    while (true) {
      propagate();
      if (nb_uncov == 0) {
        if (selected.size() < best_size) {
          best = selected;
          best_size = best.size();
          found = true;
        }
        undo_to(mark);
        return;
      }
      if (selected.size() + 1 >= best_size) {
        undo_to(mark);
        return;
      }
      size_t allow = best_size - selected.size() - 1;
      if (lower_bound() > allow) {
        undo_to(mark);
        return;
      }
      if (!u_init) {
        for (size_t e = 0; e < I.n_elem; e++)
          if (cov[e] == 0)
            u[e] = y[e];
        u_init = true;
      }
      size_t t0 = trail.size();
      if (!lagrangian(allow, nb_node == 1 ? ITER_ROOT : ITER_NODE)) {
        queue_unit.clear();
        undo_to(mark);
        return;
      }
      if (trail.size() == t0)
        break;
    }
    if (split_components(allow_now())) {
      queue_unit.clear();
      undo_to(mark);
      return;
    }
    // Uncovered element with the fewest remaining sets, ties broken by
    // the largest total gain.
    size_t e_best = std::numeric_limits<size_t>::max();
    size_t c_best = 0, g_best = 0;
    for (size_t e = 0; e < I.n_elem; e++) {
      if (cov[e] != 0)
        continue;
      if (e_best != std::numeric_limits<size_t>::max() && cand[e] > c_best)
        continue;
      size_t g = 0;
      for (auto &s : I.elem_sets[e])
        if (state[s] == 0)
          g += gain[s];
      if (e_best == std::numeric_limits<size_t>::max() || cand[e] < c_best ||
          g > g_best) {
        e_best = e;
        c_best = cand[e];
        g_best = g;
      }
    }
    std::vector<size_t> l_s;
    for (auto &s : I.elem_sets[e_best])
      if (state[s] == 0)
        l_s.push_back(s);
    std::sort(l_s.begin(), l_s.end(), [&](size_t a, size_t b) {
      if (gain[a] != gain[b])
        return gain[a] > gain[b];
      return a < b;
    });
    for (size_t i = 0; i < l_s.size(); i++) {
      size_t mark2 = trail.size();
      select(l_s[i]);
      search();
      undo_to(mark2);
      if (i + 1 == l_s.size())
        break;
      queue_unit.clear();
      if (!forbid(l_s[i]))
        break;
      // The forced selections are done in the next node. Pruning before
      // trying the next set.
      if (selected.size() + 1 >= best_size)
        break;
    }
    queue_unit.clear();
    undo_to(mark);
  }

  size_t allow_now() const { return best_size - selected.size() - 1; }

  // If the uncovered elements split into several components (two
  // elements being connected if they are in a common free set), then the
  // components are solved independently (with the reductions). Returns
  // true if the node is then fully explored.
  std::vector<size_t> comp_of;
  bool split_components(size_t allow) {
    constexpr size_t NONE = std::numeric_limits<size_t>::max();
    comp_of.assign(I.n_elem, NONE);
    std::vector<std::vector<size_t>> l_comp;
    for (size_t e0 = 0; e0 < I.n_elem; e0++) {
      if (cov[e0] != 0 || comp_of[e0] != NONE)
        continue;
      size_t i_comp = l_comp.size();
      std::vector<size_t> l{e0};
      comp_of[e0] = i_comp;
      stamp++;
      for (size_t pos = 0; pos < l.size(); pos++) {
        for (auto &s : I.elem_sets[l[pos]]) {
          if (state[s] != 0 || stamp_set[s] == stamp)
            continue;
          stamp_set[s] = stamp;
          for (auto &e2 : I.set_elems[s])
            if (cov[e2] == 0 && comp_of[e2] == NONE) {
              comp_of[e2] = i_comp;
              l.push_back(e2);
            }
        }
      }
      l_comp.push_back(std::move(l));
    }
    if (l_comp.size() < 2)
      return false;
    // The sub-instances, with the sets of the components.
    size_t n_comp = l_comp.size();
    std::vector<SetCoverInstance> l_inst;
    std::vector<std::vector<size_t>> l_set_orig(n_comp);
    std::vector<size_t> new_elem(I.n_elem), new_set(I.n_set);
    std::vector<size_t> l_lb;
    size_t sum_lb = 0;
    for (size_t i = 0; i < n_comp; i++) {
      std::vector<size_t> const &l = l_comp[i];
      for (size_t j = 0; j < l.size(); j++)
        new_elem[l[j]] = j;
      stamp++;
      for (auto &e : l)
        for (auto &s : I.elem_sets[e])
          if (state[s] == 0 && stamp_set[s] != stamp) {
            stamp_set[s] = stamp;
            new_set[s] = l_set_orig[i].size();
            l_set_orig[i].push_back(s);
          }
      std::vector<std::vector<size_t>> set_elems(l_set_orig[i].size());
      for (size_t j = 0; j < l_set_orig[i].size(); j++)
        for (auto &e : I.set_elems[l_set_orig[i][j]])
          if (cov[e] == 0)
            set_elems[j].push_back(new_elem[e]);
      l_inst.push_back(make_set_cover(l.size(), std::move(set_elems)));
      SetCoverBB sub(l_inst.back());
      size_t lb = std::max(size_t(1), sub.lower_bound());
      l_lb.push_back(lb);
      sum_lb += lb;
    }
    if (sum_lb > allow)
      return true;
    // Smallest components first.
    std::vector<size_t> order(n_comp);
    for (size_t i = 0; i < n_comp; i++)
      order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return l_comp[a].size() < l_comp[b].size();
    });
    std::vector<size_t> sol = selected;
    size_t used = 0;
    for (auto &i : order) {
      sum_lb -= l_lb[i];
      size_t cap = allow - used - sum_lb;
      std::optional<std::vector<size_t>> opt =
          solve_set_cover_capped(l_inst[i], cap, nb_node);
      if (!opt)
        return true;
      used += opt->size();
      for (auto &s : *opt)
        sol.push_back(l_set_orig[i][s]);
    }
    best = sol;
    best_size = sol.size();
    found = true;
    return true;
  }

  // Searches a solution of size at most cap, better than the greedy one.
  void solve(size_t cap) {
    std::vector<size_t> greedy = greedy_set_cover(I);
    if (greedy.size() <= cap) {
      best = greedy;
      best_size = greedy.size();
      found = true;
    } else {
      best_size = cap + 1;
    }
    search();
  }
};

// Reductions, then split into components, each solved by branch and
// bound.
inline std::optional<std::vector<size_t>>
solve_set_cover_capped(SetCoverInstance const &I, size_t cap,
                       uint64_t &nb_node) {
  ReducedSetCover R = reduce_set_cover(I);
  if (!R.feasible || R.forced.size() > cap)
    return {};
  size_t n_comp = R.components.size();
  std::vector<size_t> l_lb(n_comp);
  size_t sum_lb = 0;
  for (size_t i = 0; i < n_comp; i++) {
    SetCoverBB tmp(R.components[i]);
    l_lb[i] = std::max(size_t(1), tmp.lower_bound());
    sum_lb += l_lb[i];
  }
  if (R.forced.size() + sum_lb > cap)
    return {};
  std::vector<size_t> sol = R.forced;
  for (size_t i = 0; i < n_comp; i++) {
    sum_lb -= l_lb[i];
    size_t cap_i = cap - sol.size() - sum_lb;
    SetCoverBB bb(R.components[i]);
    bb.solve(cap_i);
    nb_node += bb.nb_node;
    if (!bb.found)
      return {};
    for (auto &s : bb.best)
      sol.push_back(R.comp_set_orig[i][s]);
  }
  std::sort(sol.begin(), sol.end());
  return sol;
}

// A minimum set cover, std::nullopt if some element is in no set.
inline std::optional<std::vector<size_t>>
minimum_set_cover(SetCoverInstance const &I, [[maybe_unused]] std::ostream &os) {
  uint64_t nb_node = 0;
  std::optional<std::vector<size_t>> opt =
      solve_set_cover_capped(I, I.n_set, nb_node);
#ifdef DEBUG_GRAPH_DOMINATION
  os << "DOM: n_elem=" << I.n_elem << " n_set=" << I.n_set
     << " nb_node=" << nb_node << "\n";
#endif
  return opt;
}

} // namespace graph_domination

struct DominationType {
  // The vertices have to be at distance at most distance of the set.
  size_t distance = 1;
  // If true, a vertex of the set has to be dominated by another vertex of
  // the set (distance at least 1).
  bool total = false;
};

namespace graph_domination {

// S_v for all vertices v.
template <typename Tgr>
SetCoverInstance domination_instance(Tgr const &G, DominationType const &type) {
  size_t n = G.GetNbVert();
  std::vector<std::vector<size_t>> adj(n);
  for (size_t v = 0; v < n; v++)
    for (auto &u : G.Adjacency(v))
      if (u != v) {
        adj[v].push_back(u);
        adj[u].push_back(v);
      }
  std::vector<std::vector<size_t>> set_elems(n);
  std::vector<size_t> dist(n, std::numeric_limits<size_t>::max());
  for (size_t v = 0; v < n; v++) {
    std::vector<size_t> ball{v};
    dist[v] = 0;
    for (size_t pos = 0; pos < ball.size(); pos++) {
      size_t x = ball[pos];
      if (dist[x] == type.distance)
        continue;
      for (auto &u : adj[x])
        if (dist[u] == std::numeric_limits<size_t>::max()) {
          dist[u] = dist[x] + 1;
          ball.push_back(u);
        }
    }
    for (auto &x : ball) {
      if (!type.total || dist[x] > 0)
        set_elems[v].push_back(x);
      dist[x] = std::numeric_limits<size_t>::max();
    }
  }
  return make_set_cover(n, std::move(set_elems));
}

} // namespace graph_domination

template <typename Tgr>
bool GRAPH_IsDominatingSet(Tgr const &G, std::vector<size_t> const &D,
                           DominationType const &type) {
  graph_domination::SetCoverInstance I =
      graph_domination::domination_instance(G, type);
  return graph_domination::is_set_cover(I, D);
}

template <typename Tgr>
bool GRAPH_IsDominatingSet(Tgr const &G, std::vector<size_t> const &D) {
  return GRAPH_IsDominatingSet(G, D, DominationType());
}

template <typename Tgr>
std::optional<std::vector<size_t>>
GRAPH_MinimumDominatingSet(Tgr const &G, DominationType const &type,
                           std::ostream &os) {
  graph_domination::SetCoverInstance I =
      graph_domination::domination_instance(G, type);
  return graph_domination::minimum_set_cover(I, os);
}

template <typename Tgr>
std::vector<size_t> GRAPH_MinimumDominatingSet(Tgr const &G,
                                               std::ostream &os) {
  std::optional<std::vector<size_t>> opt =
      GRAPH_MinimumDominatingSet(G, DominationType(), os);
  return *opt;
}

template <typename Tgr>
size_t GRAPH_DominationNumber(Tgr const &G, std::ostream &os) {
  return GRAPH_MinimumDominatingSet(G, os).size();
}

// clang-format off
#endif  // SRC_GRAPH_GRAPH_DOMINATION_H_
// clang-format on
