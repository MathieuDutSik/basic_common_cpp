// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_CYCLOTOMICCHARACTERS_H_
#define SRC_NUMBER_PARAM_CYCLOTOMICCHARACTERS_H_

// clang-format off
#include "ArithmeticFunctions.h"
#include "ScalarPolynomialModQ.h"
#include <cstdint>
#include <numeric>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_CYCLOTOMIC_CHARACTERS
#endif

/*
  The cyclotomic polynomials and the Dirichlet characters: the group of the
  characters modulo d, their values and their conductors. The cyclotomic
  fields are the NumberField of ScalarNumberField.h, the abelian fields as
  their subfields ScalarAbelianField.h.

  References:
  - L. C. Washington, Introduction to Cyclotomic Fields, 2nd ed., GTM 83,
    Springer, 1997. (Chapter 3: the Dirichlet characters and their
    conductors)

  The moduli d of the characters and the indices of the cyclotomic
  polynomials are machine integers: the group of the characters modulo d
  keeps a table of d entries (the discrete logarithms), and Phi_d has d + 1
  coefficients before the division, so they are bounded by the size of
  objects in memory.
 */

// The polynomials have integer coefficients, by increasing degree.
template <typename Tint>
inline PolyZ<Tint> ExactMonicPolynomialDivision(PolyZ<Tint> num,
                                                PolyZ<Tint> const &den) {
  int dn = UniversalScalarConversion<int, size_t>(num.size()) - 1;
  int dd = UniversalScalarConversion<int, size_t>(den.size()) - 1;
  PolyZ<Tint> quo(dn - dd + 1, Tint(0));
  for (int k = dn - dd; k >= 0; k--) {
    Tint c = num[k + dd];
    quo[k] = c;
    for (int j = 0; j <= dd; j++) {
      num[k + j] -= c * den[j];
    }
  }
#ifdef SANITY_CHECK_CYCLOTOMIC_CHARACTERS
  for (int j = 0; j < dd; j++) {
    if (num[j] != 0) {
      std::cerr << "CYCLO: the division of polynomials is not exact\n";
      throw TerminalException{1};
    }
  }
#endif
  return quo;
}

// Phi_d, by dividing x^d - 1 by the Phi_e for the proper divisors e of d;
// the coefficients are in Tint since they grow (beyond any machine integer
// for large d)
template <typename Tint> inline PolyZ<Tint> CyclotomicPolynomial(int d) {
  PolyZ<Tint> num(d + 1, Tint(0));
  num[0] = -1;
  num[d] = 1;
  for (int64_t e : DivisorsOf<int64_t>(d)) {
    if (e < d) {
      num = ExactMonicPolynomialDivision(
          num, CyclotomicPolynomial<Tint>(UniversalScalarConversion<int, int64_t>(e)));
    }
  }
  return num;
}

// Q(zeta_d) = Q(zeta_{d/2}) for d = 2 mod 4.
inline int64_t NormalizeCyclotomicIndex(int64_t d) {
  return (d % 4 == 2) ? d / 2 : d;
}

/*
  The Dirichlet characters modulo d: the units, a decomposition of (Z/d)^*
  as a product of cyclic groups of orders ord[j] with the discrete
  logarithms of every unit, and the exponent e. A character is a vector t
  with 0 <= t[j] < ord[j]; chi(a) = zeta_e^{sum_j t[j] log_j(a) e / ord[j]}.
 */
struct DirichletGroup {
  int64_t d;
  int64_t e;
  std::vector<int64_t> units;
  std::vector<int64_t> ord;
  // logs[a]: the discrete logarithms of the unit a (empty for a non-unit)
  std::vector<std::vector<int64_t>> logs;
};

inline DirichletGroup ComputeDirichletGroup(int64_t d) {
  DirichletGroup G;
  G.d = d;
  G.logs.assign(d, {});
  // the cyclic factors, one or two per prime power q^a dividing d, each by
  // a generator modulo q^a lifted to Z/d by the CRT (1 at the other primes)
  struct PrimePower {
    int64_t q;
    int64_t qa; // the power of q in d
  };
  std::vector<PrimePower> factors;
  for (int64_t q : PrimeDivisors<int64_t>(d)) {
    factors.push_back({q, PrimePowerPart<int64_t>(d, q)});
  }
  // generators modulo q^a with their orders
  struct Cyc {
    int64_t qa;
    int64_t gen;
    int64_t order;
  };
  std::vector<Cyc> cycs;
  for (auto &[q, qa] : factors) {
    if (q != 2) {
      int64_t phi = qa / q * (q - 1);
      for (int64_t g = 2; g < qa; g++) {
        if (std::gcd(g, qa) != 1) {
          continue;
        }
        int64_t x = 1, o = 0;
        do {
          x = (x * g) % qa;
          o++;
        } while (x != 1);
        if (o == phi) {
          cycs.push_back({qa, g, phi});
          break;
        }
      }
    } else if (qa == 4) {
      cycs.push_back({4, 3, 2});
    } else if (qa >= 8) {
      cycs.push_back({qa, qa - 1, 2});
      cycs.push_back({qa, 5, qa / 4});
    }
  }
  int64_t e = 1;
  for (auto &c : cycs) {
    G.ord.push_back(c.order);
    e = std::lcm(e, c.order);
  }
  G.e = e;
  for (int64_t a = 1; a < d || (d == 1 && a == 1); a++) {
    if (std::gcd(a, d) != 1) {
      continue;
    }
    G.units.push_back(a);
  }
  // discrete logarithms, factor by factor
  for (int64_t a : G.units) {
    std::vector<int64_t> lg;
    size_t j = 0;
    while (j < cycs.size()) {
      int64_t qa = cycs[j].qa;
      int64_t r = a % qa;
      if (j + 1 < cycs.size() && cycs[j + 1].qa == qa) {
        // 2^a with a >= 3: r = (-1)^s 5^t
        int64_t s = 0;
        int64_t rr = r;
        if (rr % 4 == 3) {
          s = 1;
          rr = qa - rr;
        }
        int64_t x = 1, t = 0;
        while (x != rr) {
          x = (x * 5) % qa;
          t++;
        }
        lg.push_back(s);
        lg.push_back(t);
        j += 2;
      } else {
        int64_t x = 1, t = 0;
        while (x != r) {
          x = (x * cycs[j].gen) % qa;
          t++;
        }
        lg.push_back(t);
        j += 1;
      }
    }
    G.logs[a] = lg;
  }
  return G;
}

// The exponent of zeta_e of chi(a), a unit modulo d.
inline int64_t CharacterExponent(DirichletGroup const &G,
                                 std::vector<int64_t> const &t, int64_t a) {
  std::vector<int64_t> const &lg = G.logs[a];
  int64_t s = 0;
  for (size_t j = 0; j < t.size(); j++) {
    s += t[j] * lg[j] * (G.e / G.ord[j]);
  }
  return s % G.e;
}

// Whether chi is trivial on the units of l_a.
inline bool CharacterTrivialOn(DirichletGroup const &G,
                               std::vector<int64_t> const &t,
                               std::vector<int64_t> const &l_a) {
  for (int64_t a : l_a) {
    if (CharacterExponent(G, t, a) != 0) {
      return false;
    }
  }
  return true;
}

inline std::vector<std::vector<int64_t>>
ListCharacters(DirichletGroup const &G) {
  std::vector<std::vector<int64_t>> res{{}};
  for (int64_t o : G.ord) {
    std::vector<std::vector<int64_t>> next;
    for (auto &t : res) {
      for (int64_t x = 0; x < o; x++) {
        std::vector<int64_t> t2 = t;
        t2.push_back(x);
        next.push_back(t2);
      }
    }
    res = std::move(next);
  }
  return res;
}

// The primitive character attached to a Dirichlet character chi.
struct PrimitiveDirichletCharacter {
  // the conductor f of chi
  int64_t conductor;
  // the exponents of the primitive character on the residues modulo f (-1
  // for the non-units)
  std::vector<int64_t> exponents;
};

inline PrimitiveDirichletCharacter
PrimitiveCharacter(DirichletGroup const &G, std::vector<int64_t> const &t) {
  int64_t d = G.d;
  for (int64_t f : DivisorsOf<int64_t>(d)) {
    bool trivial = true;
    for (int64_t a : G.units) {
      if ((a - 1) % f == 0 && CharacterExponent(G, t, a) != 0) {
        trivial = false;
        break;
      }
    }
    if (!trivial) {
      continue;
    }
    std::vector<int64_t> val(f, -1);
    for (int64_t a = 0; a < f; a++) {
      if (std::gcd(a, f) != 1 && f > 1) {
        continue;
      }
      // a lift of a modulo f to a unit modulo d
      for (int64_t b = a; b < d + f; b += f) {
        int64_t bb = b % d;
        if (std::gcd(bb, d) == 1 || d == 1) {
          val[a] = (d == 1) ? 0 : CharacterExponent(G, t, bb);
          break;
        }
      }
    }
    if (f == 1) {
      val[0] = 0;
    }
    return {f, std::move(val)};
  }
#ifdef SANITY_CHECK_CYCLOTOMIC_CHARACTERS
  std::cerr << "CYCLO: no conductor found\n";
  throw TerminalException{1};
#endif
  __builtin_unreachable();
}

// clang-format off
#endif  // SRC_NUMBER_PARAM_CYCLOTOMICCHARACTERS_H_
// clang-format on
