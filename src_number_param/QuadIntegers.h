// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_QUADINTEGERS_H_
#define SRC_NUMBER_PARAM_QUADINTEGERS_H_
// The number types (ResInt, T_abs, FactorsIntMap, find_quadratic_residue)
// are those of the NumberTheory headers included by the caller, as for
// fractions.h.
// clang-format off
#include "RingDescription.h"
#include "RingEuclidean.h"
#include "ArithmeticFunctions.h"
#include "factorizations.h"
#include "quadratic_residue.h"
#include "ExceptionsFunc.h"
#include <concepts>
#include <cstddef>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_QUAD_INTEGERS
#endif

/*
  What the rings of integers O_K = Z[omega] of the quadratic fields K of
  discriminant D share, imaginary (D < 0, ImagQuadIntegers.h) or real
  (D > 0, RealQuadIntegers.h). An element a + b omega is the pair (a, b) of
  an integer type T (mpz_class, fmpz_class, ...), with
    omega^2 = s omega - p,  s = 0, p = -D / 4 for D = 0 mod 4,
                            s = 1, p = (1 - D) / 4 for D = 1 mod 4,
  and the norm N(a + b omega) = a^2 + s a b + p b^2: positive definite for
  D < 0, indefinite for D > 0 (p < 0).

  QuadIntegersArithmetic<T> holds s, p, D and the operations that do not
  depend on the sign of D:
  - the arithmetic: the norm, the conjugation, the product, the exact
    division x / y = x conj(y) / N(y);
  - the Hermite basis of a lattice of Z^2 (an ideal of O_K);
  - the roots of x^2 - s x + p modulo a rational prime l, which give the
    splitting of l in O_K.
  A ring description derives from it (QuadIntegersDescription), and
  supplies EUnitNormal and primes_dividing_rational_prime(l), the primes
  of O_K dividing l in normal form. The functions below are then those of
  every such ring: the ring operations, the inverse of a unit, the
  representatives modulo an ideal (ECanonicalDivRem), the primality test
  and the factorization.

  The factorization of a nonzero a uses only that O_K is principal. If a
  prime pi divides a, then N(pi) divides N(a), and |N(pi)| is l or l^2
  for the rational prime l below pi. So the primes dividing a are the
  primes dividing the rational primes l that divide N(a). The primes
  dividing l are also called the primes "above" l.
 */

// The lattice vector v of Z^2 (an element of O_K) with the coordinates
// coef that write it on the generators of the lattice.
template <typename T> struct QuadLatticeVector {
  std::pair<T, T> v;
  std::vector<T> coef;
};

template <typename T> struct QuadIntegersArithmetic {
  using Elt = std::pair<T, T>;
  using Tint = T;
  static constexpr bool is_field = false;
  T s;
  T p;
  int D;

  explicit QuadIntegersArithmetic(int const &_D) : D(_D) {
    if (D % 4 == 0) {
      s = T(0);
      p = T(-D / 4);
    } else {
      s = T(1);
      p = T((1 - D) / 4);
    }
  }
  T norm(Elt const &x) const {
    return x.first * x.first + s * x.first * x.second +
           p * x.second * x.second;
  }
  // a + b conj(omega) = (a + s b) - b omega
  Elt conj(Elt const &x) const { return {x.first + s * x.second, -x.second}; }
  Elt mul(Elt const &x, Elt const &y) const {
    T bd = x.second * y.second;
    return {x.first * y.first - p * bd,
            x.first * y.second + x.second * y.first + s * bd};
  }
  Elt sub(Elt const &x, Elt const &y) const {
    return {x.first - y.first, x.second - y.second};
  }
  // x / y if y divides x (y nonzero): x conj(y) / N(y)
  std::optional<Elt> divide(Elt const &x, Elt const &y) const {
    T n = norm(y);
    T abs_n = T_abs(n);
    Elt num = mul(x, conj(y));
    if (ResInt(num.first, abs_n) != 0 || ResInt(num.second, abs_n) != 0) {
      return {};
    }
    return Elt{num.first / n, num.second / n};
  }
  Elt exact_divide(Elt const &x, Elt const &y) const {
    std::optional<Elt> opt = divide(x, y);
#ifdef SANITY_CHECK_QUAD_INTEGERS
    if (!opt) {
      std::cerr << "QuadIntegers: an exact division is not exact\n";
      throw TerminalException{1};
    }
#endif
    return std::move(*opt);
  }
  // floor(a / n), n > 0
  static T floor_div(T const &a, T const &n) { return (a - ResInt(a, n)) / n; }
  // ceil(a / n), n > 0
  static T ceil_div(T const &a, T const &n) { return -floor_div(-a, n); }
  /*
    The lattice of Z^2 spanned by the vectors l_v (of rank 2) in the
    basis P = (e1, f1), Q = (0, e2), e1, e2 > 0, 0 <= f1 < e2, by the
    Euclidean algorithm on the first coordinates and then on the second
    ones, the coordinates following the vectors.
   */
  std::pair<QuadLatticeVector<T>, QuadLatticeVector<T>>
  lattice_hermite_basis(std::vector<QuadLatticeVector<T>> l_v) const {
    size_t n_coef = l_v[0].coef.size();
    QuadLatticeVector<T> P{{T(0), T(0)}, std::vector<T>(n_coef, T(0))};
    QuadLatticeVector<T> Q = P;
    // w - k z, coordinates included
    auto f_sub = [&](QuadLatticeVector<T> &w, T const &k,
                     QuadLatticeVector<T> const &z) -> void {
      w.v = {w.v.first - k * z.v.first, w.v.second - k * z.v.second};
      for (size_t i = 0; i < n_coef; i++) {
        w.coef[i] -= k * z.coef[i];
      }
    };
    auto f_neg = [&](QuadLatticeVector<T> &w) -> void {
      w.v = {-w.v.first, -w.v.second};
      for (auto &c : w.coef) {
        c = -c;
      }
    };
    for (auto &w : l_v) {
      while (w.v.first != 0) {
        if (P.v.first == 0) {
          std::swap(P, w);
          continue;
        }
        T rem = ResInt(w.v.first, P.v.first);
        f_sub(w, (w.v.first - rem) / P.v.first, P);
        if (w.v.first != 0) {
          std::swap(P, w);
        }
      }
      while (w.v.second != 0) {
        if (Q.v.second == 0) {
          std::swap(Q, w);
          continue;
        }
        T rem = ResInt(w.v.second, Q.v.second);
        f_sub(w, (w.v.second - rem) / Q.v.second, Q);
        if (w.v.second != 0) {
          std::swap(Q, w);
        }
      }
    }
#ifdef SANITY_CHECK_QUAD_INTEGERS
    if (P.v.first == 0 || Q.v.second == 0) {
      std::cerr << "QuadIntegers: the lattice is not of rank 2\n";
      throw TerminalException{1};
    }
#endif
    if (P.v.first < 0) {
      f_neg(P);
    }
    if (Q.v.second < 0) {
      f_neg(Q);
    }
    T rem = ResInt(P.v.second, Q.v.second);
    f_sub(P, (P.v.second - rem) / Q.v.second, Q);
    return {std::move(P), std::move(Q)};
  }
  // The lattice vectors x and x omega, the coordinates the basis vectors
  // e_{2 pos} and e_{2 pos + 1} of Z^{n_coef}.
  void push_ideal_generators(std::vector<QuadLatticeVector<T>> &l_v,
                             Elt const &x, size_t pos, size_t n_coef) const {
    std::vector<T> c0(n_coef, T(0)), c1(n_coef, T(0));
    c0[2 * pos] = T(1);
    c1[2 * pos + 1] = T(1);
    l_v.push_back({x, std::move(c0)});
    l_v.push_back({mul(x, Elt{T(0), T(1)}), std::move(c1)});
  }
  /*
    The roots r of x^2 - s x + p (the minimal polynomial of omega) modulo
    the rational prime l: r = (s + delta) / 2 with delta^2 = D for l odd,
    by trial for l = 2. There are 0 roots if l is inert in O_K (l stays
    prime), 1 if it ramifies (l = u pi^2), 2 if it splits (l = u pi
    conj(pi), pi and conj(pi) not associate). For a root r the ideal
    (l, omega - r) is the prime ideal of norm l of basis (l, 0), (-r, 1)
    in Z^2.
   */
  std::vector<T> roots_modulo(T const &l) const {
    std::vector<T> l_root;
    if (l == 2) {
      for (int r = 0; r <= 1; r++) {
        T val = T(r * r) - s * T(r) + p;
        if (ResInt(val, l) == 0) {
          l_root.push_back(T(r));
        }
      }
    } else {
      T D_l = ResInt(T(D), l);
      T inv2 = (l + 1) / 2;
      if (D_l == 0) {
        l_root.push_back(ResInt(T(s * inv2), l));
      } else {
        std::optional<T> opt = find_quadratic_residue(D_l, l);
        if (opt) {
          l_root.push_back(ResInt(T((s + *opt) * inv2), l));
          l_root.push_back(ResInt(T((s - *opt) * inv2), l));
        }
      }
    }
#ifdef SANITY_CHECK_QUAD_INTEGERS
    for (auto const &r : l_root) {
      if (ResInt(T(r * r - s * r + p), l) != 0) {
        std::cerr << "QuadIntegers: r=" << r << " is not a root modulo " << l
                  << "\n";
        throw TerminalException{1};
      }
    }
#endif
    return l_root;
  }
};

template <typename R>
concept QuadIntegersDescription =
    std::derived_from<R, QuadIntegersArithmetic<typename R::Tint>> &&
    requires(R const &r, typename R::Tint const &l) {
      {
        r.primes_dividing_rational_prime(l)
      } -> std::same_as<std::vector<typename R::Elt>>;
    };

template <QuadIntegersDescription R> typename R::Elt EZero(R const &) {
  using T = typename R::Tint;
  return {T(0), T(0)};
}
template <QuadIntegersDescription R> typename R::Elt EOne(R const &) {
  using T = typename R::Tint;
  return {T(1), T(0)};
}
template <QuadIntegersDescription R>
typename R::Elt EAdd(typename R::Elt const &x, typename R::Elt const &y,
                     R const &) {
  return {x.first + y.first, x.second + y.second};
}
template <QuadIntegersDescription R>
typename R::Elt ESub(typename R::Elt const &x, typename R::Elt const &y,
                     R const &) {
  return {x.first - y.first, x.second - y.second};
}
template <QuadIntegersDescription R>
typename R::Elt ENeg(typename R::Elt const &x, R const &) {
  return {-x.first, -x.second};
}
template <QuadIntegersDescription R>
typename R::Elt EMul(typename R::Elt const &x, typename R::Elt const &y,
                     R const &ring) {
  return ring.mul(x, y);
}
template <QuadIntegersDescription R>
bool EIsZero(typename R::Elt const &x, R const &) {
  return x.first == 0 && x.second == 0;
}
template <QuadIntegersDescription R>
bool EEqual(typename R::Elt const &x, typename R::Elt const &y, R const &) {
  return x == y;
}
template <QuadIntegersDescription R>
bool EIsUnit(typename R::Elt const &x, R const &ring) {
  return T_abs(ring.norm(x)) == 1;
}
// The inverse of a unit x: conj(x) / N(x) = N(x) conj(x), N(x) = +-1.
template <QuadIntegersDescription R>
typename R::Elt EInv(typename R::Elt const &x, R const &ring) {
  typename R::Tint n = ring.norm(x);
#ifdef SANITY_CHECK_QUAD_INTEGERS
  if (T_abs(n) != 1) {
    std::cerr << "QuadIntegers: the inverse of a non unit\n";
    throw TerminalException{1};
  }
#endif
  typename R::Elt c = ring.conj(x);
  return {n * c.first, n * c.second};
}
// The reduction of a on the Hermite basis of the lattice b O_K.
template <QuadIntegersDescription R>
RingDivision<typename R::Elt> ECanonicalDivRem(typename R::Elt const &a,
                                               typename R::Elt const &b,
                                               R const &ring) {
  using T = typename R::Tint;
  using Elt = typename R::Elt;
  std::vector<QuadLatticeVector<T>> l_v;
  ring.push_ideal_generators(l_v, b, 0, 2);
  auto [P, Q] = ring.lattice_hermite_basis(std::move(l_v));
  T x = ResInt(a.first, P.v.first);
  T k = (a.first - x) / P.v.first;
  T y = ResInt(T(a.second - k * P.v.second), Q.v.second);
  Elt rem{std::move(x), std::move(y)};
  Elt q = ring.exact_divide(ring.sub(a, rem), b);
  return {std::move(q), std::move(rem)};
}
/*
  Whether a is a prime of O_K. Let n = |N(a)|. If n is a prime l, then
  a O_K is a prime ideal (of prime norm) and a is prime. Otherwise a is
  prime iff it is an associate of an inert rational prime l, that is iff
  n = l^2 with l prime and without root modulo l. No factorization is
  needed: only the primality of n or of its square root.
 */
template <QuadIntegersDescription R>
bool EIsPrime(typename R::Elt const &a, R const &ring) {
  using T = typename R::Tint;
  T n = T_abs(ring.norm(a));
  if (n <= 1) {
    return false;
  }
  if (IsPrime(n)) {
    return true;
  }
  T l = IntegerSquareRoot(n);
  if (l * l != n || !IsPrime(l)) {
    return false;
  }
  return ring.roots_modulo(l).empty();
}
/*
  The factorization: the cofactor starts as a, and is divided by every
  prime pi dividing a rational prime l | N(a) as long as pi divides it
  (see the top of the file for why these are all the primes dividing a).
  At the end the cofactor has norm +-1: it is the unit of the
  factorization. That check is unconditional: it is what would break for
  a ring whose primes_dividing_rational_prime misses a prime.
 */
template <QuadIntegersDescription R>
RingFactorization<typename R::Elt> EFactorize(typename R::Elt const &a,
                                              R const &ring) {
  using T = typename R::Tint;
  using Elt = typename R::Elt;
  T n = T_abs(ring.norm(a));
  if (n == 0) {
    std::cerr << "QuadIntegers: the factorization of 0\n";
    throw TerminalException{1};
  }
  Elt cofactor = a;
  std::vector<std::pair<Elt, size_t>> factors;
  if (n != 1) {
    for (auto const &kv : FactorsIntMap(n)) {
      for (auto &pi : ring.primes_dividing_rational_prime(kv.first)) {
        size_t e = 0;
        while (std::optional<Elt> opt = ring.divide(cofactor, pi)) {
          cofactor = std::move(*opt);
          e++;
        }
        if (e > 0) {
          factors.push_back({std::move(pi), e});
        }
      }
    }
  }
  if (T_abs(ring.norm(cofactor)) != 1) {
    std::cerr << "QuadIntegers: the cofactor of the primes is not a unit, "
              << "D=" << ring.D << "\n";
    throw TerminalException{1};
  }
  return {std::move(cofactor), std::move(factors)};
}

// clang-format off
#endif  // SRC_NUMBER_PARAM_QUADINTEGERS_H_
// clang-format on
