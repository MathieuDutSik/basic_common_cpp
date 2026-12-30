// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_REALQUADINTEGERS_H_
#define SRC_NUMBER_PARAM_REALQUADINTEGERS_H_
// The number types (ResInt, T_abs) are those of the NumberTheory headers
// included by the caller, as for fractions.h.
// clang-format off
#include "QuadIntegers.h"
#include "RingDescription.h"
#include "RingEuclidean.h"
#include "ArithmeticFunctions.h"
#include "ExceptionsFunc.h"
#include <algorithm>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_REAL_QUAD_INTEGERS
#endif

/*
  The ring of integers O_K = Z[omega] of a real quadratic field K of
  discriminant D > 0 that is Euclidean for the absolute value of the norm,
  RealQuadEuclideanRing<T>, its elements a + b omega the pairs (a, b) of
  an integer type T (mpz_class, fmpz_class, ...), omega^2 = s omega - p and
  N(a + b omega) = a^2 + s a b + p b^2 as in QuadIntegers.h. The norm is
  indefinite, and the elements of norm 0 are only 0 (D is not a square).

  The norm-Euclidean real quadratic fields Q(sqrt(d)) are exactly those of
    d = 2, 3, 5, 6, 7, 11, 13, 17, 19, 21, 29, 33, 37, 41, 57, 73,
  that is of discriminant
    D = 8, 12, 5, 24, 28, 44, 13, 17, 76, 21, 29, 33, 37, 41, 57, 73.
  That the list is complete is H. Chatland and H. Davenport, Euclid's
  algorithm in real quadratic fields, Canad. J. Math. 2 (1950) 289-296,
  except for d = 97, shown not norm-Euclidean by E. S. Barnes and
  H. P. F. Swinnerton-Dyer, The inhomogeneous minima of binary quadratic
  forms (I), Acta Math. 87 (1952) 259-323. That each of the 16 is
  norm-Euclidean is due to several authors; see the survey F. Lemmermeyer,
  The Euclidean algorithm in algebraic number fields, Expo. Math. 13
  (1995) 385-416. Unlike the imaginary case there is no short proof by a
  covering radius: the norm is indefinite, and the quotient q with
  |N(a / b - q)| < 1 may be far from the rounding of a / b. These results
  are not proved here. EDivRem below finds q by an exact search that
  terminates because K is norm-Euclidean.

  Some real quadratic rings are Euclidean but not for the norm. The first
  is Z[sqrt(14)]: M. Harper, Z[sqrt(14)] is Euclidean, Canad. J. Math. 56
  (2004) 55-70, proved it by a Motzkin-type construction and the large
  sieve, without a Euclidean function one could compute with. D. Cardon,
  The exact Euclidean window of Z[sqrt(14)], arXiv:2610.24309 (2026),
  proves by a computer-assisted argument that the weighted norm
  |N(x)| (t / 2)^{v_pi(x)}, pi = 4 + sqrt(14), is Euclidean exactly for
  sqrt(5) < t <= 2.2468..., but gives no algorithm for the quotient. It is
  not a description here.

  The units are +-eps^k, k in Z, for the fundamental unit eps > 1. The two
  real embeddings are sigma_{1,2}(a + b omega) = (u +- v sqrt(D)) / 2 with
  u = 2 a + s b and v = b, so N = (u^2 - D v^2) / 4.
  - fundamental_unit: the units > 1 are the (u + v sqrt(D)) / 2 with
    u, v > 0 and u^2 - D v^2 = +-4. For eps^k = (u_k + v_k sqrt(D)) / 2,
    v_{k+1} = (u_1 v_k + v_1 u_k) / 2 >= v_k, since u_k >= v_k
    (u_k^2 >= D v_k^2 - 4 >= v_k^2). So eps has the least v, and the least
    u for that v: it is found by trying v = 1, 2, ... For the 16 D
    above v <= 250 (D = 73). The continued fraction of omega would be the
    general method, for the large units of other D.
  - EUnitNormal: the associate of x != 0 is the y = +-eps^k x with
    1 <= r(y) < eps^2 for r(y) = |sigma_1(y) / sigma_2(y)|, and
    sigma_1(y) > 0. Since r(eps y) = eps^2 r(y), there is exactly one k,
    and then one sign: the normal form is the same for all the associates.
    The test 1 <= r(y) is exact: |u + v sqrt(D)| >= |u - v sqrt(D)| iff
    u v >= 0. And r(y) < eps^2 iff r(y / eps) < 1.
  - EDivRem: see below. EEuclideanSize is |N|.
  - primes_dividing_rational_prime(l): l itself if l is inert, otherwise
    the generator EGcd(l, omega - r) of the prime ideal (l, omega - r) by
    the Euclidean algorithm, and its conjugate if l splits. That the
    generator has norm +-l is checked unconditionally.
  The ring operations, the representatives modulo an ideal, EIsPrime and
  EFactorize are those of QuadIntegers.h.
 */

template <typename T> struct RealQuadEuclideanRing : QuadIntegersArithmetic<T> {
  using Base = QuadIntegersArithmetic<T>;
  using Elt = typename Base::Elt;
  using Base::conj;
  using Base::D;
  using Base::mul;
  using Base::norm;
  using Base::roots_modulo;
  using Base::s;
  Elt eps;
  Elt eps_inv;

  static std::vector<int> norm_euclidean_discriminants() {
    return {5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37, 41, 44, 57, 73, 76};
  }
  static bool is_admissible(int const &D) {
    std::vector<int> l_D = norm_euclidean_discriminants();
    return std::find(l_D.begin(), l_D.end(), D) != l_D.end();
  }
  explicit RealQuadEuclideanRing(int const &_D) : Base(_D) {
    if (!is_admissible(D)) {
      std::cerr << "RealQuadEuclideanRing: D=" << D << " is not the "
                << "discriminant of a norm-Euclidean real quadratic field\n";
      throw TerminalException{1};
    }
    eps = fundamental_unit();
    Elt c = conj(eps);
    T n = norm(eps);
    eps_inv = {n * c.first, n * c.second};
  }
  // (u, v) with 2 sigma_{1,2}(x) = u +- v sqrt(D)
  std::pair<T, T> embedding_coordinates(Elt const &x) const {
    return {2 * x.first + s * x.second, x.second};
  }
  // whether |sigma_1(x)| >= |sigma_2(x)|
  bool first_embedding_dominates(Elt const &x) const {
    auto [u, v] = embedding_coordinates(x);
    return (u >= 0 && v >= 0) || (u <= 0 && v <= 0);
  }
  // the sign of sigma_1(x), that of u + v sqrt(D)
  int sign_first_embedding(Elt const &x) const {
    auto [u, v] = embedding_coordinates(x);
    auto f_sign = [](T const &z) -> int { return (z > 0) - (z < 0); };
    if (v == 0 || (u > 0) == (v > 0) || u == 0) {
      return (u != 0) ? f_sign(u) : f_sign(v);
    }
    return (u * u > T(D) * v * v) ? f_sign(u) : f_sign(v);
  }
  Elt fundamental_unit() const {
    T v(1);
    while (true) {
      for (int sign4 : {-4, 4}) {
        T w = T(D) * v * v + T(sign4);
        T u = IntegerSquareRoot(w);
        if (u * u == w) {
          return {(u - s * v) / 2, v};
        }
      }
      v += 1;
    }
  }
  std::vector<Elt> primes_dividing_rational_prime(T const &l) const {
    std::vector<T> l_root = roots_modulo(l);
    std::vector<Elt> l_prime;
    if (l_root.empty()) {
      Elt l_elt{l, T(0)};
      l_prime.push_back(EMul(EUnitNormal(l_elt, *this), l_elt, *this));
      return l_prime;
    }
    Elt pi = EGcdEx(Elt{l, T(0)}, Elt{-l_root[0], T(1)}, *this).g;
    if (T_abs(norm(pi)) != l) {
      std::cerr << "RealQuadEuclideanRing: the generator of the prime ideal "
                << "above " << l << " is not of norm +-" << l << ", D=" << D
                << "\n";
      throw TerminalException{1};
    }
    l_prime.push_back(EMul(EUnitNormal(pi, *this), pi, *this));
    if (l_root.size() == 2) {
      Elt pi_c = conj(pi);
      l_prime.push_back(EMul(EUnitNormal(pi_c, *this), pi_c, *this));
    }
    std::sort(l_prime.begin(), l_prime.end());
    return l_prime;
  }
};

template <typename T>
std::pair<T, T> EUnitNormal(std::pair<T, T> const &x,
                            RealQuadEuclideanRing<T> const &R) {
  using Elt = std::pair<T, T>;
  Elt w = EOne(R);
  if (EIsZero(x, R)) {
    return w;
  }
  Elt y = x;
  while (!R.first_embedding_dominates(y)) {
    y = R.mul(R.eps, y);
    w = R.mul(R.eps, w);
  }
  while (true) {
    Elt y_next = R.mul(R.eps_inv, y);
    if (!R.first_embedding_dominates(y_next)) {
      break;
    }
    y = std::move(y_next);
    w = R.mul(R.eps_inv, w);
  }
  if (R.sign_first_embedding(y) < 0) {
    w = ENeg(w, R);
  }
  return w;
}
/*
  The division a = q b + r with |N(r)| < |N(b)|. With n = |N(b)| and
  num = +-a conj(b) (the sign of N(b)), a / b = num / n, and for q in O_K
  the element W = num - n q = +-r conj(b) has N(W) = +-n N(r). So r is a
  valid remainder iff |N(W)| < n^2. Write q = (qa, qb), W = (Wa, Wb) and
  Z = 2 Wa + s Wb, then 4 N(W) = Z^2 - D Wb^2 and the condition is
    D Wb^2 - 4 n^2 < Z^2 < D Wb^2 + 4 n^2.
  For a fixed qb this is one or two intervals of Z = C - 2 n qa,
  C = 2 num_a + s Wb, computed exactly by IntegerSquareRoot: the valid qa
  are exactly the integers of one or two intervals. The qb are tried in
  the order of their distance to floor(num_b / n), and the search stops
  after the first distance at which a valid q exists, with the q of least
  |N(r)| among them. A valid q exists since K is norm-Euclidean, so the
  search terminates. On 20000 random quotients per D the distance needed
  is 0 for D <= 41, at most 1 for D = 44, 57, 4 for D = 76 and 6 for
  D = 73.
 */
template <typename T>
RingDivision<std::pair<T, T>> EDivRem(std::pair<T, T> const &a,
                                      std::pair<T, T> const &b,
                                      RealQuadEuclideanRing<T> const &R) {
  using Elt = std::pair<T, T>;
  using Ring = RealQuadEuclideanRing<T>;
  T n = R.norm(b);
  Elt num = R.mul(a, R.conj(b));
  if (n < 0) {
    n = -n;
    num = {-num.first, -num.second};
  }
  T four_n2 = 4 * n * n;
  T two_n = 2 * n;
  T qb0 = Ring::floor_div(num.second, n);
  std::optional<RingDivision<Elt>> best;
  T best_norm(0);
  auto f_try = [&](T qa, T const &qb) -> void {
    Elt q{std::move(qa), qb};
    Elt r = R.sub(a, R.mul(q, b));
    T nr = T_abs(R.norm(r));
    if (!best || nr < best_norm) {
      best = RingDivision<Elt>{std::move(q), std::move(r)};
      best_norm = std::move(nr);
    }
  };
  // the qa with L <= C - 2 n qa <= U
  auto f_interval = [&](T const &C, T const &L, T const &U,
                        T const &qb) -> void {
    T qa_hi = Ring::floor_div(C - L, two_n);
    for (T qa = Ring::ceil_div(C - U, two_n); qa <= qa_hi; qa += 1) {
      f_try(qa, qb);
    }
  };
  auto f_row = [&](T const &qb) -> void {
    T Wb = num.second - n * qb;
    T DW2 = T(R.D) * Wb * Wb;
    T C = 2 * num.first + R.s * Wb;
    T Rmax = IntegerSquareRoot(T(DW2 + four_n2 - 1));
    if (DW2 < four_n2) {
      f_interval(C, -Rmax, Rmax, qb);
      return;
    }
    T Rmin = IntegerSquareRoot(T(DW2 - four_n2)) + 1;
    if (Rmin <= Rmax) {
      f_interval(C, Rmin, Rmax, qb);
      f_interval(C, -Rmax, -Rmin, qb);
    }
  };
  for (T k(0); !best; k += 1) {
    f_row(qb0 - k);
    f_row(qb0 + 1 + k);
  }
#ifdef SANITY_CHECK_REAL_QUAD_INTEGERS
  if (!(best_norm < n)) {
    std::cerr << "RealQuadEuclideanRing: the Euclidean division failed, D="
              << R.D << "\n";
    throw TerminalException{1};
  }
#endif
  return std::move(*best);
}
// |N|, a Euclidean function for the 16 D: see the top of the file.
template <typename T>
T EEuclideanSize(std::pair<T, T> const &a, RealQuadEuclideanRing<T> const &R) {
  return T_abs(R.norm(a));
}

// clang-format off
#endif  // SRC_NUMBER_PARAM_REALQUADINTEGERS_H_
// clang-format on
