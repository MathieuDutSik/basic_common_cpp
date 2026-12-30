// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_IMAGQUADINTEGERS_H_
#define SRC_NUMBER_PARAM_IMAGQUADINTEGERS_H_
// The number types (ResInt, find_quadratic_residue) are those of the
// NumberTheory headers included by the caller, as for fractions.h.
// clang-format off
#include "QuadIntegers.h"
#include "RingDescription.h"
#include "RingEuclidean.h"
#include "ExceptionsFunc.h"
#include <algorithm>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_IMAG_QUAD_INTEGERS
#endif

/*
  The ring of integers O_K = Z[omega] of an imaginary quadratic field K of
  class number 1, as a ring description of its own (RingDescription.h),
  its elements a + b omega the pairs (a, b) of an integer type T
  (mpz_class, fmpz_class, ...). As in ImagQuadRing.h, omega^2 = s omega - p
  with s = 0, p = -D / 4 for D = 0 mod 4 and s = 1, p = (1 - D) / 4 for
  D = 1 mod 4, and N(a + b omega) = a^2 + s a b + p b^2. The arithmetic,
  the representatives, EIsPrime and EFactorize are those of every ring of
  quadratic integers (QuadIntegers.h); this file adds the units, the
  Euclidean division and the generators of the ideals.

  O_K is factorial iff it is principal iff K has class number 1, which
  holds exactly for D = -3, -4, -7, -8, -11, -19, -43, -67, -163
  (Heegner, Baker, Stark). Among them O_K is Euclidean exactly for
  D = -3, -4, -7, -8, -11, and then for the norm; the four others are
  Euclidean for no function at all.

  The norm is a Euclidean function for the five D. This is classical:
  Hardy and Wright, An Introduction to the Theory of Numbers, section 14.7
  (Euclidean quadratic fields), and the survey F. Lemmermeyer, The
  Euclidean algorithm in algebraic number fields, Expo. Math. 13 (1995)
  385-416. The proof is short. For a, b in O_K, b != 0, let q in O_K be
  nearest to a / b in C. Then
    N(a - q b) = N(b) N(a / b - q) <= rho^2 N(b),
  with rho the covering radius of the lattice O_K of C, the largest
  distance from a point of C to O_K. rho is the circumradius of the
  triangle (0, 1, omega) (of the rectangle for s = 0), and
    rho^2 = (1 + p) / 4               for s = 0 (D = -4: 1/2, D = -8: 3/4),
    rho^2 = (|D| + 1)^2 / (16 |D|)    for s = 1 (D = -3: 1/3, D = -7: 4/7,
                                                   D = -11: 9/11),
  see ImagQuadRing::covering_radius_squared. In the five cases rho^2 < 1,
  so N(a - q b) < N(b). Conversely rho^2 >= 1 for every other D (D = -20:
  3/2, D = -15: 16/15, D = -19: 25/19, and rho grows with |D|). The norm
  is then not Euclidean: take x the deep hole of ImagQuadRing::deep_hole,
  b a nonzero integer with x b in O_K, and a = x b. Then
  N(a - q b) = N(b) N(x - q) >= rho^2 N(b) >= N(b) for all q.

  The four others are Euclidean for no function. This is Motzkin, The
  Euclidean algorithm, Bull. Amer. Math. Soc. 55 (1949) 1142-1146. A
  Euclidean ring that is not a field has a universal side divisor: an
  element u, neither 0 nor a unit, such that every class modulo u holds 0
  or a unit. One takes u of least Euclidean size among the non units. Here
  the units are +1 and -1, so O_K / u O_K has at most 3 elements and
  N(u) = |O_K / u O_K| is 2 or 3. But for D = -19, -43, -67, -163 we have
  D = 5 mod 8 and D = 2 mod 3, so 2 and 3 are inert. Hence no element has
  norm 2 or 3.

  Hence two descriptions:

  - ImagQuadEuclideanRing<T> (ImagQuadIntegers<T, true>), D one of the
    five: EDivRem is the division by the nearest integer of the quotient
    in K, EEuclideanSize the norm, and EGcdEx the extended Euclidean
    algorithm of RingEuclidean.h;
  - ImagQuadFactorialRing<T> (ImagQuadIntegers<T, false>), D one of the
    nine: EGcdEx comes from the lattice of the ideal (a, b) in Z^2, whose
    shortest vector for the norm is a generator, found by the Gauss
    reduction with the coordinates that write it as s a + t b.

  Both have the Hermite normal form (HermiteRingDescription) and the
  factorization (FactorialRingDescription):
  - EUnitNormal: the associate u a largest in the lexicographic order of
    the pairs;
  - ECanonicalDivRem(a, b): the representative of a modulo b O_K is its
    reduction on the Hermite basis (e1, f1), (0, e2) of the lattice b O_K
    of Z^2, with 0 <= f1 < e2: the r = (x, y) with 0 <= x < e1, 0 <= y < e2;
  - EIsPrime: by the primality of the norm (QuadIntegers.h);
  - EFactorize: for every rational prime l dividing N(a), the primes
    dividing l (primes_dividing_rational_prime) in normal form, with
    their valuations in a by exact divisions.

  The rings of class number > 1 cannot be built: the constructor accepts
  only the D listed above, and throws otherwise. Two more checks are
  unconditional, since they are cheap and are what would break first for
  a non principal ring: every prime ideal containing l has a generator
  of norm l, and the cofactor of the factorization is a unit.

  EFactorize is the same for the two descriptions. It uses only that O_K
  is principal, never the Euclidean division:
  - The primes dividing a are those dividing the rational primes l that
    divide N(a) (QuadIntegers.h).
  - The primes dividing l are found from the roots r of x^2 - s x + p
    modulo l. Without roots, l is inert and l itself is the prime. Otherwise the
    ideal I = (l, omega - r) has norm l, and the prime is a generator of
    I, with its conjugate if l splits (two roots).
  - Such a generator is a shortest vector of the lattice I of Z^2. Every
    nonzero x in I has N(I) = l dividing N(x), since I divides x O_K. A
    generator has norm l, so the shortest vectors have norm l. Any x in I
    of norm l generates I, since x O_K is inside I with the same index l
    in O_K.
  In the Euclidean case the generator could also be computed as
  EGcd(l, omega - r). It is the same prime up to a unit, and both are
  then normalized by EUnitNormal. The test Test_EuclideanRings checks
  that the factorizations of the two descriptions agree.
 */

template <typename T, bool euclidean>
struct ImagQuadIntegers : QuadIntegersArithmetic<T> {
  using Base = QuadIntegersArithmetic<T>;
  using Elt = typename Base::Elt;
  using Base::conj;
  using Base::D;
  using Base::floor_div;
  using Base::norm;
  using Base::p;
  using Base::roots_modulo;
  using Base::s;
  std::vector<Elt> l_unit;

  static std::vector<int> euclidean_discriminants() {
    return {-3, -4, -7, -8, -11};
  }
  static std::vector<int> class_number_one_discriminants() {
    return {-3, -4, -7, -8, -11, -19, -43, -67, -163};
  }
  static bool is_admissible(int const &D) {
    std::vector<int> l_D = euclidean ? euclidean_discriminants()
                                     : class_number_one_discriminants();
    return std::find(l_D.begin(), l_D.end(), D) != l_D.end();
  }
  explicit ImagQuadIntegers(int const &_D) : Base(_D) {
    if (!is_admissible(D)) {
      std::cerr << "ImagQuadIntegers: D=" << D << " is not the discriminant "
                << "of a " << (euclidean ? "Euclidean" : "factorial")
                << " ring of imaginary quadratic integers\n";
      throw TerminalException{1};
    }
    for (int a = -1; a <= 1; a++) {
      for (int b = -1; b <= 1; b++) {
        Elt u{T(a), T(b)};
        if (norm(u) == 1) {
          l_unit.push_back(u);
        }
      }
    }
  }
  // 2 B(x, y) for the bilinear form B of the norm, B(x, x) = N(x)
  T twice_bilinear(Elt const &x, Elt const &y) const {
    return 2 * x.first * y.first + s * (x.first * y.second + x.second * y.first) +
           2 * p * x.second * y.second;
  }
  /*
    A shortest vector of the lattice of basis (v1, v2) for the norm, by
    the Gauss reduction: v2 -= m v1 with m the integer nearest to
    B(v1, v2) / N(v1), m = floor((2 B2 + D2) / (2 D2)) with B2 = 2 B(v1, v2)
    and D2 = 2 N(v1), and the exchange while it shortens v2.
   */
  QuadLatticeVector<T>
  shortest_vector(QuadLatticeVector<T> v1,
                  QuadLatticeVector<T> v2) const {
    if (norm(v2.v) < norm(v1.v)) {
      std::swap(v1, v2);
    }
    while (true) {
      T D2 = 2 * norm(v1.v);
      T B2 = twice_bilinear(v1.v, v2.v);
      T m = floor_div(2 * B2 + D2, 2 * D2);
      if (m != 0) {
        v2.v = {v2.v.first - m * v1.v.first, v2.v.second - m * v1.v.second};
        for (size_t i = 0; i < v1.coef.size(); i++) {
          v2.coef[i] -= m * v1.coef[i];
        }
      }
      if (!(norm(v2.v) < norm(v1.v))) {
        return v1;
      }
      std::swap(v1, v2);
    }
  }
  /*
    The prime elements of O_K dividing the rational prime l, in normal
    form and sorted. In number theory these are the primes "above" l: the
    generators of the prime ideals containing l, the prime ideals of the
    factorization l O_K = prod P_i^e_i.
    - No root modulo l: l is inert, and l itself is the only one.
    - A root r: the prime ideal P = (l, omega - r), of norm l and of basis
      (l, 0), (-r, 1) in Z^2, has as generator a shortest vector pi of
      this lattice (see the top of the file). Its conjugate is the second
      prime if there are 2 roots.
    That pi has norm l is the principality of P: the check is
    unconditional, it is the step that fails for a class number > 1.
   */
  std::vector<Elt> primes_dividing_rational_prime(T const &l) const {
    std::vector<T> l_root = roots_modulo(l);
    std::vector<Elt> l_prime;
    if (l_root.empty()) {
      Elt l_elt{l, T(0)};
      l_prime.push_back(EMul(EUnitNormal(l_elt, *this), l_elt, *this));
      return l_prime;
    }
    QuadLatticeVector<T> v1{{l, T(0)}, {}};
    QuadLatticeVector<T> v2{{-l_root[0], T(1)}, {}};
    Elt pi = shortest_vector(std::move(v1), std::move(v2)).v;
    if (norm(pi) != l) {
      std::cerr << "ImagQuadIntegers: the prime ideal above " << l
                << " is not principal, D=" << D << "\n";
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
using ImagQuadEuclideanRing = ImagQuadIntegers<T, true>;
template <typename T>
using ImagQuadFactorialRing = ImagQuadIntegers<T, false>;

template <typename T, bool E>
std::pair<T, T> EUnitNormal(std::pair<T, T> const &x,
                            ImagQuadIntegers<T, E> const &R) {
  std::pair<T, T> best_u = EOne(R);
  std::pair<T, T> best = x;
  for (auto const &u : R.l_unit) {
    std::pair<T, T> ux = R.mul(u, x);
    if (best < ux) {
      best = std::move(ux);
      best_u = u;
    }
  }
  return best_u;
}
/*
  The division by the nearest integer q of a / b = a conj(b) / N(b) =
  (X + Y omega) / n. For s = 0 the norm a^2 + p b^2 is separable and q is
  the rounding of each coordinate. For s = 1, N(a + b omega) =
  (a + b / 2)^2 + (p - 1 / 4) b^2: for a fixed b the best a is next to
  t = (2 X + Y - b n) / (2 n), and b is within 1 of Y / n (see
  ImagQuadRing::nearest_integers): the few candidates are compared.
 */
template <typename T>
RingDivision<std::pair<T, T>> EDivRem(std::pair<T, T> const &a,
                                      std::pair<T, T> const &b,
                                      ImagQuadIntegers<T, true> const &R) {
  using Elt = std::pair<T, T>;
  using Ring = ImagQuadIntegers<T, true>;
  T n = R.norm(b);
  Elt num = R.mul(a, R.conj(b));
  std::optional<RingDivision<Elt>> best;
  T best_norm(0);
  auto f_try = [&](Elt q) -> void {
    Elt r = R.sub(a, R.mul(q, b));
    T nr = R.norm(r);
    if (!best || nr < best_norm) {
      best = RingDivision<Elt>{std::move(q), std::move(r)};
      best_norm = std::move(nr);
    }
  };
  if (R.s == 0) {
    f_try({Ring::floor_div(2 * num.first + n, 2 * n),
           Ring::floor_div(2 * num.second + n, 2 * n)});
  } else {
    T fb = Ring::floor_div(num.second, n);
    for (int k = -1; k <= 2; k++) {
      T qb = fb + T(k);
      T fa = Ring::floor_div(2 * num.first + num.second - qb * n, 2 * n);
      f_try({fa, qb});
      f_try({fa + 1, qb});
    }
  }
#ifdef SANITY_CHECK_IMAG_QUAD_INTEGERS
  if (!(best_norm < n)) {
    std::cerr << "ImagQuadIntegers: the Euclidean division failed, D=" << R.D
              << "\n";
    throw TerminalException{1};
  }
#endif
  return std::move(*best);
}
// The norm, a Euclidean function for the five D: see the proof at the top.
template <typename T>
T EEuclideanSize(std::pair<T, T> const &a,
                 ImagQuadIntegers<T, true> const &R) {
  return R.norm(a);
}
/*
  The extended gcd in a principal ring: the shortest vector g of the
  lattice of the ideal (a, b), spanned by a, a omega, b, b omega, is a
  generator, and its coordinates (c0, c1, c2, c3) on them give
  g = (c0 + c1 omega) a + (c2 + c3 omega) b.
 */
template <typename T>
RingGcdEx<std::pair<T, T>> EGcdEx(std::pair<T, T> const &a,
                                  std::pair<T, T> const &b,
                                  ImagQuadIntegers<T, false> const &R) {
  using Elt = std::pair<T, T>;
  Elt zero = EZero(R), one = EOne(R);
  if (EIsZero(a, R) && EIsZero(b, R)) {
    return {zero, one, zero, zero, one};
  }
  std::vector<QuadLatticeVector<T>> l_v;
  R.push_ideal_generators(l_v, a, 0, 4);
  R.push_ideal_generators(l_v, b, 1, 4);
  auto [P, Q] = R.lattice_hermite_basis(std::move(l_v));
  QuadLatticeVector<T> g = R.shortest_vector(std::move(P), std::move(Q));
  Elt s_elt{g.coef[0], g.coef[1]};
  Elt t_elt{g.coef[2], g.coef[3]};
  Elt u_elt = ENeg(R.exact_divide(b, g.v), R);
  Elt v_elt = R.exact_divide(a, g.v);
#ifdef SANITY_CHECK_IMAG_QUAD_INTEGERS
  if (EAdd(R.mul(s_elt, a), R.mul(t_elt, b), R) != g.v) {
    std::cerr << "ImagQuadIntegers: s a + t b is not the gcd\n";
    throw TerminalException{1};
  }
#endif
  return {std::move(g.v), std::move(s_elt), std::move(t_elt),
          std::move(u_elt), std::move(v_elt)};
}
// clang-format off
#endif  // SRC_NUMBER_PARAM_IMAGQUADINTEGERS_H_
// clang-format on
