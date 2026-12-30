// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_RINGEUCLIDEAN_H_
#define SRC_NUMBER_PARAM_RINGEUCLIDEAN_H_
// The number types (ResInt, T_abs, FactorsIntMap of IntegerRing) are those
// of the NumberTheory headers included by the caller, as for fractions.h.
// clang-format off
#include "RingDescription.h"
#include "RingPolynomial.h"
#include "factorizations.h"
#include "ExceptionsFunc.h"
#include <concepts>
#include <cstddef>
#include <iostream>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_RING_EUCLIDEAN
#endif

/*
  The rings with a division, a normal form of their elements modulo the
  units and of the residues modulo an ideal, and a factorization into
  primes. All are integral domains and are not fields (R::is_field false):
  a field is trivially all of them, and has its own EGcdEx.

  - A Euclidean ring (EuclideanRingDescription) has a division with
    remainder EDivRem(a, b, R) = {quo, rem}, a = quo b + rem for b != 0,
    with rem = 0 or EEuclideanSize(rem, R) < EEuclideanSize(b, R) for a
    size of totally ordered values. The extended Euclidean algorithm below
    is then its EGcdEx, and a Euclidean ring is a Bezout ring
    (RingDescription.h): the Gaussian elimination applies.

  - A ring with a Hermite normal form (HermiteRingDescription) is a Bezout
    ring with
    - EUnitNormal(a, R): a unit u such that u a is the normal form of a in
      its class modulo the units, the same for all the associates of a
      (u = 1 for a = 0);
    - ECanonicalDivRem(a, b, R) = {quo, rem}, a = quo b + rem for b != 0,
      with rem depending only on a modulo the ideal b R: a fixed set of
      representatives of R / b R, which contains 0.
    Every matrix then has a unique row Hermite normal form
    (MAT_MatrixHermiteRing.h): the pivots in normal form, the entries
    above a pivot the representatives modulo it. For Z these are the
    positive pivots and the residues in [0, |b|).

  - A factorial (unique factorization) ring (FactorialRingDescription)
    has EIsUnit(a, R), EUnitNormal(a, R), the primality test EIsPrime(a, R)
    and the factorization of a nonzero a, EFactorize(a, R) = {unit,
    factors}: a = unit * prod p^e for the pairs (p, e) of factors, the p
    prime, in normal form (EUnitNormal is 1), pairwise distinct, e >= 1.
    It is unique up to the order of the factors.
    EIsPrime(a, R) is whether a is prime: a is neither 0 nor a unit, and
    a | b c implies a | b or a | c. In a factorial ring these are the
    irreducible elements, and a is prime iff EFactorize(a, R) is one
    factor of exponent 1. EIsPrime is separate because testing primality
    is often much faster than factoring: in Z by Miller-Rabin, in O_K by
    the primality of the norm.

  The descriptions: the integers IntegerRing<T> (below) and the
  polynomials over a field PolynomialRing<K> are Euclidean and have the
  Hermite normal form; the integers are factorial. The rings of integers
  of the imaginary quadratic fields of class number 1 are in
  ImagQuadIntegers.h.
 */
template <typename TElt> struct RingDivision {
  TElt quo;
  TElt rem;
};

template <typename TElt> struct RingFactorization {
  TElt unit;
  std::vector<std::pair<TElt, size_t>> factors;
};

template <typename R>
concept EuclideanRingDescription =
    RingDescription<R> && (!R::is_field) &&
    requires(R const &r, typename R::Elt const &a, typename R::Elt const &b) {
      { EDivRem(a, b, r) } -> std::same_as<RingDivision<typename R::Elt>>;
      { EEuclideanSize(a, r) } -> std::totally_ordered;
    };

/*
  The extended Euclidean algorithm. The pairs (r_k, (s_k, t_k)) with
  s_k a + t_k b = r_k follow r_{k+1} = r_{k-1} - q_k r_k; each step is the
  matrix [[0, 1], [1, -q_k]] of determinant -1, so that the last two rows,
  (s, t) for the gcd and (u, v) for the zero, form a matrix of
  determinant +-1.
 */
template <EuclideanRingDescription R>
RingGcdEx<typename R::Elt> EGcdEx(typename R::Elt const &a,
                                  typename R::Elt const &b, R const &ring) {
  using Elt = typename R::Elt;
  Elt r0 = a, r1 = b;
  Elt s0 = EOne(ring), s1 = EZero(ring);
  Elt t0 = EZero(ring), t1 = EOne(ring);
  while (!EIsZero(r1, ring)) {
    RingDivision<Elt> d = EDivRem(r0, r1, ring);
    Elt s2 = ESub(s0, EMul(d.quo, s1, ring), ring);
    Elt t2 = ESub(t0, EMul(d.quo, t1, ring), ring);
    r0 = std::move(r1);
    r1 = std::move(d.rem);
    s0 = std::move(s1);
    s1 = std::move(s2);
    t0 = std::move(t1);
    t1 = std::move(t2);
  }
  return {r0, s0, t0, s1, t1};
}

template <typename R>
concept HermiteRingDescription =
    BezoutRingDescription<R> && (!R::is_field) &&
    requires(R const &r, typename R::Elt const &a, typename R::Elt const &b) {
      { EUnitNormal(a, r) } -> std::same_as<typename R::Elt>;
      { ECanonicalDivRem(a, b, r) } -> std::same_as<RingDivision<typename R::Elt>>;
    };

template <typename R>
concept FactorialRingDescription =
    RingDescription<R> && (!R::is_field) &&
    requires(R const &r, typename R::Elt const &a) {
      { EIsUnit(a, r) } -> std::same_as<bool>;
      { EUnitNormal(a, r) } -> std::same_as<typename R::Elt>;
      { EIsPrime(a, r) } -> std::same_as<bool>;
      { EFactorize(a, r) } -> std::same_as<RingFactorization<typename R::Elt>>;
    };

// Whether b divides a: the representative of 0 modulo b R is 0.
template <HermiteRingDescription R>
bool EDivides(typename R::Elt const &b, typename R::Elt const &a,
              R const &ring) {
  if (EIsZero(b, ring)) {
    return EIsZero(a, ring);
  }
  return EIsZero(ECanonicalDivRem(a, b, ring).rem, ring);
}

// The gcd in normal form.
template <HermiteRingDescription R>
typename R::Elt EGcd(typename R::Elt const &a, typename R::Elt const &b,
                     R const &ring) {
  typename R::Elt g = EGcdEx(a, b, ring).g;
  return EMul(EUnitNormal(g, ring), g, ring);
}

// The normal form of a.
template <typename R>
  requires(HermiteRingDescription<R> || FactorialRingDescription<R>)
typename R::Elt ENormalForm(typename R::Elt const &a, R const &ring) {
  return EMul(EUnitNormal(a, ring), a, ring);
}

// The product unit * prod p^e of a factorization.
template <RingDescription R>
typename R::Elt
EFactorizationProduct(RingFactorization<typename R::Elt> const &fac,
                      R const &ring) {
  typename R::Elt prod = fac.unit;
  for (auto const &[p, e] : fac.factors) {
    prod = EMul(prod, EPow(p, e, ring), ring);
  }
  return prod;
}

/*
  Z, its elements those of an integer type T (mpz_class, fmpz_class, ...)
  and its operations those of T. The division and the representatives are
  those of the residue in [0, |b|), the normal form is the absolute value,
  the primality IsPrime of |a| and the factorization that of
  FactorsIntMap.
 */
template <typename T> struct IntegerRing {
  using Elt = T;
  static constexpr bool is_field = false;
};

template <typename T> T EZero(IntegerRing<T> const &) { return T(0); }
template <typename T> T EOne(IntegerRing<T> const &) { return T(1); }
template <typename T> T EAdd(T const &a, T const &b, IntegerRing<T> const &) {
  return a + b;
}
template <typename T> T ESub(T const &a, T const &b, IntegerRing<T> const &) {
  return a - b;
}
template <typename T> T ENeg(T const &a, IntegerRing<T> const &) { return -a; }
template <typename T> T EMul(T const &a, T const &b, IntegerRing<T> const &) {
  return a * b;
}
template <typename T> bool EIsZero(T const &a, IntegerRing<T> const &) {
  return a == 0;
}
template <typename T>
bool EEqual(T const &a, T const &b, IntegerRing<T> const &) {
  return a == b;
}
template <typename T> bool EIsUnit(T const &a, IntegerRing<T> const &) {
  return a == 1 || a == -1;
}
// the inverse of a unit +-1
template <typename T> T EInv(T const &a, IntegerRing<T> const &) {
#ifdef SANITY_CHECK_RING_EUCLIDEAN
  if (a != 1 && a != -1) {
    std::cerr << "RINGEUCLIDEAN: the inverse of the non unit " << a
              << " of Z\n";
    throw TerminalException{1};
  }
#endif
  return a;
}
template <typename T>
RingDivision<T> EDivRem(T const &a, T const &b, IntegerRing<T> const &) {
  T rem = ResInt(a, b);
  // exact division
  T quo = (a - rem) / b;
  return {quo, rem};
}
template <typename T>
RingDivision<T> ECanonicalDivRem(T const &a, T const &b,
                                 IntegerRing<T> const &ring) {
  return EDivRem(a, b, ring);
}
template <typename T> T EEuclideanSize(T const &a, IntegerRing<T> const &) {
  return T_abs(a);
}
template <typename T> T EUnitNormal(T const &a, IntegerRing<T> const &) {
  return (a < 0) ? T(-1) : T(1);
}
template <typename T> bool EIsPrime(T const &a, IntegerRing<T> const &) {
  T abs_a = T_abs(a);
  return abs_a > 1 && IsPrime(abs_a);
}
template <typename T>
RingFactorization<T> EFactorize(T const &a, IntegerRing<T> const &ring) {
#ifdef SANITY_CHECK_RING_EUCLIDEAN
  if (a == 0) {
    std::cerr << "RINGEUCLIDEAN: the factorization of 0\n";
    throw TerminalException{1};
  }
#endif
  RingFactorization<T> fac{EUnitNormal(a, ring), {}};
  T abs_a = T_abs(a);
  if (abs_a != 1) {
    for (auto const &[p, e] : FactorsIntMap(abs_a)) {
      fac.factors.push_back({p, e});
    }
  }
  return fac;
}

/*
  The Euclidean structure of K[x], K a field: the division of
  RingPolynomial.h, whose remainder is unique (of degree < deg b) and is
  the representative; the size is the degree, the units are the nonzero
  constants and the normal form is the monic polynomial.
 */
template <FieldDescription K>
RingDivision<Polynomial<typename K::Elt>>
EDivRem(Polynomial<typename K::Elt> const &a,
        Polynomial<typename K::Elt> const &b, PolynomialRing<K> const &R) {
  PolyDivision<typename K::Elt> d = PolyDivRem(a, b, R);
  return {std::move(d.quo), std::move(d.rem)};
}
template <FieldDescription K>
RingDivision<Polynomial<typename K::Elt>>
ECanonicalDivRem(Polynomial<typename K::Elt> const &a,
                 Polynomial<typename K::Elt> const &b,
                 PolynomialRing<K> const &R) {
  return EDivRem(a, b, R);
}
template <FieldDescription K>
int EEuclideanSize(Polynomial<typename K::Elt> const &a,
                   PolynomialRing<K> const &) {
  return a.degree();
}
template <FieldDescription K>
bool EIsUnit(Polynomial<typename K::Elt> const &a, PolynomialRing<K> const &) {
  return a.size() == 1;
}
template <FieldDescription K>
Polynomial<typename K::Elt> EInv(Polynomial<typename K::Elt> const &a,
                                 PolynomialRing<K> const &R) {
#ifdef SANITY_CHECK_RING_EUCLIDEAN
  if (a.size() != 1) {
    std::cerr << "RINGEUCLIDEAN: the inverse of a non constant polynomial\n";
    throw TerminalException{1};
  }
#endif
  return PolyConstant(EInv(a.c[0], R.base), R);
}
template <FieldDescription K>
Polynomial<typename K::Elt> EUnitNormal(Polynomial<typename K::Elt> const &a,
                                        PolynomialRing<K> const &R) {
  if (a.size() == 0) {
    return EOne(R);
  }
  return PolyConstant(EInv(a.lead(), R.base), R);
}

// clang-format off
#endif  // SRC_NUMBER_PARAM_RINGEUCLIDEAN_H_
// clang-format on
