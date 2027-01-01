// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_RINGPOLYNOMIAL_H_
#define SRC_NUMBER_PARAM_RINGPOLYNOMIAL_H_
// clang-format off
#include "RingDescription.h"
#include "ExceptionsFunc.h"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_RING_POLYNOMIAL
#endif

/*
  The polynomials over a ring given by a description (RingDescription.h):
  the ring K[x] is the description PolynomialRing<K>, which holds that of
  K, and the quotient K[x] / (m) the description PolynomialQuotient<K>.
  Both satisfy RingDescription, so that EPow and the other generic
  algorithms apply (EPow over the quotient is the power modulo m).

  An element is a Polynomial: its coefficients by increasing degree,
  trimmed (the leading one is nonzero, the zero polynomial has none), so
  that the degree is that of the vector and the equality that of the
  coefficients. The functions taking K[x] keep it trimmed; a Polynomial is
  made from coefficients by PolyFromCoeffs, which trims.

  The division, the gcd and the inverses need the leading coefficients to
  be invertible: they are for a FieldDescription K.
 */

template <typename TElt> struct Polynomial {
  std::vector<TElt> c;

  // -1 for the zero polynomial
  int degree() const { return static_cast<int>(c.size()) - 1; }
  size_t size() const { return c.size(); }
  TElt const &operator[](size_t i) const { return c[i]; }
  TElt const &lead() const { return c.back(); }
  auto begin() const { return c.begin(); }
  auto end() const { return c.end(); }
};

// The hashing (RustHash.h): the coefficients, which are trimmed.
template <typename TElt, RustHasher H>
  requires RustHashableWith<TElt, H>
void rust_hash(Polynomial<TElt> const &a, H &h) {
  rust_hash(a.c, h);
}

template <RingDescription K> struct PolynomialRing {
  using Elt = Polynomial<typename K::Elt>;
  static constexpr bool is_field = false;
  K base;
};

// the coefficients made a polynomial, the leading zeros removed
template <RingDescription K>
Polynomial<typename K::Elt> PolyFromCoeffs(std::vector<typename K::Elt> c,
                                           PolynomialRing<K> const &R) {
  while (!c.empty() && EIsZero(c.back(), R.base)) {
    c.pop_back();
  }
  return {std::move(c)};
}

// the coefficient of x^i, 0 beyond the degree
template <RingDescription K>
typename K::Elt PolyCoeff(Polynomial<typename K::Elt> const &a, size_t i,
                          PolynomialRing<K> const &R) {
  return (i < a.size()) ? a.c[i] : EZero(R.base);
}

// the constant polynomial x
template <RingDescription K>
Polynomial<typename K::Elt> PolyConstant(typename K::Elt const &x,
                                         PolynomialRing<K> const &R) {
  return PolyFromCoeffs(std::vector<typename K::Elt>{x}, R);
}

// x^k
template <RingDescription K>
Polynomial<typename K::Elt> PolyMonomial(size_t k, PolynomialRing<K> const &R) {
  std::vector<typename K::Elt> c(k + 1, EZero(R.base));
  c[k] = EOne(R.base);
  return {std::move(c)};
}

template <RingDescription K>
Polynomial<typename K::Elt> EZero(PolynomialRing<K> const &) {
  return {};
}

template <RingDescription K>
Polynomial<typename K::Elt> EOne(PolynomialRing<K> const &R) {
  return PolyConstant(EOne(R.base), R);
}

template <RingDescription K>
Polynomial<typename K::Elt> EAdd(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialRing<K> const &R) {
  std::vector<typename K::Elt> c(std::max(a.size(), b.size()), EZero(R.base));
  for (size_t i = 0; i < c.size(); i++) {
    c[i] = EAdd(PolyCoeff(a, i, R), PolyCoeff(b, i, R), R.base);
  }
  return PolyFromCoeffs(std::move(c), R);
}

template <RingDescription K>
Polynomial<typename K::Elt> ESub(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialRing<K> const &R) {
  std::vector<typename K::Elt> c(std::max(a.size(), b.size()), EZero(R.base));
  for (size_t i = 0; i < c.size(); i++) {
    c[i] = ESub(PolyCoeff(a, i, R), PolyCoeff(b, i, R), R.base);
  }
  return PolyFromCoeffs(std::move(c), R);
}

template <RingDescription K>
Polynomial<typename K::Elt> ENeg(Polynomial<typename K::Elt> const &a,
                                 PolynomialRing<K> const &R) {
  std::vector<typename K::Elt> c(a.size(), EZero(R.base));
  for (size_t i = 0; i < c.size(); i++) {
    c[i] = ENeg(a.c[i], R.base);
  }
  return {std::move(c)};
}

template <RingDescription K>
Polynomial<typename K::Elt> EMul(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialRing<K> const &R) {
  if (a.size() == 0 || b.size() == 0) {
    return {};
  }
  std::vector<typename K::Elt> c(a.size() + b.size() - 1, EZero(R.base));
  for (size_t i = 0; i < a.size(); i++) {
    if (EIsZero(a.c[i], R.base)) {
      continue;
    }
    for (size_t j = 0; j < b.size(); j++) {
      c[i + j] = EAdd(c[i + j], EMul(a.c[i], b.c[j], R.base), R.base);
    }
  }
  // the product of the leading coefficients may vanish when K has zero
  // divisors
  return PolyFromCoeffs(std::move(c), R);
}

template <RingDescription K>
bool EIsZero(Polynomial<typename K::Elt> const &a, PolynomialRing<K> const &) {
  return a.size() == 0;
}

template <RingDescription K>
bool EEqual(Polynomial<typename K::Elt> const &a,
            Polynomial<typename K::Elt> const &b, PolynomialRing<K> const &R) {
  if (a.size() != b.size()) {
    return false;
  }
  for (size_t i = 0; i < a.size(); i++) {
    if (!EEqual(a.c[i], b.c[i], R.base)) {
      return false;
    }
  }
  return true;
}

// s a
template <RingDescription K>
Polynomial<typename K::Elt> PolyScale(typename K::Elt const &s,
                                      Polynomial<typename K::Elt> const &a,
                                      PolynomialRing<K> const &R) {
  std::vector<typename K::Elt> c(a.size(), EZero(R.base));
  for (size_t i = 0; i < c.size(); i++) {
    c[i] = EMul(s, a.c[i], R.base);
  }
  return PolyFromCoeffs(std::move(c), R);
}

// The quotient and the remainder of a division a = quo b + rem.
template <typename TElt> struct PolyDivision {
  Polynomial<TElt> quo;
  Polynomial<TElt> rem;
};

// quotient and remainder, b nonzero
template <FieldDescription K>
PolyDivision<typename K::Elt> PolyDivRem(Polynomial<typename K::Elt> const &a,
                                         Polynomial<typename K::Elt> const &b,
                                         PolynomialRing<K> const &R) {
#ifdef SANITY_CHECK_RING_POLYNOMIAL
  if (b.size() == 0) {
    std::cerr << "RPOLY: division by zero\n";
    throw TerminalException{1};
  }
#endif
  if (a.size() < b.size()) {
    return {{}, a};
  }
  std::vector<typename K::Elt> r = a.c;
  typename K::Elt inv = EInv(b.lead(), R.base);
  std::vector<typename K::Elt> quo(a.size() - b.size() + 1, EZero(R.base));
  for (size_t k = quo.size(); k-- > 0;) {
    typename K::Elt c = EMul(r[k + b.size() - 1], inv, R.base);
    quo[k] = c;
    for (size_t j = 0; j < b.size(); j++) {
      r[k + j] = ESub(r[k + j], EMul(c, b.c[j], R.base), R.base);
    }
  }
  return {PolyFromCoeffs(std::move(quo), R), PolyFromCoeffs(std::move(r), R)};
}

// the remainder of a modulo b
template <FieldDescription K>
Polynomial<typename K::Elt> PolyRem(Polynomial<typename K::Elt> const &a,
                                    Polynomial<typename K::Elt> const &b,
                                    PolynomialRing<K> const &R) {
  if (a.size() < b.size()) {
    return a;
  }
  return PolyDivRem(a, b, R).rem;
}

// a divided by its leading coefficient, 0 for 0
template <FieldDescription K>
Polynomial<typename K::Elt> PolyMonic(Polynomial<typename K::Elt> const &a,
                                      PolynomialRing<K> const &R) {
  if (a.size() == 0) {
    return a;
  }
  return PolyScale(EInv(a.lead(), R.base), a, R);
}

// the monic gcd
template <FieldDescription K>
Polynomial<typename K::Elt> PolyGcd(Polynomial<typename K::Elt> a,
                                    Polynomial<typename K::Elt> b,
                                    PolynomialRing<K> const &R) {
  while (b.size() != 0) {
    Polynomial<typename K::Elt> r = PolyRem(a, b, R);
    a = std::move(b);
    b = std::move(r);
  }
  return PolyMonic(a, R);
}

// the inverse of a modulo m, a and m coprime, by the extended Euclid
// algorithm
template <FieldDescription K>
Polynomial<typename K::Elt>
PolyInverseMod(Polynomial<typename K::Elt> const &a,
               Polynomial<typename K::Elt> const &m,
               PolynomialRing<K> const &R) {
  Polynomial<typename K::Elt> r0 = m, r1 = PolyRem(a, m, R);
  Polynomial<typename K::Elt> s0 = EZero(R), s1 = EOne(R);
  while (r1.size() != 0) {
    PolyDivision<typename K::Elt> qr = PolyDivRem(r0, r1, R);
    Polynomial<typename K::Elt> s2 = ESub(s0, EMul(qr.quo, s1, R), R);
    r0 = std::move(r1);
    r1 = std::move(qr.rem);
    s0 = std::move(s1);
    s1 = std::move(s2);
  }
#ifdef SANITY_CHECK_RING_POLYNOMIAL
  if (r0.size() != 1) {
    std::cerr << "RPOLY: the polynomials are not coprime\n";
    throw TerminalException{1};
  }
#endif
  return PolyRem(PolyScale(EInv(r0.c[0], R.base), s0, R), m, R);
}

/*
  K[x] / (m), m of degree >= 1, its elements the polynomials of degree <
  deg m. It is a field when K is one and m is irreducible, which is not
  checked: the descriptions of such fields (the finite fields, the number
  fields) are separate and say so.
 */
template <FieldDescription K> struct PolynomialQuotient {
  using Elt = Polynomial<typename K::Elt>;
  static constexpr bool is_field = false;
  PolynomialRing<K> ring;
  Polynomial<typename K::Elt> m;
};

template <FieldDescription K>
Polynomial<typename K::Elt> EZero(PolynomialQuotient<K> const &) {
  return {};
}
template <FieldDescription K>
Polynomial<typename K::Elt> EOne(PolynomialQuotient<K> const &Q) {
  return PolyRem(EOne(Q.ring), Q.m, Q.ring);
}
template <FieldDescription K>
Polynomial<typename K::Elt> EAdd(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialQuotient<K> const &Q) {
  return EAdd(a, b, Q.ring);
}
template <FieldDescription K>
Polynomial<typename K::Elt> ESub(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialQuotient<K> const &Q) {
  return ESub(a, b, Q.ring);
}
template <FieldDescription K>
Polynomial<typename K::Elt> ENeg(Polynomial<typename K::Elt> const &a,
                                 PolynomialQuotient<K> const &Q) {
  return ENeg(a, Q.ring);
}
template <FieldDescription K>
Polynomial<typename K::Elt> EMul(Polynomial<typename K::Elt> const &a,
                                 Polynomial<typename K::Elt> const &b,
                                 PolynomialQuotient<K> const &Q) {
  return PolyRem(EMul(a, b, Q.ring), Q.m, Q.ring);
}
template <FieldDescription K>
bool EIsZero(Polynomial<typename K::Elt> const &a,
             PolynomialQuotient<K> const &) {
  return a.size() == 0;
}
template <FieldDescription K>
bool EEqual(Polynomial<typename K::Elt> const &a,
            Polynomial<typename K::Elt> const &b,
            PolynomialQuotient<K> const &Q) {
  return EEqual(a, b, Q.ring);
}

// a^e modulo m, a of any degree, the exponent e >= 0 a machine integer or
// a big integer (the p of a PrimeFieldInt)
template <FieldDescription K, typename Te>
Polynomial<typename K::Elt> PolyPowMod(Polynomial<typename K::Elt> const &a,
                                       Te const &e,
                                       Polynomial<typename K::Elt> const &m,
                                       PolynomialRing<K> const &R) {
  PolynomialQuotient<K> Q{R, m};
  if constexpr (std::is_integral_v<Te>) {
    return EPow(PolyRem(a, m, R), static_cast<uint64_t>(e), Q);
  } else {
    return EPow(PolyRem(a, m, R), e, Q);
  }
}

/*
  The resultant Res(a, b) = lc(a)^(deg b) prod_{a(r) = 0} b(r), a and b
  nonzero, by the Euclidean algorithm: Res(a, b) = (-1)^(deg a deg b)
  lc(b)^(deg a - deg r) Res(b, r), r the remainder of a modulo b, and
  Res(a, c) = c^(deg a) for a constant c. For g monic irreducible over F_p
  and b prime to g, it is the norm from F_p[x] / (g) to F_p of the class of
  b.

  Reference: H. Cohen, A Course in Computational Algebraic Number Theory,
  GTM 138, Springer, 1993. (Section 3.3.1, Algorithm 3.3.7 for the
  Euclidean resultant over a field)
 */
template <FieldDescription K>
typename K::Elt PolyResultant(Polynomial<typename K::Elt> a,
                              Polynomial<typename K::Elt> b,
                              PolynomialRing<K> const &R) {
#ifdef SANITY_CHECK_RING_POLYNOMIAL
  if (a.size() == 0 || b.size() == 0) {
    std::cerr << "RPOLY: the resultant of a zero polynomial\n";
    throw TerminalException{1};
  }
#endif
  typename K::Elt res = EOne(R.base);
  while (true) {
    int da = a.degree();
    int db = b.degree();
    if (db == 0) {
      return EMul(res, EPow(b.c[0], static_cast<uint64_t>(da), R.base),
                  R.base);
    }
    Polynomial<typename K::Elt> r = PolyRem(a, b, R);
    if (r.size() == 0) {
      return EZero(R.base);
    }
    if ((da % 2 != 0) && (db % 2 != 0)) {
      res = ENeg(res, R.base);
    }
    res = EMul(res,
               EPow(b.lead(), static_cast<uint64_t>(da - r.degree()), R.base),
               R.base);
    a = std::move(b);
    b = std::move(r);
  }
}

static_assert(FieldDescription<PrimeFieldInt<int64_t>>);
static_assert(HashableRingDescription<PolynomialRing<PrimeField>>);
static_assert(HashableRingDescription<PolynomialQuotient<PrimeField>>);
static_assert(RingDescription<PolynomialRing<PrimeField>>);
static_assert(RingDescription<PolynomialQuotient<PrimeField>>);

// clang-format off
#endif  // SRC_NUMBER_PARAM_RINGPOLYNOMIAL_H_
// clang-format on
