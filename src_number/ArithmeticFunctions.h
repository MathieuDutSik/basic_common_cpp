// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_ARITHMETICFUNCTIONS_H_
#define SRC_NUMBER_ARITHMETICFUNCTIONS_H_

// clang-format off
#include "ExpressionTemplate.h"
#include "NumberTheoryCommon.h"
#include "NumberTheoryModular.h"
#include "factorizations.h"
#include <map>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

/*
  The arithmetic functions of the integers read off their factorization
  (FactorsIntMap, factorizations.h), for any integer type T:
  - EulerPhi(n), Moebius(n) for n >= 1;
  - IsSquareFree(n), SquareFreePart(n) (with the sign of n) for n != 0;
  - PrimeDivisors(n), OddPrimeDivisors(n): the primes dividing n != 0,
    without multiplicity and sorted;
  - PrimePowerDecomposition(q): the prime p and the exponent k >= 1 with
    q = p^k, nothing when q is not such a power;
  - BinomialCoefficient<T>(n, k), computed in T from integers n, k of
    another type, and the Gaussian binomial [a b]_q.
  The factorization is the expensive part, so a caller needing several of
  them for the same n can factor once and read the map.

  And, also for any integer type: the valuations at a prime of any integer
  type, the p-part of an integer, the Legendre symbol modulo q, the multiplicative order (by the
  factorization of phi(m)), the Ramanujan sums, the fundamental
  discriminants, the bit length, the integer square root, the next prime,
  and (-1)^r x.
 */

template <typename T> T IntegerAbsoluteValue(T const &n) {
  return (n < 0) ? T(-n) : n;
}

template <typename T> T EulerPhi(T const &n) {
  T res(1);
  if (n <= 1) {
    return res;
  }
  for (auto const &[p, mult] : FactorsIntMap(n)) {
    res *= p - 1;
    for (size_t i = 1; i < mult; i++) {
      res *= p;
    }
  }
  return res;
}

template <typename T> int Moebius(T const &n) {
  if (n <= 1) {
    return 1;
  }
  int mu = 1;
  for (auto const &[p, mult] : FactorsIntMap(n)) {
    if (mult > 1) {
      return 0;
    }
    mu = -mu;
  }
  return mu;
}

template <typename T> bool IsSquareFree(T const &n) {
  T n_abs = IntegerAbsoluteValue(n);
  if (n_abs <= 1) {
    return true;
  }
  for (auto const &[p, mult] : FactorsIntMap(n_abs)) {
    if (mult > 1) {
      return false;
    }
  }
  return true;
}

// The square-free part of n != 0, with the sign of n.
template <typename T> T SquareFreePart(T const &n) {
  T res(1);
  T n_abs = IntegerAbsoluteValue(n);
  if (n_abs > 1) {
    for (auto const &[p, mult] : FactorsIntMap(n_abs)) {
      if (mult % 2 == 1) {
        res *= p;
      }
    }
  }
  return (n < 0) ? T(-res) : res;
}

template <typename T> std::vector<T> PrimeDivisors(T const &n) {
  std::vector<T> res;
  T n_abs = IntegerAbsoluteValue(n);
  if (n_abs > 1) {
    for (auto const &[p, mult] : FactorsIntMap(n_abs)) {
      res.push_back(p);
    }
  }
  return res;
}

template <typename T> std::vector<T> OddPrimeDivisors(T const &n) {
  std::vector<T> res;
  for (auto const &p : PrimeDivisors(n)) {
    if (p != 2) {
      res.push_back(p);
    }
  }
  return res;
}

template <typename T>
std::optional<std::pair<T, size_t>> PrimePowerDecomposition(T const &q) {
  if (q <= 1) {
    return {};
  }
  std::map<T, size_t> map = FactorsIntMap(q);
  if (map.size() != 1) {
    return {};
  }
  return *map.begin();
}

// C(n, k) = (n / k) C(n - 1, k - 1), 0 for k < 0.
template <typename T, typename Tint>
T BinomialCoefficient(Tint const &n, Tint const &k) {
  T res(1);
  if (k < 0) {
    return T(0);
  }
  for (Tint i = 1; i <= k; i++) {
    T num = n - (k - i);
    T den = i;
    res *= num;
    res /= den;
  }
  return res;
}

/*
  The Gaussian binomial [a b]_q = prod_{i=1}^{b} (q^(a-b+i) - 1) / (q^i - 1),
  0 unless 0 <= b <= a, by the symmetry [a b] = [a a-b] with b <= a / 2:
  the powers of q are carried along and the quotient is taken once.
 */
template <typename T> T GaussianBinomial(int a, int b, T const &q) {
  if (b < 0 || b > a) {
    return T(0);
  }
  if (2 * b > a) {
    b = a - b;
  }
  T q_num(1);
  for (int i = 0; i < a - b; i++) {
    q_num *= q;
  }
  T q_den(1), num(1), den(1);
  for (int i = 1; i <= b; i++) {
    q_num *= q;
    q_den *= q;
    num *= q_num - 1;
    den *= q_den - 1;
  }
  return num / den;
}

// v_p(x) for a nonzero integer x, the prime p of any integer type.
template <typename Tint, typename Tp>
int IntegerValuation(Tint const &x, Tp const &p) {
  return static_cast<int>(
      prime_valuation(x, UniversalScalarConversion<Tint, Tp>(p)));
}

// v_p(x) for a nonzero rational x, of either sign, the prime p of any
// integer type.
template <typename T, typename Tp>
int RationalValuation(T const &x, Tp const &p) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  return rational_prime_valuation(x, UniversalScalarConversion<Tint, Tp>(p));
}

// The p-part p^v_p(d) of the nonzero integer d, for p > 1.
template <typename T> T PrimePowerPart(T const &d, T const &p) {
  T pa(1);
  for (T x = d; ResInt(x, p) == 0; x = QuoInt(x, p)) {
    pa *= p;
  }
  return pa;
}

// The Legendre symbol (a / q), q an odd prime of any integer type.
template <typename Tint, typename Tq>
int LegendreModQ(Tint const &a, Tq const &q) {
  return jacobi_symbol(a, UniversalScalarConversion<Tint, Tq>(q));
}

// The smallest prime above q (IsPrime of factorizations.h).
template <typename T> T NextPrimeAfter(T const &q) {
  T cand(2);
  if (q >= cand) {
    cand = q + 1;
  }
  while (!IsPrime(cand)) {
    cand += 1;
  }
  return cand;
}

/*
  The order of q modulo m > 0, q prime to m: phi(m) divided by each of its
  primes r while q^(o / r) = 1. The arithmetic is in T on residues modulo
  m, so a machine T needs (m - 1)^2 to fit; q itself may be of any size.
 */
template <typename T> T MultiplicativeOrder(T const &q, T const &m) {
  T one(1);
  if (m == one) {
    return one;
  }
  T x = ResInt(q, m);
  T o = EulerPhi(m);
  for (T const &r : PrimeDivisors(o)) {
    while (ResInt(o, r) == 0) {
      T o_r = QuoInt(o, r);
      if (power_modulo(x, o_r, m) != one) {
        break;
      }
      o = o_r;
    }
  }
  return o;
}

// Whether t is a power of x modulo m (x prime to m; always for m <= 2).
// The same constraint on T as MultiplicativeOrder.
template <typename T>
bool IsPowerModulo(T const &t, T const &x, T const &m) {
  if (m <= 2) {
    return true;
  }
  T target = ResInt(t, m);
  T xr = ResInt(x, m);
  T y(1);
  T ord = MultiplicativeOrder(xr, m);
  for (T k(0); k < ord; k += 1) {
    if (y == target) {
      return true;
    }
    y = ResInt(y * xr, m);
  }
  return false;
}

// The Ramanujan sum c_n(j) = Tr_{Q(zeta_n) / Q}(zeta_n^j) = sum_{e | gcd(n,
// j)} mu(n / e) e, for n > 0.
template <typename T> T RamanujanSum(T const &n, T const &j) {
  T g = GcdPair(n, ResInt(j, n));
  if (g == 0) {
    g = n;
  }
  T res(0);
  for (T e(1); e <= g; e += 1) {
    if (ResInt(g, e) == 0) {
      res += UniversalScalarConversion<T, int>(Moebius(QuoInt(n, e))) * e;
    }
  }
  return res;
}

// The discriminant of Q(sqrt(x)) for x non-zero; 1 when x is a square.
template <typename T> T FundamentalDiscriminant(T const &x) {
  T d = SquareFreePart(x);
  if (d == 1) {
    return d;
  }
  return (ResInt(d, T(4)) == 1) ? d : T(4 * d);
}

// the expression is evaluated (ExpressionTemplate.h)
template <ExpressionTemplate E> auto FundamentalDiscriminant(E const &x) {
  return FundamentalDiscriminant(number_value(x));
}

template <typename T> bool IsFundamentalDiscriminant(T const &D) {
  T four(4);
  T r = ResInt(D, four);
  if (r == 1) {
    return IsSquareFree(D);
  }
  if (r == 0) {
    T k = QuoInt(D, four);
    T rk = ResInt(k, four);
    return (rk == 2 || rk == 3) && IsSquareFree(k);
  }
  return false;
}

// The number of bits of |x|.
template <typename Tint> size_t BitLength(Tint x) {
  if (x < 0) {
    x = -x;
  }
  size_t n = 0;
  Tint two(2);
  while (x > 0) {
    x = QuoInt(x, two);
    n++;
  }
  return n;
}

// The floor of the square root of a nonnegative integer.
template <typename Tint> Tint IntegerSquareRoot(Tint const &a) {
  Tint lo(0), hi(1);
  while (hi * hi <= a) {
    hi *= 2;
  }
  // lo^2 <= a < hi^2
  while (hi - lo > 1) {
    Tint mid = (lo + hi) / 2;
    if (mid * mid <= a) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

// the expression is evaluated (ExpressionTemplate.h)
template <ExpressionTemplate E> auto IntegerSquareRoot(E const &x) {
  return IntegerSquareRoot(number_value(x));
}

// (-1)^r x, (-1)^e and the floor of a / 2.
template <typename T> T SignedPower(int r, T const &x) {
  return (r % 2 == 0) ? x : T(-x);
}

// the expression is evaluated (ExpressionTemplate.h)
template <ExpressionTemplate E> auto SignedPower(int r, E const &x) {
  return SignedPower(r, number_value(x));
}
inline int MinusOnePower(int e) { return (e % 2 == 0) ? 1 : -1; }
inline int FloorDiv2(int a) { return (a >= 0) ? a / 2 : -((-a + 1) / 2); }

// clang-format off
#endif  // SRC_NUMBER_ARITHMETICFUNCTIONS_H_
// clang-format on
