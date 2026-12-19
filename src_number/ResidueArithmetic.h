// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_RESIDUEARITHMETIC_H_
#define SRC_NUMBER_RESIDUEARITHMETIC_H_

// clang-format off
#include "NumberTheoryCommon.h"
#include "NumberTheoryModular.h"
#include "ExceptionsFunc.h"
#include <cstdint>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <type_traits>
// clang-format on

/*
  Residues modulo a word-sized modulus.

  The glue modules, the multiplicity factors and their orbits work with
  residues modulo prime powers q^k. They are kept in machine integers, as
  they are the inner loops of the listings, but the code using them never
  multiplies or adds them directly: every operation below takes residues
  in [0, m) for any modulus 1 <= m < 2^64 and returns one, the sums being
  formed without overflow and the products and the extended Euclid
  algorithm going through __int128.

  A modulus comes from an unbounded integer by UniversalScalarConversion<
  T_small_prime, Tint>, which is a ConversionError beyond 2^64, and from
  ResiduePrimePower (p^k), an error beyond 2^64. A residue goes back to a
  signed integer by ResToSigned, a ConversionError beyond 2^63.
 */

// A small prime, and a residue modulo a word-sized modulus (a prime or a
// prime power), in [0, m). Both are unsigned: a signed value enters only
// through ResModSigned or ResModOf, and the operations below refuse signed
// arguments (deleted templates), so that a negative number is never
// silently read as a huge residue.
using T_small_prime = uint64_t;
using T_residue = uint64_t;

T_residue const kMaxResidueModulus = std::numeric_limits<T_residue>::max();

// p^k as a modulus, p >= 2, k >= 0.
inline T_residue ResiduePrimePower(T_small_prime p, int k) {
  T_residue res = 1;
  for (int i = 0; i < k; i++) {
    if (res > kMaxResidueModulus / p) {
      std::cerr << "RESIDUE: the modulus " << p << "^" << k
                << " exceeds 2^64\n";
      throw TerminalException{1};
    }
    res *= p;
  }
  return res;
}

// a mod m in [0, m) for a signed machine integer a.
inline T_residue ResModSigned(int64_t a, T_residue m) {
  __int128 m_s = static_cast<__int128>(m);
  __int128 r = static_cast<__int128>(a) % m_s;
  return static_cast<T_residue>((r < 0) ? r + m_s : r);
}

// x mod m in [0, m), for an unbounded integer x of either sign.
template <typename Tint> T_residue ResModOf(Tint const &x, T_residue m) {
  Tint m_T = UniversalScalarConversion<Tint, uint64_t>(m);
  Tint r = ResInt(x, m_T);
  if (r < Tint(0)) {
    r += m_T;
  }
  return UniversalScalarConversion<uint64_t, Tint>(r);
}

// a residue as a signed machine integer, a ConversionError beyond 2^63
inline int64_t ResToSigned(T_residue a) {
  return UniversalScalarConversion<int64_t, T_residue>(a);
}

// The operations on residues a, b in [0, m). a + b >= m iff a >= m - b, so
// that the sum is not formed when it could exceed 2^64.
inline T_residue ResAdd(T_residue a, T_residue b, T_residue m) {
  return (a >= m - b) ? a - (m - b) : a + b;
}

inline T_residue ResSub(T_residue a, T_residue b, T_residue m) {
  return (a >= b) ? a - b : a + (m - b);
}

inline T_residue ResNeg(T_residue a, T_residue m) {
  return (a == 0) ? 0 : m - a;
}

inline T_residue ResMul(T_residue a, T_residue b, T_residue m) {
  unsigned __int128 prod =
      static_cast<unsigned __int128>(a) * static_cast<unsigned __int128>(b);
  return static_cast<T_residue>(prod % m);
}

// a^e mod m, by binary exponentiation.
inline T_residue ResPow(T_residue a, uint64_t e, T_residue m) {
  T_residue res = (m == 1) ? 0 : 1;
  while (e > 0) {
    if (e & 1) {
      res = ResMul(res, a, m);
    }
    a = ResMul(a, a, m);
    e >>= 1;
  }
  return res;
}

// The inverse of a modulo m, an error when a is not invertible. The
// coefficients of the extended Euclid algorithm are bounded by m < 2^64 in
// absolute value, and q s1 by 2 m, so they fit in __int128.
inline T_residue ResInv(T_residue a, T_residue m) {
  __int128 r0 = static_cast<__int128>(m), r1 = static_cast<__int128>(a % m);
  __int128 s0 = 0, s1 = 1;
  while (r1 != 0) {
    __int128 q = r0 / r1;
    __int128 r2 = r0 - q * r1;
    r0 = r1;
    r1 = r2;
    __int128 s2 = s0 - q * s1;
    s0 = s1;
    s1 = s2;
  }
  if (r0 != 1) {
    std::cerr << "RESIDUE: " << a << " is not invertible modulo " << m << "\n";
    throw TerminalException{1};
  }
  __int128 m_s = static_cast<__int128>(m);
  __int128 r = s0 % m_s;
  return static_cast<T_residue>((r < 0) ? r + m_s : r);
}

// The least quadratic non-residue modulo the odd prime p, by Euler's
// criterion.
inline T_residue ResLeastNonResidue(T_residue p) {
  T_residue u = 2;
  while (ResPow(u, (p - 1) / 2, p) != p - 1) {
    u++;
  }
  return u;
}

/*
  A square root of a modulo the prime p, or nothing when a is not a
  square. Tonelli-Shanks: with p - 1 = 2^s q, q odd, and c = z^q for a
  non-residue z, r = a^((q+1)/2) and t = a^q satisfy r^2 = a t; while t !=
  1, its order 2^i < 2^m is lowered by the factor b^2, b = c^(2^(m-i-1)).
  For p = 3 mod 4 (s = 1) this is a^((p+1)/4) at once.
 */
inline std::optional<T_residue> ResSqrtPrime(T_residue a, T_residue p) {
  a %= p;
  if (a == 0 || p == 2) {
    return a;
  }
  if (ResPow(a, (p - 1) / 2, p) != 1) {
    return {};
  }
  T_residue q = p - 1;
  int s = 0;
  while (q % 2 == 0) {
    q /= 2;
    s++;
  }
  if (s == 1) {
    return ResPow(a, (p + 1) / 4, p);
  }
  int m = s;
  T_residue c = ResPow(ResLeastNonResidue(p), q, p);
  T_residue t = ResPow(a, q, p);
  T_residue r = ResPow(a, (q + 1) / 2, p);
  while (t != 1) {
    int i = 0;
    T_residue t2 = t;
    while (t2 != 1) {
      t2 = ResMul(t2, t2, p);
      i++;
    }
    T_residue b = c;
    for (int j = 0; j < m - i - 1; j++) {
      b = ResMul(b, b, p);
    }
    m = i;
    c = ResMul(b, b, p);
    t = ResMul(t, c, p);
    r = ResMul(r, b, p);
  }
  return r;
}

// The Legendre symbol of a residue a modulo the prime p, p < 2^63.
inline int ResKronecker(T_residue a, T_small_prime p) {
  return kronecker_symbol<int64_t>(ResToSigned(a), ResToSigned(p));
}

// v_p(x) of a residue modulo p^K, K for x = 0.
inline int ResValuation(T_residue x, T_small_prime p, int K) {
  if (x == 0) {
    return K;
  }
  int v = 0;
  while (x % p == 0) {
    x /= p;
    v++;
  }
  return v;
}

// The residue modulo M of the M-integral rational x.
template <typename T, typename Tint>
T_residue ResModOfRational(T const &x, T_residue M) {
  Tint num = UniversalScalarConversion<Tint, T>(GetNumerator(x));
  Tint den = UniversalScalarConversion<Tint, T>(GetDenominator(x));
  return ResMul(ResModOf(num, M), ResInv(ResModOf(den, M), M), M);
}

// The residue in [0, mod) of the integer val held in any type T, reduced
// exactly before the conversion to 64 bits (val itself may not fit), and
// the centered residue in (-mod/2, mod/2]
template <typename T> int64_t ResidueOfInteger(T const &val, int64_t mod) {
  T mod_T = UniversalScalarConversion<T, int64_t>(mod);
  T fl = UniversalFloorScalarInteger<T, T>(val / mod_T);
  T r = val - mod_T * fl;
  return UniversalScalarConversion<int64_t, T>(r);
}

template <typename T>
int64_t CenteredResidueOfInteger(T const &val, int64_t mod) {
  int64_t r = ResidueOfInteger(val, mod);
  return (r > mod / 2) ? r - mod : r;
}

inline int64_t CenteredModP(int64_t x, int64_t mod) {
  int64_t r = x % mod;
  if (r < 0) {
    r += mod;
  }
  return (r > mod / 2) ? r - mod : r;
}

// No signed argument, not even a literal: a negative value would be read
// as a huge residue (ResMul(a, -1, p) is not -a for an odd p). Reduce it
// with ResModSigned first, and write the constants as T_residue(c).
template <typename T>
concept ResidueSignedArgument = std::is_signed_v<T>;
template <typename A, typename B, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B> ||
           ResidueSignedArgument<M>)
T_residue ResAdd(A, B, M) = delete;
template <typename A, typename B, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B> ||
           ResidueSignedArgument<M>)
T_residue ResSub(A, B, M) = delete;
template <typename A, typename B, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B> ||
           ResidueSignedArgument<M>)
T_residue ResMul(A, B, M) = delete;
template <typename A, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<M>)
T_residue ResNeg(A, M) = delete;
template <typename A, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<M>)
T_residue ResInv(A, M) = delete;
template <typename A, typename E, typename M>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<M>)
T_residue ResPow(A, E, M) = delete;

// The product of sizes, saturated at the largest size_t, for the bounds of
// the listings: a product too large to be listed is never mistaken for a
// small one.
inline size_t SaturatedSizeProduct(size_t a, size_t b) {
  if (a != 0 && b > std::numeric_limits<size_t>::max() / a) {
    return std::numeric_limits<size_t>::max();
  }
  return a * b;
}

// clang-format off
#endif  // SRC_NUMBER_RESIDUEARITHMETIC_H_
// clang-format on
