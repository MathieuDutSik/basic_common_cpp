// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_FACTORIZATIONS_H_
#define SRC_NUMBER_FACTORIZATIONS_H_

// clang-format off
#include "TemplateTraits.h"
#include "ResidueArithmetic.h"
#include <algorithm>
#include <concepts>
#include <cstddef>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

/*
  A nontrivial factor of the composite number N > 1, or nothing, by the rho
  method of Pollard in the variant of Brent: the sequence y <- y^2 + c
  modulo N, the differences |x - y| with the x of the powers of 2
  multiplied modulo N and one gcd per block of RHO_POLLARD_BLOCK steps
  instead of one per step, the block being run again one step at a time
  when its gcd is N. A sequence whose gcd is N even then is started again
  with the next c, for RHO_POLLARD_N_CONSTANT values of c; nothing after
  that (on a prime N the sequence only ends when it cycles, after about
  sqrt(N) steps: the caller tests the primality first).

  Reference: R. P. Brent, An improved Monte Carlo factorization algorithm,
  BIT 20 (1980), 176-184.
 */
// The block of steps between two gcds: a gcd of two numbers of the size of
// N costs about as much as a hundred products modulo N, so that the gcds
// are then a small part of the time, while a block that overshoots the
// period costs at most that many steps again.
inline constexpr size_t RHO_POLLARD_BLOCK = 128;
// The constants c tried: a sequence fails (gcd N for every step of a
// block) with a probability of the order of 1 / (smallest prime of N), so
// that a second c is rarely needed; 20 is a margin.
inline constexpr int RHO_POLLARD_N_CONSTANT = 20;

template <typename T>
std::optional<T> rho_pollard_factorize(T const &number) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
#ifdef SANITY_CHECK_FACTORIZATION
  if (number == 0) {
    std::cerr << "FACT: Trying to factorize a number equal to zero is probably "
                 "not what you had in mind\n";
    throw TerminalException{1};
  }
#endif
  auto abs_diff = [](T const &a, T const &b) -> T {
    T d = a - b;
    if (d < 0) {
      d = -d;
    }
    return d;
  };
  for (int i_c = 1; i_c <= RHO_POLLARD_N_CONSTANT; i_c++) {
    T c(i_c);
    auto step = [&](T const &v) -> T {
      T w;
      ResInt_Kernel(T(v * v + c), number, w);
      return w;
    };
    T y(2), x(2), ys(2), q(1), g(1);
    size_t r = 1;
    while (g == 1) {
      x = y;
      for (size_t i = 0; i < r; i++) {
        y = step(y);
      }
      size_t k = 0;
      while (k < r && g == 1) {
        ys = y;
        size_t len = std::min(RHO_POLLARD_BLOCK, r - k);
        for (size_t i = 0; i < len; i++) {
          y = step(y);
          ResInt_Kernel(T(q * abs_diff(x, y)), number, q);
        }
        g = GcdPair(q, number);
        k += len;
      }
      r *= 2;
    }
    if (g == number) {
      // the block again, one gcd per step, from its start ys
      do {
        ys = step(ys);
        g = GcdPair(abs_diff(x, ys), number);
      } while (g == 1);
    }
    if (g != number) {
      return g;
    }
  }
  return {};
}

template <typename T> std::vector<T> successive_division_factorize(T const &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  T pos = 2;
  while (true) {
    T res = ResInt(N, pos);
    if (res == 0) {
      T quot = QuoInt(N, pos);
      if (quot > 1) {
        std::vector<T> eVect = successive_division_factorize(quot);
        eVect.push_back(pos);
        return eVect;
      }
      return {pos};
    }
    pos++;
    if (pos * pos > N)
      break;
  }
  return {N};
}

template <typename T> bool successive_division_isprime(T const &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  if (N == 2) {
    return true;
  }
  T pos = 2;
  while (true) {
    T res = ResInt(N, pos);
    if (res == 0)
      return false;
    pos++;
    if (pos * pos > N)
      break;
  }
  return true;
}

/*
  The Miller-Rabin test of N > 0 with the first 13 primes 2, ..., 41 as
  bases. A base a is a witness that N is composite when N - 1 = 2^s d with
  d odd, a^d != 1 and a^(2^r d) != -1 modulo N for 0 <= r < s; a prime has
  no witness. With these 13 bases there is no composite N without witness
  below 3317044064679887385961981 (about 3.3 10^24, 2^81.4), see
  J. Sorenson and J. Webster, Strong pseudoprimes to twelve prime bases,
  Math. Comp. 86 (2017), 985-1003, Section 1, the value psi_13. So:
  - false: N is composite (or N = 1), always exact.
  - true: N is prime, exact below that bound.
  - nothing: N above the bound has no witness among the bases, which a
    prime never has and a composite very seldom.
  Below 2^63 the powers are computed with ResPow on T_residue (products
  through __int128), above it in the arithmetic of T, which then holds
  integers beyond 2^63.
 */
inline bool MillerRabinWitness_u64(T_residue n, T_residue d, int s,
                                   T_residue a) {
  T_residue x = ResPow(a % n, d, n);
  if (x == 1 || x == n - 1) {
    return false;
  }
  for (int r = 1; r < s; r++) {
    x = ResMul(x, x, n);
    if (x == n - 1) {
      return false;
    }
  }
  return true;
}

template <typename T>
bool MillerRabinWitness_T(T const &N, T const &d, int s, T const &a) {
  T one = 1;
  T Nm1 = N - one;
  // x = a^d mod N by binary exponentiation
  T x = one, base = ResInt(a, N), e = d, two = 2;
  while (e > 0) {
    if (ResInt(e, two) == one) {
      x = ResInt(x * base, N);
    }
    base = ResInt(base * base, N);
    e = QuoInt(e, two);
  }
  if (x == one || x == Nm1) {
    return false;
  }
  for (int r = 1; r < s; r++) {
    x = ResInt(x * x, N);
    if (x == Nm1) {
      return false;
    }
  }
  return true;
}

template <typename T> std::optional<bool> MillerRabinPrimality(T const &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  static int const bases[13] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
  if (N < 2) {
    return false;
  }
  for (int a : bases) {
    T a_T = a;
    if (N == a_T) {
      return true;
    }
    if (ResInt(N, a_T) == 0) {
      return false;
    }
  }
  // N > 41, odd, coprime to the bases
  T one = 1, two = 2;
  T d = N - one;
  int s = RemovePrimePower(d, two);
  T int64_max = UniversalScalarConversion<T, int64_t>(
      std::numeric_limits<int64_t>::max());
  if (N <= int64_max) {
    T_residue n = static_cast<T_residue>(UniversalScalarConversion<int64_t, T>(N));
    T_residue d_u = static_cast<T_residue>(UniversalScalarConversion<int64_t, T>(d));
    for (int a : bases) {
      if (MillerRabinWitness_u64(n, d_u, s, static_cast<T_residue>(a))) {
        return false;
      }
    }
    return true;
  }
  for (int a : bases) {
    if (MillerRabinWitness_T(N, d, s, T(a))) {
      return false;
    }
  }
  // psi_13 = 3317044064679887385961981 = 3317044064 10^15 + 679887385961981
  T psi13 = UniversalScalarConversion<T, int64_t>(3317044064) *
                UniversalScalarConversion<T, int64_t>(1000000000000000) +
            UniversalScalarConversion<T, int64_t>(679887385961981);
  if (N < psi13) {
    return true;
  }
  return {};
}

/*
  The strong Lucas test of the odd N > 1 that is not a square, with the
  parameters of Selfridge: D the first of 5, -7, 9, -11, 13, ... with
  Jacobi symbol (D / N) = -1, P = 1 and Q = (1 - D) / 4. With alpha, beta
  the roots of x^2 - P x + Q, the Lucas sequences are
  U_k = (alpha^k - beta^k) / (alpha - beta) and V_k = alpha^k + beta^k.
  For a prime N with (D / N) = -1, alpha and beta are in F_{N^2} and
  exchanged by the Frobenius, so that alpha / beta is of norm 1, in the
  group of order N + 1. U_k = 0 is (alpha / beta)^k = 1, V_k = 0 is
  (alpha / beta)^k = -1, so that with N + 1 = 2^s d, d odd, a prime has
  U_d = 0 or V_{2^r d} = 0 for some 0 <= r < s modulo N, the analogue for
  N + 1 of the strong test of Miller-Rabin for N - 1. So:
  - false: N is composite, always exact.
  - true: N is a strong Lucas probable prime.
  The sequences are computed along the bits of d with
  U_{2k} = U_k V_k, V_{2k} = V_k^2 - 2 Q^k,
  U_{k+1} = (P U_k + V_k) / 2, V_{k+1} = (D U_k + P V_k) / 2,
  the halving modulo the odd N being the one of x + N for an odd x.
  The cost is that of two or three rounds of Miller-Rabin.
  T must hold the products of two residues modulo N: IsPrime only calls
  it beyond psi_13 > 2^81, where T is an integer type of unlimited size.

  Reference: R. Baillie and S. Wagstaff, Lucas pseudoprimes, Math. Comp.
  35 (1980), 1391-1417, Section 5 (the parameters, method A) and
  Section 6 (the strong test).
 */
template <typename T> bool StrongLucasProbablePrime(T const &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
#ifdef SANITY_CHECK_FACTORIZATION
  if (N < 3 || ResInt(N, T(2)) == 0) {
    std::cerr << "FACT: StrongLucasProbablePrime needs an odd N > 1, N=" << N
              << "\n";
    throw TerminalException{1};
  }
#endif
  // a square has no D with (D / N) = -1: the search would never end
  std::optional<T> opt_root = exact_integer_root(N, 2);
  if (opt_root) {
    return false;
  }
  T D = 5;
  while (true) {
    int jac = jacobi_symbol(D, N);
    if (jac == -1) {
      break;
    }
    if (jac == 0) {
      // gcd(D, N) > 1: N is composite unless N = |D|
      T abs_D = (D < 0) ? T(-D) : D;
      return N == abs_D;
    }
    D = (D > 0) ? T(-D - 2) : T(-D + 2);
  }
  T one = 1, two = 2;
  T Q = QuoInt(T(one - D), T(4));
  // gcd(N, Q) > 1 with N > |Q|: N is composite
  T abs_Q = (Q < 0) ? T(-Q) : Q;
  T g = GcdPair(abs_Q, N);
  if (g != one && g != N) {
    return false;
  }
  T D_res = ResInt(D, N), Q_res = ResInt(Q, N);
  auto half = [&](T const &x) -> T {
    if (ResInt(x, two) == one) {
      return QuoInt(T(x + N), two);
    }
    return QuoInt(x, two);
  };
  T d = N + one;
  int s = RemovePrimePower(d, two);
  // the bits of d, the most significant one first
  std::vector<bool> bits;
  T e = d;
  while (e > 0) {
    bits.push_back(ResInt(e, two) == one);
    e = QuoInt(e, two);
  }
  std::reverse(bits.begin(), bits.end());
  // k = 1: U_1 = 1, V_1 = P = 1, Q^1 = Q
  T U = one, V = one, Qk = Q_res;
  for (size_t i = 1; i < bits.size(); i++) {
    // k -> 2k
    U = ResInt(T(U * V), N);
    V = ResInt(T(V * V - two * Qk), N);
    Qk = ResInt(T(Qk * Qk), N);
    if (bits[i]) {
      // k -> k + 1, with P = 1
      T U_new = half(ResInt(T(U + V), N));
      T V_new = half(ResInt(T(D_res * U + V), N));
      U = U_new;
      V = V_new;
      Qk = ResInt(T(Qk * Q_res), N);
    }
  }
  // now k = d
  if (U == 0) {
    return true;
  }
  for (int r = 0; r < s; r++) {
    if (V == 0) {
      return true;
    }
    V = ResInt(T(V * V - two * Qk), N);
    Qk = ResInt(T(Qk * Qk), N);
  }
  return false;
}

/*
  Primality of N. Below psi_13 the answer of MillerRabinPrimality is
  exact. Beyond it, a number with no witness among the 13 bases, which
  include 2, gets the strong Lucas test: the two make the test of Baillie,
  Pomerance, Selfridge and Wagstaff (BPSW). It is exact below 2^64 and no
  composite passing it is known; its answer is taken as the primality
  beyond psi_13, with no certificate.

  Reference: C. Pomerance, J. Selfridge and S. Wagstaff, The
  pseudoprimes to 25 10^9, Math. Comp. 35 (1980), 1003-1026, and
  R. Baillie and S. Wagstaff, Lucas pseudoprimes, Math. Comp. 35 (1980),
  1391-1417.
 */
template <typename T> bool IsPrime(const T &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  std::optional<bool> opt = MillerRabinPrimality(N);
  if (opt) {
    return *opt;
  }
  return StrongLucasProbablePrime(N);
}

template <typename T> std::vector<T> Kernel_FactorsInt(T const &N) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  if (N == 1)
    return {};
  // a prime is returned at once: rho_pollard_factorize on a prime N only
  // stops when its sequence modulo N cycles, after about sqrt(N) steps
  if (IsPrime(N)) {
    return {N};
  }
  std::optional<T> opt_fact = rho_pollard_factorize(N);
  if (opt_fact) {
    T fact1 = *opt_fact;
    T fact2 = QuoInt(N, fact1);
    std::vector<T> ListPrime = Kernel_FactorsInt(fact1);
    std::vector<T> V2 = Kernel_FactorsInt(fact2);
    ListPrime.insert(ListPrime.end(), V2.begin(), V2.end());
    return ListPrime;
  } else {
    return successive_division_factorize(N);
  }
}

// The prime factors of N with multiplicity, in non-decreasing order. The
// kernel returns them unsorted (rho-Pollard splits N into arbitrary factors,
// and successive_division_factorize recurses before appending), so the sort
// is what makes the order a guarantee callers can rely on.
template <typename T>
requires is_implementation_of_Z<T>::value
inline std::vector<T> FactorsInt(T const &N) {
  std::vector<T> LFact = Kernel_FactorsInt(N);
  std::sort(LFact.begin(), LFact.end());
  return LFact;
}

// An unsigned machine integer (a size_t, the order of an object listed
// in memory): factored as the signed integer of the same width (a fixed
// width type: on Apple std::make_signed_t<size_t> is long, not int64_t),
// the conversion being checked (a ConversionError beyond its range).
template <typename T>
requires std::unsigned_integral<T>
inline std::vector<T> FactorsInt(T const &N) {
  using Ts = std::conditional_t<
      sizeof(T) == 8, int64_t,
      std::conditional_t<sizeof(T) == 4, int32_t,
                         std::conditional_t<sizeof(T) == 2, int16_t, int8_t>>>;
  Ts N_s = UniversalScalarConversion<Ts, T>(N);
  std::vector<Ts> LFact_s = Kernel_FactorsInt(N_s);
  std::sort(LFact_s.begin(), LFact_s.end());
  std::vector<T> LFact;
  for (auto const &val_s : LFact_s) {
    LFact.push_back(static_cast<T>(val_s));
  }
  return LFact;
}

template <typename T>
requires (!is_implementation_of_Z<T>::value && !std::unsigned_integral<T>)
inline std::vector<T> FactorsInt(T const &N) {
  using Tint = typename underlying_ring<T>::ring_type;
  Tint N_int = UniversalScalarConversion<Tint, T>(N);
  std::vector<Tint> LFact_int = Kernel_FactorsInt(N_int);
  std::sort(LFact_int.begin(), LFact_int.end());
  std::vector<T> LFact;
  for (auto &val_i : LFact_int) {
    T val = UniversalScalarConversion<T, Tint>(val_i);
    LFact.push_back(val);
  }
  return LFact;
}

template <typename T> std::map<T, size_t> FactorsIntMap(T const &N) {
  std::vector<T> vect = FactorsInt(N);
  std::map<T, size_t> map;
  for (auto &eV : vect) {
    map[eV] += 1;
  }
  return map;
}

// The positive divisors of N > 0, sorted.
template <typename T> std::vector<T> DivisorsOf(T const &N) {
  std::vector<T> divisors{T(1)};
  if (N > 1) {
    for (auto const &[q, mult] : FactorsIntMap(N)) {
      std::vector<T> next;
      for (auto const &x : divisors) {
        T y = x;
        for (size_t i = 0; i <= mult; i++) {
          next.push_back(y);
          y *= q;
        }
      }
      divisors = next;
    }
  }
  std::sort(divisors.begin(), divisors.end());
  return divisors;
}

// 389258285913703137976972453410674957488110405
// 2265346989680430163430848057126071 10374024096391 Factorizing is expensive,
// so if you know some number that could get you some factors, then use them.
template <typename T>
std::map<T, size_t> FactorsIntMap_help(T const &N,
                                       std::vector<T> const &list_help) {
  std::vector<T> ListN{N};
#ifdef DEBUG_FACTORIZATION
  std::cerr << "FACT: N=" << N << "\n";
#endif
  // Using the helper factors to break N into some factors,
  for (auto &help : list_help) {
#ifdef DEBUG_FACTORIZATION
    std::cerr << "help=" << help << "\n";
#endif
    std::vector<T> NewListN;
    for (auto &eN : ListN) {
      T gcd = GcdPair(eN, help);
#ifdef DEBUG_FACTORIZATION
      std::cerr << "  eN=" << eN << " gcd=" << gcd << "\n";
#endif
      if (gcd != 1 && gcd != eN) {
        NewListN.push_back(gcd);
        NewListN.push_back(eN / gcd);
      } else {
        NewListN.push_back(eN);
      }
    }
    ListN = NewListN;
  }
#ifdef DEBUG_FACTORIZATION
  std::cerr << "FACT: ListN=";
  for (auto &eN : ListN) {
    std::cerr << " " << eN;
  }
  std::cerr << "\n";
#endif
  struct result {
    size_t u;
    size_t v;
    T gcd;
  };
  std::map<T, size_t> MapN;
  for (auto &val : ListN) {
    MapN[val] += 1;
  }
#ifdef DEBUG_FACTORIZATION
  std::cerr << "FACT: 1 : MapN=";
  for (auto &kv : MapN) {
    std::cerr << " (" << kv.first << "," << kv.second << ")";
  }
  std::cerr << "\n";
#endif
  auto get_list =
      [](std::map<T, size_t> const &m) -> std::vector<std::pair<T, size_t>> {
    std::vector<std::pair<T, size_t>> v;
    for (auto &kv : m) {
      v.push_back({kv.first, kv.second});
    }
    return v;
  };
  auto get_map =
      [](std::vector<std::pair<T, size_t>> const &v) -> std::map<T, size_t> {
    std::map<T, size_t> m;
    for (auto &pair : v) {
      m[pair.first] += pair.second;
    }
    return m;
  };
  // Detect some factors
  auto get_pair =
      [](std::vector<std::pair<T, size_t>> const &V) -> std::optional<result> {
    size_t len = V.size();
    for (size_t u = 0; u < len; u++) {
      for (size_t v = u + 1; v < len; v++) {
        T gcd = GcdPair(V[u].first, V[v].first);
        if (gcd != 1) {
          result res{u, v, gcd};
          return res;
        }
      }
    }
    return {};
  };
  while (true) {
    std::vector<std::pair<T, size_t>> NewListN = get_list(MapN);
    std::optional<result> opt = get_pair(NewListN);
    if (opt) {
      result res = *opt;
      std::vector<std::pair<T, size_t>> NewListN2;
      size_t u = res.u;
      size_t v = res.v;
      T gcd = res.gcd;
      for (size_t i = 0; i < NewListN.size(); i++) {
        if (i != u && i != v) {
          NewListN2.push_back(NewListN[i]);
        } else {
          T val1 = NewListN[i].first / gcd;
          std::vector<T> V{gcd, val1};
          for (auto &val : V) {
            if (val != 1) {
              NewListN2.push_back({val, NewListN[i].second});
            }
          }
        }
      }
      MapN = get_map(NewListN2);
#ifdef DEBUG_FACTORIZATION
      std::cerr << "FACT: 2 : MapN=";
      for (auto &kv : MapN) {
        std::cerr << " (" << kv.first << "," << kv.second << ")";
      }
      std::cerr << "\n";
#endif
    } else {
      break;
    }
  }
  std::map<T, size_t> map_ret;
  for (auto &kv1 : MapN) {
    T const &eN = kv1.first;
    size_t const &mult = kv1.second;
#ifdef DEBUG_FACTORIZATION
    std::cerr << "FACT: eN=" << eN << " mult=" << mult << "\n";
#endif
    std::map<T, size_t> map = FactorsIntMap(eN);
    for (auto &kv2 : map) {
      map_ret[kv2.first] += kv2.second * mult;
    }
  }
  return map_ret;
}

template <typename T>
std::vector<T> GetAllFactors(std::map<T, int> const &eMap) {
  std::vector<T> LVal = {T(1)};
  for (auto &kv : eMap) {
    std::vector<T> NewVal;
    T ePow(1);
    T mult = kv.first;
    for (int i = 0; i <= kv.second; i++) {
      for (auto &eVal : LVal)
        NewVal.push_back(ePow * eVal);
      ePow *= mult;
    }
    LVal = NewVal;
  }
  return LVal;
}

template <typename T> std::vector<T> GetAllFactors(T const &N) {
  std::vector<T> LFact = FactorsInt(N);
  std::map<T, int> eMap;
  for (auto &eVal : LFact)
    eMap[eVal]++;
  return GetAllFactors(eMap);
}

template <typename T> class PrimeGenerator {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");

private:
  T current;
  std::vector<T> small_primes;

  bool is_divisible_by_small_primes(T const &N) const {
    for (const T &p : small_primes) {
      if (ResInt(N, p) == 0 && N != p) {
        return true;
      }
    }
    return false;
  }

public:
  PrimeGenerator() : current(T(10001)) {
    small_primes.push_back(T(3));
    small_primes.push_back(T(5));
    small_primes.push_back(T(7));
    small_primes.push_back(T(11));
    small_primes.push_back(T(13));
  }

  T get_prime() {
    while (true) {
      // Quick check: skip if divisible by small primes
      if (!is_divisible_by_small_primes(current)) {
        // Use the full primality test
        if (IsPrime(current)) {
          T result = current;
          current += 2; // Move to next odd number
          return result;
        }
      }
      current += 2; // Always move to next odd number
    }
  }
};

// clang-format off
#endif  // SRC_NUMBER_FACTORIZATIONS_H_
// clang-format on
