// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "ResidueArithmetic.h"
#include <random>
// clang-format on

/*
  The residue operations of ResidueArithmetic.h against exact integers, on
  random residues for moduli up to 2^64 - 1, where every naive sum or
  product would overflow, and the refusal of a modulus beyond 2^64 and of a
  residue beyond 2^63 as a signed integer.
 */

// Whether f stops with an error (a ConversionError is reported as a
// TerminalException by UniversalScalarConversion).
template <typename F> bool IsRefused(F f) {
  try {
    f();
  } catch (TerminalException const &) {
    return true;
  }
  return false;
}

int main() {
  try {
    using Tint = mpz_class;
    // the draws are taken as rng() % m, the same on every platform
    std::mt19937_64 rng(1);
    T_residue const max_u = std::numeric_limits<T_residue>::max();
    std::vector<T_residue> moduli{1,
                                  2,
                                  3,
                                  4,
                                  9,
                                  1024,
                                  3486784401,
                                  (T_residue(1) << 31) + 11,
                                  T_residue(3486784401) * 3,
                                  ResiduePrimePower(3, 39),
                                  ResiduePrimePower(2, 62),
                                  ResiduePrimePower(3, 40),
                                  ResiduePrimePower(2, 63),
                                  max_u - 58,
                                  max_u - 1,
                                  max_u};
    size_t n_check = 0;
    for (T_residue m : moduli) {
      Tint m_T = UniversalScalarConversion<Tint, T_residue>(m);
      for (int iter = 0; iter < 2000; iter++) {
        T_residue a = rng() % m, b = rng() % m;
        if (iter == 0) {
          a = m - 1;
          b = m - 1;
        }
        Tint a_T = UniversalScalarConversion<Tint, T_residue>(a);
        Tint b_T = UniversalScalarConversion<Tint, T_residue>(b);
        auto exact = [&](Tint const &x) -> T_residue { return ResModOf(x, m); };
        if (ResMul(a, b, m) != exact(a_T * b_T) ||
            ResAdd(a, b, m) != exact(a_T + b_T) ||
            ResSub(a, b, m) != exact(a_T - b_T) ||
            ResNeg(a, m) != exact(-a_T)) {
          std::cerr << "Test_ResidueArithmetic: wrong result for a=" << a
                    << " b=" << b << " m=" << m << "\n";
          return 1;
        }
        Tint g;
        mpz_gcd(g.get_mpz_t(), a_T.get_mpz_t(), m_T.get_mpz_t());
        if (m > 1 && g == 1) {
          T_residue ai = ResInv(a, m);
          if (exact(a_T * UniversalScalarConversion<Tint, T_residue>(ai)) !=
              1) {
            std::cerr << "Test_ResidueArithmetic: wrong inverse of " << a
                      << " modulo " << m << "\n";
            return 1;
          }
        }
        int64_t s = static_cast<int64_t>(a >> 1) - static_cast<int64_t>(b >> 1);
        if (ResModSigned(s, m) !=
            exact(UniversalScalarConversion<Tint, int64_t>(s))) {
          std::cerr << "Test_ResidueArithmetic: wrong reduction of " << s
                    << " modulo " << m << "\n";
          return 1;
        }
        n_check++;
      }
    }
    // the moduli and the signed residues out of range are refused
    Tint two64 = UniversalScalarConversion<Tint, T_residue>(max_u) + 1;
    bool refused =
        IsRefused([] { (void)ResiduePrimePower(2, 64); }) &&
        IsRefused([&] {
          (void)UniversalScalarConversion<T_small_prime, Tint>(two64);
        }) &&
        IsRefused([] {
          (void)UniversalScalarConversion<T_small_prime, Tint>(Tint(-3));
        }) &&
        IsRefused([] { (void)ResToSigned(T_residue(1) << 63); }) &&
        !IsRefused([] { (void)ResToSigned((T_residue(1) << 63) - 1); }) &&
        IsRefused([] { (void)UniversalScalarConversion<int32_t, int64_t>(
                           int64_t(1) << 31); }) &&
        IsRefused([] { (void)UniversalScalarConversion<uint64_t, int64_t>(-1); });
    if (!refused) {
      std::cerr << "Test_ResidueArithmetic: a value out of range was accepted\n";
      return 1;
    }
    std::cerr << "Test_ResidueArithmetic: " << n_check
              << " random checks passed, the values out of range refused\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in Test_ResidueArithmetic\n";
    exit(e.eVal);
  }
}
