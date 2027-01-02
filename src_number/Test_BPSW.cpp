// Copyright (C) 2027 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheoryCommon.h"
#include "NumberTheory.h"
#include "factorizations.h"
#include "Timings.h"
#include <string>
#include <vector>
// clang-format on

/*
  The primality test of factorizations.h beyond psi_13, the test of
  Baillie, Pomerance, Selfridge and Wagstaff:
  - the strong Lucas test of StrongLucasProbablePrime is passed by every
    odd prime, and by the composites below 130140 exactly the strong Lucas
    pseudoprimes of the parameters of Selfridge (OEIS A217255);
  - it rejects the strong pseudoprimes to base 2 below 100000 (OEIS
    A001262), which is what makes the two tests together so strong;
  - psi_13 itself, the smallest composite with no witness among the 13
    bases of MillerRabinPrimality, is found composite by IsPrime and is
    factored;
  - Mersenne primes beyond psi_13 are found prime (MillerRabinPrimality
    leaving them undecided) and are factored at once, alone or times a
    small prime.
 */

template <typename T> int test(std::string const &name_numeric) {
  HumanTime time;
  int n_error = 0;
  auto check = [&](bool cond, std::string const &what) -> void {
    if (!cond) {
      std::cerr << "Test_BPSW(" << name_numeric << "): failed: " << what
                << "\n";
      n_error++;
    }
  };
  // the strong Lucas test on the small odd numbers
  int const n_lucas_max = 130140;
  std::vector<int> const lucas_psp = {5459,   5777,   10877,  16109,  18971,
                                      22499,  24569,  25199,  40309,  58519,
                                      75077,  97439,  100127, 113573, 115639,
                                      130139};
  std::vector<int> found_psp;
  for (int n = 3; n < n_lucas_max; n += 2) {
    T n_T = n;
    bool is_prime = successive_division_isprime(n_T);
    bool is_lucas = StrongLucasProbablePrime(n_T);
    if (is_prime && !is_lucas) {
      check(false, "the prime " + std::to_string(n) + " fails the Lucas test");
    }
    if (!is_prime && is_lucas) {
      found_psp.push_back(n);
    }
  }
  check(found_psp == lucas_psp, "the strong Lucas pseudoprimes below 130140");
  // the strong pseudoprimes to base 2 fail the strong Lucas test
  std::vector<int> const base2_spsp = {2047,  3277,  4033,  4681,  8321,
                                       15841, 29341, 42799, 49141, 52633,
                                       65281, 74665, 80581, 85489, 88357,
                                       90751};
  for (int n : base2_spsp) {
    T n_T = n;
    check(!successive_division_isprime(n_T), std::to_string(n) + " composite");
    check(!StrongLucasProbablePrime(n_T),
          "the base 2 pseudoprime " + std::to_string(n) + " fails Lucas");
  }
  // psi_13 = 3317044064679887385961981
  T psi13 = T(3317044064) * T(1000000000000000) + T(679887385961981);
  check(!MillerRabinPrimality(psi13), "psi_13 is undecided by the 13 bases");
  check(!IsPrime(psi13), "psi_13 is composite");
  std::vector<T> fact = FactorsInt(psi13);
  T prod = 1;
  for (auto const &p : fact) {
    prod *= p;
    check(IsPrime(p), "a factor of psi_13 is prime");
  }
  check(fact.size() >= 2 && prod == psi13, "the factorization of psi_13");
  // Mersenne numbers beyond psi_13
  auto mersenne = [](int e) -> T {
    T res = 1;
    for (int i = 0; i < e; i++) {
      res *= 2;
    }
    return res - T(1);
  };
  for (int e : {89, 107, 127, 521}) {
    T M = mersenne(e);
    check(!MillerRabinPrimality(M), "2^" + std::to_string(e) +
                                        "-1 is undecided by the 13 bases");
    check(IsPrime(M), "2^" + std::to_string(e) + "-1 is prime");
  }
  // 2^101 - 1 = 7432339208719 * 341117531003194129
  check(!IsPrime(mersenne(101)), "2^101-1 is composite");
  T M89 = mersenne(89);
  check(FactorsInt(M89) == std::vector<T>{M89}, "the factors of 2^89-1");
  T small_p = 1000003;
  check(FactorsInt(T(small_p * M89)) == std::vector<T>{small_p, M89},
        "the factors of 1000003 (2^89-1)");
  std::cerr << "Result for numeric=" << name_numeric << " n_error=" << n_error
            << " time=" << time << "\n";
  return n_error;
}

int main() {
  HumanTime time;
  try {
    int n_error = 0;
    n_error += test<mpz_class>("mpz_class");
    n_error += test<boost::multiprecision::cpp_int>("cpp_int");
    n_error += test<boost::multiprecision::mpz_int>("mpz_int");
    if (n_error > 0) {
      std::cerr << "Test_BPSW: " << n_error << " failures\n";
      throw TerminalException{1};
    }
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Something went wrong in the program\n";
    exit(e.eVal);
  }
  runtime(time);
}
