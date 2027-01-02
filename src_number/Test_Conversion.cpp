// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheoryCommon.h"
#include "NumberTheorySafeInt.h"
#include "NumberTheory.h"
#include "TypeConversion.h"
#include "TypeConversionFinal.h"
// clang-format on

/*
  Conversions between the number types. The boost headers come first, so
  the conversions of the boost rationals to mpq_class must not depend on
  gmpxx being included before them.
 */
template <typename Trat> int check_to_mpq(std::string const &name) {
  int n_error = 0;
  for (auto const &[num, den] : std::vector<std::pair<long, long>>{
           {0, 1}, {3, 7}, {-22, 14}, {123456789, 1000}, {-5, 1}}) {
    Trat x = Trat(num) / Trat(den);
    mpq_class expected(num, den);
    expected.canonicalize();
    mpq_class y = UniversalScalarConversion<mpq_class, Trat>(x);
    if (y != expected) {
      std::cerr << "Test_Conversion: " << name << " " << x << " gave " << y
                << " and not " << expected << "\n";
      n_error++;
    }
  }
  return n_error;
}

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
  double val1_d = 1.0;
  mpz_class val1_z = UniversalScalarConversion<mpz_class, double>(val1_d);
  SafeInt64 val1_si = UniversalScalarConversion<SafeInt64, double>(val1_d);
  std::cerr << "val1_z=" << val1_z << " val1_si=" << val1_si
            << " val1_d=" << val1_d << "\n";
  int n_error = 0;
  n_error += check_to_mpq<boost::multiprecision::mpq_rational>("mpq_rational");
  n_error += check_to_mpq<boost::multiprecision::cpp_rational>("cpp_rational");
  n_error += check_to_mpq<mpq_class>("mpq_class");
  if (n_error > 0) {
    std::cerr << "Test_Conversion: " << n_error << " failures\n";
    return 1;
  }
  std::cerr << "Normal termination of the program\n";
  return 0;
}
