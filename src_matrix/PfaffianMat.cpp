// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryRealField.h"
#ifdef QUADRATIC_FIELDS
#include "NumberTheoryQuadField.h"
#endif
#include "NumberTheorySafeInt.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "MAT_MatrixInt.h"
// clang-format on

// The combinatorial formula has (n-1)!! terms: it is skipped above this size.
constexpr int MAX_SIZE_COMBINATORIAL = 16;

template <typename T>
void compute_pfaffian_kernel(std::string const &eFile) {
  MyMatrix<T> A = ReadMatrixFile<T>(eFile);
  std::cerr << "Benchmarking Pfaffian of a " << A.rows() << " x " << A.cols()
            << " matrix\n";
  if (!IsSkewSymmetricMatrix(A)) {
    std::cerr << "The matrix is not skew-symmetric\n";
    throw TerminalException{1};
  }

  MicrosecondTime time;
  T pf_dispatch = PfaffianMat(A);
  std::cerr << "|PfaffianMat|=" << time << "\n";

  T pf_bareiss = PfaffianMatBareiss(A);
  std::cerr << "|PfaffianMatBareiss|=" << time << "\n";

  T pf_divfree = PfaffianMatDivisionFree(A);
  std::cerr << "|PfaffianMatDivisionFree|=" << time << "\n";

  T det = DeterminantMat(A);
  std::cerr << "|DeterminantMat|=" << time << "\n";

  std::cerr << "pf_dispatch      =" << pf_dispatch << "\n";
  std::cerr << "pf_bareiss       =" << pf_bareiss << "\n";
  std::cerr << "pf_divfree       =" << pf_divfree << "\n";
  std::cerr << "det              =" << det << "\n";
  if (pf_bareiss != pf_dispatch || pf_divfree != pf_dispatch) {
    std::cerr << "Inconsistency between the Pfaffian methods\n";
    throw TerminalException{1};
  }
  if constexpr (is_ring_field<T>::value) {
    T pf_kernel = PfaffianMatKernel(A);
    std::cerr << "|PfaffianMatKernel|=" << time << "\n";
    std::cerr << "pf_kernel        =" << pf_kernel << "\n";
    if (pf_kernel != pf_dispatch) {
      std::cerr << "Inconsistency: PfaffianMat != PfaffianMatKernel\n";
      throw TerminalException{1};
    }
  }
  if (pf_dispatch * pf_dispatch != det) {
    std::cerr << "Inconsistency: PfaffianMat^2 != DeterminantMat\n";
    throw TerminalException{1};
  }
  if (A.rows() <= MAX_SIZE_COMBINATORIAL) {
    T pf_comb = PfaffianMatCombinatorial(A);
    std::cerr << "|PfaffianMatCombinatorial|=" << time << "\n";
    std::cerr << "pf_combinatorial =" << pf_comb << "\n";
    if (pf_comb != pf_dispatch) {
      std::cerr << "Inconsistency: PfaffianMat != PfaffianMatCombinatorial\n";
      throw TerminalException{1};
    }
  }
  std::cout << pf_dispatch << "\n";
}

void compute_pfaffian(std::string const &arithmetic,
                      std::string const &eFile) {
  if (arithmetic == "safe_integer") {
    using T = SafeInt64;
    return compute_pfaffian_kernel<T>(eFile);
  }
  if (arithmetic == "safe_rational") {
    using T = Rational<SafeInt64>;
    return compute_pfaffian_kernel<T>(eFile);
  }
  if (arithmetic == "cpp_rational") {
    using T = boost::multiprecision::cpp_rational;
    return compute_pfaffian_kernel<T>(eFile);
  }
#ifdef ENABLE_FLINT_SUPPORT
  if (arithmetic == "flint_integer") {
    using T = fmpz_class;
    return compute_pfaffian_kernel<T>(eFile);
  }
  if (arithmetic == "flint_rational") {
    using T = fmpq_class;
    return compute_pfaffian_kernel<T>(eFile);
  }
#endif
#ifndef DISABLE_GMP_ARITHMETIC
  if (arithmetic == "integer") {
    using T = mpz_class;
    return compute_pfaffian_kernel<T>(eFile);
  }
  if (arithmetic == "rational") {
    using T = mpq_class;
    return compute_pfaffian_kernel<T>(eFile);
  }
#ifdef QUADRATIC_FIELDS
  if (arithmetic == "Qsqrt5") {
    using Trat = Trat_quad_field;
    using T = QuadField<Trat, 5>;
    return compute_pfaffian_kernel<T>(eFile);
  }
  if (arithmetic == "Qsqrt2") {
    using Trat = Trat_quad_field;
    using T = QuadField<Trat, 2>;
    return compute_pfaffian_kernel<T>(eFile);
  }
#endif
  std::optional<std::string> opt_realalgebraic =
      get_postfix(arithmetic, "RealAlgebraic=");
  if (opt_realalgebraic) {
    std::string const &FileAlgebraicField = *opt_realalgebraic;
    if (!FILE_IsExistingFile(FileAlgebraicField)) {
      std::cerr << "FileAlgebraicField=" << FileAlgebraicField
                << " is missing\n";
      throw TerminalException{1};
    }
    using T_rat = Trat_real_field;
    HelperClassRealField<T_rat> hcrf(FileAlgebraicField);
    int const idx_real_algebraic_field = 1;
    insert_helper_real_algebraic_field(idx_real_algebraic_field, hcrf);
    using T = RealField<idx_real_algebraic_field>;
    return compute_pfaffian_kernel<T>(eFile);
  }
#endif
  std::cerr << "Failed to find a matching arithmetic\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    if (argc != 3) {
      std::cerr << "This program is used as\n";
      std::cerr << "PfaffianMat [arithmetic] [inputMat]\n";
      std::cerr << "The matrix should be skew-symmetric. The Pfaffian is printed\n";
      std::cerr << "on stdout, and checked against the determinant (Pf^2 = det)\n";
      std::cerr << "and, for size at most 16, the combinatorial formula\n";
      return -1;
    }
    std::string arithmetic = argv[1];
    std::string eFile = argv[2];
    compute_pfaffian(arithmetic, eFile);
    std::cerr << "Normal termination of the program\n";
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of the program\n";
    exit(e.eVal);
  }
  runtime(time);
}
