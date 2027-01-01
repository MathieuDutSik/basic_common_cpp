// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MATRIXTYPES_H_
#define SRC_MATRIX_MATRIXTYPES_H_

// clang-format off
#include "EigenProductThreshold.h"
#include <Eigen/Dense>
#include <Eigen/LU>
#include <type_traits>
// clang-format on

#if defined INCLUDE_NUMBER_THEORY_BOOST_GMP_INT ||                             \
    defined INCLUDE_NUMBER_THEORY_BOOST_CPP_INT
#include <boost/multiprecision/eigen.hpp>
#endif

#if defined INCLUDE_NUMBER_THEORY_BOOST_GMP_INT ||                             \
    defined INCLUDE_NUMBER_THEORY_BOOST_CPP_INT
// Must come after boost/multiprecision/eigen.hpp: overrides Literal=double
// for cpp_int / cpp_rational / mpz_int / mpq_rational so Eigen >= 3.5 does
// not emit (boost::multiprecision::number == double) inside
// is_exactly_zero / equal_strict.
#include "EigenBoostNumTraits.h"
#endif

template <typename T> using MyVector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

template <typename T>
using MyMatrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

/*
  The plain matrix (vector) of an Eigen expression: a product, a transpose,
  a block, ... A function whose scalar type T is deduced from an argument
  MyMatrix<T> (MyVector<T>) does not take an expression, whose type is not
  MyMatrix<T>. So the most used of them (Inverse, DeterminantMat, RankMat,
  NullspaceMat, ...) have an overload on Eigen::MatrixBase<Derived>, at the
  end of their header, that calls them on EvalMatrix of the expression: the
  callers write Inverse(A * B), not Inverse(MyMatrix<T>(A * B)). A
  MyMatrix<T> argument is an exact match of the function itself, which is
  kept. When T is given by another argument (or explicitly), the parameter
  is a MyMatrix<std::type_identity_t<T>> instead, which takes an
  expression.
 */
template <typename Derived>
MyMatrix<typename Derived::Scalar>
EvalMatrix(Eigen::MatrixBase<Derived> const &M) {
  return M;
}
template <typename Derived>
MyVector<typename Derived::Scalar>
EvalVector(Eigen::MatrixBase<Derived> const &V) {
  return V;
}
// The argument of those overloads, taken as a Derived const &: an Eigen
// dense expression, not a plain MyMatrix or MyVector (which the function
// itself takes). The test names no Eigen template: a call that gives the
// scalar type explicitly (IsPositiveDefinite<T>(M, os)) makes Derived the
// scalar type, and discards the overload without instantiating Eigen on it.
template <typename Derived>
concept EigenDenseExpression =
    requires {
      typename Derived::Scalar;
      Derived::RowsAtCompileTime;
      Derived::ColsAtCompileTime;
    } &&
    !std::is_same_v<Derived, MyMatrix<typename Derived::Scalar>> &&
    !std::is_same_v<Derived, MyVector<typename Derived::Scalar>>;

// The products of the flint types go to the flint kernels. This has to be
// seen wherever such a product is instantiated, so it comes with the types.
#ifdef ENABLE_FLINT_SUPPORT
#include "EigenFlintProduct.h"
#endif

// clang-format off
#endif  // SRC_MATRIX_MATRIXTYPES_H_
// clang-format on
