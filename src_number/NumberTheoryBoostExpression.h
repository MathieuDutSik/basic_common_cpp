// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_NUMBERTHEORYBOOSTEXPRESSION_H_
#define SRC_NUMBER_NUMBERTHEORYBOOSTEXPRESSION_H_

// clang-format off
#include "ExpressionTemplate.h"
#include <boost/multiprecision/number.hpp>
// clang-format on

// The value of an expression template of the boost multiprecision types
// (cpp_int, mpz_int, ... with et_on: -x is not a number but an expression),
// for the overloads of ExpressionTemplate.h.
template <class tag, class A1, class A2, class A3, class A4>
struct expression_number_type<
    boost::multiprecision::detail::expression<tag, A1, A2, A3, A4>> {
  using type = typename boost::multiprecision::detail::expression<
      tag, A1, A2, A3, A4>::result_type;
};

// clang-format off
#endif  // SRC_NUMBER_NUMBERTHEORYBOOSTEXPRESSION_H_
// clang-format on
