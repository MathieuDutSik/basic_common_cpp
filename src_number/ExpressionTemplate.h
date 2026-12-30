// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_EXPRESSIONTEMPLATE_H_
#define SRC_NUMBER_EXPRESSIONTEMPLATE_H_

// clang-format off
#include <concepts>
// clang-format on

/*
  The expression templates of the number types: x * y + 1 for two
  mpz_class is a __gmp_expr that is computed when it is converted to an
  mpz_class, x * y for two fmpz_class is an fmpz_product. A function
  template f(T const &a, T const &b) deduces no T from f(x * y + 1, m), so
  the functions of the number types (ResInt, QuoInt) also have overloads
  that convert an expression to its value type, which is given here.
 */
// The number type of the value of an expression template (mpz_class for
// a __gmp_expr<mpz_t, U>, fmpz_class for an fmpz_product), specialized
// next to each type; void for any other type.
template <typename T> struct expression_number_type {
  using type = void;
};
template <typename T>
using expression_number_t = typename expression_number_type<T>::type;

// whether T is not an expression template: the primary templates
// ResInt(T, T) and QuoInt(T, T) are for these
template <typename T>
concept NotExpressionTemplate =
    std::same_as<expression_number_t<T>, void> ||
    std::same_as<expression_number_t<T>, T>;

// clang-format off
#endif  // SRC_NUMBER_EXPRESSIONTEMPLATE_H_
// clang-format on
