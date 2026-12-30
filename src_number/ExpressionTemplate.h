// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_EXPRESSIONTEMPLATE_H_
#define SRC_NUMBER_EXPRESSIONTEMPLATE_H_

// clang-format off
#include <concepts>
#include <type_traits>
// clang-format on

/*
  The expression templates of the number types: x * y + 1 for two
  mpz_class is a __gmp_expr that is computed when it is converted to an
  mpz_class, x * y for two fmpz_class is an fmpz_product. A function
  template f(T const &a, T const &b) deduces no T from f(x * y + 1, m), so
  the function templates of the number types (ResInt, QuoInt, GcdPair,
  UniversalSquareRoot, ...) also have overloads that convert an expression
  to its value type, which is given here.
 */
// The number type of the value of an expression template (mpz_class for
// a __gmp_expr<mpz_t, U>, fmpz_class for an fmpz_product), specialized
// next to each type; void for any other type.
template <typename T> struct expression_number_type {
  using type = void;
};
template <typename T>
using expression_number_t = typename expression_number_type<T>::type;

// whether E is an expression template (mpz_class, the __gmp_expr of
// mpz_t itself, is not one)
template <typename E>
concept ExpressionTemplate =
    !std::same_as<expression_number_t<E>, void> &&
    !std::same_as<expression_number_t<E>, E>;

// the primary templates ResInt(T, T) and QuoInt(T, T) are for these
template <typename T>
concept NotExpressionTemplate = !ExpressionTemplate<T>;

/*
  The value of x: its evaluation when x is an expression, x itself
  otherwise (no copy). A function template f(T const &) gets, next to it,
  the overload

    template <ExpressionTemplate E> auto f(E const &x) {
      return f(number_value(x));
    }

  so that f(a * b + c) compiles as f(T(a * b + c)) would.
 */
template <typename E> decltype(auto) number_value(E const &x) {
  if constexpr (ExpressionTemplate<E>) {
    return expression_number_t<E>(x);
  } else {
    return (x);
  }
}

// The number type of the arguments of a function f(T const &, T const &)
// when at least one is an expression and both have that number type
// (GcdPair(a * c, b * c), GcdPair(a * c, c)); void otherwise, a number
// with an int (GcdPair(a, 2)) included.
template <typename A, typename B> struct expression_pair_number_type {
  using type = void;
};
template <typename A, typename B>
  requires(ExpressionTemplate<A> || ExpressionTemplate<B>)
struct expression_pair_number_type<A, B> {
  using TA = std::conditional_t<ExpressionTemplate<A>, expression_number_t<A>, A>;
  using TB = std::conditional_t<ExpressionTemplate<B>, expression_number_t<B>, B>;
  using type = std::conditional_t<std::same_as<TA, TB>, TA, void>;
};
template <typename A, typename B>
using expression_pair_number_t = typename expression_pair_number_type<A, B>::type;

// whether f(a, b) is to be forwarded as f(number_value(a), number_value(b))
template <typename A, typename B>
concept ExpressionPair = !std::same_as<expression_pair_number_t<A, B>, void>;

// clang-format off
#endif  // SRC_NUMBER_EXPRESSIONTEMPLATE_H_
// clang-format on
