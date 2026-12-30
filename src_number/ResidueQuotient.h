// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_RESIDUEQUOTIENT_H_
#define SRC_NUMBER_RESIDUEQUOTIENT_H_

// clang-format off
#include "BasicNumberTypes.h"
#include "ExpressionTemplate.h"
#include <concepts>
#include <cstdint>
#include <cstdlib>
// clang-format on

// The number of bits in integer

template <typename T> size_t get_bit_C(T const &a) {
  T val;
  if (a < 0) {
    val = -a;
  } else {
    val = a;
  }
  size_t targetlevel = 1;
  while (val >>= 1)
    ++targetlevel;
  return targetlevel;
}

inline size_t get_bit(int8_t const &a) { return get_bit_C<int8_t>(a); }

inline size_t get_bit(int16_t const &a) { return get_bit_C<int16_t>(a); }

inline size_t get_bit(int32_t const &a) { return get_bit_C<int32_t>(a); }

inline size_t get_bit(int64_t const &a) { return get_bit_C<int64_t>(a); }

// The remainder and quotient of integers

template <typename T> T ResInt_C_integer(T const &a, T const &b) {
  T res2 = a % b;
  if (a < 0 && res2 != 0)
    res2 += std::abs(b);
  return res2;
}

template <typename T> T ResInt_C_unsigned_integer(T const &a, T const &b) {
  T res2 = a % b;
  return res2;
}

// Specific functions for number type.
// We basically want to do the PID (Principal Ideal Domain) case.
// What are needed for that are two functions:
// ---QuotInt for the quotient
// ---T_Norm for the norm of elements.
// Result of QuoInt(a,b) is an integer q such that q is the quotient.
// We then have a = q b + r
//
// For natural integer Z (i.e. int/long/mpz_class/mpq_class)
// We should have a = bq + r
// with 0 <= r < |b| and q integer.
template <typename T> T ResInt_Generic(T const &a, T const &b) {
  // We cannot use std::abs which is not defined for all data types.
  T b_abs;
  if (b > 0)
    b_abs = b;
  else
    b_abs = -b;
  T res = a % b_abs;
  while (true) {
    if (res >= 0 && res < b_abs)
      break;
    if (res < 0)
      res += b_abs;
    if (res >= b_abs)
      res -= b_abs;
  }
  return res;
}

inline void ResInt_Kernel(int8_t const &a, int8_t const &b, int8_t &res) {
  res = ResInt_C_integer<int8_t>(a, b);
}

inline void ResInt_Kernel(int16_t const &a, int16_t const &b, int16_t &res) {
  res = ResInt_C_integer<int16_t>(a, b);
}

inline void ResInt_Kernel(int32_t const &a, int32_t const &b, int32_t &res) {
  res = ResInt_C_integer<int32_t>(a, b);
}

inline void ResInt_Kernel(int64_t const &a, int64_t const &b, int64_t &res) {
  res = ResInt_C_integer<int64_t>(a, b);
}

inline void ResInt_Kernel(uint8_t const &a, uint8_t const &b, uint8_t &res) {
  res = ResInt_C_unsigned_integer<uint8_t>(a, b);
}

inline void ResInt_Kernel(uint16_t const &a, uint16_t const &b, uint16_t &res) {
  res = ResInt_C_unsigned_integer<uint16_t>(a, b);
}

inline void ResInt_Kernel(uint32_t const &a, uint32_t const &b, uint32_t &res) {
  res = ResInt_C_unsigned_integer<uint32_t>(a, b);
}

inline void ResInt_Kernel(uint64_t const &a, uint64_t const &b, uint64_t &res) {
  res = ResInt_C_unsigned_integer<uint64_t>(a, b);
}

template <typename T> T QuoInt_C_integer(T const &a, T const &b) {
  T quo2 = a / b;
  if (a < 0 && b * quo2 != a) {
    if (b > 0)
      quo2--;
    else
      quo2++;
  }
  return quo2;
}

// On an unsigned type both operands are non negative, so the truncation
// of the division is already the floor and no correction is needed.
template <typename T> T QuoInt_C_unsigned_integer(T const &a, T const &b) {
  return a / b;
}

template <typename T> T QuoInt_Generic(T const &a, T const &b) {
  T res = ResInt_Generic(a, b);
  return (a - res) / b;
}

inline void QUO_INT(stc<int8_t> const &a, stc<int8_t> const &b, int8_t &q) {
  q = QuoInt_C_integer<int8_t>(a.val, b.val);
}

inline void QUO_INT(stc<int16_t> const &a, stc<int16_t> const &b, int16_t &q) {
  q = QuoInt_C_integer<int16_t>(a.val, b.val);
}

inline void QUO_INT(stc<int32_t> const &a, stc<int32_t> const &b, int32_t &q) {
  q = QuoInt_C_integer<int32_t>(a.val, b.val);
}

inline void QUO_INT(stc<int64_t> const &a, stc<int64_t> const &b, int64_t &q) {
  q = QuoInt_C_integer<int64_t>(a.val, b.val);
}

inline void QUO_INT(stc<uint8_t> const &a, stc<uint8_t> const &b, uint8_t &q) {
  q = QuoInt_C_unsigned_integer<uint8_t>(a.val, b.val);
}

inline void QUO_INT(stc<uint16_t> const &a, stc<uint16_t> const &b,
                    uint16_t &q) {
  q = QuoInt_C_unsigned_integer<uint16_t>(a.val, b.val);
}

inline void QUO_INT(stc<uint32_t> const &a, stc<uint32_t> const &b,
                    uint32_t &q) {
  q = QuoInt_C_unsigned_integer<uint32_t>(a.val, b.val);
}

inline void QUO_INT(stc<uint64_t> const &a, stc<uint64_t> const &b,
                    uint64_t &q) {
  q = QuoInt_C_unsigned_integer<uint64_t>(a.val, b.val);
}

#include "QuoIntFcts.h"

//

inline int GetDenominator([[maybe_unused]] int const &x) { return 1; }

inline long GetDenominator([[maybe_unused]] long const &x) { return 1; }

//

inline int GetNumerator(int const &x) { return x; }

inline long GetNumerator(long const &x) { return x; }

//

inline int GetNumerator_z(int const &x) { return x; }

inline int GetDenominator_z([[maybe_unused]] int const &x) { return 1; }

//

inline long GetNumerator_z(long const &x) { return x; }

inline long GetDenominator_z([[maybe_unused]] long const &x) { return 1; }

//

template <typename T>
  requires NotExpressionTemplate<T>
T ResInt(T const &a, T const &b) {
  T res;
  ResInt_Kernel(a, b, res);
  return res;
}

/*
  ResInt and QuoInt for arguments of two types: one is a number type of
  the library (it has a kernel ResInt_Kernel, resp. QUO_INT) and the other
  converts to it implicitly. This is the case of the expression templates
  of gmpxx: x * y + 1 is not an mpz_class but a __gmp_expr, so the
  templates ResInt(T, T) and QuoInt(T, T) cannot deduce T from
  ResInt(x * y + 1, m); it is also that of ResInt(m, 2). The other
  argument is converted and the result has the number type. When both
  are expressions of one number type (expression_number_type), both are
  converted to it. When each
  type is a number type converting to the other (int and int64_t), no
  overload applies, so that the type of the result is never a silent
  choice.
 */
template <typename T>
concept ResIntNumber = requires(T const &a, T &r) { ResInt_Kernel(a, a, r); };

// both arguments expressions of the same number type, neither being that
// number type itself (mpz_class is the __gmp_expr<mpz_t, mpz_t>)
template <typename A, typename B>
inline constexpr bool both_expressions_of_one_number =
    !std::same_as<expression_number_t<A>, void> &&
    std::same_as<expression_number_t<A>, expression_number_t<B>> &&
    !std::same_as<A, expression_number_t<A>> &&
    !std::same_as<B, expression_number_t<A>>;

template <typename T>
concept QuoIntNumber = requires(stc<T> const &a, T &r) { QUO_INT(a, a, r); };

// whether B is the type of the result of an operation on A and B
template <typename A, typename B, bool number_B, bool number_A>
inline constexpr bool mixed_operation_to_second =
    !std::same_as<A, B> && number_B && std::convertible_to<A const &, B> &&
    !(number_A && std::convertible_to<B const &, A>);

template <typename A, typename B>
  requires mixed_operation_to_second<A, B, ResIntNumber<B>, ResIntNumber<A>>
B ResInt(A const &a, B const &b) {
  return ResInt(B(a), b);
}
template <typename A, typename B>
  requires mixed_operation_to_second<B, A, ResIntNumber<A>, ResIntNumber<B>>
A ResInt(A const &a, B const &b) {
  return ResInt(a, A(b));
}
template <typename A, typename B>
  requires both_expressions_of_one_number<A, B>
expression_number_t<A> ResInt(A const &a, B const &b) {
  using T = expression_number_t<A>;
  return ResInt(T(a), T(b));
}
template <typename A, typename B>
  requires mixed_operation_to_second<A, B, QuoIntNumber<B>, QuoIntNumber<A>>
B QuoInt(A const &a, B const &b) {
  return QuoInt(B(a), b);
}
template <typename A, typename B>
  requires mixed_operation_to_second<B, A, QuoIntNumber<A>, QuoIntNumber<B>>
A QuoInt(A const &a, B const &b) {
  return QuoInt(a, A(b));
}

template <typename A, typename B>
  requires both_expressions_of_one_number<A, B>
expression_number_t<A> QuoInt(A const &a, B const &b) {
  using T = expression_number_t<A>;
  return QuoInt(T(a), T(b));
}

template <typename T> std::pair<T, T> ResQuoInt(T const &a, T const &b) {
  T res = ResInt(a, b);
  T TheQ = (a - res) / b;
  return {res, TheQ};
}

// clang-format off
#endif  // SRC_NUMBER_RESIDUEQUOTIENT_H_
// clang-format on
