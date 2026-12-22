// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_NUMBERTHEORYSAFEINT_H_
#define SRC_NUMBER_NUMBERTHEORYSAFEINT_H_

// clang-format off
#include "BasicNumberTypes.h"
#include "NumberTheoryGeneric.h"
#include "NumberTheoryTryInt.h"
#include "ResidueQuotient.h"
#include "Temp_common.h"
#include "TypeConversion.h"
#include "hash_functions.h"
#include "rational.h"
#include <boost/safe_numerics/checked_integer.hpp>
#include <boost/safe_numerics/checked_result.hpp>
#include <boost/serialization/nvp.hpp>
#include <format>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
// clang-format on

using boost::safe_numerics::checked_result;

// The overflows are caught by the callers (fallback to a wider type), so they
// are reported only when debugging.
#ifdef DEBUG
# define DEBUG_SAFETY_INTEGER_OVERFLOW
#endif

inline int64_t safe_add_int64(int64_t a, int64_t b) {
  checked_result<int64_t> r =
      boost::safe_numerics::checked::add<int64_t>(a, b);
  if (r.exception()) {
#ifdef DEBUG_SAFETY_INTEGER_OVERFLOW
    std::cerr << "Overflow in SafeInt64 addition a=" << a << " b=" << b
              << "\n";
#endif
    throw SafeIntException{1};
  }
  return r;
}

inline int64_t safe_subtract_int64(int64_t a, int64_t b) {
  checked_result<int64_t> r =
      boost::safe_numerics::checked::subtract<int64_t>(a, b);
  if (r.exception()) {
#ifdef DEBUG_SAFETY_INTEGER_OVERFLOW
    std::cerr << "Overflow in SafeInt64 subtraction a=" << a << " b=" << b
              << "\n";
#endif
    throw SafeIntException{1};
  }
  return r;
}

inline int64_t safe_multiply_int64(int64_t a, int64_t b) {
  checked_result<int64_t> r =
      boost::safe_numerics::checked::multiply<int64_t>(a, b);
  if (r.exception()) {
#ifdef DEBUG_SAFETY_INTEGER_OVERFLOW
    std::cerr << "Overflow in SafeInt64 multiplication a=" << a << " b=" << b
              << "\n";
#endif
    throw SafeIntException{1};
  }
  return r;
}

inline int64_t safe_negate_int64(int64_t a) {
  // -INT64_MIN does not fit in int64_t. Use checked subtract 0 - a.
  return safe_subtract_int64(0, a);
}

struct SafeInt64 {
public:
  using Tint = int64_t;

private:
  Tint val;

public:
  SafeInt64() : val(0) {
#ifdef DEBUG_SAFETY_INTEGER
    std::cerr << "Default constructor for SafeInt64 val=" << val << "\n";
#endif
  }
  // Single constructor accepting any built-in integral type (int, long,
  // long long, unsigned, uint32_t, size_t, etc.).  This avoids the
  // ambiguity that arose when separate overloads for int and int64_t
  // coexisted: a uint32_t argument would have two equally-ranked
  // integral conversions.
  template <class U,
            std::enable_if_t<std::is_integral_v<U>, int> = 0>
  SafeInt64(U const &x) : val(static_cast<Tint>(x)) {
#ifdef DEBUG_SAFETY_INTEGER
    std::cerr << "Integral constructor for SafeInt64 val=" << val << "\n";
#endif
  }
  SafeInt64(SafeInt64 const &x) : val(x.val) {
#ifdef DEBUG_SAFETY_INTEGER
    std::cerr << "SafeInt64 constructor for SafeInt64 val=" << x << "\n";
#endif
  }
  double get_d() const { return static_cast<double>(val); }
  // Assignment operators
  SafeInt64 &operator=(SafeInt64 const &u) {
    // assignment operator. Must return `SafeInt64&` (not by value) so that
    // Eigen expressions of the form `return (x = y);` bind to a real lvalue
    // reference. Returning a fresh temporary broke SparseMatrix::insertBack*.
    val = u.val;
    return *this;
  }
  Tint &get_val() { return val; }
  const Tint &get_const_val() const { return val; }
  SafeInt64 &operator+=(SafeInt64 const &x) {
    val = safe_add_int64(val, x.val);
    return *this;
  }
  SafeInt64 &operator-=(SafeInt64 const &x) {
    val = safe_subtract_int64(val, x.val);
    return *this;
  }
  friend SafeInt64 operator+(SafeInt64 const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = safe_add_int64(x.val, y.val);
    return z;
  }
  friend SafeInt64 operator+(Tint const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = safe_add_int64(x, y.val);
    return z;
  }
  friend SafeInt64 operator+(SafeInt64 const &x, Tint const &y) {
    SafeInt64 z;
    z.val = safe_add_int64(x.val, y);
    return z;
  }
  friend SafeInt64 operator-(SafeInt64 const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = safe_subtract_int64(x.val, y.val);
    return z;
  }
  friend SafeInt64 operator-(SafeInt64 const &x) {
    SafeInt64 z;
    z.val = safe_negate_int64(x.val);
    return z;
  }
  SafeInt64 &operator++() {
    val = safe_add_int64(val, 1);
    return *this;
  }
  SafeInt64 operator++(int) {
    SafeInt64 tmp = *this;
    val = safe_add_int64(val, 1);
    return tmp;
  }
  SafeInt64 &operator--() {
    val = safe_subtract_int64(val, 1);
    return *this;
  }
  SafeInt64 operator--(int) {
    SafeInt64 tmp = *this;
    val = safe_subtract_int64(val, 1);
    return tmp;
  }
  SafeInt64 &operator*=(SafeInt64 const &x) {
    val = safe_multiply_int64(val, x.val);
    return *this;
  }
  friend SafeInt64 operator*(SafeInt64 const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = safe_multiply_int64(x.val, y.val);
    return z;
  }
  friend SafeInt64 operator/(SafeInt64 const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = x.val / y.val;
    return z;
  }
  friend SafeInt64 operator%(SafeInt64 const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = x.val % y.val;
    return z;
  }
  friend SafeInt64 operator*(Tint const &x, SafeInt64 const &y) {
    SafeInt64 z;
    z.val = safe_multiply_int64(x, y.val);
    return z;
  }
  friend SafeInt64 operator*(SafeInt64 const &x, Tint const &y) {
    SafeInt64 z;
    z.val = safe_multiply_int64(x.val, y);
    return z;
  }
  friend std::ostream &operator<<(std::ostream &os, SafeInt64 const &v) {
    return os << v.val;
  }
  friend std::istream &operator>>(std::istream &is, SafeInt64 &v) {
    is >> v.val;
    return is;
  }
  //
  friend bool operator==(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val == y.val;
  }
  friend bool operator==(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val == y_i;
  }
  //
  friend bool operator!=(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val != y.val;
  }
  friend bool operator!=(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val != y_i;
  }
  //
  friend bool operator>=(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val >= y.val;
  }
  friend bool operator>=(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val >= y_i;
  }
  //
  friend bool operator<=(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val <= y.val;
  }
  friend bool operator<=(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val <= y_i;
  }
  //
  friend bool operator>(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val > y.val;
  }
  friend bool operator>(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val > y_i;
  }
  //
  friend bool operator<(SafeInt64 const &x, SafeInt64 const &y) {
    return x.val < y.val;
  }
  friend bool operator<(SafeInt64 const &x, int const &y) {
    Tint y_i = static_cast<Tint>(y);
    return x.val < y_i;
  }
};

inline void QUO_INT(stc<SafeInt64> const &a, stc<SafeInt64> const &b,
                    SafeInt64 &q) {
  using Tint = typename SafeInt64::Tint;
  const Tint &a_int = a.val.get_const_val();
  const Tint &b_int = b.val.get_const_val();
  Tint quot = QuoInt_C_integer<Tint>(a_int, b_int);
  q = SafeInt64(quot);
}

size_t get_bit(SafeInt64 const &x) {
  int64_t const &val = x.get_const_val();
  return get_bit(val);
}

#include "QuoIntFcts.h"

void ResInt_Kernel(SafeInt64 const &a, SafeInt64 const &b, SafeInt64 &res) {
  using Tint = typename SafeInt64::Tint;
  const Tint &a_int = a.get_const_val();
  const Tint &b_int = b.get_const_val();
  res.get_val() = ResInt_C_integer<Tint>(a_int, b_int);
}

template <> struct has_reduction_subset_solver<SafeInt64> {
  static const bool value = true;
};

template <> struct has_reduction_subset_solver<Rational<SafeInt64>> {
  static const bool value = true;
};

// is an implementation of Z

template <> struct is_implementation_of_Z<SafeInt64> {
  static const bool value = true;
};

// FMA form (see is_fma_prefered). SafeInt64 is a native-width integer with no
// heap allocation, so the direct/fused form is best (nothing for a scratch to
// save).
template <> struct is_fma_prefered<SafeInt64> {
  static const bool value = true;
};

// is an implementation of Q

template <> struct is_implementation_of_Q<SafeInt64> {
  static const bool value = false;
};

// is_euclidean_domain property

template <> struct is_euclidean_domain<SafeInt64> {
  static const bool value = true;
};

// is_ring_field (i.e. non-zero elements are invertible)

template <> struct is_ring_field<SafeInt64> {
  static const bool value = false;
};

// is_totally_ordered (i.e. not a complex field or ring)

template <> struct is_totally_ordered<SafeInt64> {
  static const bool value = true;
};

// is exact arithmetic
// Yes, SafeInt64 is exact arithmetic since if some overflow happens
// an exception occurs and never a bad result is propagated

template <> struct is_exact_arithmetic<SafeInt64> {
  static const bool value = true;
};

//
// Underlying ring
// For some operations, we do not need divisions
// but we need some ways to convert from one setting to another
//

template <> struct underlying_ring<Rational<SafeInt64>> {
  typedef SafeInt64 ring_type;
};

template <> struct underlying_ring<SafeInt64> {
  typedef SafeInt64 ring_type;
};

//
//

// SafeInt64 is a ring and contains no Q, so it gets no underlying_q_field.
// Rational<SafeInt64> is covered by the generic Rational<Tint> of rational.h.
template <> struct underlying_z_ring<SafeInt64> {
  typedef SafeInt64 ring_type;
};

template <> struct overlying_field<SafeInt64> {
  typedef Rational<SafeInt64> field_type;
};

template <> struct overlying_field<Rational<SafeInt64>> {
  typedef Rational<SafeInt64> field_type;
};

template <> struct underlying_totally_ordered_ring<Rational<SafeInt64>> {
  typedef Rational<SafeInt64> real_type;
};

template <> struct underlying_totally_ordered_ring<SafeInt64> {
  typedef SafeInt64 real_type;
};

/*
template<>
struct underlying_totally_ordered_ring<int64_t> {
  typedef int64_t real_type;
};
*/

// Range-checked conversion from int64_t (the underlying type of SafeInt64) to
// any narrower integer type. Throws ConversionException if the value does not
// fit. Not meant for uint64_t targets (where max() does not fit in int64_t).
template <typename Tout>
inline void int64_to_small_integer(int64_t val, Tout &out) {
  if (val < static_cast<int64_t>(std::numeric_limits<Tout>::min()) ||
      val > static_cast<int64_t>(std::numeric_limits<Tout>::max())) {
    throw ConversionException{"out of range: val=" + std::to_string(val)};
  }
  out = static_cast<Tout>(val);
}

// std::format support, delegating to the operator<< above. See
// BasicNumberTypes.h for why this and not an overload of std::to_string.

template <> struct std::formatter<SafeInt64> : ostream_formatter<SafeInt64> {};

// hash functionality

namespace std {
// hash functionality
template <> struct hash<SafeInt64> {
  std::size_t operator()(const SafeInt64 &val) const {
    unsigned long int val_uli = val.get_const_val();
    return val_uli;
  }
};
template <> struct hash<Rational<SafeInt64>> {
  std::size_t operator()(const Rational<SafeInt64> &val) const {
    int64_t const &val_den = val.get_const_den().get_const_val();
    int64_t const &val_num = val.get_const_num().get_const_val();
    size_t hash1 = std::hash<int64_t>()(val_den);
    size_t hash2 = std::hash<int64_t>()(val_num);
    return hash1 + (hash2 << 6) + (hash2 >> 2);
  }
};
// No to_string here. Adding a function to namespace std is never permitted
// ([namespace.std]/1), and these two were non-inline definitions in a header
// besides. Both types are printed through std::format: the std::formatter for
// SafeInt64 is above, the one for Rational<Tint> is in rational.h, and both
// delegate to the operator<< that produced exactly these strings.
// clang-format off
}  // namespace std
// clang-format on

//
inline void ResInt_Kernel(Rational<SafeInt64> const &a,
                          Rational<SafeInt64> const &b,
                          Rational<SafeInt64> &res) {
  SafeInt64 const &a_den = a.get_const_den();
  SafeInt64 const &b_den = b.get_const_den();
  SafeInt64 const &a_num = a.get_const_num();
  SafeInt64 const &b_num = b.get_const_num();
  SafeInt64 gcd = KernelGcdPair(a_den, b_den);
  SafeInt64 a_mul = a_num * (b_den / gcd);
  SafeInt64 b_mul = b_num * (a_den / gcd);
  SafeInt64 res_i(0);
  ResInt_Kernel(a_mul, b_mul, res_i);
  SafeInt64 prod = a_den * (b_den / gcd);
  res = Rational(res_i, prod);
}

inline SafeInt64 CanonicalizationUnit(SafeInt64 const &eVal) {
  if (eVal < 0)
    return -1;
  return 1;
}

inline Rational<SafeInt64>
CanonicalizationUnit(Rational<SafeInt64> const &eVal) {
  if (eVal < 0)
    return Rational<SafeInt64>(-1);
  return Rational<SafeInt64>(1);
}

inline Rational<SafeInt64> T_NormGen(Rational<SafeInt64> const &x) {
  return T_abs(x);
}

inline SafeInt64 T_NormGen(SafeInt64 const &x) { return T_abs(x); }

inline bool IsInteger(Rational<SafeInt64> const &x) {
  int64_t const &val = x.get_const_den().get_const_val();
  return val == 1;
}

inline Rational<SafeInt64> GetDenominator(Rational<SafeInt64> const &x) {
  SafeInt64 const &eDen = x.get_const_den();
  return Rational(eDen);
}

inline Rational<SafeInt64> GetNumerator(Rational<SafeInt64> const &x) {
  SafeInt64 const &eNum = x.get_const_num();
  return Rational(eNum);
}

inline SafeInt64 GetDenominator([[maybe_unused]] SafeInt64 const &x) {
  return 1;
}

inline SafeInt64 GetNumerator_z(Rational<SafeInt64> const &x) {
  return x.get_const_num();
}

inline SafeInt64 GetDenominator_z(Rational<SafeInt64> const &x) {
  return x.get_const_den();
}

inline SafeInt64 GetNumerator_z(SafeInt64 const &x) { return x; }

inline SafeInt64 GetDenominator_z([[maybe_unused]] SafeInt64 const &x) {
  return 1;
}

inline void ScalingInteger_Kernel(stc<Rational<SafeInt64>> const &x,
                                  SafeInt64 &x_ret) {
  x_ret = x.val.get_const_den();
}

inline void ScalingInteger_Kernel([[maybe_unused]] stc<SafeInt64> const &x,
                                  SafeInt64 &x_ret) {
  x_ret = 1;
}

// Rational<SafeInt64> as input

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1,
                            Rational<SafeInt64> &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, double &a2) {
  int64_t const &val_den = a1.val.get_const_den().get_const_val();
  int64_t const &val_num = a1.val.get_const_num().get_const_val();
  double val_den_d = static_cast<double>(val_den);
  double val_num_d = static_cast<double>(val_num);
  a2 = val_num_d / val_den_d;
}

void Termination_rat_safeint_not_integer(stc<Rational<SafeInt64>> const &a1) {
  if (!IsInteger(a1.val)) {
    std::string str = "a1=" + std::format("{}", a1.val) + " is not an integer";
    throw ConversionException{str};
  }
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, SafeInt64 &a2) {
  Termination_rat_safeint_not_integer(a1);
  a2 = a1.val.get_const_num();
}

template <typename T>
  requires (std::is_same_v<T, int>
            && !std::is_same_v<int, int8_t>
            && !std::is_same_v<int, int16_t>
            && !std::is_same_v<int, int32_t>
            && !std::is_same_v<int, int64_t>)
inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, T &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, uint8_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, int8_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, uint16_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, int16_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, int32_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, uint32_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, T &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, int64_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  int64_to_small_integer(a1.val.get_const_num().get_const_val(), a2);
}

// uint8_t as input

inline void TYPE_CONVERSION(stc<uint8_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<uint8_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// uint16_t as input

inline void TYPE_CONVERSION(stc<uint16_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<uint16_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val);
}

// uint32_t as input

inline void TYPE_CONVERSION(stc<uint32_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<uint32_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val);
}

// Conversion to SafeInt64

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// int64_t as input

inline void TYPE_CONVERSION(stc<int64_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<int64_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// int32_t as input

inline void TYPE_CONVERSION(stc<int32_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<int32_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// int16_t as input

inline void TYPE_CONVERSION(stc<int16_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<int16_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// int8_t as input

inline void TYPE_CONVERSION(stc<int8_t> const &a1, Rational<SafeInt64> &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  SafeInt64 val2(val1);
  a2 = Rational(val2);
}

inline void TYPE_CONVERSION(stc<int8_t> const &a1, SafeInt64 &a2) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(a1.val);
  a2 = SafeInt64(val1);
}

// SafeInt64 as input

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, SafeInt64 &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, Rational<SafeInt64> &a2) {
  a2 = Rational(a1.val);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, int8_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, uint8_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, int16_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, uint16_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, int32_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, uint32_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, int64_t &a2) {
  int64_to_small_integer(a1.val.get_const_val(), a2);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, double &a2) {
  a2 = a1.val.get_d();
}

inline void TYPE_CONVERSION(stc<double> const &a1, SafeInt64 &a2) {
  int64_t val = static_cast<int64_t>(a1.val);
  a2 = SafeInt64(val);
}

inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, uint64_t &a2) {
  int64_t const &eVal = a1.val.get_const_val();
  a2 = static_cast<uint64_t>(eVal);
}

inline void TYPE_CONVERSION(stc<uint64_t> const &a1, SafeInt64 &a2) {
  uint64_t const &val1 = a1.val;
  int64_t val2 = static_cast<int64_t>(val1);
  a2 = SafeInt64(val2);
}

inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1,
                            uint64_t &a2) {
  Termination_rat_safeint_not_integer(a1);
  SafeInt64 a1_z = a1.val.get_const_num();
  a2 = static_cast<uint64_t>(a1_z.get_const_val());
}

inline void TYPE_CONVERSION(stc<uint64_t> const &a1,
                            Rational<SafeInt64> &a2) {
  uint64_t const &val1 = a1.val;
  int64_t val2 = static_cast<int64_t>(val1);
  SafeInt64 val3(val2);
  a2 = Rational(val3);
}

// size_t conversions, only when size_t is distinct from both uint64_t and
// uint32_t (e.g. Apple, where size_t is `unsigned long` while uint64_t is
// `unsigned long long`). On Linux and 32-bit, the uint64_t / uint32_t
// overloads above already cover size_t.
template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<SafeInt64> const &a1, T &a2) {
  int64_t const &eVal = a1.val.get_const_val();
  a2 = static_cast<T>(eVal);
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, SafeInt64 &a2) {
  T const &val1 = a1.val;
  int64_t val2 = static_cast<int64_t>(val1);
  a2 = SafeInt64(val2);
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<Rational<SafeInt64>> const &a1, T &a2) {
  Termination_rat_safeint_not_integer(a1);
  SafeInt64 a1_z = a1.val.get_const_num();
  a2 = static_cast<T>(a1_z.get_const_val());
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, Rational<SafeInt64> &a2) {
  T const &val1 = a1.val;
  int64_t val2 = static_cast<int64_t>(val1);
  SafeInt64 val3(val2);
  a2 = Rational(val3);
}

bool universal_square_root(SafeInt64 &ret, SafeInt64 const &val) {
  int64_t const &val_i = val.get_const_val();
  if (val_i < 0) {
    return false;
  }
  double val_d = static_cast<double>(val_i);
  double ret_d = sqrt(val_d);
  int64_t ret_i = static_cast<int64_t>(round(ret_d));
  ret = SafeInt64(ret_i);
  SafeInt64 eProd = ret * ret;
  return eProd == val;
}

bool universal_square_root(Rational<SafeInt64> &ret,
                           Rational<SafeInt64> const &val) {
  SafeInt64 const &val_num = val.get_const_num();
  SafeInt64 const &val_den = val.get_const_den();
  SafeInt64 ret_num, ret_den;
  if (!universal_square_root(ret_num, val_num))
    return false;
  if (!universal_square_root(ret_den, val_den))
    return false;
  ret = Rational(ret_num, ret_den);
  return true;
}

inline void set_to_infinity(SafeInt64 &x) {
  int64_t val = std::numeric_limits<int64_t>::max();
  x = SafeInt64(val);
}

inline void set_to_infinity(Rational<SafeInt64> &x) {
  int64_t val1 = std::numeric_limits<int64_t>::max();
  SafeInt64 val2(val1);
  x = Rational(val2);
}

//
// Nearest integer and similar stuff.
//
inline Rational<SafeInt64> FractionalPart(Rational<SafeInt64> const &x) {
  SafeInt64 const &eNum = x.get_const_num();
  SafeInt64 const &eDen = x.get_const_den();
  SafeInt64 r(0);
  ResInt_Kernel(eNum, eDen, r);
  return Rational(r, eDen);
}

inline Rational<SafeInt64> Floor_safe_rat(Rational<SafeInt64> const &x) {
  Rational<SafeInt64> eFrac = FractionalPart(x);
  return x - eFrac;
}

inline Rational<SafeInt64> Ceil_safe_rat(Rational<SafeInt64> const &x) {
  Rational<SafeInt64> eFrac = FractionalPart(x);
  if (eFrac == 0)
    return x;
  return 1 + x - eFrac;
}

inline void FloorInteger(Rational<SafeInt64> const &xI,
                         Rational<SafeInt64> &xO) {
  xO = Floor_safe_rat(xI);
}

inline void FloorInteger(Rational<SafeInt64> const &xI, SafeInt64 &xO) {
  Rational<SafeInt64> xO_q = Floor_safe_rat(xI);
  xO = xO_q.get_const_num();
}

inline void FloorInteger(Rational<SafeInt64> const &xI, int &xO) {
  Rational<SafeInt64> xO_q = Floor_safe_rat(xI);
  xO = static_cast<int>(xO_q.get_const_num().get_const_val());
}

inline void FloorInteger(Rational<SafeInt64> const &xI, long &xO) {
  Rational<SafeInt64> xO_q = Floor_safe_rat(xI);
  xO = static_cast<long>(xO_q.get_const_num().get_const_val());
}

inline void CeilInteger(Rational<SafeInt64> const &xI,
                        Rational<SafeInt64> &xO) {
  xO = Ceil_safe_rat(xI);
}

inline void CeilInteger(Rational<SafeInt64> const &xI, SafeInt64 &xO) {
  Rational<SafeInt64> xO_q = Ceil_safe_rat(xI);
  xO = xO_q.get_const_num();
}

inline void CeilInteger(Rational<SafeInt64> const &xI, int &xO) {
  Rational<SafeInt64> xO_q = Ceil_safe_rat(xI);
  xO = static_cast<int>(xO_q.get_const_num().get_const_val());
}

inline void CeilInteger(Rational<SafeInt64> const &xI, long &xO) {
  Rational<SafeInt64> xO_q = Ceil_safe_rat(xI);
  xO = static_cast<long>(xO_q.get_const_num().get_const_val());
}

// return the nearest integer to x.
// If x is of the form y + 1/2 then it returns y.
inline Rational<SafeInt64> NearestInteger_rni(Rational<SafeInt64> const &x) {
  Rational<SafeInt64> eFrac = FractionalPart(x);
  Rational<SafeInt64> eDiff1 = eFrac;
  Rational<SafeInt64> eDiff2 = 1 - eFrac;
  Rational<SafeInt64> RetVal = x - eFrac;
  if (eDiff1 <= eDiff2) {
    return RetVal;
  } else {
    return RetVal + 1;
  }
}

inline void NearestInteger(Rational<SafeInt64> const &xI,
                           Rational<SafeInt64> &xO) {
  xO = NearestInteger_rni(xI);
}

inline void NearestInteger(Rational<SafeInt64> const &xI, SafeInt64 &xO) {
  Rational<SafeInt64> xO_q = NearestInteger_rni(xI);
  xO = xO_q.get_const_num();
}

inline void NearestInteger(int const &xI, Rational<SafeInt64> &xO) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(xI);
  SafeInt64 val2(val1);
  xO = Rational(val2);
}

inline void NearestInteger(long const &xI, Rational<SafeInt64> &xO) {
  using Tint = typename SafeInt64::Tint;
  Tint val1 = static_cast<Tint>(xI);
  SafeInt64 val2(val1);
  xO = Rational(val2);
}

inline void NearestInteger(Rational<SafeInt64> const &xI, int &xO) {
  Rational<SafeInt64> xO_q = NearestInteger_rni(xI);
  xO = static_cast<int>(xO_q.get_const_num().get_const_val());
}

inline void NearestInteger(Rational<SafeInt64> const &xI, long &xO) {
  Rational<SafeInt64> xO_q = NearestInteger_rni(xI);
  xO = static_cast<long>(xO_q.get_const_num().get_const_val());
}

namespace boost::serialization {

// SafeInt64

template <class Archive>
inline void serialize(Archive &ar, SafeInt64 &x,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("the_val", x.get_val());
}

// clang-format off
}  // namespace boost::serialization
// clang-format on

// clang-format off
#endif  // SRC_NUMBER_NUMBERTHEORYSAFEINT_H_
// clang-format on
