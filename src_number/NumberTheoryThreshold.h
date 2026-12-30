// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_NUMBERTHEORYTHRESHOLD_H_
#define SRC_NUMBER_NUMBERTHEORYTHRESHOLD_H_

// clang-format off
#include "MAT_Matrix.h"
#include "NumberTheory.h"
#include "Temp_common.h"
#include "RustHash.h"
#include <bit>
#include <cstdint>
#include <boost/serialization/nvp.hpp>
#include <map>
#include <string>
#include <vector>
// clang-format on

// For general real field.
// We need to use more sophisticated and slower algorithms than quadratic
// fields. (A) linear algebra is needed. (B) analysis is needed for deciding
// signs.

std::map<int, double> list_threshold;

void insert_helper_real_algebraic_field(int i_field, double const &thr) {
  list_threshold.emplace(i_field, thr);
}

template <int i_field> class ThresholdField {
public:
  using T = double;

private:
  T a;

public:
  T &get_val() { return a; }
  const T &get_const_val() const { return a; }

  // Note: We are putting "int" as argument here because we want to do the
  // comparison with the stuff like x > 0 or x = 1. For the type "rational<T>"
  // we had to forbid that because this lead to erroneous conversion of say
  // int64_t to int with catastrophic loss of precision. But for the
  // QuadField<T> the loss of precision does not occur because T is typically
  // mpq_class. or some other type that does not convert to integers easily. And
  // at the same time the natural conversion of int to int64_t allows the
  // comparison x > 0 and equality set x = 1 to work despite the lack of a
  // operator=(int const& u)

  // Constructor
  ThresholdField() { a = 0; }
  ThresholdField(int const &u) { a = UniversalScalarConversion<T, int>(u); }
  ThresholdField(T const &u) { a = u; }
  ThresholdField(ThresholdField<i_field> const &x) : a(x.a) {}
  // assignment operator from int
  ThresholdField<i_field> operator=(int const &u) {
    a = UniversalScalarConversion<T, int>(u);
    return *this;
  }
  // assignment operator
  ThresholdField<i_field> operator=(ThresholdField<i_field> const &x) {
    a = x.a;
    return *this;
  }
  //
  // Arithmetic operators below:
  void operator+=(ThresholdField<i_field> const &x) { a += x.a; }
  void operator-=(ThresholdField<i_field> const &x) { a -= x.a; }
  void operator/=(ThresholdField<i_field> const &x) { a = a / x.a; }
  friend ThresholdField<i_field> operator+(ThresholdField<i_field> const &x,
                                      ThresholdField<i_field> const &y) {
    T val = x.a + y.a;
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator-(ThresholdField<i_field> const &x,
                                      ThresholdField<i_field> const &y) {
    T val = x.a - y.a;
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator-(ThresholdField<i_field> const &x,
                                      int const &y) {
    T val = x.a - UniversalScalarConversion<T, int>(y);
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator-(ThresholdField<i_field> const &x) {
    T val = -x.a;
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator/(int const &x,
                                      ThresholdField<i_field> const &y) {
    T val = UniversalScalarConversion<T, int>(x) / y.a;
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator/(ThresholdField<i_field> const &x,
                                      ThresholdField<i_field> const &y) {
    T val = x.a / y.a;
    return ThresholdField<i_field>(val);
  }
  double get_d() const { return UniversalScalarConversion<double, T>(a); }
  void operator*=(ThresholdField<i_field> const &x) { a *= x.a; }
  friend ThresholdField<i_field> operator*(ThresholdField<i_field> const &x,
                                      ThresholdField<i_field> const &y) {
    T val = x.a * y.a;
    return ThresholdField<i_field>(val);
  }
  friend ThresholdField<i_field> operator*(int const &x,
                                      ThresholdField<i_field> const &y) {
    T val = UniversalScalarConversion<T, int>(x) * y.a;
    return ThresholdField<i_field>(val);
  }
  friend std::ostream &operator<<(std::ostream &os,
                                  ThresholdField<i_field> const &v) {
    os << v.a;
    return os;
  }
  friend std::istream &operator>>(std::istream &is, ThresholdField<i_field> &v) {
    T val;
    is >> val;
    v = ThresholdField<i_field>(val);
    return is;
  }
  friend bool operator==(ThresholdField<i_field> const &x,
                         ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (T_abs(x.a - y.a) < thr)
      return true;
    return false;
  }
  friend bool operator!=(ThresholdField<i_field> const &x,
                         ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (T_abs(x.a - y.a) < thr)
      return false;
    return true;
  }
  friend bool operator!=(ThresholdField<i_field> const &x, int const &y) {
    double const &thr = list_threshold.at(i_field);
    if (T_abs(x.a - UniversalScalarConversion<T, int>(y)) < thr)
      return false;
    return true;
  }
  friend bool operator>=(ThresholdField<i_field> const &x,
                         ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a >= y.a - thr)
      return true;
    return false;
  }
  friend bool operator>=(ThresholdField<i_field> const &x, int const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a >= UniversalScalarConversion<T, int>(y) - thr)
      return true;
    return false;
  }
  friend bool operator<=(ThresholdField<i_field> const &x,
                         ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a <= y.a + thr)
      return true;
    return false;
  }
  friend bool operator<=(ThresholdField<i_field> const &x, int const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a <= UniversalScalarConversion<T, int>(y) + thr)
      return true;
    return false;
  }
  friend bool operator>(ThresholdField<i_field> const &x,
                        ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a > y.a + thr)
      return true;
    return false;
  }
  friend bool operator>(ThresholdField<i_field> const &x, int const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a > UniversalScalarConversion<T, int>(y) + thr)
      return true;
    return false;
  }
  friend bool operator<(ThresholdField<i_field> const &x,
                        ThresholdField<i_field> const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a < y.a - thr)
      return true;
    return false;
  }
  friend bool operator<(ThresholdField<i_field> const &x, int const &y) {
    double const &thr = list_threshold.at(i_field);
    if (x.a < UniversalScalarConversion<T, int>(y) - thr)
      return true;
    return false;
  }
};

// For this construction we cannot hope to handle rings and fields nicely

template <int i_field> struct overlying_field<ThresholdField<i_field>> {
  typedef ThresholdField<i_field> field_type;
};

// Note that the underlying ring is not unique, there are many possibiliies
// actually but we can represent only one in our scheme.
template <int i_field> struct underlying_ring<ThresholdField<i_field>> {
  typedef ThresholdField<i_field> ring_type;
};

template <int i_field>
inline void TYPE_CONVERSION(stc<ThresholdField<i_field>> const &eQ, double &eD) {
  eD = eQ.val.get_d();
}

template <int i_field>
inline void TYPE_CONVERSION(stc<ThresholdField<i_field>> const &eQ,
                            ThresholdField<i_field> &eD) {
  eD = eQ.val;
}

template <int i_field> struct is_totally_ordered<ThresholdField<i_field>> {
  static const bool value = true;
};

template <int i_field> struct is_ring_field<ThresholdField<i_field>> {
  static const bool value = true;
};

template <int i_field> struct is_exact_arithmetic<ThresholdField<i_field>> {
  static const bool value = true;
};

// Hashing function

template <int i_field> struct is_implementation_of_Z<ThresholdField<i_field>> {
  static const bool value = false;
};

template <int i_field> struct is_implementation_of_Q<ThresholdField<i_field>> {
  static const bool value = false;
};

/*
  The hashing (RustHash.h): the bits of the value, -0 as +0. The equality
  of ThresholdField is up to a threshold, which no hash of the value
  respects: two values closer than the threshold, equal, may have
  different hashes. This is the hash of the double the type had before.
 */
template <int i_field, RustHasher H>
void rust_hash(ThresholdField<i_field> const &x, H &h) {
  double val = x.get_const_val();
  if (val == 0) {
    val = 0;
  }
  h.write_u64(std::bit_cast<uint64_t>(val));
}

// Local typing info

template <int i_field> struct is_real_algebraic_field<ThresholdField<i_field>> {
  static const bool value = true;
};

// Some functionality

template <int i_field> bool IsInteger(ThresholdField<i_field> const &x) {
  double const &val = x.get_const_val();
  double const &thr = list_threshold.at(i_field);
  double rounded = std::round(val);
  return T_abs(val - rounded) < thr;
}

// The conversion tools (int)

template <typename T2, int i_field>
requires (!is_real_algebraic_field<T2>::value)
inline void TYPE_CONVERSION(stc<ThresholdField<i_field>> const &x1, T2 &x2) {
  stc<double> a1{x1.val.get_const_val()};
  TYPE_CONVERSION(a1, x2);
}

// Serialization stuff

namespace boost::serialization {

template <class Archive, int i_field>
inline void serialize(Archive &ar, ThresholdField<i_field> &val,
                      [[maybe_unused]] const unsigned int version) {
  ar &make_nvp("threshold_val", val.get_val());
}

// clang-format off
}  // namespace boost::serialization
// clang-format on

// Turning into something rational

// The value carries no fraction to clear, so no scaling is ever needed and
// the argument is unused, as in the RealRing case.
template <typename Tring, int i_field>
void ScalingInteger_Kernel(
    [[maybe_unused]] stc<ThresholdField<i_field>> const &x, Tring &x_res) {
  x_res = 1;
}

// clang-format off
#endif  // SRC_NUMBER_NUMBERTHEORYTHRESHOLD_H_
// clang-format on
