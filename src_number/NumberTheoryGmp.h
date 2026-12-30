// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_NUMBERTHEORYGMP_H_
#define SRC_NUMBER_NUMBERTHEORYGMP_H_
// clang-format off
#include "BasicNumberTypes.h"
#include "ExpressionTemplate.h"
#include "NumberTheoryTryInt.h"
#include "ResidueQuotient.h"
#include "Temp_common.h"
#include "TypeConversion.h"
#include "gmpxx.h"
#include "gmp_pool_allocator.h"
#include "RustHash.h"
#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_free.hpp>
#include <limits>
#include <string>
#include <utility>
// clang-format on

// the values of the expression templates of gmpxx (ExpressionTemplate.h)
template <typename U> struct expression_number_type<__gmp_expr<mpz_t, U>> {
  using type = mpz_class;
};
template <typename U> struct expression_number_type<__gmp_expr<mpq_t, U>> {
  using type = mpq_class;
};

// The fast conversion into a try-type: an exact fit test with no allocation,
// preferred by overload resolution to the generic round-trip template of
// NumberTheoryTryInt.h (this overload fixes the source type to mpz_class, so
// it is more specialized). On the 64-bit platforms long is int64_t, so
// fits_slong_p is exactly the int64_t fit test. Ttry defaults to TryInt64.
template <typename Ttry = TryInt64>
inline Ttry ConvertToTryInt64(mpz_class const &val,
                              [[maybe_unused]] mpz_class &scratch) {
  if (!val.fits_slong_p())
    throw TryIntException{1};
  return Ttry(static_cast<int64_t>(val.get_si()));
}

// get_bit

size_t get_bit(mpz_class const &v) { return mpz_sizeinbase(v.get_mpz_t(), 2); }

// The scheme for rank one reduction is some advanced scheme

template <> struct has_reduction_subset_solver<mpz_class> {
  static const bool value = true;
};

template <> struct has_reduction_subset_solver<mpq_class> {
  static const bool value = true;
};

// We need to use is_mpq_class and is_mpz_class.
// We cannot use the std::is_same_v<T,mpq_class>  or std::is_same_v<T,mpz_class>
// because this requires mpz_class / mpq_class to be known in the scope.

template <> struct is_mpq_class<mpq_class> {
  static const bool value = true;
};

template <> struct is_mpz_class<mpz_class> {
  static const bool value = true;
};

// is an implementation of Z

template <> struct is_implementation_of_Z<mpz_class> {
  static const bool value = true;
};

template <> struct is_implementation_of_Z<mpq_class> {
  static const bool value = false;
};

// is an implementation of Q

template <> struct is_implementation_of_Q<mpz_class> {
  static const bool value = false;
};

template <> struct is_implementation_of_Q<mpq_class> {
  static const bool value = true;
};

// is_euclidean_domain property

template <> struct is_euclidean_domain<mpz_class> {
  static const bool value = true;
};

template <> struct is_euclidean_domain<mpq_class> {
  static const bool value = true;
};

// is_ring_field (i.e. non-zero elements are invertible)

template <> struct is_ring_field<mpz_class> {
  static const bool value = false;
};

template <> struct is_ring_field<mpq_class> {
  static const bool value = true;
};

// Exact fraction field: Bareiss beats classical Gaussian elimination on ratio-
// nal matrices for n above ~25 (see use_bareiss_for_determinants).
template <> struct use_bareiss_for_determinants<mpq_class> {
  static const bool value = true;
};

template <> struct use_hnf_mod_D<mpz_class> {
  static const bool value = true;
};

template <> struct use_integer_ring_detour<mpq_class> {
  static const bool value = true;
};

// gmpxx does not fuse `acc += a*b`; it allocates a temporary for the product on
// every evaluation. A reused scratch (prod = a*b; acc += prod) avoids that, so
// the scratch form is preferred for both mpz_class and mpq_class.
template <> struct is_fma_prefered<mpz_class> {
  static const bool value = false;
};

// The native fused calls: about 2x faster than the compound expression
// and 15% faster than the reused scratch on the multiply-accumulate.
template <>
inline void AddMul(mpz_class &acc, mpz_class const &a, mpz_class const &b) {
  mpz_addmul(acc.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
}

template <>
inline void SubMul(mpz_class &acc, mpz_class const &a, mpz_class const &b) {
  mpz_submul(acc.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
}

template <> struct is_fma_prefered<mpq_class> {
  static const bool value = false;
};

// is_totally_ordered (i.e. not a complex field or ring)

template <> struct is_totally_ordered<mpz_class> {
  static const bool value = true;
};

template <> struct is_totally_ordered<mpq_class> {
  static const bool value = true;
};

// is exact arithmetic
// --- This excludes floating point types such as float/double
// --- This excludes limited types such as int/long

template <> struct is_exact_arithmetic<mpz_class> {
  static const bool value = true;
};

template <> struct is_exact_arithmetic<mpq_class> {
  static const bool value = true;
};

//
// Underlying ring
// For some operations, we do not need divisions
// but we need some ways to convert from one setting to another
//

template <> struct underlying_ring<mpz_class> {
  typedef mpz_class ring_type;
};

template <> struct underlying_ring<mpq_class> {
  typedef mpz_class ring_type;
};

//
//

template <> struct underlying_z_ring<mpz_class> {
  typedef mpz_class ring_type;
};

template <> struct underlying_z_ring<mpq_class> {
  typedef mpz_class ring_type;
};

// mpz_class is a ring and contains no Q, so it gets no underlying_q_field.
template <> struct underlying_q_field<mpq_class> {
  typedef mpq_class field_type;
};

template <> struct overlying_field<mpz_class> {
  typedef mpq_class field_type;
};

template <> struct overlying_field<mpq_class> {
  typedef mpq_class field_type;
};

template <> struct underlying_totally_ordered_ring<mpq_class> {
  typedef mpq_class real_type;
};

template <> struct underlying_totally_ordered_ring<mpz_class> {
  typedef mpz_class real_type;
};

/*
template<>
struct underlying_totally_ordered_ring<int64_t> {
  typedef int64_t real_type;
};
*/

/*
  The hashing (RustHash.h). An integer is its signed number of limbs, then
  its limbs as bytes: its representation, which is canonical (no leading
  zero limb). A rational is its numerator, then its denominator (they are
  canonical, coprime with a positive denominator). TryIntGen
  (NumberTheoryTryInt.h) writes its values in the same way, so that the
  hash tables over the two types are traversed in the same order.
 */
template <RustHasher H> void rust_hash_mpz(mpz_srcptr z, H &h) {
  size_t n = mpz_size(z);
  h.write_i32(static_cast<int32_t>(mpz_sgn(z)) * static_cast<int32_t>(n));
  if (n > 0) {
    h.write(reinterpret_cast<uint8_t const *>(mpz_limbs_read(z)),
            n * sizeof(mp_limb_t));
  }
}
template <RustHasher H> void rust_hash(mpz_class const &x, H &h) {
  rust_hash_mpz(x.get_mpz_t(), h);
}
template <RustHasher H> void rust_hash(mpq_class const &x, H &h) {
  rust_hash_mpz(mpq_numref(x.get_mpq_t()), h);
  rust_hash_mpz(mpq_denref(x.get_mpq_t()), h);
}

// to_string functionality

/*
  One partial specialization covers the whole of gmpxx. mpz_class and mpq_class
  are themselves __gmp_expr<mpz_t, mpz_t> and __gmp_expr<mpq_t, mpq_t>, and the
  arithmetic of gmpxx returns expression templates of the same family rather
  than the concrete types. This matters here in a way it did not for the
  std::to_string overloads that this replaces: an overload accepted an
  expression through the implicit conversion to mpz_class, whereas the
  formatter of std::format is selected on the exact type and no conversion
  takes place. Without this, std::format("{}", a + b) would not compile.
 */
template <typename T, typename U>
struct std::formatter<__gmp_expr<T, U>> : ostream_formatter<__gmp_expr<T, U>> {
};

// As documented in section 5.6 this is done exactly as in C int
inline void ResInt_Kernel(mpz_class const &a, mpz_class const &b,
                          mpz_class &res) {
  mpz_cdiv_r(res.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
  if (b > 0 && res != 0) {
    if (b < 0)
      res -= b;
    else
      res += b;
  }
}

inline void ResInt_Kernel(mpq_class const &a, mpq_class const &b,
                          mpq_class &res) {
  mpz_class a_den = a.get_den();
  mpz_class b_den = b.get_den();
  mpz_class eGcd;
  mpz_gcd(eGcd.get_mpz_t(), a_den.get_mpz_t(), b_den.get_mpz_t());
  mpz_class eLCM = a_den * b_den / eGcd;
  mpq_class aProd = a * eLCM;
  mpq_class bProd = b * eLCM;
  mpz_class a_num = aProd.get_num();
  mpz_class b_num = bProd.get_num();
  mpz_class b_num_pos;
  if (b_num < 0) {
    b_num_pos = -b_num;
  } else {
    b_num_pos = b_num;
  }
  mpz_class res_z = a_num % b_num_pos;
  while (true) {
    if (res_z >= 0 && res_z < b_num_pos)
      break;
    if (res_z < 0)
      res_z += b_num_pos;
    if (res_z >= b_num_pos)
      res_z -= b_num_pos;
  }
  res = mpq_class(res_z) / mpq_class(eLCM);
}

inline void QUO_INT(stc<mpz_class> const &a, stc<mpz_class> const &b,
                    mpz_class &q) {
  mpz_cdiv_q(q.get_mpz_t(), a.val.get_mpz_t(), b.val.get_mpz_t());
  if (b.val > 0 && b.val * q != a.val) {
    if (b.val > 0)
      q--;
    else
      q++;
  }
}

inline void QUO_INT(stc<mpq_class> const &a, stc<mpq_class> const &b,
                    mpq_class &q) {
  mpq_class res = ResInt(a.val, b.val);
  q = (a.val - res) / b.val;
}

#include "QuoIntFcts.h"

inline mpz_class CanonicalizationUnit(mpz_class const &eVal) {
  if (eVal < 0)
    return -1;
  return 1;
}

inline mpq_class CanonicalizationUnit(mpq_class const &eVal) {
  if (eVal < 0)
    return -1;
  return 1;
}

inline mpq_class T_NormGen(mpq_class const &x) { return T_abs(x); }

inline mpz_class T_NormGen(mpz_class const &x) { return T_abs(x); }

// Pivot cost: the number of machine words. Smaller pivots keep the intermediate
// fractions small during exact Gaussian elimination (see PivotCost.h). For a
// rational, num and den contribute jointly.
inline size_t f_cost_pivot(mpz_class const &x) {
  return mpz_size(x.get_mpz_t());
}
inline size_t f_cost_pivot(mpq_class const &x) {
  return mpz_size(x.get_num_mpz_t()) + mpz_size(x.get_den_mpz_t());
}

inline bool IsInteger(mpq_class const &x) {
  mpz_class eDen = x.get_den();
  return eDen == 1;
}

//

inline mpq_class GetDenominator(mpq_class const &x) {
  mpz_class eDen = x.get_den();
  mpq_class eDen_q = eDen;
  return eDen_q;
}

inline mpz_class GetDenominator([[maybe_unused]] mpz_class const &x) {
  return 1;
}

//

inline mpq_class GetNumerator(mpq_class const &x) { return x.get_num(); }

inline mpz_class GetNumerator(mpz_class const &x) { return x; }

//

inline mpz_class GetDenominator_z(mpq_class const &x) { return x.get_den(); }

inline mpz_class GetDenominator_z([[maybe_unused]] mpz_class const &x) {
  return 1;
}

//

inline mpz_class GetNumerator_z(mpq_class const &x) { return x.get_num(); }

inline mpz_class GetNumerator_z(mpz_class const &x) { return x; }

//

inline void ScalingInteger_Kernel(stc<mpq_class> const &x, mpz_class &x_ret) {
  x_ret = x.val.get_den();
}

inline void ScalingInteger_Kernel([[maybe_unused]] stc<mpz_class> const &x,
                                  mpz_class &x_ret) {
  x_ret = 1;
}

template <typename T>
requires is_mpz_class<T>::value
inline T KernelGcdPair(T const &a, T const &b) {
  mpz_class eGCD;
  mpz_gcd(eGCD.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
  return eGCD;
}

template <typename T>
requires is_mpz_class<T>::value
inline PairGCD_dot<T> ComputePairGcdDot(T const &m, T const &n) {
  mpz_class eGCD;
  if (n == 0 && m == 0) {
    eGCD = 0;
    return {0, 0, eGCD};
  }
  mpz_class s, t;
  mpz_gcdext(eGCD.get_mpz_t(), s.get_mpz_t(), t.get_mpz_t(), m.get_mpz_t(),
             n.get_mpz_t());
#ifdef SANITY_CHECK_NB_THEORY_GMP
  T diff1 = eGCD - s * m - t * n;
  if (diff1 != 0) {
    std::cerr << "A: diff1=" << diff1 << "\n";
    throw TerminalException{1};
  }
  // Check that coefficients are "small enough"
  // For Extended Euclidean Algorithm, coefficients should satisfy |eCoeff1| <=
  // |n/gcd| and |eCoeff2| <= |m/gcd| when both inputs are non-zero
  if (m != 0 && n != 0 && eGCD != 0) {
    T abs_m = T_abs(m);
    T abs_n = T_abs(n);
    T abs_eCoeff1 = T_abs(s);
    T abs_eCoeff2 = T_abs(t);
    T abs_gcd = T_abs(eGCD);

    T bound1 = abs_n / abs_gcd;
    T bound2 = abs_m / abs_gcd;

    if (abs_eCoeff1 > bound1) {
      std::cerr << "ERROR: |eCoeff1| = " << abs_eCoeff1 << " > " << bound1
                << " = |n|/|gcd|\n";
      std::cerr << "m=" << m << ", n=" << n << ", gcd=" << eGCD << "\n";
      throw TerminalException{1};
    }

    if (abs_eCoeff2 > bound2) {
      std::cerr << "ERROR: |eCoeff2| = " << abs_eCoeff2 << " > " << bound2
                << " = |m|/|gcd|\n";
      std::cerr << "m=" << m << ", n=" << n << ", gcd=" << eGCD << "\n";
      throw TerminalException{1};
    }
  }
#endif
  return {s, t, eGCD};
}

template <typename T>
requires is_mpz_class<T>::value
inline T KernelLCMpair(T const &a, T const &b) {
  mpz_class eLCM;
  mpz_lcm(eLCM.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
  return eLCM;
}

// mpq_class as input

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, mpq_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, double &a2) {
  a2 = a1.val.get_d();
}

void Termination_mpq_not_integer(stc<mpq_class> const &a1) {
  if (!IsInteger(a1.val)) {
    std::string str = std::format("a1={} is not an integer", a1.val);
    throw ConversionException{str};
  }
}

/*
  mpz_class as source for the bounded integer types.

  mpz_get_si returns a truncated value when the integer does not fit in a long
  and a further static_cast to a narrower type truncates again, so the range is
  checked before converting and a ConversionException reports the overflow.
  That exception is what UniversalScalarConversionCheck turns into an empty
  optional, so without it an out of range value is silently replaced by a wrong
  one. Same contract as mpz_int_to_small_integer for the boost types.

  On LLP64 platforms (Windows) long is 32-bit while int64_t is long long, so
  targets wider than long cannot go through mpz_get_si / mpz_get_ui. Those take
  a separate path: the range is checked against the exact bounds of Tout as
  mpz_class values and the magnitude is then extracted with mpz_export, which
  is not limited to the width of long.
 */
template <typename Tout>
inline void mpz_class_to_small_integer(mpz_class const &val, Tout &out) {
  static_assert(std::is_integral_v<Tout>,
                "mpz_class_to_small_integer is for the integral types");
  if constexpr (std::is_signed_v<Tout>) {
    if constexpr (sizeof(Tout) <= sizeof(long)) {
      if (!mpz_fits_slong_p(val.get_mpz_t())) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      long e_val = val.get_si();
      if (e_val < static_cast<long>(std::numeric_limits<Tout>::min()) ||
          e_val > static_cast<long>(std::numeric_limits<Tout>::max())) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      out = static_cast<Tout>(e_val);
    } else {
      constexpr int nbits = std::numeric_limits<Tout>::digits;
      mpz_class const upper = mpz_class(1) << nbits;
      if (val >= upper || val < -upper) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      using Tu = std::make_unsigned_t<Tout>;
      mpz_class a_abs = abs(val);
      Tu mag = 0;
      mpz_export(&mag, nullptr, -1, sizeof(Tu), 0, 0, a_abs.get_mpz_t());
      // Unsigned to signed conversion is modular (two's complement), so the
      // negation below is exact, including for the minimum value.
      if (sgn(val) < 0)
        out = static_cast<Tout>(static_cast<Tu>(0) - mag);
      else
        out = static_cast<Tout>(mag);
    }
  } else {
    if constexpr (sizeof(Tout) <= sizeof(unsigned long)) {
      if (sgn(val) < 0 || !mpz_fits_ulong_p(val.get_mpz_t())) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      unsigned long e_val = val.get_ui();
      if (e_val >
          static_cast<unsigned long>(std::numeric_limits<Tout>::max())) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      out = static_cast<Tout>(e_val);
    } else {
      constexpr int nbits = std::numeric_limits<Tout>::digits;
      mpz_class const upper = mpz_class(1) << nbits;
      if (sgn(val) < 0 || val >= upper) {
        std::string str = "value=" + val.get_str() +
                          " does not fit in the destination integer type";
        throw ConversionException{str};
      }
      Tout mag = 0;
      mpz_export(&mag, nullptr, -1, sizeof(Tout), 0, 0, val.get_mpz_t());
      out = mag;
    }
  }
}

// Same for the mpq_class source: the value has to be an integer first.
template <typename Tout>
inline void mpq_class_to_small_integer(stc<mpq_class> const &a1, Tout &out) {
  Termination_mpq_not_integer(a1);
  mpz_class a1_z = a1.val.get_num();
  mpz_class_to_small_integer(a1_z, out);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, mpz_class &a2) {
  Termination_mpq_not_integer(a1);
  a2 = a1.val.get_num();
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, int &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, uint8_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, int8_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, uint16_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, int16_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, uint32_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<mpq_class> const &a1, T &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, int64_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

// uint8_t as input

inline void TYPE_CONVERSION(stc<uint8_t> const &a1, mpq_class &a2) {
  a2 = static_cast<long>(a1.val);
}

inline void TYPE_CONVERSION(stc<uint8_t> const &a1, mpz_class &a2) {
  a2 = static_cast<long>(a1.val);
}

// uint16_t as input

inline void TYPE_CONVERSION(stc<uint16_t> const &a1, mpq_class &a2) {
  a2 = static_cast<long>(a1.val);
}

inline void TYPE_CONVERSION(stc<uint16_t> const &a1, mpz_class &a2) {
  a2 = static_cast<long>(a1.val);
}

// uint32_t as input

inline void TYPE_CONVERSION(stc<uint32_t> const &a1, mpq_class &a2) {
  a2 = static_cast<long>(a1.val);
}

inline void TYPE_CONVERSION(stc<uint32_t> const &a1, mpz_class &a2) {
  a2 = static_cast<long>(a1.val);
}

// Conversion to mpz_class

mpz_class convert_mpz_class_uint64_t(uint64_t const &val) {
  mpz_class ret = 0;
  uint64_t shift = 256;
  int32_t shift_i = 256;
  uint64_t work_val = val;
  mpz_class prod = 1;
  while (true) {
    if (work_val == 0)
      return ret;
    uint64_t res = work_val % shift;
    uint64_t q = work_val / shift;
    int32_t res_t = static_cast<int32_t>(res);
    ret += mpz_class(res_t) * prod;
    prod *= shift_i;
    work_val = q;
  }
}

mpz_class convert_mpz_class_int64_t(int64_t const &val) {
  if (val > 0) {
    return convert_mpz_class_uint64_t(val);
  }
  return -convert_mpz_class_uint64_t(-val);
}

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, mpq_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val);
}

template <typename T>
  requires (std::is_same_v<T, long>
            && !std::is_same_v<long, int64_t>
            && !std::is_same_v<long, int32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, mpz_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val);
}

// double as input

// This conversion could be improved upon. But that would slow it
// and in any case the conversion from double has inherent issues
// that have to be addressed in other parts of the code.
inline void TYPE_CONVERSION(stc<double> const &a1, mpz_class &a2) {
  int64_t a1_b = static_cast<int64_t>(a1.val);
  a2 = convert_mpz_class_int64_t(a1_b);
}

// int64_t as input

inline void TYPE_CONVERSION(stc<int64_t> const &a1, mpq_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val);
}

inline void TYPE_CONVERSION(stc<int64_t> const &a1, mpz_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val);
}

// int32_t as input

inline void TYPE_CONVERSION(stc<int32_t> const &a1, mpq_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<int32_t> const &a1, mpz_class &a2) {
  a2 = a1.val;
}

// int16_t as input

inline void TYPE_CONVERSION(stc<int16_t> const &a1, mpq_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<int16_t> const &a1, mpz_class &a2) {
  a2 = a1.val;
}

// int8_t as input

inline void TYPE_CONVERSION(stc<int8_t> const &a1, mpq_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<int8_t> const &a1, mpz_class &a2) {
  a2 = a1.val;
}

// mpz_class as input

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, mpz_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, mpq_class &a2) {
  a2 = a1.val;
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, int8_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, uint8_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, int16_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, uint16_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, int32_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, uint32_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, int64_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, double &a2) {
  a2 = a1.val.get_d();
}

// See T_frexp in TypeConversion.h.
inline double T_frexp(mpz_class const &x, long &e) {
  return mpz_get_d_2exp(&e, x.get_mpz_t());
}

inline double T_frexp(mpq_class const &x, long &e) {
  long e_num, e_den;
  double m_num = mpz_get_d_2exp(&e_num, x.get_num_mpz_t());
  double m_den = mpz_get_d_2exp(&e_den, x.get_den_mpz_t());
  return T_frexp_quotient(m_num, e_num, m_den, e_den, e);
}

inline void TYPE_CONVERSION(stc<mpz_class> const &a1, uint64_t &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

inline void TYPE_CONVERSION(stc<uint64_t> const &a1, mpz_class &a2) {
  uint64_t const &eVal = a1.val;
  a2 = convert_mpz_class_uint64_t(eVal);
}

inline void TYPE_CONVERSION(stc<mpq_class> const &a1, uint64_t &a2) {
  mpq_class_to_small_integer(a1, a2);
}

inline void TYPE_CONVERSION(stc<uint64_t> const &a1, mpq_class &a2) {
  uint64_t const &eVal = a1.val;
  a2 = convert_mpz_class_uint64_t(eVal);
}

// size_t conversions, only when size_t is distinct from both uint64_t and
// uint32_t (e.g. Apple, where size_t is `unsigned long` while uint64_t is
// `unsigned long long`). On Linux and 32-bit, the uint64_t / uint32_t
// overloads above already cover size_t.
template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<mpz_class> const &a1, T &a2) {
  mpz_class_to_small_integer(a1.val, a2);
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, mpz_class &a2) {
  T const &eVal = a1.val;
  a2 = convert_mpz_class_uint64_t(eVal);
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<mpq_class> const &a1, T &a2) {
  Termination_mpq_not_integer(a1);
  mpz_class a1_z = a1.val.get_num();
  a2 = a1_z.get_si();
}

template <typename T>
  requires (std::is_same_v<T, size_t>
            && !std::is_same_v<size_t, uint64_t>
            && !std::is_same_v<size_t, uint32_t>)
inline void TYPE_CONVERSION(stc<T> const &a1, mpq_class &a2) {
  T const &eVal = a1.val;
  a2 = convert_mpz_class_uint64_t(eVal);
}

bool universal_square_root(mpz_class &ret, mpz_class const &val) {
  mpz_sqrt(ret.get_mpz_t(), val.get_mpz_t());
  mpz_class eProd = ret * ret;
  return eProd == val;
}

bool universal_square_root(mpq_class &ret, mpq_class const &val) {
  mpz_class val_num = val.get_num();
  mpz_class val_den = val.get_den();
  mpz_class ret_num, ret_den;
  if (!universal_square_root(ret_num, val_num))
    return false;
  if (!universal_square_root(ret_den, val_den))
    return false;
  ret = mpq_class(ret_num) / mpq_class(ret_den);
  return true;
}

inline void set_to_infinity(mpz_class &x) {
  x = convert_mpz_class_uint64_t(std::numeric_limits<uint64_t>::max());
}

inline void set_to_infinity(mpq_class &x) {
  x = convert_mpz_class_uint64_t(std::numeric_limits<uint64_t>::max());
}

//
// Nearest integer and similar stuff.
//
inline mpq_class FractionalPart(mpq_class const &x) {
  mpz_class eNum = x.get_num();
  mpz_class eDen = x.get_den();
  mpz_class res;
  mpz_mod(res.get_mpz_t(), eNum.get_mpz_t(), eDen.get_mpz_t());
  mpq_class eRet = mpq_class(res, eDen);
  return eRet;
}

inline mpq_class Floor_mpq(mpq_class const &x) {
  mpq_class eFrac = FractionalPart(x);
  return x - eFrac;
}

inline mpq_class Ceil_mpq(mpq_class const &x) {
  mpq_class eFrac = FractionalPart(x);
  if (eFrac == 0)
    return x;
  return 1 + x - eFrac;
}

inline void FloorInteger(mpq_class const &xI, mpq_class &xO) {
  xO = Floor_mpq(xI);
}

inline void FloorInteger(mpq_class const &xI, mpz_class &xO) {
  mpq_class xO_q = Floor_mpq(xI);
  xO = xO_q.get_num();
}

inline void FloorInteger(mpq_class const &xI, int &xO) {
  mpq_class xO_q = Floor_mpq(xI);
  xO = static_cast<int>(xO_q.get_num().get_si());
}

inline void FloorInteger(mpq_class const &xI, long &xO) {
  mpq_class xO_q = Floor_mpq(xI);
  xO = xO_q.get_num().get_si();
}

inline void CeilInteger(mpq_class const &xI, mpq_class &xO) {
  xO = Ceil_mpq(xI);
}

inline void CeilInteger(mpq_class const &xI, mpz_class &xO) {
  mpq_class xO_q = Ceil_mpq(xI);
  xO = xO_q.get_num();
}

inline void CeilInteger(mpq_class const &xI, int &xO) {
  mpq_class xO_q = Ceil_mpq(xI);
  xO = static_cast<int>(xO_q.get_num().get_si());
}

inline void CeilInteger(mpq_class const &xI, long &xO) {
  mpq_class xO_q = Ceil_mpq(xI);
  xO = xO_q.get_num().get_si();
}

// return the nearest integer to x.
// If x is of the form y + 1/2 then it returns y.
inline mpq_class NearestInteger_rni(mpq_class const &x) {
  mpq_class eFrac = FractionalPart(x);
  mpq_class eDiff1 = eFrac;
  mpq_class eDiff2 = 1 - eFrac;
  mpq_class RetVal = x - eFrac;
  if (eDiff1 <= eDiff2) {
    return RetVal;
  } else {
    return RetVal + 1;
  }
}

inline void NearestInteger(mpq_class const &xI, mpq_class &xO) {
  xO = NearestInteger_rni(xI);
}

inline void NearestInteger(mpq_class const &xI, mpz_class &xO) {
  mpq_class xO_q = NearestInteger_rni(xI);
  xO = xO_q.get_num();
}

inline void NearestInteger(int const &xI, mpq_class &xO) { xO = xI; }

inline void NearestInteger(long const &xI, mpq_class &xO) { xO = xI; }

inline void NearestInteger(mpq_class const &xI, int &xO) {
  mpq_class xO_q = NearestInteger_rni(xI);
  xO = static_cast<int>(xO_q.get_num().get_si());
}

inline void NearestInteger(mpq_class const &xI, long &xO) {
  mpq_class xO_q = NearestInteger_rni(xI);
  xO = xO_q.get_num().get_si();
}

/*
  The try-types of NumberTheoryTryInt.h and the gmp types. A value that does
  not fit into int64_t raises TryIntException, on which the caller reruns
  the computation over the exact type; a non-integral rational is an error,
  as for mpz_class. The conversions out of the try-type are exact.
 */
template <class Pol>
inline void TYPE_CONVERSION(stc<mpz_class> const &a1, TryIntGen<Pol> &a2) {
  if (!a1.val.fits_slong_p())
    throw TryIntException{1};
  a2 = TryIntGen<Pol>(static_cast<int64_t>(a1.val.get_si()));
}

template <class Pol>
inline void TYPE_CONVERSION(stc<mpq_class> const &a1, TryIntGen<Pol> &a2) {
  Termination_mpq_not_integer(a1);
  mpz_class a1_z = a1.val.get_num();
  TYPE_CONVERSION(stc<mpz_class>{a1_z}, a2);
}

template <class Pol>
inline void TYPE_CONVERSION(stc<TryIntGen<Pol>> const &a1, mpz_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val.get_const_val());
}

template <class Pol>
inline void TYPE_CONVERSION(stc<TryIntGen<Pol>> const &a1, mpq_class &a2) {
  a2 = convert_mpz_class_int64_t(a1.val.get_const_val());
}

template <class Pol>
inline void FloorInteger(mpq_class const &xI, TryIntGen<Pol> &xO) {
  mpq_class xO_q = Floor_mpq(xI);
  TYPE_CONVERSION(stc<mpq_class>{xO_q}, xO);
}

template <class Pol>
inline void CeilInteger(mpq_class const &xI, TryIntGen<Pol> &xO) {
  mpq_class xO_q = Ceil_mpq(xI);
  TYPE_CONVERSION(stc<mpq_class>{xO_q}, xO);
}

template <class Pol>
inline void NearestInteger(mpq_class const &xI, TryIntGen<Pol> &xO) {
  mpq_class xO_q = NearestInteger_rni(xI);
  TYPE_CONVERSION(stc<mpq_class>{xO_q}, xO);
}

namespace boost::serialization {

// mpq_class

template <class Archive>
inline void load(Archive &ar, mpq_class &val,
                 [[maybe_unused]] const unsigned int version) {
  std::string str;
  ar &make_nvp("mpq", str);
  std::istringstream is(str);
  is >> val;
  // operator>> does not reduce the fraction.
  val.canonicalize();
}

template <class Archive>
inline void save(Archive &ar, mpq_class const &val,
                 [[maybe_unused]] const unsigned int version) {
  std::ostringstream os;
  os << val;
  std::string str = os.str();
  ar &make_nvp("mpq", str);
}

template <class Archive>
inline void serialize(Archive &ar, mpq_class &val,
                      [[maybe_unused]] const unsigned int version) {
  split_free(ar, val, version);
}

// mpz_class

template <class Archive>
inline void load(Archive &ar, mpz_class &val,
                 [[maybe_unused]] const unsigned int version) {
  std::string str;
  ar &make_nvp("mpz", str);
  std::istringstream is(str);
  is >> val;
}

template <class Archive>
inline void save(Archive &ar, mpz_class const &val,
                 [[maybe_unused]] const unsigned int version) {
  std::ostringstream os;
  os << val;
  std::string str = os.str();
  ar &make_nvp("mpz", str);
}

template <class Archive>
inline void serialize(Archive &ar, mpz_class &val, const unsigned int version) {
  split_free(ar, val, version);
}

// clang-format off
}  // namespace boost::serialization
// clang-format on

// clang-format off
#endif  // SRC_NUMBER_NUMBERTHEORYGMP_H_
// clang-format on
