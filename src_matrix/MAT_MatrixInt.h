// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MAT_MATRIXINT_H_
#define SRC_MATRIX_MAT_MATRIXINT_H_

// clang-format off
#include "Boost_bitset.h"
#include "MAT_Matrix.h"
#include "MAT_MatrixRankmat.h"
#include "NumberTheoryGeneric.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "MAT_MatrixFlint.h"
#endif
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

#ifdef DEBUG
#define DEBUG_MATRIX_INT
#endif

// Now declarations of generic code.
// The code below generally requires the field T to be the ring (or fraction
// ring) of a factorial ring. Operations may work for fields and rings as well.
template <typename T> bool IsIntegralVector(MyVector<T> const &V) {
  int nbCol = V.size();
  for (int i = 0; i < nbCol; i++)
    if (!IsInteger(V(i)))
      return false;
  return true;
}

template <typename T> bool IsIntegralMatrix(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  for (int iCol = 0; iCol < nbCol; iCol++)
    for (int iRow = 0; iRow < nbRow; iRow++)
      if (!IsInteger(M(iRow, iCol)))
        return false;
  return true;
}

// T must be an integral domain with a norm function
// for computing GCD.
// eMat is a m x n matrix which defines a submodule L of T^n.
// The function computes the index i of L in T^n.
template <typename T> T Int_IndexLattice(MyMatrix<T> const &eMat) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in Int_IndexLattice");
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  size_t iRowF = 0, iColF = 0;
  MyMatrix<T> eMatW = eMat;
  size_t nbCol = eMat.cols();
  size_t nbRow = eMat.rows();
  std::vector<int> colStat(nbCol, 1);
  std::vector<int> rowStat(nbRow, 1);
  size_t nbDone = 0;
  T TheIndex(1);
  while (true) {
    bool IsFirst = true;
    Treal MinPivot(0);
    for (size_t iCol = 0; iCol < nbCol; iCol++) {
      if (colStat[iCol] == 1) {
        for (size_t iRow = 0; iRow < nbRow; iRow++) {
          if (rowStat[iRow] == 1) {
            T eVal = eMatW(iRow, iCol);
            if (eVal != T(0)) {
              Treal eValA = T_NormGen(eVal);
              if (IsFirst) {
                iRowF = iRow;
                iColF = iCol;
                MinPivot = eValA;
              } else {
                if (eValA < MinPivot) {
                  iRowF = iRow;
                  iColF = iCol;
                  MinPivot = eValA;
                }
              }
              IsFirst = false;
            }
          }
        }
      }
    }
    if (IsFirst)
      return T(0);
#ifdef SANITY_CHECK_MATRIX_INT
    if (MinPivot == 0) {
      std::cerr << "Clear error in the code of IndexLattice\n";
      throw TerminalException{1};
    }
#endif
    T ThePivot = eMatW(iRowF, iColF);
    bool IsFinished = true;
    for (size_t iRow = 0; iRow < nbRow; iRow++) {
      if (rowStat[iRow] == 1 && iRow != iRowF) {
        T eVal = eMatW(iRow, iColF);
        if (eVal != 0) {
          IsFinished = false;
          T TheQ = QuoInt(eVal, ThePivot);
          if (TheQ != 0)
            RowSubMul(eMatW, iRow, TheQ, iRowF);
        }
      }
    }
    if (IsFinished) {
      colStat[iColF] = 0;
      rowStat[iRowF] = 0;
      nbDone++;
      TheIndex = TheIndex * ThePivot;
    }
    if (nbDone == nbCol)
      return TheIndex;
  }
}

// This is the return type for GCD dot computation
// In input a list of entires x=(x_0, ...., x_m)
// In return we have:
// ---gcd: The greatest common divisor
// ---A vector v
//    x \dot v = gcd
template <typename T> struct GCD_dot {
  MyVector<T> V;
  T gcd;
};

template <typename T> GCD_dot<T> ComputeGcdDot(MyVector<T> const &x) {
  int siz = x.size();
  T gcd = x(0);
  MyVector<T> V(siz);
  V(0) = 1;
  for (int u = 1; u < siz; u++) {
    PairGCD_dot<T> res = ComputePairGcdDot(gcd, x(u));
    gcd = res.gcd;
    V(u) = res.b;
    for (int v = 0; v < u; v++) {
      V(v) = V(v) * res.a;
    }
  }
#ifdef SANITY_CHECK_MATRIX_INT
  T sum(0);
  for (int u = 0; u < siz; u++) {
    AddMul(sum, V(u), x(u));
  }
  if (sum != gcd) {
    std::cerr << "A: sum=" << sum << " gcd=" << gcd << "\n";
    throw TerminalException{1};
  }
#endif
  return {std::move(V), gcd};
}

template <typename T>
GCD_dot<T> PositivityNormalizeGcdDot(GCD_dot<T> const &x) {
  if (x.gcd > 0) {
    return x;
  }
  return {-x.V, -x.gcd};
}

// This is the return type for the second extended GCD computations
// In input a list of entries x=(x_0, ...., x_m)
// In return we have:
// ---gcd: The greatest common divisor
// ---Pmat: An unimodular matrix P such that
//    x P = (gcd, 0, ....., 0)
template <typename T> struct GCD_int {
  MyMatrix<T> Pmat;
  T gcd;
};

template <typename T>
void WriteGCD_int(std::ostream &os, GCD_int<T> const &eGCD) {
  os << "gcd=" << eGCD.gcd << "\n";
  os << "Pmat=";
  WriteMatrix(os, eGCD.Pmat);
}

template <typename T>
requires (!is_mpz_class<T>::value)
inline GCD_int<T> ComputePairGcd(T const &m, T const &n) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in ComputePairGcd");
  T f, g, h, fm, gm, hm, q;
  if (n == 0 && m == 0) {
    f = 0;
    MyMatrix<T> Pmat = IdentityMat<T>(2);
    return {std::move(Pmat), f};
  }
  if (m >= 0) {
    f = m;
    fm = 1;
  } else {
    f = -m;
    fm = -1;
  }
  if (n >= 0) {
    g = n;
    gm = 0;
  } else {
    g = -n;
    gm = 0;
  }
  while (g != 0) {
    q = QuoInt(f, g);
    h = g;
    hm = gm;
    g = f - q * g;
    gm = fm - q * gm;
    f = h;
    fm = hm;
  }
  T eCoeff1, eCoeff2;
  if (n == 0) {
    eCoeff1 = fm;
    eCoeff2 = 0;
  } else {
    eCoeff1 = fm;
    eCoeff2 = (f - fm * m) / n;
  }
  MyMatrix<T> Pmat(2, 2);
  Pmat(0, 0) = eCoeff1;
  Pmat(1, 0) = eCoeff2;
  Pmat(0, 1) = -n / f;
  Pmat(1, 1) = m / f;
#ifdef SANITY_CHECK_MATRIX_INT
  T diff1 = f - Pmat(0, 0) * m - Pmat(1, 0) * n;
  T diff2 = Pmat(0, 1) * m + Pmat(1, 1) * n;
  if (diff1 != 0 || diff2 != 0) {
    std::cerr << "A: diff1=" << diff1 << " diff2=" << diff2 << "\n";
    throw TerminalException{1};
  }
#endif
  return {std::move(Pmat), f};
}

#ifdef SRC_NUMBER_NUMBERTHEORYGMP_H_

template <typename T>
requires is_mpz_class<T>::value
inline GCD_int<T> ComputePairGcd(T const &m, T const &n) {
  mpz_class eGCD;
  if (n == 0 && m == 0) {
    eGCD = 0;
    MyMatrix<T> Pmat = IdentityMat<T>(2);
    return {std::move(Pmat), eGCD};
  }
  mpz_class s, t;
  mpz_gcdext(eGCD.get_mpz_t(), s.get_mpz_t(), t.get_mpz_t(), m.get_mpz_t(),
             n.get_mpz_t());
  MyMatrix<T> Pmat(2, 2);
  Pmat(0, 0) = s;
  Pmat(1, 0) = t;
  Pmat(0, 1) = -n / eGCD;
  Pmat(1, 1) = m / eGCD;
#ifdef SANITY_CHECK_MATRIX_INT
  T diff1 = eGCD - Pmat(0, 0) * m - Pmat(1, 0) * n;
  T diff2 = Pmat(0, 1) * m + Pmat(1, 1) * n;
  if (diff1 != 0 || diff2 != 0) {
    std::cerr << "m=" << m << " n=" << n << "\n";
    std::cerr << "s=" << s << " t=" << t << "  eGCD=" << eGCD << "\n";
    std::cerr << "B: diff1=" << diff1 << " diff2=" << diff2 << "\n";
    throw TerminalException{1};
  }
#endif
  return {std::move(Pmat), eGCD};
}

#endif

template <typename T> T ComputeLCM(std::vector<T> const &eVect) {
  int siz = eVect.size();
  T eLCM(1);
  for (int i = 0; i < siz; i++)
    eLCM = LCMpair(eLCM, eVect[i]);
  return eLCM;
}

template <typename T, typename Tint>
MyVector<Tint> RescaleVec(MyVector<T> const &v) {
  static_assert(is_implementation_of_Q<T>::value,
                "Requires T to be an implementation of Q");
  static_assert(is_implementation_of_Q<Tint>::value ||
                    is_implementation_of_Z<Tint>::value,
                "Requires Tint to be an implementation of Z or Q");
  int cols = v.size();
  std::vector<Tint> dens(cols, 1);
  MyVector<Tint> vret = MyVector<Tint>(cols);
  for (int iCol = 0; iCol < cols; iCol++) {
    dens[iCol] = v(iCol).get_den();
  }
  Tint scale = LCMlist(dens);
  for (int iCol = 0; iCol < cols; iCol++) {
    vret(iCol) = (scale / v(iCol).get_den()) * v(iCol).get_num();
  }
  return vret;
}

template <typename T, typename Tint>
MyMatrix<Tint> RescaleRows(MyMatrix<T> const &M) {
  static_assert(is_implementation_of_Q<T>::value,
                "Requires T to be an implementation of Q");
  static_assert(is_implementation_of_Q<Tint>::value ||
                    is_implementation_of_Z<Tint>::value,
                "Requires Tint to be an implementation of Z or Q");
  int rows = M.rows();
  int cols = M.cols();
  std::vector<Tint> dens(cols, 1);
  MyMatrix<Tint> Mret = MyMatrix<Tint>(rows, cols);
  for (int iRow = 0; iRow < rows; iRow++) {
    for (int iCol = 0; iCol < cols; iCol++) {
      dens[iCol] = M(iRow, iCol).get_den();
    }
    Tint scale = LCMlist(dens);
    for (int iCol = 0; iCol < cols; iCol++) {
      Mret(iRow, iCol) =
          (scale / M(iRow, iCol).get_den()) * M(iRow, iCol).get_num();
    }
  }
  return Mret;
}

template <typename T> struct FractionMatrix {
  T TheMult;
  MyMatrix<T> TheMat;
};

// The scaled matrix expressed over the underlying ring: TheMat is over the
// ring and TheMat = TheMult * M, following the design of FractionVectorRing
// in MAT_NonUniqueRescale.h.
template <typename T> struct FractionMatrixRing {
  using Tring = typename underlying_ring<T>::ring_type;
  T TheMult;
  MyMatrix<Tring> TheMat;
};

// The matrix counterpart of NonUniqueScaleToIntegerVectorPlusCoeff_Kernel: a
// single multiplier for the whole matrix, so the scaling is by one scalar and
// the direction of the matrix is preserved.
template <typename T>
FractionMatrix<T>
NonUniqueScaleToIntegerMatrixPlusCoeff_Kernel(MyMatrix<T> const &M) {
  using Tresidual = typename T::Tresidual;
  using Tring = typename underlying_ring<Tresidual>::ring_type;
  int nbRow = M.rows();
  int nbCol = M.cols();
  Tring eLCM_ring(1);
  for (int iRow = 0; iRow < nbRow; iRow++)
    for (int iCol = 0; iCol < nbCol; iCol++)
      eLCM_ring = LCMpair(eLCM_ring, ScalingInteger<Tring, T>(M(iRow, iCol)));
  Tresidual eLCM_res = UniversalScalarConversion<Tresidual, Tring>(eLCM_ring);
  T eLCM(eLCM_res);
  MyMatrix<T> Mret = M * eLCM;
  return {eLCM, std::move(Mret)};
}

// Scale the matrix M to TheMat = TheMult * M with TheMat over the
// underlying ring, TheMult > 0 and, in the rational case, the entries of
// TheMat coprime. All the arithmetic is done in the ring: no canonicalizing
// field operation occurs and the gcd of the entries is computed with an early
// exit since it usually collapses to 1 after a few entries. Follows the same
// two regimes as RemoveFractionVectorPlusCoeffRing in MAT_NonUniqueRescale.h,
// the second one serving the number fields, whose underlying ring has no gcd
// to reduce a content with.
template <typename T>
FractionMatrixRing<T> RemoveFractionMatrixPlusCoeffRing(MyMatrix<T> const &M) {
  using Tring = typename underlying_ring<T>::ring_type;
  if constexpr (is_implementation_of_Q<T>::value ||
                is_implementation_of_Z<T>::value) {
    int nbRow = M.rows();
    int nbCol = M.cols();
    MyMatrix<Tring> W(nbRow, nbCol);
    Tring eLCM(1);
    if constexpr (is_implementation_of_Z<T>::value) {
      // No denominator to clear for a ring type: only the content reduction
      // remains.
      W = UniversalMatrixConversion<Tring, T>(M);
    } else {
      // iRow is the inner loop because of cache locality.
      std::vector<Tring> dens(nbRow * nbCol);
      for (int iCol = 0; iCol < nbCol; iCol++)
        for (int iRow = 0; iRow < nbRow; iRow++) {
          Tring den = GetDenominator_z(M(iRow, iCol));
          eLCM = LCMpair(eLCM, den);
          dens[iRow + nbRow * iCol] = std::move(den);
        }
      for (int iCol = 0; iCol < nbCol; iCol++)
        for (int iRow = 0; iRow < nbRow; iRow++)
          W(iRow, iCol) = GetNumerator_z(M(iRow, iCol)) *
                          (eLCM / dens[iRow + nbRow * iCol]);
    }
    Tring eGCD(0);
    for (int iCol = 0; iCol < nbCol && eGCD != 1; iCol++) {
      for (int iRow = 0; iRow < nbRow; iRow++) {
        eGCD = GcdPair(eGCD, W(iRow, iCol));
        if (eGCD == 1)
          break;
      }
    }
    if constexpr (is_totally_ordered<Tring>::value) {
      if (eGCD < 0)
        eGCD = -eGCD;
    }
    if (eGCD == 0) {
      // The zero matrix, for which any multiplier works.
      eGCD = 1;
    }
    if (eGCD != 1)
      for (int iCol = 0; iCol < nbCol; iCol++)
        for (int iRow = 0; iRow < nbRow; iRow++)
          W(iRow, iCol) = W(iRow, iCol) / eGCD;
    T TheMult = UniversalScalarConversion<T, Tring>(eLCM) /
                UniversalScalarConversion<T, Tring>(eGCD);
    return {std::move(TheMult), std::move(W)};
  } else {
    FractionMatrix<T> fr = NonUniqueScaleToIntegerMatrixPlusCoeff_Kernel(M);
    return {std::move(fr.TheMult),
            UniversalMatrixConversion<Tring, T>(fr.TheMat)};
  }
}

template <typename T>
FractionMatrix<T> RemoveFractionMatrixPlusCoeff(MyMatrix<T> const &M) {
  using Tring = typename underlying_ring<T>::ring_type;
  FractionMatrixRing<T> frr = RemoveFractionMatrixPlusCoeffRing(M);
  return {std::move(frr.TheMult),
          UniversalMatrixConversion<T, Tring>(frr.TheMat)};
}

template <typename T> T GetDenominatorMatrix(MyMatrix<T> const &M) {
  return RemoveFractionMatrixPlusCoeff(M).TheMult;
}

template <typename T> MyMatrix<T> RemoveFractionMatrix(MyMatrix<T> const &M) {
  return RemoveFractionMatrixPlusCoeff(M).TheMat;
}

template <typename T>
requires is_ring_field<T>::value
inline MyMatrix<T> ScaledInverse(MyMatrix<T> const &M) {
  return Inverse(M);
}

template <typename T>
requires (!is_ring_field<T>::value)
inline MyMatrix<T> ScaledInverse(MyMatrix<T> const &M) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> M_field = UniversalMatrixConversion<Tfield, T>(M);
  MyMatrix<Tfield> Minv_field = Inverse(M_field);
  MyMatrix<Tfield> MinvRescal_field = RemoveFractionMatrix(Minv_field);
  MyMatrix<T> MinvRescal =
      UniversalMatrixConversion<T, Tfield>(MinvRescal_field);
  return MinvRescal;
}

template <typename T>
FractionVector<T>
CanonicalizationSmallestCoefficientVectorPlusCoeff(MyVector<T> const &V) {
  static_assert(is_ring_field<T>::value, "Requires T to be a field");
  T the_sma = GetSmallestVectorCoefficient(V);
  MyVector<T> V2 = V / the_sma;
  T TheMult = 1 / the_sma;
  return {TheMult, std::move(V2)};
}

// The canonical representative of V on its ray: two vectors differing by a
// positive scalar give the same output. Four regimes, by what the type has to
// normalize with:
//   --- the rational types clear the denominators and reduce the content;
//   --- a field with no gcd divides by its smallest coefficient;
//   --- a ring with a canonicalization of its own uses it (see
//       has_ring_canonicalization, the order Z[x] underlying a real algebraic
//       field), which stays in the ring;
//   --- any other ring normalizes in its overlying field and is scaled back.
// Leaving a vector untouched is not an option for the ring regimes: the
// coefficients then grow without bound over the repeated combinations the
// callers perform, and the growth eventually defeats the sign determination.
//
// The multiplier that produced the representative is deliberately not
// returned: it does not exist in T for a ring, and no caller has needed it.
template <typename T>
MyVector<T> ScalarCanonicalizationVector(MyVector<T> const &V) {
  using Tfield = typename overlying_field<T>::field_type;
  if constexpr (is_implementation_of_Q<Tfield>::value) {
    return RemoveFractionVectorPlusCoeff(V).TheVect;
  } else if constexpr (is_ring_field<T>::value) {
    return CanonicalizationSmallestCoefficientVectorPlusCoeff(V).TheVect;
  } else if constexpr (has_ring_canonicalization<T>::value) {
    return ScalarCanonicalizationVectorRing(V);
  } else {
    MyVector<Tfield> V_field = UniversalVectorConversion<Tfield, T>(V);
    MyVector<Tfield> V_can =
        CanonicalizationSmallestCoefficientVectorPlusCoeff(V_field).TheVect;
    return RemoveFractionVectorPlusCoeffRing(V_can).TheVect;
  }
}

// The same rule for a matrix. Being canonical on the ray does not depend on
// the shape, so this is the vector rule on the entries rather than a second
// implementation of it; the two used to be written out in parallel and the
// ring regime was added to one of them only.
template <typename T>
MyMatrix<T> ScalarCanonicalizationMatrix(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyVector<T> V(nbRow * nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++)
    for (int iCol = 0; iCol < nbCol; iCol++)
      V(iRow * nbCol + iCol) = M(iRow, iCol);
  MyVector<T> Vcan = ScalarCanonicalizationVector(V);
  MyMatrix<T> Mret(nbRow, nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++)
    for (int iCol = 0; iCol < nbCol; iCol++)
      Mret(iRow, iCol) = Vcan(iRow * nbCol + iCol);
  return Mret;
}

// Replace V by a positive multiple of itself with small entries, along a
// fraction-free computation. What is preserved is the ray of V, not V up to a
// unit, so the callers may only use V up to a positive scalar: the
// independence of rows, the rays and the facets of a cone.
//
// For a euclidean domain it is the division by the gcd of the content, done
// in place with an early exit; for the rationals that gcd is the generator of
// the Z-module spanned by the entries, so the result is the primitive integral
// vector on the ray. Every other type goes through
// ScalarCanonicalizationVector, which has a rule for each of them: a field
// divides by its smallest coefficient, a ring with a canonicalization of its
// own (the order Z[x] underlying a real algebraic field) uses it, and any
// other ring normalizes in its overlying field. No type is left untouched:
// the cross multiplications of the callers would otherwise make the entries
// grow without bound.
template <typename T> void NormalizeVectorContent(MyVector<T> &V) {
  if constexpr (is_euclidean_domain<T>::value) {
    int n = V.size();
    T eGCD(0);
    for (int i = 0; i < n; i++) {
      eGCD = GcdPair(eGCD, V(i));
      if (eGCD == 1)
        return;
    }
    if constexpr (is_totally_ordered<T>::value) {
      if (eGCD < 0)
        eGCD = -eGCD;
    }
    if (eGCD == 0 || eGCD == 1)
      return;
    for (int i = 0; i < n; i++)
      V(i) = V(i) / eGCD;
  } else {
    V = ScalarCanonicalizationVector(V);
  }
}

// Greedy selection of a maximal set of linearly independent rows among the
// listed candidates, in the given order, by DIVISION-FREE elimination: each
// candidate row is reduced against the echelon rows accumulated so far using
// cross-multiplication only, and content-normalized to keep entries small.
// Usable over a ring (no overlying field needed), which is the point: it is
// the ring-arithmetic counterpart of TMat_ListRowSelect for the fraction-free
// / machine-integer settings where the overlying field is unavailable or
// undesirable (e.g. TryInt64). Stops early once max_rank rows are found.
template <typename T>
std::vector<int> SelectIndependentRows(MyMatrix<T> const &M,
                                       std::vector<int> const &candidates,
                                       size_t const &max_rank) {
  int nbCol = M.cols();
  std::vector<MyVector<T>> echelon;
  std::vector<int> pivcol;
  std::vector<int> selected;
  for (auto &iRow : candidates) {
    MyVector<T> V = GetMatrixRow(M, iRow);
    for (size_t k = 0; k < echelon.size(); k++) {
      int c = pivcol[k];
      if (V(c) != 0) {
        T coef1 = echelon[k](c);
        T coef2 = V(c);
        for (int j = 0; j < nbCol; j++) {
          V(j) *= coef1;
          SubMul(V(j), coef2, echelon[k](j));
        }
        NormalizeVectorContent(V);
      }
    }
    int c_piv = -1;
    for (int j = 0; j < nbCol; j++) {
      if (V(j) != 0) {
        c_piv = j;
        break;
      }
    }
    if (c_piv >= 0) {
      echelon.push_back(V);
      pivcol.push_back(c_piv);
      selected.push_back(iRow);
      if (selected.size() == max_rank)
        return selected;
    }
  }
  return selected;
}

// Convenience: a maximal independent row set of the whole matrix (a row
// basis), the ring-arithmetic counterpart of TMat_ListRowSelect(M).
template <typename T>
std::vector<int> SelectIndependentRows(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  std::vector<int> candidates(nbRow);
  for (int i = 0; i < nbRow; i++)
    candidates[i] = i;
  return SelectIndependentRows(M, candidates,
                               static_cast<size_t>(std::min(nbRow, nbCol)));
}

// Greedy maximal independent set of columns, via the row selection on the
// transpose.
template <typename T>
std::vector<int> SelectIndependentColumns(MyMatrix<T> const &M) {
  MyMatrix<T> Mtr = TransposedMat(M);
  int nbRow = Mtr.rows();
  std::vector<int> candidates(nbRow);
  for (int i = 0; i < nbRow; i++)
    candidates[i] = i;
  return SelectIndependentRows(Mtr, candidates, static_cast<size_t>(nbRow));
}

template <typename T>
MyVector<typename underlying_ring<T>::ring_type>
NonUniqueRescaleVecRing(MyVector<T> const &V) {
  // It is non-unique because if we have V = (4, 6, 8) then we return (4, 6, 8)
  // while for RemoveFraction it returns (2,3,4).
  int n = V.size();
  using Tring = typename underlying_ring<T>::ring_type;
  std::vector<Tring> Lden(n);
  for (int i = 0; i < n; i++) {
    Lden[i] = GetDenominator_z(V(i));
  }
  Tring scale = LCMlist(Lden);
  MyVector<Tring> Vret(n);
  for (int i = 0; i < n; i++) {
    Vret(i) = (scale / Lden[i]) * GetNumerator_z(V(i));
  }
  return Vret;
}

template <typename T>
MyMatrix<typename underlying_ring<T>::ring_type>
NonUniqueRescaleRowsRing(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  using Tring = typename underlying_ring<T>::ring_type;
  MyMatrix<Tring> Mret(nbRow, nbCol);
  std::vector<Tring> dens(nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    for (int iCol = 0; iCol < nbCol; iCol++) {
      dens[iCol] = GetDenominator_z(M(iRow, iCol));
    }
    Tring scale = LCMlist(dens);
    for (int iCol = 0; iCol < nbCol; iCol++) {
      Mret(iRow, iCol) = (scale / dens[iCol]) * GetNumerator_z(M(iRow, iCol));
    }
  }
  return Mret;
}

template <typename T>
MyMatrix<typename underlying_ring<T>::ring_type>
UniqueRescaleRowsRing(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  using Tring = typename underlying_ring<T>::ring_type;
  MyMatrix<Tring> Mret(nbRow, nbCol);
  std::vector<Tring> dens(nbCol), Vret(nbCol);
  for (int iRow = 0; iRow < nbRow; iRow++) {
    for (int iCol = 0; iCol < nbCol; iCol++) {
      dens[iCol] = GetDenominator_z(M(iRow, iCol));
    }
    Tring scale = LCMlist(dens);
    for (int iCol = 0; iCol < nbCol; iCol++) {
      Vret[iCol] = (scale / dens[iCol]) * GetNumerator_z(M(iRow, iCol));
    }
    // The gcd must be positive so that the signs of the row are kept:
    // seeding at zero and going through GcdPair guarantees it, with the
    // guard for the generality. The early exit applies since the gcd
    // usually collapses to 1 after a few entries.
    Tring eGCD(0);
    for (int iCol = 0; iCol < nbCol; iCol++) {
      eGCD = GcdPair(eGCD, Vret[iCol]);
      if (eGCD == 1)
        break;
    }
    if constexpr (is_totally_ordered<Tring>::value) {
      if (eGCD < 0)
        eGCD = -eGCD;
    }
    if (eGCD == 0) {
      // The zero row, for which no reduction applies.
      eGCD = 1;
    }
    for (int iCol = 0; iCol < nbCol; iCol++) {
      Mret(iRow, iCol) = Vret[iCol] / eGCD;
    }
  }
  return Mret;
}

template <typename T>
requires is_implementation_of_Z<T>::value
inline MyVector<T> CanonicalizeVector(MyVector<T> const &V) {
  return RemoveFractionVectorPlusCoeff(V).TheVect;
}

template <typename T>
requires (!is_float_arithmetic<T>::value)
inline MyVector<T> RemoveFractionVector(MyVector<T> const &V) {
  return RemoveFractionVectorPlusCoeff(V).TheVect;
}

// In this function we do not care about the invertible elements of the ring
// Below is the Z-case where we just have +1, -1.
template <typename T>
requires is_totally_ordered<T>::value
inline MyVector<T> CanonicalizeVectorToInvertible(MyVector<T> const &V) {
  MyVector<T> eVect = CanonicalizeVector(V);
  int len = eVect.size();
  int FirstNZ = -1;
  for (int u = 0; u < len; u++)
    if (eVect(u) != 0 && FirstNZ == -1)
      FirstNZ = u;
  if (FirstNZ == -1)
    return eVect;
  if (eVect(FirstNZ) < 0)
    return -eVect;
  return eVect;
}

template <typename T> bool IsVectorPrimitive(MyVector<T> const &TheV) {
  size_t n = TheV.size();
  T TheGCD = TheV(0);
  for (size_t i = 1; i < n; i++) {
    T val = TheV(i);
    TheGCD = GcdPair(TheGCD, val);
  }
  return T_abs(TheGCD) == 1;
}

template <typename T>
void CheckGCD_information(GCD_int<T> const &gi, std::vector<T> const &ListX) {
  auto print_inf = [&]() -> void {
    WriteGCD_int(std::cerr, gi);
    std::cerr << "ListX =";
    for (auto &val : ListX)
      std::cerr << " " << val;
    std::cerr << "\n";
  };
  if (!IsIntegralMatrix(gi.Pmat)) {
    std::cerr << "Matrix should be integral\n";
    print_inf();
    throw TerminalException{1};
  }
  if (T_abs(DeterminantMat(gi.Pmat)) != 1) {
    std::cerr << "The determinant should be 1\n";
    print_inf();
    throw TerminalException{1};
  }
  size_t len = ListX.size();
  MyVector<T> V(len);
  for (size_t i = 0; i < len; i++)
    V(i) = ListX[i];
  MyVector<T> eP = gi.Pmat.transpose() * V;
  for (size_t i = 0; i < len; i++) {
    T val = 0;
    if (i == 0) {
      val = gi.gcd;
    }
    if (val != eP(i)) {
      std::cerr << "We should have val=" << val << " but we have eP=" << eP(i)
                << "\n";
      print_inf();
      throw TerminalException{1};
    }
  }
}

template <typename T>
GCD_int<T> ComputeGCD_information(std::vector<T> const &ListX) {
  static_assert(
      is_euclidean_domain<T>::value,
      "Requires T to be an Euclidean domain in ComputeGCD_information");
  size_t siz = ListX.size();
  if (siz == 1) {
    T gcd = ListX[0];
    MyMatrix<T> Pmat = IdentityMat<T>(1);
    GCD_int<T> eGCD_int{std::move(Pmat), gcd};
    return eGCD_int;
  }
  if (siz == 2)
    return ComputePairGcd(ListX[0], ListX[1]);
  std::vector<T> ListXred(ListX.begin(), ListX.end() - 1);
  GCD_int<T> eGCD_int = ComputeGCD_information(ListXred);
  GCD_int<T> eGCD2 = ComputePairGcd(eGCD_int.gcd, ListX[siz - 1]);
  MyMatrix<T> Pmat = MyMatrix<T>(siz, siz);
  // 1 : the column for the GCD
  for (size_t i = 0; i < siz - 1; i++)
    Pmat(i, 0) = eGCD2.Pmat(0, 0) * eGCD_int.Pmat(i, 0);
  Pmat(siz - 1, 0) = eGCD2.Pmat(1, 0);
  // 2 : The columns from the previous block
  for (size_t i = 0; i < siz - 2; i++) {
    for (size_t j = 0; j < siz - 1; j++)
      Pmat(j, i + 1) = eGCD_int.Pmat(j, i + 1);
    Pmat(siz - 1, i + 1) = 0;
  }
  // 3 : The zero columns
  for (size_t i = 0; i < siz - 1; i++)
    Pmat(i, siz - 1) = eGCD2.Pmat(0, 1) * eGCD_int.Pmat(i, 0);
  Pmat(siz - 1, siz - 1) = eGCD2.Pmat(1, 1);
  //
  return {std::move(Pmat), eGCD2.gcd};
}

// See https://en.wikipedia.org/wiki/Hermite_normal_form
// for the Row-style Hermite normal form
//
// The matrix M is rewritten as U A = H
// * H is upper triangular with H_{ij}=0 for i > j.
// * The leading coefficient of H of a row is strictly to the right of the above
// one.
// * The elements below pivots are zero and elements above pivots are
// nonnegative and strictly smaller than the pivot.
//
// This implementation is fairly naive. But its advantage is that it follows the
// same Template structure as other codes in this library.
// The output of the call of ComputeRowHermiteNormalForm ( M )
// The return (U,H) is U an unimodular matrix with U M = H
template <typename T, typename F>
void ComputeRowHermiteNormalForm_Kernel(MyMatrix<T> &H, F f) {
  size_t nbRow = H.rows();
  size_t nbCol = H.cols();
  Face StatusRow(nbRow);
  //
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
  T MaxSizeCoeff = 0;
#endif

  size_t TopPosition = 0;
  for (size_t iCol = 0; iCol < nbCol; iCol++) {
    std::vector<T> ListX;
    std::vector<size_t> ListIdx;
    bool HasNonZero = false;
    for (size_t iRow = 0; iRow < nbRow; iRow++)
      if (StatusRow[iRow] == 0) {
        ListIdx.push_back(iRow);
        T eVal = H(iRow, iCol);
        ListX.push_back(eVal);
        if (eVal != 0) {
          HasNonZero = true;
        }
      }
    if (HasNonZero) {
      //
      // Ensuring that the column has a pivot and that everything below is ZERO
      size_t siz = ListIdx.size();
      GCD_int<T> eGCD = ComputeGCD_information(ListX);
      // The rows ListIdx are replaced by their combinations by Pmat^T, the
      // other rows are unchanged: the product by the matrix that is the
      // identity outside of the block ListIdx x ListIdx, without forming it.
      // That is siz^2 instead of nbRow^2 products per column of m, and the
      // zero entries of Pmat are skipped.
      auto fct1 = [&](MyMatrix<T> &m) -> void {
        size_t mCol = m.cols();
        MyMatrix<T> rows(siz, mCol);
        for (size_t i = 0; i < siz; i++)
          rows.row(i) = m.row(ListIdx[i]);
        for (size_t i = 0; i < siz; i++)
          for (size_t c = 0; c < mCol; c++) {
            T sum(0);
            for (size_t j = 0; j < siz; j++)
              if (eGCD.Pmat(j, i) != 0)
                sum += eGCD.Pmat(j, i) * rows(j, c);
            m(ListIdx[i], c) = sum;
          }
      };
      f(fct1);
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(eGCD.Pmat));
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(H));
#endif
      //
      // Ensuring that the pivot is strictly positive
      // (in the case of integer. For other rings this is a different story)
      T eCanUnit = CanonicalizationUnit(H(TopPosition, iCol));
      if (eCanUnit != 1) {
        auto fct2 = [&](MyMatrix<T> &m) -> void {
          m.row(TopPosition) = eCanUnit * m.row(TopPosition);
        };
        f(fct2);
      }
      //
      // Putting the coefficients over the pivot
      T ThePivot = H(TopPosition, iCol);
      for (size_t iRow = 0; iRow < TopPosition; iRow++) {
        T eVal = H(iRow, iCol);
        T TheQ = QuoInt(eVal, ThePivot);
        if (TheQ != 0) {
          auto fct3 = [&](MyMatrix<T> &m) -> void {
            RowSubMul(m, iRow, TheQ, TopPosition);
          };
          f(fct3);
        }
      }
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(H));
#endif
      //
      // Increasing the index
      StatusRow[TopPosition] = 1;
      TopPosition++;
    }
  }
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
  std::cerr << "MaxSizeCoeff = " << MaxSizeCoeff << "\n";
#endif
}

template <typename T>
std::optional<MyMatrix<T>> HermiteNormalFormModD_or_none(MyMatrix<T> const &M);

// The pair (U, H) through the modulo-D form: for a square nonsingular M
// the transform U = H M^{-1} is unique and integral (the rows of H lie in
// the row lattice of M), so it is recovered by one inversion over the
// overlying field. The rectangular / singular cases keep the generic
// kernel, whose U is a choice among many.
template <typename T>
std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>>
HermiteNormalFormModDTransform_or_none(MyMatrix<T> const &M) {
  if (M.rows() != M.cols())
    return {};
  std::optional<MyMatrix<T>> optH = HermiteNormalFormModD_or_none(M);
  if (!optH)
    return {};
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> M_f = UniversalMatrixConversion<Tfield, T>(M);
  MyMatrix<Tfield> Minv_f = Inverse(M_f);
  MyMatrix<Tfield> H_f = UniversalMatrixConversion<Tfield, T>(*optH);
  MyMatrix<Tfield> U_f = H_f * Minv_f;
  MyMatrix<T> U = UniversalMatrixConversion<T, Tfield>(U_f);
  return std::pair<MyMatrix<T>, MyMatrix<T>>{std::move(U), std::move(*optH)};
}

/*
  The rank profile of the columns modulo a prime p < 2^31: the columns where
  the rank of the prefix increases, at most M.rows() of them. A column
  independent modulo p is independent over Q, so the profile modulo p is
  the profile over Q except when p divides a minor; the users check.
 */
template <typename T>
std::vector<int> ColumnRankProfileModPrime(MyMatrix<T> const &M) {
  int64_t const p = 2147483629;
  T const p_T = UniversalScalarConversion<T, int64_t>(p);
  int n = M.rows();
  int k = M.cols();
  auto mod = [&](T const &x) -> int64_t {
    return UniversalScalarConversion<int64_t, T>(ResInt(x, p_T));
  };
  auto inv = [&](int64_t a) -> int64_t {
    // a^(p-2) modulo p
    int64_t res = 1, base = a, e = p - 2;
    while (e > 0) {
      if (e & 1)
        res = (res * base) % p;
      base = (base * base) % p;
      e >>= 1;
    }
    return res;
  };
  std::vector<std::vector<int64_t>> basis; // reduced, pivot entry 1
  std::vector<int> pivpos;
  std::vector<int> profile;
  for (int c = 0; c < k && static_cast<int>(basis.size()) < n; c++) {
    std::vector<int64_t> v(n);
    for (int r = 0; r < n; r++)
      v[r] = mod(M(r, c));
    for (size_t b = 0; b < basis.size(); b++) {
      int64_t f = v[pivpos[b]];
      if (f != 0)
        for (int r = 0; r < n; r++)
          v[r] = ((v[r] - f * basis[b][r]) % p + p) % p;
    }
    int pv = -1;
    for (int r = 0; r < n; r++)
      if (v[r] != 0) {
        pv = r;
        break;
      }
    if (pv < 0)
      continue;
    int64_t i_pv = inv(v[pv]);
    for (int r = 0; r < n; r++)
      v[r] = (v[r] * i_pv) % p;
    for (size_t b = 0; b < basis.size(); b++) {
      int64_t f = basis[b][pv];
      if (f != 0)
        for (int r = 0; r < n; r++)
          basis[b][r] = ((basis[b][r] - f * v[r]) % p + p) % p;
    }
    basis.push_back(v);
    pivpos.push_back(pv);
    profile.push_back(c);
  }
  return profile;
}

/*
  The row Hermite normal form (U, H) of an n x k matrix M of rank n, by the
  modulo-D form of n columns, without the coefficient growth of the
  generic kernel on wide matrices. With P the pivot columns (the rank
  profile) and A_P the square submatrix on them, H_P = HNF(A_P) = U A_P with
  U unimodular; then H = U M is the normal form of M: the pivots of H are
  the diagonal of H_P, the entries above them are reduced, and the entries
  of row i before column P_i vanish, every such column being a rational
  combination of pivot columns of the rows above i. The profile is found
  modulo a prime, so that vanishing is checked, and nothing is returned
  when it fails, M has a lower rank, or the modulo-D form declines. For a
  matrix of full row rank U is unique, so this is the output of the
  generic kernel.
 */
template <typename T>
std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>>
RowHermiteNormalFormFullRowRank_or_none(MyMatrix<T> const &M) {
  int n = M.rows();
  int k = M.cols();
  if (n == 0 || k < n)
    return {};
  std::vector<int> piv = ColumnRankProfileModPrime(M);
  if (static_cast<int>(piv.size()) != n)
    return {};
  MyMatrix<T> A_P(n, n);
  for (int j = 0; j < n; j++)
    A_P.col(j) = M.col(piv[j]);
  std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>> opt =
      HermiteNormalFormModDTransform_or_none(A_P);
  if (!opt)
    return {};
  MyMatrix<T> H = opt->first * M;
  for (int i = 0; i < n; i++)
    for (int c = 0; c < piv[i]; c++)
      if (H(i, c) != 0)
        return {};
  return std::pair<MyMatrix<T>, MyMatrix<T>>{std::move(opt->first),
                                             std::move(H)};
}

template <typename T>
std::pair<MyMatrix<T>, MyMatrix<T>>
ComputeRowHermiteNormalForm(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  // Modular HNF, no coefficient explosion: H is identical to the one of the
  // generic kernel; for a rank deficient M the (non-unique) U may differ.
  if constexpr (is_fmpz_class<T>::value) {
    return FlintRowHermiteNormalFormTransform(M);
  }
#endif
  if constexpr (use_hnf_mod_D<T>::value) {
    std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>> opt =
        (M.rows() < M.cols()) ? RowHermiteNormalFormFullRowRank_or_none(M)
                              : HermiteNormalFormModDTransform_or_none(M);
    if (opt)
      return std::move(*opt);
  }
  int nbRow = M.rows();
  MyMatrix<T> H = M;
  MyMatrix<T> U = IdentityMat<T>(nbRow);
  auto f = [&](auto g) -> void {
    g(H);
    g(U);
  };
  ComputeRowHermiteNormalForm_Kernel(H, f);
  return {std::move(U), std::move(H)};
}

template <typename T>
MyMatrix<T> ComputeRowHermiteNormalForm_first(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  if constexpr (is_fmpz_class<T>::value) {
    return FlintRowHermiteNormalFormTransform(M).first;
  }
#endif
  if constexpr (use_hnf_mod_D<T>::value) {
    std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>> opt =
        HermiteNormalFormModDTransform_or_none(M);
    if (opt)
      return std::move(opt->first);
  }
  int nbRow = M.rows();
  MyMatrix<T> H = M;
  MyMatrix<T> U = IdentityMat<T>(nbRow);
  auto f = [&](auto g) -> void {
    g(H); // We need to update H because that is what we work on
    g(U);
  };
  ComputeRowHermiteNormalForm_Kernel(H, f);
  return U;
}

// ---- The modulo-D Hermite normal form (Domich-Kannan-Trotter) ----
//
// For M with full column rank n over an exact euclidean domain, let B be a
// nonsingular n x n submatrix of its rows and D = |det B|. The adjugate
// identity adj(B) B = (det B) I expresses every D e_j as an integer
// combination of rows of B, so D Z^n is contained in the row lattice L of
// M. Two consequences drive the algorithm:
//   --- a row D e_c can be appended to the generating set at any moment;
//   --- any entry can be reduced modulo D (subtracting multiples of the
//       lattice vectors D e_j), so nothing ever grows beyond ~D^2.
// The elimination is then the standard xgcd row reduction, with one fresh
// D e_c row appended per column (which also guarantees a pivot in every
// column) and a mod D reduction after every row operation.
//
// The mod D reductions can in principle drop the computed lattice L' below
// L (they subtract lattice vectors, so L' is a sublattice of L). The final
// certificate closes that gap: back-substituting every original row of M
// against the computed H proves L is a subset of L', hence L' = L, and by
// the uniqueness of the Hermite normal form H is THE HNF of M. When the
// certificate fails (or the matrix does not have full column rank) the
// caller falls back to the generic kernel, so the routine is an
// optimization, never a change of behavior.

// The absolute determinant of a nonsingular n x n row-submatrix, by
// fraction-free Bareiss elimination with row pivoting (all divisions are
// exact, the entries stay polynomially bounded). Returns nothing when the
// rank is below the column count.
template <typename T>
std::optional<T> HNF_ModD_AbsRowSelectionDeterminant(MyMatrix<T> const &M) {
  int m = M.rows();
  int n = M.cols();
  if (n == 0 || m < n)
    return {};
  MyMatrix<T> W = M;
  T prev(1);
  for (int c = 0; c < n; c++) {
    int pivot = -1;
    for (int r = c; r < m; r++)
      if (W(r, c) != 0) {
        pivot = r;
        break;
      }
    if (pivot == -1)
      return {};
    if (pivot != c)
      W.row(c).swap(W.row(pivot));
    for (int r = c + 1; r < m; r++) {
      for (int j = c + 1; j < n; j++)
        W(r, j) = (W(c, c) * W(r, j) - W(r, c) * W(c, j)) / prev;
      W(r, c) = 0;
    }
    prev = W(c, c);
  }
  return T_abs(prev);
}

/*
  The row Hermite normal form (n x n, upper triangular, the pivots
  positive, 0 <= H(i, j) < H(j, j) above them) of the lattice spanned by
  the rows of M (m x n) and D Z^n, D > 0. Since D Z^n is in the lattice,
  every entry right of the current column is kept reduced modulo D (the D
  e_c rows being added back as they are needed): the values stay below 2
  D^2 in absolute value. This is the kernel of
  HermiteNormalFormModD_or_none (D the determinant of a selection of n
  rows) and of RowHermiteNormalFormModD (D given: the key of a submodule of
  (Z / D)^n).
 */
template <typename T>
MyMatrix<T> RowHermiteNormalFormModD_kernel(MyMatrix<T> const &M, T const &D) {
  int m = M.rows();
  int n = M.cols();
  // Work matrix: the m rows of M reduced mod D, then room for the n
  // appended D e_c rows.
  MyMatrix<T> W = MyMatrix<T>::Zero(m + n, n);
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      W(i, j) = ResInt(M(i, j), D);
  auto reduce_row = [&](int r, int c_start) -> void {
    for (int j = c_start; j < n; j++)
      W(r, j) = ResInt(W(r, j), D);
  };
  int n_active = m;
  for (int c = 0; c < n; c++) {
    // The fresh D e_c row (its slot is still zero-initialized).
    W(n_active, c) = D;
    n_active++;
    int top = c;
    for (int r = top + 1; r < n_active; r++) {
      if (W(r, c) == 0)
        continue;
      if (W(top, c) == 0) {
        W.row(top).swap(W.row(r));
        continue;
      }
      T a = W(top, c);
      T b = W(r, c);
      PairGCD_dot<T> pg = ComputePairGcdDot(a, b);
      T ag = a / pg.gcd;
      T bg = b / pg.gcd;
      for (int j = c; j < n; j++) {
        T vt = W(top, j);
        T vr = W(r, j);
        W(top, j) = pg.a * vt + pg.b * vr;
        W(r, j) = ag * vr - bg * vt;
      }
      reduce_row(top, c + 1);
      reduce_row(r, c + 1);
    }
    // The appended row guarantees the column is nonzero, so a pivot exists.
    T eCanUnit = CanonicalizationUnit(W(top, c));
    if (eCanUnit != 1)
      for (int j = c; j < n; j++)
        W(top, j) = eCanUnit * W(top, j);
    T const &ThePivot = W(top, c);
    for (int r = 0; r < top; r++) {
      T TheQ = QuoInt(W(r, c), ThePivot);
      if (TheQ != 0) {
        for (int j = c; j < n; j++)
          W(r, j) -= TheQ * W(top, j);
        reduce_row(r, c + 1);
      }
    }
  }
  // the entry (r, c) above a pivot is final once the column c is done: the
  // later steps only change the columns right of it
  return W.topRows(n);
}

// The bound on D below which RowHermiteNormalFormModD runs in int64_t: its
// values are below 2 D^2 < 2^63.
inline constexpr int64_t HNF_MOD_D_INT64_MAX_MODULUS = int64_t(1) << 31;

/*
  The row Hermite normal form (n x n) of the lattice spanned by the rows of
  M and D Z^n, D > 0 (RowHermiteNormalFormModD_kernel): in int64_t when D <
  2^31, in T otherwise. For T = int64_t, D must be below that bound.
 */
template <typename T>
MyMatrix<T> RowHermiteNormalFormModD(MyMatrix<T> const &M, T const &D) {
  if constexpr (std::is_same_v<T, int64_t>) {
    if (D >= HNF_MOD_D_INT64_MAX_MODULUS) {
      std::cerr << "HNF: the modulus " << D
                << " is beyond 2^31 for the int64_t arithmetic\n";
      throw TerminalException{1};
    }
    return RowHermiteNormalFormModD_kernel(M, D);
  } else {
    if (D < UniversalScalarConversion<T, int64_t>(HNF_MOD_D_INT64_MAX_MODULUS)) {
      int m = M.rows();
      int n = M.cols();
      MyMatrix<int64_t> M64(m, n);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
          T r = ResInt(M(i, j), D);
          M64(i, j) = UniversalScalarConversion<int64_t, T>(r);
        }
      int64_t D64 = UniversalScalarConversion<int64_t, T>(D);
      return UniversalMatrixConversion<T, int64_t>(
          RowHermiteNormalFormModD_kernel(M64, D64));
    }
    return RowHermiteNormalFormModD_kernel(M, D);
  }
}

template <typename T>
std::optional<MyMatrix<T>> HermiteNormalFormModD_or_none(MyMatrix<T> const &M) {
  int m = M.rows();
  int n = M.cols();
  std::optional<T> optD = HNF_ModD_AbsRowSelectionDeterminant(M);
  if (!optD)
    return {};
  MyMatrix<T> W = RowHermiteNormalFormModD_kernel(M, *optD);
  // Certificate: every row of M reduces to zero against the triangular
  // top n rows, proving the computed lattice contains (hence equals) the
  // row lattice of M.
  MyVector<T> v(n);
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++)
      v(j) = M(i, j);
    for (int p = 0; p < n; p++) {
      T TheQ = QuoInt(v(p), W(p, p));
      if (TheQ != 0)
        for (int j = p; j < n; j++)
          v(j) -= TheQ * W(p, j);
      if (v(p) != 0)
        return {};
    }
  }
  // Same shape as the generic kernel output: the n pivot rows on top,
  // zero rows below.
  MyMatrix<T> H = MyMatrix<T>::Zero(m, n);
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++)
      H(i, j) = W(i, j);
  return H;
}

template <typename T>
MyMatrix<T> ComputeRowHermiteNormalForm_second(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  if constexpr (is_fmpz_class<T>::value) {
    return FlintRowHermiteNormalForm(M);
  }
#endif
  if constexpr (use_hnf_mod_D<T>::value) {
    if (M.rows() < M.cols()) {
      std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>> opt =
          RowHermiteNormalFormFullRowRank_or_none(M);
      if (opt)
        return std::move(opt->second);
    } else {
      std::optional<MyMatrix<T>> opt = HermiteNormalFormModD_or_none(M);
      if (opt)
        return std::move(*opt);
    }
  }
  MyMatrix<T> H = M;
  auto f = [&](auto g) -> void { g(H); };
  ComputeRowHermiteNormalForm_Kernel(H, f);
  return H;
}

template <typename T, typename F>
void ComputeColHermiteNormalForm_Kernel(MyMatrix<T> &H, F f) {
  size_t nbRow = H.rows();
  size_t nbCol = H.cols();
  Face StatusRow(nbCol);
  //
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
  T MaxSizeCoeff = 0;
#endif

  size_t TopPosition = 0;
  MyMatrix<T> TheMat1 = IdentityMat<T>(nbCol);
  for (size_t iRow = 0; iRow < nbRow; iRow++) {
    std::vector<T> ListX;
    std::vector<size_t> ListIdx;
    bool HasNonZero = false;
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      if (StatusRow[iCol] == 0) {
        ListIdx.push_back(iCol);
        T eVal = H(iRow, iCol);
        ListX.push_back(eVal);
        if (eVal != 0) {
          HasNonZero = true;
        }
      }
    if (HasNonZero) {
      //
      // Ensuring that the column has a pivot and that everything below is ZERO
      size_t siz = ListIdx.size();
      GCD_int<T> eGCD = ComputeGCD_information(ListX);
      for (size_t i = 0; i < siz; i++)
        for (size_t j = 0; j < siz; j++)
          TheMat1(ListIdx[i], ListIdx[j]) = eGCD.Pmat(i, j);
      auto fct1 = [&](MyMatrix<T> &m) -> void { m = m * TheMat1; };
      f(fct1);
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(TheMat1));
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(H));
#endif
      for (size_t i = 0; i < siz; i++)
        for (size_t j = 0; j < siz; j++) {
          if (i != j)
            TheMat1(ListIdx[i], ListIdx[j]) = 0;
          else
            TheMat1(ListIdx[i], ListIdx[j]) = 1;
        }
      //
      // Ensuring that the pivot is strictly positive
      // (in the case of integer. For other rings this is a different story)
      T eCanUnit = CanonicalizationUnit(H(iRow, TopPosition));
      if (eCanUnit != 1) {
        auto fct2 = [&](MyMatrix<T> &m) -> void {
          m.col(TopPosition) = eCanUnit * m.col(TopPosition);
        };
        f(fct2);
      }
      //
      // Putting the coefficients over the pivot
      T ThePivot = H(iRow, TopPosition);
      for (size_t iCol = 0; iCol < TopPosition; iCol++) {
        T eVal = H(iRow, iCol);
        T TheQ = QuoInt(eVal, ThePivot);
        if (TheQ != 0) {
          auto fct3 = [&](MyMatrix<T> &m) -> void {
            ColSubMul(m, iCol, TheQ, TopPosition);
          };
          f(fct3);
        }
      }
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
      MaxSizeCoeff = T_max(MaxSizeCoeff, Linfinity_norm_mat(H));
#endif
      //
      // Increasing the index
      StatusRow[TopPosition] = 1;
      TopPosition++;
    }
  }
#ifdef DEBUG_MATRIX_INT_MAX_SIZE_COEFF
  std::cerr << "MaxSizeCoeff = " << MaxSizeCoeff << "\n";
#endif
}

template <typename T>
std::pair<MyMatrix<T>, MyMatrix<T>>
ComputeColHermiteNormalForm(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  if constexpr (is_fmpz_class<T>::value) {
    return FlintColHermiteNormalFormTransform(M);
  }
#endif
  // The column convention is the mirror of the row one (M U = H), so the
  // fast path goes through the transpose.
  if constexpr (use_hnf_mod_D<T>::value) {
    std::optional<std::pair<MyMatrix<T>, MyMatrix<T>>> opt =
        HermiteNormalFormModDTransform_or_none(TransposedMat(M));
    if (opt)
      return {TransposedMat(opt->first), TransposedMat(opt->second)};
  }
  int nbCol = M.cols();
  MyMatrix<T> H = M;
  MyMatrix<T> U = IdentityMat<T>(nbCol);
  auto f = [&](auto g) -> void {
    g(H);
    g(U);
  };
  ComputeColHermiteNormalForm_Kernel(H, f);
  return {std::move(U), std::move(H)};
}

template <typename T>
MyMatrix<T> ComputeColHermiteNormalForm_second(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  if constexpr (is_fmpz_class<T>::value) {
    return FlintColHermiteNormalForm(M);
  }
#endif
  if constexpr (use_hnf_mod_D<T>::value) {
    std::optional<MyMatrix<T>> opt =
        HermiteNormalFormModD_or_none(TransposedMat(M));
    if (opt)
      return TransposedMat(*opt);
  }
  MyMatrix<T> H = M;
  auto f = [&](auto g) -> void { g(H); };
  ComputeColHermiteNormalForm_Kernel(H, f);
  return H;
}

template <typename T> void flip_rows(MyMatrix<T> &M, int row1, int row2) {
  int nbCol = M.cols();
  for (int iCol = 0; iCol < nbCol; iCol++) {
    std::swap(M(row1, iCol), M(row2, iCol));
  }
}

template <typename T> void flip_cols(MyMatrix<T> &M, int col1, int col2) {
  int nbRow = M.rows();
  for (int iRow = 0; iRow < nbRow; iRow++) {
    std::swap(M(iRow, col1), M(iRow, col2));
  }
}

/*
  Smith Normal form is needed for a number of applications.
  We apply here a fairly naive algorithm by acting on rows and columns.
  The result is a pair of matrices A and B such that A M B = Mred
  With Mred a reduced matrix.
  ---
  Action on rows correspond to multiplying on the left (by A)
  Action on columns correspond to multiplying on the right (by B)
 */
template <typename T, typename Frow_oper, typename Frow_flip,
          typename Fcol_oper, typename Fcol_flip>
MyMatrix<T> SmithNormalFormKernel(MyMatrix<T> const &M, Frow_oper f_row_oper,
                                  Frow_flip f_row_flip, Fcol_oper f_col_oper,
                                  Fcol_flip f_col_flip) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyMatrix<T> H = M;
  int posDone = 0;
  auto run_elimination = [&]() -> void {
    while (true) {
      struct choice {
        int iRow;
        int iCol;
        T norm;
      };
      std::optional<choice> opt;
      for (int iRow = posDone; iRow < nbRow; iRow++) {
        for (int iCol = posDone; iCol < nbCol; iCol++) {
          T eVal = T_abs(H(iRow, iCol));
          if (eVal != 0) {
            if (!opt) {
              opt = {iRow, iCol, eVal};
            } else {
              if (eVal < opt->norm) {
                opt = {iRow, iCol, eVal};
              }
            }
          }
        }
      }
      if (!opt) {
        break;
      }
      int iRowF = opt->iRow;
      int iColF = opt->iCol;
      T ThePivot = H(iRowF, iColF);
      bool NonZeroResidue = false;
      for (int iRow = posDone; iRow < nbRow; iRow++) {
        if (iRow != iRowF) {
          T eVal = H(iRow, iColF);
          if (eVal != 0) {
            T TheQ = QuoInt(eVal, ThePivot);
            RowSubMul(H, iRow, TheQ, iRowF);
            f_row_oper(iRow, iRowF, TheQ);
            if (H(iRow, iColF) != 0)
              NonZeroResidue = true;
          }
        }
      }
      for (int iCol = posDone; iCol < nbCol; iCol++) {
        if (iCol != iColF) {
          T eVal = H(iRowF, iCol);
          if (eVal != 0) {
            T TheQ = QuoInt(eVal, ThePivot);
            ColSubMul(H, iCol, TheQ, iColF);
            f_col_oper(iCol, iColF, TheQ);
            if (H(iRowF, iCol) != 0) {
              NonZeroResidue = true;
            }
          }
        }
      }
      if (!NonZeroResidue) {
        if (iRowF != posDone) {
          f_row_flip(posDone, iRowF);
          flip_rows(H, posDone, iRowF);
        }
        if (iColF != posDone) {
          f_col_flip(posDone, iColF);
          flip_cols(H, posDone, iColF);
        }
        T CanUnit = CanonicalizationUnit(H(posDone, posDone));
        if (CanUnit != 1) {
          f_row_oper(posDone, posDone, 1 - CanUnit);
          H.row(posDone) = CanUnit * H.row(posDone);
        }
        posDone++;
      }
    }
  };
  run_elimination();
  // The elimination diagonalizes but the diagonal entries frozen early
  // can fail to divide the later ones. Whenever a pair violates the
  // divisibility chain, the later row is added to the earlier one and
  // the elimination is rerun from there: the smallest pivot strategy
  // then puts the gcd of the pair in the earlier position. The rank
  // does not change, so the process ends with the divisibility chain
  // holding on the whole diagonal.
  int rank = posDone;
  while (true) {
    int i_fix = -1;
    for (int i = 0; i + 1 < rank && i_fix < 0; i++) {
      if (ResInt(H(i + 1, i + 1), H(i, i)) != 0) {
        i_fix = i;
      }
    }
    if (i_fix < 0) {
      break;
    }
    H.row(i_fix) += H.row(i_fix + 1);
    f_row_oper(i_fix, i_fix + 1, T(-1));
    posDone = i_fix;
    run_elimination();
  }
  return H;
}

template <typename T> MyVector<T> GetDiagonalInvariant(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  int minDim = nbRow;
  if (nbCol < nbRow) {
    minDim = nbCol;
  }
  MyVector<T> VectInv(minDim);
  for (int i = 0; i < minDim; i++) {
    VectInv(i) = M(i, i);
  }
  return VectInv;
}

template <typename T> struct ResultSmithNormalForm {
  MyMatrix<T> ROW;
  MyMatrix<T> COL;
  MyVector<T> Invariant;
};

template <typename T>
ResultSmithNormalForm<T> SmithNormalForm(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyMatrix<T> ROW = IdentityMat<T>(nbRow);
  MyMatrix<T> COL = IdentityMat<T>(nbCol);
  auto f_row_oper = [&](int row1, int row2, T val) -> void {
    RowSubMul(ROW, row1, val, row2);
  };
  auto f_row_flip = [&](int row1, int row2) -> void {
    flip_rows(ROW, row1, row2);
  };
  auto f_col_oper = [&](int col1, int col2, T val) -> void {
    ColSubMul(COL, col1, val, col2);
  };
  auto f_col_flip = [&](int col1, int col2) -> void {
    flip_cols(COL, col1, col2);
  };
  MyMatrix<T> H =
      SmithNormalFormKernel<T, decltype(f_row_oper), decltype(f_row_flip),
                            decltype(f_col_oper), decltype(f_col_flip)>(
          M, f_row_oper, f_row_flip, f_col_oper, f_col_flip);
#ifdef SANITY_CHECK_MATRIX_INT
  MyMatrix<T> Test = ROW * M * COL;
  auto show_res = [&]() -> void {
    std::cerr << "Test=\n";
    WriteMatrix(std::cerr, Test);
    std::cerr << "ROW=\n";
    WriteMatrix(std::cerr, ROW);
    std::cerr << "COL=\n";
    WriteMatrix(std::cerr, COL);
    std::cerr << "M=\n";
    WriteMatrix(std::cerr, M);
    std::cerr << "Please debug\n";
    throw TerminalException{1};
  };
  for (int iRow = 0; iRow < nbRow; iRow++)
    for (int iCol = 0; iCol < nbCol; iCol++) {
      if (iRow != iCol && Test(iRow, iCol) != 0)
        show_res();
      if (iRow == iCol && Test(iRow, iCol) < 0)
        show_res();
    }
#endif
  MyVector<T> Invariant = GetDiagonalInvariant(H);
  return {ROW, COL, Invariant};
}

// ---- Sparse unit-pivot pre-elimination for the Smith normal form ----
//
// If M has an entry u = M(p, q) that is a unit of the ring, then column q
// can be cleared by row operations and row p by column operations, both
// unimodular, which leaves
//     [ u  0 ]
//     [ 0  B ]
// so the invariant factors of M are one 1 followed by those of B. Clearing
// the row after the column does not touch B (the column operations
// subtract multiples of a column whose only nonzero entry is the pivot),
// so B is simply M with row p and column q deleted.
//
// Iterating this strips the trivial part of the Smith form. The gain is in
// the sparsity: the elimination of a pivot only touches the entries of its
// row and column, so for the boundary matrices of a chain complex -- very
// sparse, entries +-1, invariant factors nearly all 1 -- the computation
// collapses here and the backend receives a tiny core. That is the regime
// where the dense backends (the generic Smith kernel as much as
// fmpz_mat_snf) are at their worst, since their cost follows the
// dimensions and not the number of nonzero entries.
//
// The pivot is chosen by the Markowitz criterion, minimizing
// (|row p| - 1) * (|col q| - 1), the number of entries that its
// elimination can fill in. The search looks at the sparsest rows only, and
// the pass stops as soon as no pivot below the fill bound is left, so a
// dense matrix falls through to the backend after a single search.

// The working structure of the elimination: the entries by row, and the
// occupied rows by column for the column access that the Markowitz cost
// and the elimination both need. It is filled either from a MyMatrix or
// directly from a MySparseMatrix (see MAT_MatrixIntSparse.h), which is
// the point of having it separate: the sparse input never has to be
// expanded to its dense form.
template <typename T> struct SmithSparseWork {
  int nbRow;
  int nbCol;
  std::vector<std::map<int, T>> rows;
  std::vector<std::set<int>> cols;
  size_t nnz;
  SmithSparseWork(int nbRow, int nbCol)
      : nbRow(nbRow), nbCol(nbCol), rows(nbRow), cols(nbCol), nnz(0) {}
  void set_entry(int i, int j, T const &val) {
    rows[i].emplace(j, val);
    cols[j].insert(i);
    nnz++;
  }
};

// Whether x is a unit of the ring. The default holds in any ring with a 1
// and is exact for every subring of Z; a ring with more units (Z[i],
// whose units are +-1 and +-i) can overload this for its own type to
// expose them. Reporting fewer units than the ring has costs pivots,
// never correctness.
template <typename T> inline bool IsUnitForPivot(T const &x) {
  return x == 1 || x == -1;
}

// Whether u divides a exactly. Written with a division and a
// multiplication rather than a remainder so that it asks nothing of T
// beyond what the elimination already uses.
template <typename T> inline bool DividesExactly(T const &u, T const &a) {
  T q = a / u;
  return q * u == a;
}

// Whether the entry u = W(i, j) is a splitting pivot: it divides every
// entry of its own row and of its own column. That is what makes both
// eliminations exact, and it is the whole condition -- there is nothing
// to choose or to tune. A unit satisfies it for free, which is worth
// testing first since units are the common case.
template <typename T>
bool IsSplittingPivot(SmithSparseWork<T> const &W, int i, int j,
                      T const &u) {
  if (IsUnitForPivot(u))
    return true;
  for (auto &ent : W.rows[i])
    if (!DividesExactly(u, ent.second))
      return false;
  for (int r : W.cols[j])
    if (!DividesExactly(u, W.rows[r].at(j)))
      return false;
  return true;
}

template <typename T> struct SmithUnitPivotReduction {
  // The pivots removed, each contributing its own factor to the cokernel,
  // the matrix that remains, and its number of nonzero entries (the
  // elimination knows it, and a zero core means there is nothing left for
  // the backend to do).
  std::vector<T> pivots;
  MyMatrix<T> core;
  size_t core_nnz;
};

// What the elimination leaves behind: the pivots removed and the
// surviving rows and columns, the core being read off the work structure
// by the caller in whatever representation it wants.
template <typename T> struct SmithUnitPivotLayout {
  std::vector<T> pivots;
  std::vector<int> keep_rows;
  std::vector<int> keep_cols;
};

template <typename T>
SmithUnitPivotLayout<T> SmithUnitPivotEliminate_Work(SmithSparseWork<T> &W,
                                                     int nb_candidates,
                                                     double switch_density) {
  int nbRow = W.nbRow;
  int nbCol = W.nbCol;
  std::vector<std::map<int, T>> &rows = W.rows;
  std::vector<std::set<int>> &cols = W.cols;
  std::vector<uint8_t> row_alive(nbRow, 1), col_alive(nbCol, 1);
  int n_row_live = nbRow, n_col_live = nbCol;
  // The live rows and columns ordered by their number of entries, so that
  // the pivot search can start from the sparsest ones. The search has to
  // be symmetric in the two: a boundary matrix of a graph, for instance,
  // has a dozen entries per row but exactly two per column, and its cheap
  // pivots are only visible from the column side. Empty rows and columns
  // are left out, they host no pivot.
  std::set<std::pair<size_t, int>> by_size_row, by_size_col;
  for (int i = 0; i < nbRow; i++)
    if (!rows[i].empty())
      by_size_row.emplace(rows[i].size(), i);
  for (int j = 0; j < nbCol; j++)
    if (!cols[j].empty())
      by_size_col.emplace(cols[j].size(), j);
  auto update_row_key = [&](int i, size_t old_size) -> void {
    if (old_size > 0)
      by_size_row.erase({old_size, i});
    if (!rows[i].empty())
      by_size_row.emplace(rows[i].size(), i);
  };
  auto col_insert = [&](int j, int i) -> void {
    size_t old_size = cols[j].size();
    cols[j].insert(i);
    if (old_size > 0)
      by_size_col.erase({old_size, j});
    by_size_col.emplace(cols[j].size(), j);
  };
  auto col_erase = [&](int j, int i) -> void {
    size_t old_size = cols[j].size();
    cols[j].erase(i);
    by_size_col.erase({old_size, j});
    if (!cols[j].empty())
      by_size_col.emplace(cols[j].size(), j);
  };
  std::vector<T> pivots;
  while (true) {
    // The elimination is worth running only while what is left is sparse.
    // Once the fill has made it dense, the dense backend is the better
    // tool and the pass hands over. Measured on the boundary matrices of a
    // chain complex, the density climbs from about 0.06% to at most 5%
    // before the unit pivots run out, so this rarely fires; it is the
    // guard for the inputs where the fill does run away.
    if (n_row_live > 0 && n_col_live > 0) {
      double density = static_cast<double>(W.nnz) /
                       (static_cast<double>(n_row_live) * n_col_live);
      if (density > switch_density)
        break;
    }
    int best_p = -1, best_q = -1;
    size_t best_cost = 0;
    auto consider = [&](int i, int j) -> void {
      size_t cost = (rows[i].size() - 1) * (cols[j].size() - 1);
      if (best_p == -1 || cost < best_cost) {
        best_p = i;
        best_q = j;
        best_cost = cost;
      }
    };
    // Markowitz search over the sparsest rows, then over the sparsest
    // columns. A pivot of cost zero cannot be beaten, so it ends the
    // search immediately.
    //
    // The whole search is run twice: once accepting only units, and only
    // if that finds nothing, once accepting any splitting pivot. The
    // order is not a preference about which pivot is better -- both are
    // exact and both split off a factor -- but about cost: a unit is
    // recognized by looking at it, while a general splitting pivot costs
    // a pass over its row and column to certify. Units are also the
    // common case until they run out, which on a boundary matrix happens
    // exactly where the torsion begins.
    auto search = [&](bool units_only) -> void {
      int seen = 0;
      for (auto &kv : by_size_row) {
        if (seen >= nb_candidates)
          break;
        seen++;
        int i = kv.second;
        for (auto &ent : rows[i]) {
          bool ok = units_only ? IsUnitForPivot(ent.second)
                               : IsSplittingPivot(W, i, ent.first, ent.second);
          if (ok)
            consider(i, ent.first);
        }
        if (best_p != -1 && best_cost == 0)
          break;
      }
      if (best_p != -1 && best_cost == 0)
        return;
      seen = 0;
      for (auto &kv : by_size_col) {
        if (seen >= nb_candidates)
          break;
        seen++;
        int j = kv.second;
        for (int i : cols[j]) {
          T const &val = rows[i].at(j);
          bool ok = units_only ? IsUnitForPivot(val)
                               : IsSplittingPivot(W, i, j, val);
          if (ok)
            consider(i, j);
        }
        if (best_p != -1 && best_cost == 0)
          break;
      }
    };
    search(true);
    if (best_p == -1)
      search(false);
    if (best_p == -1)
      break;
    // Clear column best_q with the pivot row.
    T u = rows[best_p].at(best_q);
    std::vector<int> to_update(cols[best_q].begin(), cols[best_q].end());
    for (int i : to_update) {
      if (i == best_p)
        continue;
      auto it_iq = rows[i].find(best_q);
      // Exact division, the pivot being a unit.
      T f = it_iq->second / u;
      size_t old_size = rows[i].size();
      // The entry in the pivot column becomes zero by construction.
      rows[i].erase(it_iq);
      col_erase(best_q, i);
      W.nnz--;
      for (auto &ent : rows[best_p]) {
        int j = ent.first;
        if (j == best_q)
          continue;
        auto it = rows[i].find(j);
        if (it == rows[i].end()) {
          T prod = f * ent.second;
          rows[i].emplace(j, -prod);
          col_insert(j, i);
          W.nnz++;
        } else {
          it->second -= f * ent.second;
          if (it->second == 0) {
            rows[i].erase(it);
            col_erase(j, i);
            W.nnz--;
          }
        }
      }
      update_row_key(i, old_size);
    }
    // Drop the pivot row and the pivot column.
    size_t old_p = rows[best_p].size();
    W.nnz -= rows[best_p].size();
    for (auto &ent : rows[best_p])
      col_erase(ent.first, best_p);
    rows[best_p].clear();
    update_row_key(best_p, old_p);
    row_alive[best_p] = 0;
    col_alive[best_q] = 0;
    n_row_live--;
    n_col_live--;
    pivots.push_back(T_abs(u));
  }
  // The surviving rows and columns; the core itself is read off the work
  // structure by the caller.
  SmithUnitPivotLayout<T> layout;
  layout.pivots = std::move(pivots);
  for (int i = 0; i < nbRow; i++)
    if (row_alive[i])
      layout.keep_rows.push_back(i);
  for (int j = 0; j < nbCol; j++)
    if (col_alive[j])
      layout.keep_cols.push_back(j);
  return layout;
}

// The core as a dense matrix, over the surviving rows and columns.
template <typename T>
MyMatrix<T> SmithCoreDense(SmithSparseWork<T> const &W,
                           SmithUnitPivotLayout<T> const &layout) {
  std::vector<int> col_pos(W.nbCol, -1);
  for (size_t idx = 0; idx < layout.keep_cols.size(); idx++)
    col_pos[layout.keep_cols[idx]] = idx;
  int n_row_core = layout.keep_rows.size();
  int n_col_core = layout.keep_cols.size();
  MyMatrix<T> core = MyMatrix<T>::Zero(n_row_core, n_col_core);
  for (int idx = 0; idx < n_row_core; idx++)
    for (auto &ent : W.rows[layout.keep_rows[idx]])
      core(idx, col_pos[ent.first]) = ent.second;
  return core;
}

template <typename T>
SmithUnitPivotReduction<T>
SmithUnitPivotEliminate(MyMatrix<T> const &M, int nb_candidates,
                        double switch_density) {
  SmithSparseWork<T> W(M.rows(), M.cols());
  for (int i = 0; i < M.rows(); i++)
    for (int j = 0; j < M.cols(); j++)
      if (M(i, j) != 0)
        W.set_entry(i, j, M(i, j));
  SmithUnitPivotLayout<T> layout =
      SmithUnitPivotEliminate_Work(W, nb_candidates, switch_density);
  MyMatrix<T> core = SmithCoreDense(W, layout);
  return {std::move(layout.pivots), std::move(core), W.nnz};
}

// The Smith invariant factors through the modulo-D machinery, by the
// Kannan-Bachem alternation: a row Hermite reduction of the matrix, then
// of its transpose, and so on. Every pass is a one-sided unimodular
// equivalence (the modulo-D HNF certifies the row lattice is preserved,
// which is exactly left equivalence), so the Smith class never changes;
// the alternation drives the off-diagonal mass to zero (Kannan-Bachem),
// and the invariant factors of the resulting diagonal are its gcd / lcm
// cascade. Rank deficiency or non-convergence returns nothing and the
// caller falls back to the generic kernel.
template <typename T>
std::optional<MyVector<T>>
SmithNormalFormInvariantModD_or_none(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  if (nbRow == 0 || nbCol == 0)
    return {};
  MyMatrix<T> W;
  if (nbRow < nbCol)
    W = TransposedMat(M);
  else
    W = M;
  int const max_iter = 100;
  for (int iter = 0; iter < max_iter; iter++) {
    std::optional<MyMatrix<T>> opt = HermiteNormalFormModD_or_none(W);
    if (!opt)
      return {};
    int k = W.cols();
    MyMatrix<T> H(k, k);
    for (int i = 0; i < k; i++)
      for (int j = 0; j < k; j++)
        H(i, j) = (*opt)(i, j);
    bool is_diagonal = true;
    for (int i = 0; i < k && is_diagonal; i++)
      for (int j = i + 1; j < k; j++)
        if (H(i, j) != 0) {
          is_diagonal = false;
          break;
        }
    if (is_diagonal) {
      MyVector<T> V(k);
      for (int i = 0; i < k; i++)
        V(i) = H(i, i);
      for (int i = 0; i < k; i++)
        for (int j = i + 1; j < k; j++) {
          T g = GcdPair(V(i), V(j));
          T l = (V(i) / g) * V(j);
          V(i) = g;
          V(j) = l;
        }
      return V;
    }
    W = TransposedMat(H);
  }
  return {};
}

// The backend for the invariant factors, and the stop of the unit-pivot
// pre-elimination that wraps it.
template <typename T>
MyVector<T> SmithNormalFormInvariant_Kernel(MyMatrix<T> const &M) {
#ifdef ENABLE_FLINT_SUPPORT
  if constexpr (is_fmpz_class<T>::value) {
    return FlintSmithNormalFormInvariant(M);
  }
#endif
  if constexpr (use_snf_mod_D<T>::value) {
    std::optional<MyVector<T>> opt = SmithNormalFormInvariantModD_or_none(M);
    if (opt)
      return std::move(*opt);
  }
  auto f_row_oper = [&]([[maybe_unused]] int row1, [[maybe_unused]] int row2,
                        [[maybe_unused]] T val) -> void {};
  auto f_row_flip = [&]([[maybe_unused]] int row1,
                        [[maybe_unused]] int row2) -> void {};
  auto f_col_oper = [&]([[maybe_unused]] int col1, [[maybe_unused]] int col2,
                        [[maybe_unused]] T val) -> void {};
  auto f_col_flip = [&]([[maybe_unused]] int col1,
                        [[maybe_unused]] int col2) -> void {};
  MyMatrix<T> H =
      SmithNormalFormKernel<T, decltype(f_row_oper), decltype(f_row_flip),
                            decltype(f_col_oper), decltype(f_col_flip)>(
          M, f_row_oper, f_row_flip, f_col_oper, f_col_flip);
  MyVector<T> Invariant = GetDiagonalInvariant(H);
  return Invariant;
}

// The two quantities the elimination is parameterized by.
//
// The first is the number of rows and of columns the Markowitz search
// looks at. It is a search effort, and more of it is not better: an
// unbounded window is an exact Markowitz minimum, which on a 11568 x 12119
// boundary matrix costs 121 seconds against 2.3 and leaves a WORSE core
// (208k nonzero entries against 176k), Markowitz being a greedy criterion
// whose exact minimum is not a global optimum.
//
// The second is the density at which the sparse phase hands over to the
// dense backend. It is derived rather than tuned: an entry of the sparse
// structure costs a row index, a column index and a value against the
// single value of the dense form, so a sparse representation stops paying
// for itself around one third.
//
// A bound on the fill of a single pivot used to sit here as well. It was
// removed after being measured to be inert -- 2^20 and 2^40 give
// bit-identical results -- the elimination being stopped by the exhaustion
// of its pivots, never by the fill of one of them.
inline constexpr int smith_unit_pivot_nb_candidates = 64;
inline constexpr double smith_unit_pivot_switch_density = 1.0 / 3.0;

// The invariant factors of a matrix from the pivots split off by the
// pre-elimination and the invariants of the core.
//
// Each pivot u splits the matrix as diag(u) + core, so the cokernel is a
// direct sum and the elementary divisors of the whole are the union of
// those of the parts. What that union is NOT, in general, is a
// divisibility chain: a pivot 3 removed early says nothing about the
// invariants of the core. The chain is restored by the gcd / lcm cascade,
// which is exactly the Smith normal form of the diagonal matrix carrying
// all of those factors.
//
// When every pivot is a unit, as on a matrix without torsion, the cascade
// has nothing to do -- 1 divides everything -- and the assembly reduces to
// the concatenation it was before. Those leading ones are therefore left
// out of the cascade, along with the trailing zeros, which keeps the
// quadratic cost to the few factors that are neither 0 nor 1.
template <typename T>
MyVector<T> SmithInvariantFromCore(int min_dim, std::vector<T> const &pivots,
                                   MyMatrix<T> const &core, size_t core_nnz) {
  int nb_pivot = pivots.size();
  MyVector<T> V(min_dim);
  // The units first, so that the cascade can skip over them.
  int pos = 0;
  for (int i = 0; i < nb_pivot; i++)
    if (IsUnitForPivot(pivots[i]))
      V(pos++) = 1;
  int nb_unit = pos;
  for (int i = 0; i < nb_pivot; i++)
    if (!IsUnitForPivot(pivots[i]))
      V(pos++) = pivots[i];
  for (int i = nb_pivot; i < min_dim; i++)
    V(i) = 0;
  // A core that is empty or identically zero contributes only zeros, and
  // there is no reason to hand it to a backend.
  if (core_nnz > 0 && core.rows() > 0 && core.cols() > 0) {
    MyVector<T> core_inv = SmithNormalFormInvariant_Kernel(core);
    for (int i = 0; i < core_inv.size(); i++)
      V(nb_pivot + i) = core_inv(i);
  }
  // The cascade, over the part that is neither a leading unit nor a
  // trailing zero.
  int last = min_dim - 1;
  while (last >= nb_unit && V(last) == 0)
    last--;
  for (int i = nb_unit; i <= last; i++)
    for (int j = i + 1; j <= last; j++) {
      if (V(i) == 0 && V(j) == 0)
        continue;
      T g = GcdPair(V(i), V(j));
      T l = (V(i) / g) * V(j);
      V(i) = g;
      V(j) = l;
    }
  return V;
}

// The same density, used as the cheap outer guard of the dense entry
// point: it decides from a plain count of the nonzero entries, before the
// sparse image of the matrix is built at all, whereas the test inside the
// elimination stops a pass whose fill has made the core dense along the
// way.
inline constexpr double smith_unit_pivot_max_density =
    smith_unit_pivot_switch_density;

template <typename T>
MyVector<T> SmithNormalFormInvariant(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  int min_dim = std::min(nbRow, nbCol);
  if constexpr (use_unit_pivot_preelimination<T>::value) {
    if (min_dim > 0) {
      // The cheap scan first: building the sparse image of a dense matrix
      // is a pure loss, so the density decides before any allocation.
      size_t nnz = 0;
      for (int i = 0; i < nbRow; i++)
        for (int j = 0; j < nbCol; j++)
          if (M(i, j) != 0)
            nnz++;
      double density =
          static_cast<double>(nnz) /
          (static_cast<double>(nbRow) * static_cast<double>(nbCol));
      if (density <= smith_unit_pivot_max_density) {
        SmithUnitPivotReduction<T> red = SmithUnitPivotEliminate(
            M, smith_unit_pivot_nb_candidates,
            smith_unit_pivot_switch_density);
        if (!red.pivots.empty())
          return SmithInvariantFromCore(min_dim, red.pivots, red.core,
                                        red.core_nnz);
      }
    }
  }
  return SmithNormalFormInvariant_Kernel(M);
}

/*
  After thinking, it would seem that we need to use the
  SmithNormalForm in order to do those SubspaceCompletionInt
  operations.
 */
template <typename T>
MyMatrix<T> SubspaceCompletionInt(MyMatrix<T> const &M, int const &n) {
  int nbRow = M.rows();
#ifdef SANITY_CHECK_MATRIX_INT
  if (nbRow > 0) {
    if (M.cols() != n) {
      std::cerr << "MAT_INT: We should have M.cols() = n\n";
      throw TerminalException{1};
    }
  }
#endif
  //  int nbCol = M.cols();
  if (nbRow == 0)
    return IdentityMat<T>(n);
  ResultSmithNormalForm<T> rec = SmithNormalForm(M);
  MyMatrix<T> const &A1 = rec.ROW;
  MyMatrix<T> const &A2 = rec.COL;
  MyMatrix<T> TheProd = A1 * M * A2;
  for (int iRow = 0; iRow < nbRow; iRow++) {
    if (TheProd(iRow, iRow) != 1) {
      std::cerr << "The Smith normal form indicates that the matrix is not "
                   "adequate\n";
      std::cerr << "The subspace spanned is not saturated\n";
      throw TerminalException{1};
    }
  }
  MyMatrix<T> A1bis = ZeroMatrix<T>(n, n);
  int d = nbRow;
  for (int i = 0; i < d; i++)
    for (int j = 0; j < d; j++)
      A1bis(i, j) = A1(i, j);
  for (int i = d; i < n; i++)
    A1bis(i, i) = 1;
  MyMatrix<T> FullBasis = Inverse(A1bis) * Inverse(A2);
  MyMatrix<T> TheCompletion(n - d, n);
  for (int i = d; i < n; i++)
    TheCompletion.row(i - d) = FullBasis.row(i);
  return TheCompletion;
}

template <typename T>
bool IsColumnNonEmpty(MyMatrix<T> const &eMat, int const &minAllowed,
                      int const &iCol) {
  int nbRow = eMat.rows();
  for (int iRow = minAllowed; iRow < nbRow; iRow++) {
    T eVal = eMat(iRow, iCol);
    if (eVal != 0)
      return true;
  }
  return false;
}

// T should be a ring of integers with factorization,
// e.g. Gaussian Integers, Eisenstein Integers, etc.
// but we need to provide QuoInt and T_Norm functions.
//
// The matrix in output is the matrix NullspaceIntMat(TransposedMat(M))
template <typename T> MyMatrix<T> NullspaceIntTrMat(MyMatrix<T> const &eMat) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in NullspaceIntTrMat");
  auto INT_ClearColumn = [](MyMatrix<T> &eMat, size_t const &iCol,
                            size_t const &MinAllowedRow,
                            size_t &iRowFound) -> void {
    using Treal = typename underlying_totally_ordered_ring<T>::real_type;
    size_t nbRow = eMat.rows();
    while (true) {
      Treal MinVal(-1);
      size_t nbFound = 0;
      for (size_t iRow = MinAllowedRow; iRow < nbRow; iRow++) {
        T eVal = eMat(iRow, iCol);
        if (eVal != 0) {
          Treal AbsEVal = T_NormGen(eVal);
          if (nbFound == 0) {
            MinVal = AbsEVal;
            iRowFound = iRow;
          } else {
            if (AbsEVal < MinVal) {
              MinVal = AbsEVal;
              iRowFound = iRow;
            }
          }
          nbFound++;
        }
      }
#ifdef SANITY_CHECK_MATRIX_INT
      if (nbFound == 0) {
        std::cerr << "The column is zero. No work possible\n";
        throw TerminalException{1};
      }
#endif
      T ThePivot = eMat(iRowFound, iCol);
      for (size_t iRow = 0; iRow < nbRow; iRow++)
        if (iRow != iRowFound) {
          T eVal = eMat(iRow, iCol);
          T TheQ = QuoInt(eVal, ThePivot);
          if (TheQ != 0)
            RowSubMul(eMat, iRow, TheQ, iRowFound);
        }
      if (nbFound == 1)
        return;
    }
  };
  auto SwitchRow = [](MyMatrix<T> &eMat, int const &iRow,
                      int const &jRow) -> void {
    int nbCol = eMat.cols();
    if (iRow == jRow)
      return;
    for (int iCol = 0; iCol < nbCol; iCol++) {
      T eVal1 = eMat(iRow, iCol);
      T eVal2 = eMat(jRow, iCol);
      eMat(iRow, iCol) = eVal2;
      eMat(jRow, iCol) = eVal1;
    }
  };
  MyMatrix<T> eMatW = eMat;
  size_t nbCol = eMat.cols();
  std::vector<size_t> ListIndex;
  std::vector<size_t> ListNonIndex;
  size_t eRank = 0;
  for (size_t iCol = 0; iCol < nbCol; iCol++)
    if (IsColumnNonEmpty(eMatW, eRank, iCol)) {
      ListIndex.push_back(iCol);
      size_t iRowFound = 444;
      INT_ClearColumn(eMatW, iCol, eRank, iRowFound);
      SwitchRow(eMatW, eRank, iRowFound);
      eRank++;
    } else {
      ListNonIndex.push_back(iCol);
    }
  size_t dimSpace = ListNonIndex.size();
  std::vector<std::vector<T>> TheBasis;
  for (size_t i = 0; i < dimSpace; i++) {
    std::vector<T> eVect;
    for (size_t j = 0; j < dimSpace; j++) {
      if (i == j) {
        eVect.push_back(T(1));
      } else {
        eVect.push_back(T(0));
      }
    }
    TheBasis.push_back(eVect);
  }
  for (size_t iRank = 0; iRank < eRank; iRank++) {
    size_t iRow = eRank - 1 - iRank;
    size_t iCol = ListIndex[iRow];
    std::vector<T> ListX;
    T eVal = eMatW(iRow, iCol);
    ListX.push_back(eVal);
    std::vector<size_t> ListRelIndex;
    for (size_t jRow = iRow + 1; jRow < eRank; jRow++) {
      size_t jCol = ListIndex[jRow];
      ListRelIndex.push_back(jCol);
    }
    for (auto &jCol : ListNonIndex) {
      ListRelIndex.push_back(jCol);
    }
    size_t sizRelIndex = ListRelIndex.size();
    for (size_t iVect = 0; iVect < dimSpace; iVect++) {
      std::vector<T> eVect = TheBasis[iVect];
      T eSum(0);
      for (size_t iRel = 0; iRel < sizRelIndex; iRel++) {
        size_t jCol = ListRelIndex[iRel];
        T fVal = eMatW(iRow, jCol);
        AddMul(eSum, eVect[iRel], fVal);
      }
      ListX.push_back(eSum);
    }
    GCD_int<T> eGCD = ComputeGCD_information(ListX);
    //    CheckGCD_information(eGCD, ListX);
    std::vector<std::vector<T>> NewBasis;
    for (size_t iVect = 0; iVect < dimSpace; iVect++) {
      std::vector<T> eVectNew(sizRelIndex + 1, T(0));
      eVectNew[0] = eGCD.Pmat(0, iVect + 1);
      for (size_t i = 1; i <= dimSpace; i++) {
        T fVal = eGCD.Pmat(i, iVect + 1);
        std::vector<T> basVect = TheBasis[i - 1];
        for (size_t j = 0; j < sizRelIndex; j++)
          eVectNew[j + 1] += fVal * basVect[j];
      }
      NewBasis.push_back(eVectNew);
    }
    TheBasis = NewBasis;
  }
  MyMatrix<T> retNSP(dimSpace, nbCol);
  for (size_t iVect = 0; iVect < dimSpace; iVect++) {
    std::vector<T> eVect = TheBasis[iVect];
    size_t idx = 0;
    for (size_t iRank = 0; iRank < eRank; iRank++) {
      size_t iCol = ListIndex[iRank];
      retNSP(iVect, iCol) = eVect[idx];
      idx++;
    }
    for (size_t iDim = 0; iDim < dimSpace; iDim++) {
      size_t iCol = ListNonIndex[iDim];
      retNSP(iVect, iCol) = eVect[idx];
      idx++;
    }
  }
#ifdef SANITY_CHECK_MATRIX_INT
  size_t nbRow = eMat.rows();
  for (size_t iVect = 0; iVect < dimSpace; iVect++)
    for (size_t iRow = 0; iRow < nbRow; iRow++) {
      T eSum(0);
      for (size_t iCol = 0; iCol < nbCol; iCol++)
        AddMul(eSum, eMat(iRow, iCol), retNSP(iVect, iCol));
      if (eSum != 0) {
        std::cerr << "There are remaining errors in NullspaceIntTrMat\n";
        throw TerminalException{1};
      }
    }
#endif
  return retNSP;
}

template <typename T> MyMatrix<T> NullspaceIntMat(MyMatrix<T> const &eMat) {
  return NullspaceIntTrMat(TransposedMat(eMat));
}

template <typename T> MyMatrix<T> NullspaceIntVect(MyVector<T> const &V) {
  int n = V.size();
  MyMatrix<T> eMat(1, n);
  for (int i = 0; i < n; i++) {
    eMat(0, i) = V(i);
  }
  return NullspaceIntTrMat(eMat);
}

// Given a vector v of T^n which is primitive
// the function returns a family of vector v1, ...., v(n-1)
// such that (v1, ...., v(n-1), v) is a T-basis of T^n
template <typename T> MyMatrix<T> ComplementToBasis(MyVector<T> const &TheV) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in ComplementToBasis");
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  std::vector<int> OperCol1;
  std::vector<int> OperCol2;
  std::vector<T> OperCoef;
  Treal AbsVal = -400;
  MyVector<T> TheVcopy = TheV;
  int n = TheV.size();
  int idxSelect;
  while (true) {
    bool IsFirst = true;
    int nbDiffZero = 0;
    idxSelect = -1;
    for (int i = 0; i < n; i++)
      if (TheVcopy(i) != 0) {
        nbDiffZero++;
        Treal hVal = T_NormGen(TheVcopy(i));
        if (IsFirst) {
          IsFirst = false;
          AbsVal = hVal;
          idxSelect = i;
        } else {
          if (hVal < AbsVal) {
            idxSelect = i;
            AbsVal = hVal;
          }
        }
      }
#ifdef SANITY_CHECK_MATRIX_INT
    if (idxSelect == -1) {
      std::cerr << "Inconsistency in computation of value\n";
      throw TerminalException{1};
    }
#endif
    if (nbDiffZero == 1) {
#ifdef SANITY_CHECK_MATRIX_INT
      if (AbsVal != 1) {
        std::cerr << "Wrong value for AbsVal\n";
        throw TerminalException{1};
      }
#endif
      break;
    }
    for (int j = 0; j < n; j++)
      if (TheVcopy(j) != 0 && idxSelect != j) {
        T eVal1 = TheVcopy(idxSelect);
        T eVal2 = TheVcopy(j);
        std::pair<T, T> ePair = ResQuoInt(eVal2, eVal1);
        TheVcopy(j) = ePair.first;
        OperCol1.push_back(idxSelect);
        OperCol2.push_back(j);
        OperCoef.push_back(ePair.second);
      }
  }
  size_t nbOper = OperCol1.size();
  MyMatrix<T> TheReturn = MyMatrix<T>(n - 1, n);
  int idx = 0;
  for (int i = 0; i < n; i++)
    if (i != idxSelect) {
      for (int j = 0; j < n; j++) {
        T eVal = 0;
        if (j == i)
          eVal = 1;
        TheReturn(idx, j) = eVal;
      }
      idx++;
    }
  for (size_t iOper = 0; iOper < nbOper; iOper++) {
    size_t jOper = nbOper - 1 - iOper;
    int i1 = OperCol1[jOper];
    int i2 = OperCol2[jOper];
    T eCoeff = OperCoef[jOper];
    for (int iRow = 0; iRow < n - 1; iRow++) {
      T eVal = TheReturn(iRow, i2) + eCoeff * TheReturn(iRow, i1);
      TheReturn(iRow, i2) = eVal;
    }
    T eVal = TheVcopy(i2) + eCoeff * TheVcopy(i1);
    TheVcopy(i2) = eVal;
  }
#ifdef SANITY_CHECK_MATRIX_INT
  if (!TestEquality(TheVcopy, TheV)) {
    std::cerr << "TheVcopy =";
    WriteVectorNoDim(std::cerr, TheVcopy);
    std::cerr << "TheV =";
    WriteVectorNoDim(std::cerr, TheV);
    std::cerr << "Bookkeeping error\n";
    throw TerminalException{1};
  }
#endif
  return TheReturn;
}

// We have two matrices M1 and M2 and we check if they define
// the same subspace of T^n
template <typename T>
bool TestEqualitySpaces(MyMatrix<T> const &M1, MyMatrix<T> const &M2) {
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  size_t idxSelect = std::numeric_limits<size_t>::max();
  size_t k = M1.rows();
  size_t n = M1.cols();
  MyMatrix<T> M1copy = M1;
  MyMatrix<T> M2copy = M2;
  std::vector<int> StatusRow(k, 0);
  int idxSearch = 0;
  for (size_t iK = 0; iK < k; iK++) {
    while (true) {
      int nbDiff = 0;
      for (size_t j = 0; j < k; j++)
        if (StatusRow[j] == 0)
          if (M1copy(j, idxSearch) != 0)
            nbDiff++;
      if (nbDiff > 0)
        break;
      idxSearch++;
    }
    while (true) {
      int nbDiff = 0;
      bool IsFirst = true;
      Treal AbsVal(0);
      for (size_t j = 0; j < k; j++) {
        T eVal = M1copy(j, idxSearch);
        if (eVal != 0 && StatusRow[j] == 0) {
          nbDiff++;
          Treal hVal = T_NormGen(eVal);
          if (IsFirst) {
            IsFirst = false;
            AbsVal = hVal;
            idxSelect = j;
          } else {
            if (hVal < AbsVal) {
              idxSelect = j;
              AbsVal = hVal;
            }
          }
        }
      }
      if (nbDiff == 1)
        break;
      for (size_t j = 0; j < k; j++)
        if (j != idxSelect) {
          T eVal1 = M1copy(idxSelect, idxSearch);
          T eVal2 = M1copy(j, idxSearch);
          T TheQ = QuoInt(eVal2, eVal1);
          if (TheQ != 0)
            RowSubMul(M1copy, j, TheQ, idxSelect);
        }
    }
    StatusRow[idxSelect] = 1;
    T eVal1 = M1copy(idxSelect, idxSearch);
    for (size_t j = 0; j < k; j++) {
      T eVal2 = M2copy(j, idxSearch);
      std::pair<T, T> ePair = ResQuoInt(eVal2, eVal1);
      if (ePair.first != 0)
        return false;
      if (ePair.second != 0)
        M2copy.row(j) = M2copy.row(j) - ePair.second * M1copy.row(idxSelect);
    }
    idxSearch++;
  }
  for (size_t j = 0; j < k; j++)
    for (size_t i = 0; i < n; i++)
      if (M2copy(j, i) != 0)
        return false;
  return true;
}

template <typename T>
int PositionSubspace(std::vector<MyMatrix<T>> const &ListSubspace,
                     MyMatrix<T> const &OneSubspace) {
  int nbSpace = ListSubspace.size();
  for (int iSub = 0; iSub < nbSpace; iSub++) {
    bool test = TestEqualitySpaces(ListSubspace[iSub], OneSubspace);
    if (test)
      return iSub;
  }
  return -1;
}

template <typename Ti, typename Td>
void FuncInsertSubspace(std::vector<MyMatrix<Ti>> &ListSubspace,
                        std::vector<Td> &ListDet,
                        MyMatrix<Ti> const &OneSubspace, Td const &OneDet) {
  if (PositionSubspace(ListSubspace, OneSubspace) == -1) {
    ListSubspace.push_back(OneSubspace);
    ListDet.push_back(OneDet);
  }
}

// T1 is integer type and T2 is real kind type
template <typename Ti, typename Td>
void ReorderSubspaceDet(std::vector<MyMatrix<Ti>> &ListSubspace,
                        std::vector<Td> &ListDet) {
  int nbSub = ListSubspace.size();
  for (int i = 0; i < nbSub - 1; i++)
    for (int j = i + 1; j < nbSub; j++)
      if (ListDet[i] > ListDet[j]) {
        MyMatrix<Ti> eSub = ListSubspace[i];
        Td eDet = ListDet[i];
        ListSubspace[i] = ListSubspace[j];
        ListDet[i] = ListDet[j];
        ListSubspace[j] = eSub;
        ListDet[j] = eDet;
      }
}

/* test if ListSub2 is a subset of ListSub1 */
template <typename T>
bool TestInclusionFamilySubspace(std::vector<MyMatrix<T>> const &ListSub1,
                                 std::vector<MyMatrix<T>> const &ListSub2) {
  int nbSub2 = ListSub2.size();
  for (int i = 0; i < nbSub2; i++)
    if (PositionSubspace(ListSub1, ListSub2[i]) == -1)
      return false;
  return true;
}

template <typename T>
bool TestEqualityFamilySubspace(std::vector<MyMatrix<T>> const &ListSub1,
                                std::vector<MyMatrix<T>> const &ListSub2) {
  int nbSub1 = ListSub1.size();
  int nbSub2 = ListSub2.size();
  if (nbSub1 != nbSub2)
    return false;
  return TestInclusionFamilySubspace(ListSub1, ListSub2);
}

template <typename T>
MyMatrix<T>
GetNoncontainedSubspace(std::vector<MyMatrix<T>> const &ListSubBig,
                        std::vector<MyMatrix<T>> const &ListSubSma) {
  int nbSubBig = ListSubBig.size();
  int nbSubSma = ListSubSma.size();
  for (int i = 0; i < nbSubBig; i++)
    if (PositionSubspace(ListSubSma, ListSubBig[i]) == -1)
      return ListSubBig[i];
  std::cerr << "We did not find any subspace\n";
  std::cerr << "nbSubBig=" << nbSubBig << " nbSumSma=" << nbSubSma << "\n";
  throw TerminalException{1};
}

template <typename T>
std::string ResultSolutionIntMat_to_GAP(const std::optional<MyVector<T>> &res) {
  if (res) {
    std::stringstream s;
    WriteVectorGAP(s, *res);
    return s.str();
  }
  return "fail";
}

// Find an integral solution of the equation Y = X A
// if it exists.
template <typename T>
std::optional<MyVector<T>> SolutionIntMat(MyMatrix<T> const &TheMat,
                                          MyVector<T> const &TheVect) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in SolutionIntMat");
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  int nbDiff;
  int len = TheVect.size();
  int nbVect = TheMat.rows();
  int nbCol = TheMat.cols();
  if (len != nbCol) {
    std::cerr << "Error in SolutionIntMat : The number of column of TheMat "
                 "should be equal to the size of TheVect\n";
    std::cerr << "nbCol(TheMat)=" << TheMat.cols()
              << " |TheVect|=" << TheVect.size() << "\n";
    throw TerminalException{1};
  }
  if (nbVect == 0) {
    MyVector<T> eSol;
    if (IsZeroVector(TheVect)) {
      return eSol;
    } else {
      return {};
    }
  }
  MyVector<T> eSol = ZeroVector<T>(nbVect);
  MyMatrix<T> eEquivMat = IdentityMat<T>(nbVect);
  MyMatrix<T> TheMatWork = TheMat;
  MyVector<T> TheVectWork = TheVect;
  std::vector<int> VectStatus(nbVect, 1);
  for (int i = 0; i < nbCol; i++) {
    int iVectFound = -1;
    while (true) {
      bool IsFirst = true;
      Treal MinValue(0);
      nbDiff = 0;
      for (int iVect = 0; iVect < nbVect; iVect++)
        if (VectStatus[iVect] == 1) {
          T prov1 = TheMatWork(iVect, i);
          Treal eNorm = T_NormGen(prov1);
          if (prov1 != 0) {
            nbDiff++;
            if (IsFirst) {
              IsFirst = false;
              MinValue = eNorm;
              iVectFound = iVect;
            } else {
              if (eNorm < MinValue) {
                MinValue = eNorm;
                iVectFound = iVect;
              }
            }
          }
        }
      if (nbDiff == 1 || nbDiff == 0) {
        break;
      }
#ifdef SANITY_CHECK_MATRIX_INT
      if (MinValue == 0) {
        std::cerr << "MinValue should not be zero\n";
        throw TerminalException{1};
      }
#endif
      for (int iVect = 0; iVect < nbVect; iVect++)
        if (VectStatus[iVect] == 1 && iVect != iVectFound) {
          T prov1b = TheMatWork(iVectFound, i);
          T prov2 = TheMatWork(iVect, i);
          T TheQ = QuoInt(prov2, prov1b);
          if (TheQ != 0) {
            RowSubMul(TheMatWork, iVect, TheQ, iVectFound);
            RowSubMul(eEquivMat, iVect, TheQ, iVectFound);
          }
        }
    }
    if (nbDiff == 1) {
#ifdef SANITY_CHECK_MATRIX_INT
      if (iVectFound == -1) {
        std::cerr << "Clear error in the program\n";
        throw TerminalException{1};
      }
#endif
      VectStatus[iVectFound] = 0;
      T prov1 = TheVectWork(i);
      T prov2 = TheMatWork(iVectFound, i);
      T TheQ = QuoInt(prov1, prov2);
      if (TheQ != 0) {
        for (int j = 0; j < nbCol; j++)
          SubMul(TheVectWork(j), TheQ, TheMatWork(iVectFound, j));
        for (int iVect = 0; iVect < nbVect; iVect++)
          AddMul(eSol(iVect), TheQ, eEquivMat(iVectFound, iVect));
      }
    }
    if (TheVectWork(i) != 0)
      return {};
  }
  return eSol;
}

template <typename T> struct RecSolutionIntMat {
private:
  int nbRow;
  int nbCol;
  std::vector<int> ListRow;
  MyMatrix<T> TheMatWork;
  MyMatrix<T> eEquivMat;

public:
  RecSolutionIntMat(MyMatrix<T> const &TheMat) {
    static_assert(is_euclidean_domain<T>::value,
                  "Requires T to be an Euclidean domain in "
                  "ComputeCanonicalFormFastReduction");
    using Treal = typename underlying_totally_ordered_ring<T>::real_type;
    int nbDiff;
    nbRow = TheMat.rows();
    nbCol = TheMat.cols();
    ListRow = std::vector<int>(nbCol);
    eEquivMat = IdentityMat<T>(nbRow);
    TheMatWork = TheMat;
#ifdef SANITY_CHECK_MATRIX_INT
    if (nbRow == 0) {
      std::cerr << "Need to write the code here\n";
      throw TerminalException{1};
    }
#endif
    std::vector<int> VectStatus(nbRow, 1);
    for (int i = 0; i < nbCol; i++) {
      int iVectFound = -1;
      while (true) {
        bool IsFirst = true;
        Treal MinValue(0);
        nbDiff = 0;
        for (int iVect = 0; iVect < nbRow; iVect++) {
          if (VectStatus[iVect] == 1) {
            T prov1 = TheMatWork(iVect, i);
            Treal eNorm = T_NormGen(prov1);
            if (prov1 != 0) {
              nbDiff++;
              if (IsFirst) {
                IsFirst = false;
                MinValue = eNorm;
                iVectFound = iVect;
              } else {
                if (eNorm < MinValue) {
                  MinValue = eNorm;
                  iVectFound = iVect;
                }
              }
            }
          }
        }
        if (nbDiff == 1 || nbDiff == 0) {
          break;
        }
#ifdef SANITY_CHECK_MATRIX_INT
        if (MinValue == 0) {
          std::cerr << "MinValue should not be zero\n";
          throw TerminalException{1};
        }
#endif
        for (int iVect = 0; iVect < nbRow; iVect++)
          if (VectStatus[iVect] == 1 && iVect != iVectFound) {
            T prov1b = TheMatWork(iVectFound, i);
            T prov2 = TheMatWork(iVect, i);
            T TheQ = QuoInt(prov2, prov1b);
            if (TheQ != 0) {
              RowSubMul(TheMatWork, iVect, TheQ, iVectFound);
              RowSubMul(eEquivMat, iVect, TheQ, iVectFound);
            }
          }
      }
      int eVal;
      if (nbDiff == 1) {
        eVal = iVectFound;
#ifdef SANITY_CHECK_MATRIX_INT
        if (iVectFound == -1) {
          std::cerr << "Clear error in the program\n";
          throw TerminalException{1};
        }
#endif
        VectStatus[iVectFound] = 0;
      } else {
        eVal = -1;
      }
      ListRow[i] = eVal;
    }
  }
  bool has_solution_v(MyVector<T> const &TheVect) const {
    MyVector<T> TheVectWork = TheVect;
    for (int i = 0; i < nbCol; i++) {
      int iRow = ListRow[i];
      if (iRow >= 0) {
        T const &prov2 = TheMatWork(iRow, i);
        T TheQ = QuoInt(TheVectWork(i), prov2);
        if (TheQ != 0) {
          for (int j = 0; j < nbCol; j++) {
            SubMul(TheVectWork(j), TheQ, TheMatWork(iRow, j));
          }
        }
      }
      if (TheVectWork(i) != 0) {
        return false;
      }
    }
    return true;
  }
  std::optional<MyVector<T>> get_solution_v(MyVector<T> const &TheVect) const {
    int nbVect = TheMatWork.rows();
    int nbCol = TheMatWork.cols();
    MyVector<T> TheVectWork = TheVect;
    MyVector<T> eSol = ZeroVector<T>(nbVect);
    for (int i = 0; i < nbCol; i++) {
      int iRow = ListRow[i];
      if (iRow >= 0) {
        T const &prov2 = TheMatWork(iRow, i);
        T TheQ = QuoInt(TheVectWork(i), prov2);
        if (TheQ != 0) {
          for (int j = 0; j < nbCol; j++) {
            SubMul(TheVectWork(j), TheQ, TheMatWork(iRow, j));
          }
          for (int iVect = 0; iVect < nbVect; iVect++) {
            AddMul(eSol(iVect), TheQ, eEquivMat(iRow, iVect));
          }
        }
      }
      if (TheVectWork(i) != 0) {
        return {};
      }
    }
    return eSol;
  }
  std::optional<MyMatrix<T>> get_solution_m(MyMatrix<T> const &TheMat) const {
    int n_row = TheMat.rows();
    MyMatrix<T> RetMat(n_row, nbRow);
    for (int i = 0; i < n_row; i++) {
      MyVector<T> V = GetMatrixRow(TheMat, i);
      std::optional<MyVector<T>> opt = get_solution_v(V);
      if (!opt)
        return {};
      AssignMatrixRow(RetMat, i, *opt);
    }
    return RetMat;
  }
  bool is_containing_m(MyMatrix<T> const &TheMat) const {
    int n_row = TheMat.rows();
    MyVector<T> V(nbCol);
    for (int i_row = 0; i_row < n_row; i_row++) {
      for (int i_col = 0; i_col < nbCol; i_col++) {
        V(i_col) = TheMat(i_row, i_col);
      }
      bool test = has_solution_v(V);
      if (!test) {
        return false;
      }
    }
    return true;
  }
};

template <typename T> struct BasisReduction {
  MyMatrix<T> TheBasisReduced;
  MyMatrix<T> Pmat;
  std::vector<int> IdxVector;
  MyMatrix<T> TheBasisReord;
};

// We need TheBasis to be of full rank.
// This code is for the Copositivity.
//
// Following operation is done on the matrix
// The matrix TheBasis is transformed by operations
// on the columns in order to diminish the size
// of the coefficients.
//
// Specifically, the matrix TheBasisReord is changed so that
// it is of the form
// (a11 0 ....... 0)
// ( x  a22 0 ... 0)
//     .
//     .
// ( x  .... x  ann)
// We have aII > 0
// This is done in two ways
// Applying an integral matrix to the column
// and then a permutation on the rows.
template <typename T>
BasisReduction<T> ComputeBasisReduction(MyMatrix<T> const &TheBasis) {
  static_assert(
      is_euclidean_domain<T>::value,
      "Requires T to be an Euclidean domain in ComputeBasisReduction");
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  size_t nbCol = TheBasis.cols();
  size_t nbRow = TheBasis.rows();
  std::vector<int> colStat(nbCol, 1);
  std::vector<int> rowStat(nbRow, 1);
  MyMatrix<T> TheBasisReduced = TheBasis;
  MyMatrix<T> Pmat = IdentityMat<T>(nbCol);
  MyMatrix<T> TheBasisReord(nbRow, nbCol);
  std::vector<int> IdxVector;
  size_t miss_val = std::numeric_limits<size_t>::max();
  auto FindMinGCDrow = [&](int const &iRank) -> size_t {
    size_t iRowSearch = miss_val;
    bool IsFirst = true;
    Treal AbsVal = 0;
    for (size_t iRow = 0; iRow < nbRow; iRow++)
      if (rowStat[iRow] == 1) {
        std::vector<T> eRowRed(nbCol - iRank);
        for (size_t iCol = 0; iCol < nbCol - iRank; iCol++) {
          T eVal = TheBasisReduced(iRow, iCol + iRank);
          eRowRed[iCol] = eVal;
        }
        GCD_int<T> eGCD = ComputeGCD_information(eRowRed);
        Treal eNorm = T_NormGen(eGCD.gcd);
        if (IsFirst) {
          IsFirst = false;
          AbsVal = eNorm;
          iRowSearch = iRow;
        } else {
          if (eNorm < AbsVal) {
            AbsVal = eNorm;
            iRowSearch = iRow;
          }
        }
      }
    return iRowSearch;
  };
  auto SingleMultiplicationUpdate = [&](MyMatrix<T> const &PartMat) -> void {
    Pmat = Pmat * PartMat;
    TheBasisReduced = TheBasisReduced * PartMat;
  };
  auto UpdateMatrices = [&](size_t const &iRank,
                            size_t const &iRowSearch) -> void {
    rowStat[iRowSearch] = 0;
    IdxVector.push_back(iRowSearch);
    std::vector<T> eRowRed(nbCol - iRank);
    for (size_t iCol = 0; iCol < nbCol - iRank; iCol++)
      eRowRed[iCol] = TheBasisReduced(iRowSearch, iCol + iRank);
    GCD_int<T> eGCD = ComputeGCD_information(eRowRed);
    MyMatrix<T> PartMat = IdentityMat<T>(nbCol);
    for (size_t iCol = iRank; iCol < nbCol; iCol++)
      for (size_t iRow = iRank; iRow < nbCol; iRow++)
        PartMat(iRow, iCol) = eGCD.Pmat(iRow - iRank, iCol - iRank);

    SingleMultiplicationUpdate(PartMat);
    for (size_t iCol = 0; iCol < iRank; iCol++) {
      T a = TheBasisReduced(iRowSearch, iCol);
      T b = TheBasisReduced(iRowSearch, iRank);
      T q = QuoInt(a, b);
      MyMatrix<T> PartMatB = IdentityMat<T>(nbCol);
      PartMatB(iRank, iCol) = -q;
      SingleMultiplicationUpdate(PartMatB);
    }
    if (TheBasisReduced(iRowSearch, iRank) < 0) {
      MyMatrix<T> PartMatC = IdentityMat<T>(nbCol);
      PartMatC(iRank, iRank) = -1;
      SingleMultiplicationUpdate(PartMatC);
    }
    TheBasisReord.row(iRank) = TheBasisReduced.row(iRowSearch);
  };
  size_t TheRank = std::min(nbCol, nbRow);
  for (size_t iRank = 0; iRank < TheRank; iRank++) {
    size_t iRowSearch = FindMinGCDrow(iRank);
    UpdateMatrices(iRank, iRowSearch);
  }
  BasisReduction<T> eRed{TheBasisReduced, Pmat, IdxVector, TheBasisReord};
  return eRed;
}

struct AffineBasisResult {
  bool result;
  std::vector<int> ListIdx;
};

// Given a family of points EXT, find a subset (v1, ...., vN) of EXT
// such that for every point of v of EXT there exist lambda1, ..., lambdaN in T
// with v=lambda1 v1 + .... + lambdaN vN
// This may not exist
template <typename T>
AffineBasisResult Kernel_ComputeAffineBasis(MyMatrix<T> const &EXT) {
  static_assert(is_ring_field<T>::value,
                "Requires T to have inverses in Kernel_ComputeAffineBasis");
  size_t nbRow = EXT.rows();
  size_t nbCol = EXT.cols();
  size_t n = nbCol;
  MyMatrix<T> ListExp = ZeroMatrix<T>(nbRow, nbCol);
  MyMatrix<T> EXTwork = EXT;
  std::vector<int> RowStatus(nbRow, 0);
  std::vector<int> ColumnStatus(nbCol, 1);
#ifdef DEBUG_MATRIX_INT
  std::cerr << "Starting Kernel_ComputeAffineBasis\n";
#endif
  MyVector<T> V1(nbCol);
  MyVector<T> V2(nbCol);
  MyVector<T> eExpr(nbCol);
  size_t miss_val = std::numeric_limits<size_t>::max();
  auto fInsertValue = [&](size_t const &idx, int const &iVect) -> bool {
    size_t eCol = miss_val;
    for (size_t iCol = 0; iCol < nbCol; iCol++)
      if (eCol == miss_val && EXTwork(iVect, iCol) != 0 &&
          ColumnStatus[iCol] == 1)
        eCol = iCol;
#ifdef SANITY_CHECK_MATRIX_INT
    if (eCol == miss_val) {
      std::cerr << "This should not be selected\n";
      std::cerr << "nbCol=" << nbCol << "\n";
      for (size_t iCol = 0; iCol < nbCol; iCol++) {
        std::cerr << " iCol=" << iCol << " stat=" << ColumnStatus[iCol]
                  << " val=" << EXTwork(iVect, iCol) << "\n";
      }
      throw TerminalException{1};
    }
#endif
    V1 = EXTwork.row(iVect);
#ifdef DEBUG_MATRIX_INT
    std::cerr << "V1 rows=" << V1.rows() << " cols=" << V1.cols() << "\n";
#endif
    ListExp(iVect, idx) = 1;
    for (size_t iRow = 0; iRow < nbRow; iRow++)
      if (RowStatus[iRow] == 0) {
        V2 = EXTwork.row(iRow);
        bool test = IsVectorMultiple(V1, V2);
        if (test) {
          T eQuot = V2(eCol) / V1(eCol);
          eExpr = ListExp.row(iRow) - eQuot * ListExp.row(iVect);
          for (size_t iCol = 0; iCol < nbCol; iCol++)
            if (!IsInteger(eExpr(iCol)))
              return false;
        }
      }
    ColumnStatus[eCol] = 0;
    RowStatus[iVect] = 1;
    for (size_t iRow = 0; iRow < nbRow; iRow++)
      if (RowStatus[iRow] == 0) {
        V2 = EXTwork.row(iRow);
        T eQuot = V2(eCol) / V1(eCol);
        ListExp.row(iRow) = ListExp.row(iRow) - eQuot * ListExp.row(iVect);
        EXTwork.row(iRow) = EXTwork.row(iRow) - eQuot * EXTwork.row(iVect);
        V2 = EXTwork.row(iRow);
        bool IsZero = IsZeroVector(V2);
        if (IsZero)
          RowStatus[iRow] = 1;
      }
#ifdef DEBUG_MATRIX_INT
    size_t nbFinished = 0;
    for (size_t iRow = 0; iRow < nbRow; iRow++)
      if (RowStatus[iRow] == 1)
        nbFinished++;
    std::cerr << "nbFinished=" << nbFinished << "\n";
#endif
    return true;
  };
  int nbIter = 1000;
  std::vector<int> ListIdx(n);
  std::vector<int> UsedNumber(nbRow, 0);
  auto GetRandomNumber = [&]() -> int {
    for (int iter = 0; iter < nbIter; iter++) {
      // An index in [0, nbRow), as int for the -1 sentinel of the callers.
      int eVal = static_cast<int>(random_index(nbRow));
      if (UsedNumber[eVal] == 0 && RowStatus[eVal] == 0)
        return eVal;
    }
    return -1;
  };
  auto SetLocallyCorrectIndex = [&](size_t const &idx) -> int {
    for (int iter = 0; iter < nbIter; iter++) {
      int eVal = GetRandomNumber();
      if (eVal == -1)
        return -1;
      bool res = fInsertValue(idx, eVal);
      UsedNumber[eVal] = 1;
      if (res) {
        ListIdx[idx] = eVal;
        return 0;
      }
    }
    return -1;
  };
  for (size_t i = 0; i < n; i++) {
#ifdef DEBUG_MATRIX_INT
    std::cerr << "i=" << i << "\n";
#endif
    int eVal = SetLocallyCorrectIndex(i);
    if (eVal == -1)
      return {false, {}};
  }
  return {true, std::move(ListIdx)};
}

template <typename T> MyMatrix<T> RandomUnimodularMatrix(int const &n) {
  MyMatrix<T> RetMat = IdentityMat<T>(n);
  int n_iter = 3 * n;
  for (int iter = 0; iter < n_iter; iter++) {
    MyMatrix<T> eMat = IdentityMat<T>(n);
    int idx1 = random_int(0, n - 1);
    int idx2 = random_int(0, n - 1);
    if (idx1 != idx2) {
      int pivot = random_int(-10, 10);
      eMat(idx1, idx2) = pivot;
    }
    RetMat = eMat * RetMat;
  }
  return RetMat;
}

template <typename T>
AffineBasisResult ComputeAffineBasis(MyMatrix<T> const &EXT) {
  int nbIter = 1000;
  for (int iter = 0; iter < nbIter; iter++) {
    AffineBasisResult eAffRes = Kernel_ComputeAffineBasis(EXT);
    if (eAffRes.result)
      return eAffRes;
  }
  return {false, {}};
}

// Compute the translation classes.
// Two classes eV and fV are equivalent if there exists a vector w integer such
// that eV - fV = w M that is we need to compute (eV - fV) M^(-1)
// Equivalently, eV M^(-1) and fV M^(-1) have the same fractional parts, which
// is the key under which the classes are stored: a membership test is then a
// hash lookup and not a comparison with every class found so far, which made
// the enumeration quadratic in the index (11.6 s for an index of 512 in
// dimension 26). The classes and their order are those of the comparison.
template <typename T, typename Tout>
std::vector<MyVector<Tout>>
Kernel_ComputeTranslationClasses(MyMatrix<T> const &M) {
  int n = M.rows();
  MyMatrix<T> eInv = Inverse(M);
  std::vector<MyVector<Tout>> ListClasses;
  std::vector<uint8_t> ListStatus;
  std::unordered_set<MyVector<T>> SetKeys;
  auto GetKey = [&](MyVector<Tout> const &eV) -> MyVector<T> {
    MyVector<T> eKey(n);
    for (int i = 0; i < n; i++) {
      T eVal(0);
      for (int j = 0; j < n; j++)
        eVal += UniversalScalarConversion<T, Tout>(eV(j)) * eInv(j, i);
      eKey(i) = eVal - UniversalFloorScalarInteger<T, T>(eVal);
    }
    return eKey;
  };
  auto FuncInsert = [&](MyVector<Tout> const &eV) -> void {
    if (!SetKeys.insert(GetKey(eV)).second)
      return;
    ListClasses.push_back(eV);
    ListStatus.push_back(1);
  };
  MyVector<Tout> zerV = ZeroVector<Tout>(n);
  FuncInsert(zerV);
  while (true) {
    bool IsFinished = true;
    size_t nbClass = ListClasses.size();
    for (size_t iClass = 0; iClass < nbClass; iClass++) {
      if (ListStatus[iClass] == 1) {
        ListStatus[iClass] = 0;
        IsFinished = false;
        MyVector<Tout> eClass = ListClasses[iClass];
        for (int i = 0; i < n; i++) {
          MyVector<Tout> fClass = eClass;
          fClass[i] += Tout(1);
          FuncInsert(fClass);
        }
      }
    }
    if (IsFinished)
      break;
  }
#ifdef SANITY_CHECK_MATRIX_INT
  T det = T_abs(DeterminantMat(M));
  T n_class = UniversalScalarConversion<T, uint64_t>(
      static_cast<uint64_t>(ListClasses.size()));
  if (det != n_class) {
    std::cerr << "The determinant det=" << det
              << " does not coincide with the number of classes =" << n_class
              << "\n";
    std::cerr << "This ought to be considered a bug\n";
    throw TerminalException{1};
  }
#endif
  return ListClasses;
}

template <typename T, typename Tout>
requires is_ring_field<T>::value
inline std::vector<MyVector<Tout>> ComputeTranslationClasses(
    MyMatrix<T> const &Input) {
  return Kernel_ComputeTranslationClasses<T, Tout>(Input);
}

template <typename T, typename Tout>
requires (!is_ring_field<T>::value)
inline std::vector<MyVector<Tout>> ComputeTranslationClasses(
    MyMatrix<T> const &Input) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> Input_field = UniversalMatrixConversion<Tfield, T>(Input);
  return Kernel_ComputeTranslationClasses<Tfield, Tout>(Input_field);
}

template <typename T>
std::vector<size_t> GetActionOnClasses(std::vector<MyVector<T>> const &l_v,
                                       MyMatrix<T> const &Transform,
                                       MyMatrix<T> const &M) {
  MyMatrix<T> eInv = Inverse(M);
  int n = M.rows();
  auto IsEquivalent = [&](MyVector<T> const &eV,
                          MyVector<T> const &fV) -> bool {
    MyVector<T> diff = eV - fV;
    for (int i = 0; i < n; i++) {
      T eVal(0);
      for (int j = 0; j < n; j++)
        eVal += diff(j) * eInv(j, i);
      if (!IsInteger(eVal))
        return false;
    }
    return true;
  };
  size_t len = l_v.size();
  auto get_position = [&](MyVector<T> const &eV) -> size_t {
    for (size_t i = 0; i < len; i++)
      if (IsEquivalent(eV, l_v[i]))
        return i;
    std::cerr << "Failed to find\n";
    throw TerminalException{1};
  };
  std::vector<size_t> V(len);
  for (size_t i = 0; i < len; i++) {
    MyVector<T> eV_img = Transform.transpose() * l_v[i];
    V[i] = get_position(eV_img);
  }
  return V;
}

// Given a family of vector v1, ....., vN
// Find an integral family of vector w1, ...., wR
// such that all vi are expressed integrally in term of wi
// and uniquely.
// This always exist as opposed to affine basis.
//
// As it happens, the algorithms works canonically.
// That is if you replace the family of vectors V by VP
// for some invertible P then we have
// Zbasis(VP) = Zbasis(V) P
// But of course this depends on the ordering of the operations.
//
template <typename T>
MyMatrix<T> GetZbasis_Kernel(MyMatrix<T> const &ListElement) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in GetZbasis");
  using Treal = typename underlying_totally_ordered_ring<T>::real_type;
  int TheDim = ListElement.cols();
  MyMatrix<T> ListEqua;
  MyMatrix<T> InvMatrix;
  MyMatrix<T> InvMatrixTr;
  MyMatrix<T> TheBasis;
  std::vector<int> eSet;
  auto fGetOneBasis = [&](MyVector<T> const &eSol) -> MyMatrix<T> {
    int DimLoc = TheBasis.rows();
    MyMatrix<T> TheRedMat = ZeroMatrix<T>(DimLoc + 1, DimLoc);
    for (int i = 0; i < DimLoc; i++)
      TheRedMat(i, i) = 1;
    for (int i = 0; i < DimLoc; i++)
      TheRedMat(DimLoc, i) = eSol(i);
    MyMatrix<T> NSP = NullspaceIntMat(TheRedMat);
#ifdef SANITY_CHECK_MATRIX_INT
    if (NSP.rows() != 1) {
      std::cerr << "|NSP|=" << NSP.rows() << " when it should be 1\n";
      std::cerr << "TheRedMat:\n";
      WriteMatrix(std::cerr, TheRedMat);
      std::cerr << "TheRedMat:\n";
      WriteMatrix(std::cerr, NSP);
      std::cerr << "Inconsistency that needs to be corrected\n";
      throw TerminalException{1};
    }
#endif
    MyVector<T> eVect_pre = GetMatrixRow(NSP, 0);
    MyVector<T> eVect = CanonicalizeVectorToInvertible(eVect_pre);
    int n2 = DimLoc + 1;
    while (true) {
      std::vector<int> ListIdxZ;
      std::vector<int> ListIdxNZ;
      for (int i = 0; i < n2; i++) {
        if (eVect(i) == 0) {
          ListIdxZ.push_back(i);
        } else {
          ListIdxNZ.push_back(i);
        }
      }
      if (ListIdxNZ.size() == 1)
        return SelectRow(TheRedMat, ListIdxZ);
      std::vector<int> AbsList;
      bool IsFirst = true;
      int ThePivot = -1;
      Treal TheMin(-1);
      for (auto &eVal : ListIdxNZ) {
        T eVal_T = eVect(eVal);
        Treal eAbs = T_NormGen(eVal_T);
        if (IsFirst) {
          TheMin = eAbs;
          ThePivot = eVal;
        } else {
          if (eAbs < TheMin) {
            TheMin = eAbs;
            ThePivot = eVal;
          }
        }
        IsFirst = false;
      }
      for (int iCol = 0; iCol < n2; iCol++)
        if (iCol != ThePivot) {
          T TheQ = QuoInt(eVect(iCol), eVect(ThePivot));
          if (TheQ != 0) {
            RowAddMul(TheRedMat, ThePivot, TheQ, iCol);
            SubMul(eVect(iCol), TheQ, eVect(ThePivot));
          }
        }
    }
  };
  auto fComputeSpeed = [&]() -> void {
    int dimSpace = TheBasis.rows();
    if (dimSpace == 0) {
      ListEqua = IdentityMat<T>(TheDim);
      eSet = {};
    } else {
      ListEqua = NullspaceTrMat(TheBasis);
      eSet = ColumnReductionSet(TheBasis);
      InvMatrix = Inverse(SelectColumn(TheBasis, eSet));
      InvMatrixTr = InvMatrix.transpose();
    }
  };
  auto IsInSpace = [&](MyVector<T> const &eElt) -> bool {
    int nbEqua = ListEqua.rows();
    for (int iEqua = 0; iEqua < nbEqua; iEqua++) {
      T eSum(0);
      for (int i = 0; i < TheDim; i++)
        AddMul(eSum, ListEqua(iEqua, i), eElt(i));
      if (eSum != 0)
        return false;
    }
    return true;
  };
  auto fInsert = [&](MyVector<T> const &eElt) -> void {
    bool test = IsInSpace(eElt);
    if (!test) {
      TheBasis = ConcatenateMatVec(TheBasis, eElt);
      fComputeSpeed();
    } else {
      if (TheBasis.rows() == 0)
        return;
      MyVector<T> eEltRed = SelectColumnVector(eElt, eSet);
      MyVector<T> eSol = InvMatrixTr * eEltRed;
      if (IsIntegralVector(eSol))
        return;
      MyMatrix<T> NewBasis = fGetOneBasis(eSol);
      TheBasis = NewBasis * TheBasis;
      fComputeSpeed();
    }
  };
  fComputeSpeed();
  int nbElt = ListElement.rows();
  for (int iElt = 0; iElt < nbElt; iElt++) {
    MyVector<T> eElt = GetMatrixRow(ListElement, iElt);
    fInsert(eElt);
  }

  // That check is just too expensive. Skipping it.
#ifdef SANITY_CHECK_MATRIX_INT_EXTENSIVE
  std::cerr << "Before SANITY_CHECK_MATRIX_INT_EXTENSIVE of GetZbasis\n";
  int DimSpace = TheBasis.rows();
  for (int iBas = 0; iBas < DimSpace; iBas++) {
    MyVector<T> eLine = GetMatrixRow(TheBasis, iBas);
    std::optional<MyVector<T>> opt = SolutionIntMat(ListElement, eLine);
    if (!opt) {
      std::cerr << "Error in GetZbasis 1\n";
      throw TerminalException{1};
    }
  }
  for (int iElt = 0; iElt < nbElt; iElt++) {
    MyVector<T> eElt = GetMatrixRow(ListElement, iElt);
    std::optional<MyVector<T>> opt = SolutionIntMat(TheBasis, eElt);
    if (!opt) {
      std::cerr << "Error in GetZbasis 2\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "After SANITY_CHECK_MATRIX_INT_EXTENSIVE of GetZbasis\n";
#endif
  return TheBasis;
}
// The kernel works with fractional coordinates (the inverse of the
// selected basis columns and the integrality test on the solutions), so
// a field is required. A euclidean ring goes through the overlying
// field: the resulting basis of the lattice is integral, so the
// conversion back is exact.
//
// This is the equivariant entry point: the kernel only ever works with
// the coordinates relative to the current basis, never with the ambient
// ones, so Zbasis(V P) = Zbasis(V) P for an invertible P. GetZbasis is
// much faster but does not have that property.
template <typename T>
requires is_ring_field<T>::value
inline MyMatrix<T> GetZbasis_Equivariant(MyMatrix<T> const &ListElement) {
  return GetZbasis_Kernel(ListElement);
}

template <typename T>
requires (!is_ring_field<T>::value)
inline MyMatrix<T> GetZbasis_Equivariant(MyMatrix<T> const &ListElement) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> ListElementF =
      UniversalMatrixConversion<Tfield, T>(ListElement);
  MyMatrix<Tfield> TheBasisF = GetZbasis_Kernel(ListElementF);
  return UniversalMatrixConversion<T, Tfield>(TheBasisF);
}

/*
  ---- The Hermite algorithm for the Z-basis ----

  The rows of the row Hermite normal form of ListElement are, by the
  definition of the form, a triangular Z-basis of the lattice they
  generate, so the whole of GetZbasis is one Hermite normal form.
  Computing it by the general purpose kernel would be wasteful: the
  families met in practice have far more rows than columns (families of
  short vectors, vertex sets) and are massively redundant, most of the
  rows landing in the lattice generated by the previous ones. So the form
  is built by insertion, one row at a time, into the triangular basis:
  ---- the basis is kept in Hermite form (increasing pivot columns,
       positive pivots, entries above a pivot reduced modulo it), so the
       reduction of an incoming vector against it is the triangular
       back-substitution and costs O(n^2) with no fraction anywhere;
  ---- a vector reducing to zero lies in the lattice and is dropped, which
       is the case of almost every row once the basis has stabilized;
  ---- a vector reducing to something nonzero either extends the rank or
       refines the lattice, in which case the basis absorbs it by the xgcd
       row operation and is renormalized. That happens at most
       rank + log_2(index) times over the whole run.

  The coefficient growth is handled the way the modulo-D Hermite normal
  form handles it (see HermiteNormalFormModD_or_none): once the rank is
  full the determinant D of the basis satisfies D Z^n contained in the
  lattice, so an incoming vector is reduced modulo D before anything else
  and every entry in play stays below D. The renormalization keeps the
  basis itself reduced, that is canonical, so nothing accumulates from one
  insertion to the next. When D reaches 1 the lattice is Z^n and the
  remaining rows cannot teach us anything: the loop stops.

  Compared to GetZbasis_Kernel, which maintains the equations of the span
  and the inverse of the basis over the overlying field and tests the
  membership by an integrality test on the rational coordinates, this
  stays over the ring: no matrix inversion, no nullspace, no fraction.

  The one property of GetZbasis_Kernel that is NOT shared is the
  equivariance Zbasis(V P) = Zbasis(V) P: the Hermite form is canonical
  for the lattice but it is attached to the ambient coordinates, whereas
  the kernel only ever works with the coordinates relative to the current
  basis. A caller needing the equivariance must call
  GetZbasis_Equivariant.
 */
template <typename T> struct ZbasisHermiteRec {
  // The rows of the Hermite basis and their pivot columns.
  std::vector<MyVector<T>> TheBasis;
  std::vector<int> ListPivot;
  // The rows of the input that changed the lattice when inserted. They
  // generate the same lattice as the whole family, the other ones being
  // in the lattice of the rows preceding them.
  std::vector<int> ListRowChange;
  // The subfamily of those that increased the rank. They are linearly
  // independent and span the same space as the whole family.
  std::vector<int> ListRowRank;
};

template <typename T>
ZbasisHermiteRec<T>
GetZbasis_Hermite_Incremental(MyMatrix<T> const &ListElement) {
  static_assert(is_euclidean_domain<T>::value,
                "Requires T to be an Euclidean domain in GetZbasis_Hermite");
  int nbRow = ListElement.rows();
  int n = ListElement.cols();
  ZbasisHermiteRec<T> rec;
  std::vector<MyVector<T>> &TheBasis = rec.TheBasis;
  std::vector<int> &ListPivot = rec.ListPivot;
  // The determinant of the basis once the rank is full, zero before that.
  // It is the modulus of the reduction of the incoming vectors.
  T TheDet(0);
  MyVector<T> v(n);
  // Restores the Hermite form: positive pivots and the entries above a
  // pivot reduced modulo it. Only called when the lattice has changed.
  auto f_normalize = [&]() -> void {
    int r = TheBasis.size();
    for (int k = 0; k < r; k++) {
      int const &pivcol = ListPivot[k];
      T eCanUnit = CanonicalizationUnit(TheBasis[k](pivcol));
      if (eCanUnit != 1) {
        for (int j = pivcol; j < n; j++) {
          TheBasis[k](j) *= eCanUnit;
        }
      }
      T const &ThePivot = TheBasis[k](pivcol);
      for (int i = 0; i < k; i++) {
        T TheQ = QuoInt(TheBasis[i](pivcol), ThePivot);
        if (TheQ != 0) {
          for (int j = pivcol; j < n; j++) {
            SubMul(TheBasis[i](j), TheQ, TheBasis[k](j));
          }
        }
      }
    }
    if (r == n) {
      TheDet = T(1);
      for (int k = 0; k < n; k++) {
        TheDet *= TheBasis[k](k);
      }
    }
  };
  auto f_insert = [&](int const &iRow) -> void {
    int r = TheBasis.size();
    if (TheDet != 0) {
      // D Z^n is contained in the lattice: the reduction modulo D changes
      // neither the lattice nor the membership and bounds the entries.
      bool IsZero = true;
      for (int j = 0; j < n; j++) {
        v(j) = ResInt(ListElement(iRow, j), TheDet);
        if (v(j) != 0) {
          IsZero = false;
        }
      }
      if (IsZero) {
        return;
      }
    } else {
      for (int j = 0; j < n; j++) {
        v(j) = ListElement(iRow, j);
      }
    }
    bool HasChanged = false;
    int k = 0;
    for (int j = 0; j < n; j++) {
      if (k < r && ListPivot[k] == j) {
        if (v(j) != 0) {
          T const &a = TheBasis[k](j);
          T const &b = v(j);
          T TheRes = ResInt(b, a);
          if (TheRes == 0) {
            // The pivot divides the entry: a plain reduction, the lattice
            // is unchanged.
            T TheQ = b / a;
            for (int u = j; u < n; u++) {
              SubMul(v(u), TheQ, TheBasis[k](u));
            }
          } else {
            // The unimodular [[x, y], [-b/g, a/g]] with g = x a + y b
            // replaces the pair (basis row, v) by (a row of pivot g, a row
            // with a zero in column j).
            PairGCD_dot<T> pg = ComputePairGcdDot(a, b);
            T ag = a / pg.gcd;
            T bg = b / pg.gcd;
            for (int u = j; u < n; u++) {
              T vt = TheBasis[k](u);
              T vr = v(u);
              TheBasis[k](u) = pg.a * vt + pg.b * vr;
              v(u) = ag * vr - bg * vt;
            }
            HasChanged = true;
          }
        }
        k++;
        continue;
      }
      if (v(j) != 0) {
        // A pivot in a column that had none: the rank increases and v
        // enters the basis at the position dictated by its pivot column.
        TheBasis.insert(TheBasis.begin() + k, v);
        ListPivot.insert(ListPivot.begin() + k, j);
        HasChanged = true;
        rec.ListRowRank.push_back(iRow);
        break;
      }
    }
    if (HasChanged) {
      rec.ListRowChange.push_back(iRow);
      f_normalize();
    }
  };
  for (int iRow = 0; iRow < nbRow; iRow++) {
    f_insert(iRow);
    if (TheDet == 1) {
      // The lattice is Z^n, no further row can refine it.
      break;
    }
  }
  return rec;
}

/*
  The Hermite basis is the right answer only when the family has full rank.
  A lattice L of rank r < n meets a set S of r columns of Z^n on which it
  projects injectively, but in a sublattice of index typically enormous, and
  the Hermite form pays for the reduction of its pivot entries by entries in
  the other columns of the size of the r x r minors of the family: hundreds
  of digits where the input has two. The canonicity of the form makes this
  unavoidable, so a well conditioned basis has to be built elsewhere.

  Elsewhere is the coordinates relative to r linearly independent rows R of
  the family. There the lattice of the coordinates Lc contains Z^r (the rows
  of R are in L) with index I = [L : L(R)], so its Hermite basis C has a
  diagonal in (0, 1] and off-diagonal entries in [0, 1): the returned basis
  C R is bounded by r times the largest entry of the input, which is the
  order of magnitude GetZbasis_Kernel achieves as well.

  Lc is reached over the ring: with A = R_S and (adj A, det A) the adjugate
  pair, a row v of the family (always in the span of R) has coordinates
  v_S A^{-1}, so w(v) = v_S adj(A) = det(A) v_S A^{-1} is integral and the
  w(v) generate det(A) Lc. That one is of full rank r -- it contains
  det(A) Z^r since w of a row of R is det(A) e_i -- so the incremental
  algorithm applies to it, and dividing by det(A) at the end (the exact
  division of the integral C R = (Hw R) / det A) comes back.

  Only the rows that changed the lattice are mapped: the others were in the
  lattice generated by their predecessors, so they are in the lattice
  generated by that subfamily as well and bring nothing. There are at most
  rank + log_2(index) of them, so this second phase is over a handful of
  vectors whatever the size of the family.
 */
template <typename T>
MyMatrix<T> GetZbasis_Hermite_Deficient(MyMatrix<T> const &ListElement,
                                        ZbasisHermiteRec<T> const &rec) {
  int n = ListElement.cols();
  int r = rec.TheBasis.size();
  int nbChange = rec.ListRowChange.size();
  // A = R_S, the r independent rows restricted to the r pivot columns. It
  // is invertible: the projection on the pivot columns is injective on the
  // span of the family (the Hermite basis is triangular there) and R is a
  // basis of that span.
  MyMatrix<T> A(r, r);
  for (int i = 0; i < r; i++) {
    for (int j = 0; j < r; j++) {
      A(i, j) = ListElement(rec.ListRowRank[i], rec.ListPivot[j]);
    }
  }
  std::pair<MyMatrix<T>, T> pair_adj = AdjugateDeterminant(A);
  MyMatrix<T> const &adjA = pair_adj.first;
  T const &detA = pair_adj.second;
  // The scaled coordinates w(v) = v_S adj(A) of the rows that matter.
  MyMatrix<T> W(nbChange, r);
  for (int i = 0; i < nbChange; i++) {
    int const &iRow = rec.ListRowChange[i];
    for (int j = 0; j < r; j++) {
      T eSum(0);
      for (int k = 0; k < r; k++) {
        AddMul(eSum, ListElement(iRow, rec.ListPivot[k]), adjA(k, j));
      }
      W(i, j) = eSum;
    }
  }
  ZbasisHermiteRec<T> rec_w = GetZbasis_Hermite_Incremental(W);
#ifdef SANITY_CHECK_MATRIX_INT
  if (static_cast<int>(rec_w.TheBasis.size()) != r) {
    std::cerr << "GetZbasis_Hermite_Deficient: the scaled coordinates should "
                 "have full rank "
              << r << " and not " << rec_w.TheBasis.size() << "\n";
    throw TerminalException{1};
  }
#endif
  // The basis is (Hw R) / det(A): Hw = det(A) C with C the Hermite basis of
  // the coordinate lattice, and C R is integral by construction.
  MyMatrix<T> RetBasis(r, n);
  for (int i = 0; i < r; i++) {
    for (int j = 0; j < n; j++) {
      T eSum(0);
      for (int k = 0; k < r; k++) {
        AddMul(eSum, rec_w.TheBasis[i](k), ListElement(rec.ListRowRank[k], j));
      }
#ifdef SANITY_CHECK_MATRIX_INT
      if (ResInt(eSum, detA) != 0) {
        std::cerr << "GetZbasis_Hermite_Deficient: the division by det(A) "
                     "should be exact\n";
        throw TerminalException{1};
      }
#endif
      RetBasis(i, j) = eSum / detA;
    }
  }
  return RetBasis;
}

template <typename T>
MyMatrix<T> GetZbasis_Hermite(MyMatrix<T> const &ListElement) {
  int n = ListElement.cols();
  ZbasisHermiteRec<T> rec = GetZbasis_Hermite_Incremental(ListElement);
  int r = rec.TheBasis.size();
  MyMatrix<T> RetBasis(r, n);
  if (r == n || r == 0) {
    for (int k = 0; k < r; k++) {
      AssignMatrixRow(RetBasis, k, rec.TheBasis[k]);
    }
  } else {
    RetBasis = GetZbasis_Hermite_Deficient(ListElement, rec);
  }
#ifdef SANITY_CHECK_MATRIX_INT_EXTENSIVE
  std::cerr << "Before SANITY_CHECK_MATRIX_INT_EXTENSIVE of "
               "GetZbasis_Hermite\n";
  int nbRow = ListElement.rows();
  for (int iRow = 0; iRow < nbRow; iRow++) {
    MyVector<T> eElt = GetMatrixRow(ListElement, iRow);
    std::optional<MyVector<T>> opt = SolutionIntMat(RetBasis, eElt);
    if (!opt) {
      std::cerr << "Error in GetZbasis_Hermite: the row " << iRow
                << " is not in the computed lattice\n";
      throw TerminalException{1};
    }
  }
  for (int k = 0; k < r; k++) {
    MyVector<T> eBas = GetMatrixRow(RetBasis, k);
    std::optional<MyVector<T>> opt = SolutionIntMat(ListElement, eBas);
    if (!opt) {
      std::cerr << "Error in GetZbasis_Hermite: the basis vector " << k
                << " is not in the lattice of the family\n";
      throw TerminalException{1};
    }
  }
  std::cerr << "After SANITY_CHECK_MATRIX_INT_EXTENSIVE of GetZbasis_Hermite\n";
#endif
  return RetBasis;
}

// The Hermite algorithm works over the ring, so an integer type goes
// straight in. A rational one is first scaled to the ring by a single
// multiplier: the lattice is scaled along with the family, so dividing
// the computed basis back by the multiplier is exact and lands on the
// basis of the original lattice. A type that is neither (a finite field,
// say) keeps the generic kernel.
template <typename T>
inline MyMatrix<T> GetZbasis(MyMatrix<T> const &ListElement) {
  if constexpr (is_implementation_of_Z<T>::value) {
    return GetZbasis_Hermite(ListElement);
  } else if constexpr (is_implementation_of_Q<T>::value) {
    using Tring = typename underlying_ring<T>::ring_type;
    FractionMatrixRing<T> frr = RemoveFractionMatrixPlusCoeffRing(ListElement);
    MyMatrix<Tring> BasisRing = GetZbasis_Hermite(frr.TheMat);
    MyMatrix<T> Basis = UniversalMatrixConversion<T, Tring>(BasisRing);
    T TheInv = T(1) / frr.TheMult;
    return TheInv * Basis;
  } else {
    return GetZbasis_Equivariant(ListElement);
  }
}

/*
  WRONG IDEA:
  M1 spans a lattice L1
  M2 spans a lattice L2
  We want to find a basis of the lattice L1 cap L2.
  ---
  We have the formula (L1 \cap L2)* = L1* + L2*
  This allows to apply the GetZbasis function

  CORRECT SOLUTION:
  write the equation system:
  sum_i lambda_i v^1_i = sum_j mu_j v^2_j
  with lambda and mu integer and deduce from there.
  ---
  This solution works even if the lattices are not full
  dimensional. But this requires a little bit of additional processing.
 */
template <typename T>
MyMatrix<T> IntersectionLattice(MyMatrix<T> const &M1,
                                MyMatrix<std::type_identity_t<T>> const &M2) {
  int dim1 = M1.rows();
  int dim2 = M2.rows();
  int n = M1.cols();
  if (n != M2.cols()) {
    std::cerr << "The dimension of M1 and M2 should be the same\n";
    throw TerminalException{1};
  }
  MyMatrix<T> M1_M2 = Concatenate(M1, M2);
  MyMatrix<T> NSP = NullspaceIntMat(M1_M2);
  std::vector<int> L(dim1);
  for (int i = 0; i < dim1; i++)
    L[i] = i;
  MyMatrix<T> NSPred = SelectColumn(NSP, L);
  MyMatrix<T> SpannSet = NSPred * M1;
  if (dim1 == n && dim2 == n) {
    if (SpannSet.rows() != n) {
      std::cerr << "The dimension should be exactl n. Bug to be solved\n";
      throw TerminalException{1};
    }
  }
  return SpannSet;
}

template <typename T>
MyMatrix<T> IntersectionLattice_VectorSpace(MyMatrix<T> const &Latt,
                                            MyMatrix<T> const &Space) {
  int n = Latt.rows();
  int n_spa = Space.rows();
  MyMatrix<T> eBasis = ExtendToBasis(Space);
  MyMatrix<T> Latt2 = Latt * Inverse(eBasis);
  std::vector<int> V(n - n_spa);
  for (int i = 0; i < n - n_spa; i++)
    V[i] = i + n_spa;
  MyMatrix<T> Latt3 = SelectColumn(Latt2, V);
  MyMatrix<T> NSP = NullspaceIntMat(Latt3);
#ifdef SANITY_CHECK_MATRIX_INT
  if (!IsIntegralMatrix(NSP)) {
    std::cerr << "NSP should be integral\n";
    throw TerminalException{1};
  }
#endif
  MyMatrix<T> IntBasis = NSP * Latt;
#ifdef SANITY_CHECK_MATRIX_INT
  for (int i_s = 0; i_s < n_spa; i_s++) {
    MyVector<T> v = GetMatrixRow(IntBasis, i_s);
    std::optional<MyVector<T>> opt1 = SolutionIntMat(Latt, v);
    if (!opt1) {
      std::cerr << "The vector should be expressed integrally in terms of the "
                   "lattice\n";
      throw TerminalException{1};
    }
    using Tfield = typename overlying_field<T>::field_type;
    std::optional<MyVector<Tfield>> opt2 = SolutionMat(Space, v);
    if (!opt2) {
      std::cerr
          << "The vector should be expressible in terms of the space\n";
      throw TerminalException{1};
    }
  }
#endif
  return IntBasis;
}

template <typename Tint>
MyMatrix<Tint> SYMPL_ComputeSymplecticBasis(MyMatrix<Tint> const &M) {
  int nb_row = M.rows();
  int n = M.cols() / 2;
  MyMatrix<Tint> Mwork = M;
  MyMatrix<Tint> SympFormMat = ZeroMatrix<Tint>(2 * n, 2 * n);
  for (int i = 0; i < n; i++) {
    SympFormMat(i, n + i) = 1;
    SympFormMat(n + i, i) = -1;
  }
  auto GetInitialVector = [&]() -> MyMatrix<Tint> {
    int pos = 0;
    std::vector<Tint> ListX(2 * n);
    while (true) {
      MyVector<Tint> V = GetMatrixRow(Mwork, pos);
      if (!IsZeroVector(V))
        return CanonicalizeVector(V);
      pos++;
      if (pos == 2 * n)
        break;
    }
    std::cerr << "Failed to find non-zero vector\n";
    throw TerminalException{1};
  };
  auto GetPairVector = [&](MyVector<Tint> const &w1) -> MyVector<Tint> {
    std::vector<Tint> ListScal(nb_row);
    for (int i_row = 0; i_row < nb_row; i_row++) {
      Tint eScal = 0;
      for (int i = 0; i < 2 * n; i++)
        AddMul(eScal, w1(i), Mwork(i_row, i));
      ListScal[i_row] = eScal;
    }
    GCD_int<Tint> eGCD = ComputeGCD_information(ListScal);
    if (T_abs(eGCD.gcd) != 1) {
      std::cerr << "The gcd should be equal to 1\n";
      throw TerminalException{1};
    }
    MyVector<Tint> SumVect = ZeroVector<Tint>(2 * n);
    for (int i_row = 0; i_row < nb_row; i_row++)
      SumVect += GetMatrixRow(Mwork, i_row) * eGCD.Pmat(i_row, 0);
    return SumVect;
  };
  MyMatrix<Tint> CompleteBasis(2 * n, 2 * n);
  for (int i = 0; i < n; i++) {
    MyVector<Tint> w1 = GetInitialVector();
    MyVector<Tint> wN = GetPairVector(w1);
    CompleteBasis.row(i) = w1;
    CompleteBasis.row(n + i) = wN;
    MyVector<Tint> J_w1 = SympFormMat * w1;
    MyVector<Tint> J_wN = SympFormMat * wN;
    for (int i_row = 0; i_row < nb_row; i_row++) {
      MyVector<Tint> eRow = Mwork.row(i_row);
      Tint scal1 = eRow.dot(J_w1);
      Tint scalN = eRow.dot(J_wN);
      MyVector<Tint> NewRow = eRow - scalN * w1 + scal1 * wN;
      Mwork.row(i_row) = NewRow;
    }
  }
  return CompleteBasis;
}

template <typename T>
MyMatrix<T> CanonicalizeOrderedMatrix_Kernel(const MyMatrix<T> &M) {
  static_assert(is_ring_field<T>::value,
                "Requires T to have inverses in Kernel_ComputeAffineBasis");
  MyMatrix<T> Basis = RowReduction(M);
  MyMatrix<T> M1 = M * Inverse(Basis);
  return ScalarCanonicalizationMatrix(M1);
}

template <typename T>
requires is_ring_field<T>::value
inline MyMatrix<T> CanonicalizeOrderedMatrix(MyMatrix<T> const &Input) {
  return CanonicalizeOrderedMatrix_Kernel(Input);
}

/*
  The first maximal set of linearly independent rows of M, by greedy
  division-free elimination: each candidate row is reduced against the
  echelon rows accumulated so far using cross multiplication only, so the
  selection works over a ring and matches the greedy selection of
  TMat_SelectRowCol over the overlying field.

  The reduced rows go through NormalizeVectorContent, which is what keeps the
  entries small: the cross multiplication doubles their size at every echelon
  level, so without it they grow through the whole elimination. That matters
  for every ring that does not reduce on its own, not only the euclidean ones
  -- the reduction used to be open coded here behind is_euclidean_domain,
  which silently did nothing for a ring such as the order Z[x] underlying a
  real algebraic field. Scaling a row by a non-zero scalar changes neither the
  independence nor the pivot column, so the selection is unaffected.
*/
template <typename T>
std::vector<int> SelectIndependentRowsRing(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  std::vector<MyVector<T>> echelon;
  std::vector<int> pivcol;
  std::vector<int> selected;
  for (int iRow = 0; iRow < nbRow; iRow++) {
    MyVector<T> V = GetMatrixRow(M, iRow);
    for (size_t k = 0; k < echelon.size(); k++) {
      int c = pivcol[k];
      if (V(c) != 0) {
        T coef1 = echelon[k](c);
        T coef2 = V(c);
        for (int j = 0; j < nbCol; j++) {
          V(j) = V(j) * coef1 - coef2 * echelon[k](j);
        }
        NormalizeVectorContent(V);
      }
    }
    int c_piv = -1;
    for (int j = 0; j < nbCol; j++) {
      if (V(j) != 0) {
        c_piv = j;
        break;
      }
    }
    if (c_piv >= 0) {
      echelon.push_back(V);
      pivcol.push_back(c_piv);
      selected.push_back(iRow);
      if (selected.size() == static_cast<size_t>(nbCol)) {
        return selected;
      }
    }
  }
  return selected;
}

/*
  Any other ring: the canonicalization is done natively over the ring.
  The independent rows are selected division-free, the inverse of the
  basis is replaced by its adjugate -- which differs from it by the
  determinant, a single scalar for the whole matrix -- with the sign of
  the determinant compensated, and the scalar canonicalization absorbs
  the remaining positive factor.

  The output is on the same ray as the computation over the overlying field,
  not equal to it: the field representative carries a rational denominator
  that the ring cannot divide by, so the ring returns the integral multiple of
  it. Being canonical on the ray is the contract, and it holds within either
  type; only a comparison across the two sees the positive scalar.
*/
template <typename T>
requires (!is_ring_field<T>::value)
inline MyMatrix<T> CanonicalizeOrderedMatrix(MyMatrix<T> const &Input) {
  std::vector<int> ListRowSelect = SelectIndependentRowsRing(Input);
  MyMatrix<T> Basis = SelectRow(Input, ListRowSelect);
  std::pair<MyMatrix<T>, T> pair = AdjugateDeterminant(Basis);
  MyMatrix<T> M1 = Input * pair.first;
  if constexpr (is_totally_ordered<T>::value) {
    if (pair.second < 0) {
      M1 = -M1;
    }
  }
  return ScalarCanonicalizationMatrix(M1);
}

template <typename Tint, typename Tfloat>
std::pair<Tfloat, MyVector<Tint>>
FindBestIntegerApproximation(MyVector<Tfloat> const &V, int const &N) {
  int n = V.size();
  Tfloat SumAbsVal = 0;
  for (int i = 0; i < n; i++)
    SumAbsVal += T_abs(V(i));
  Tfloat MinErr = SumAbsVal;
  MyVector<Tint> MinimalApprox(n);
  //
  for (int iter = 1; iter < N; iter++) {
    MyVector<Tint> CandApprox(n);
    Tfloat SumErr = 0;
    Tfloat TheMult = iter;
    for (int i = 0; i < n; i++) {
      Tfloat val = TheMult * V(i);
      Tint val_i = UniversalNearestScalarInteger<Tint, Tfloat>(val);
      CandApprox(i) = val_i;
      Tfloat valApprox_d =
          UniversalScalarConversion<Tfloat, Tint>(val_i) / TheMult;
      SumErr += T_abs(valApprox_d - V(i));
    }
    //
    if (SumErr < MinErr) {
      MinErr = SumErr;
      MinimalApprox = CandApprox;
    }
  }
  return {MinErr, std::move(MinimalApprox)};
}

template <typename T> MyMatrix<T> GetZbasisColumn(MyMatrix<T> const &Amat) {
  MyMatrix<T> AmatTr = Amat.transpose();
  MyMatrix<T> Xmat = GetZbasis(AmatTr);
  MyMatrix<T> XmatTr = Xmat.transpose();
  return XmatTr;
}

// We want to consider the equation X A = B
// The equation is potentially underdefined and B in Z^*
// We look for the number d>0 such that for all B in Z^*
// the equation has a solution in Z^* / d
template <typename T>
T GetDenominatorQuotientSolution(MyMatrix<T> const &Amat) {
  MyMatrix<T> AmatRed1 = GetZbasis(Amat);
  MyMatrix<T> AmatRed2 = GetZbasisColumn(AmatRed1);
  return T_abs(DeterminantMat(AmatRed2));
}

/*
  The integral left kernel of an integral matrix K, the integral x with
  x K = 0, of dimension dim, as rows. With U K = H the row Hermite normal
  form, the rows of U facing the zero rows of H are a Z-basis of it, U being
  unimodular.
 */
template <typename T>
MyMatrix<T> IntegralLeftKernelHermite(MyMatrix<T> const &K, int const &dim) {
  std::pair<MyMatrix<T>, MyMatrix<T>> pair = ComputeRowHermiteNormalForm(K);
  MyMatrix<T> const &U = pair.first;
  MyMatrix<T> const &H = pair.second;
  MyMatrix<T> Ker(dim, K.rows());
  int pos = 0;
  for (int i = 0; i < H.rows(); i++) {
    bool is_zero = true;
    for (int j = 0; j < H.cols(); j++) {
      if (H(i, j) != 0) {
        is_zero = false;
        break;
      }
    }
    if (is_zero) {
#ifdef SANITY_CHECK_MATRIX_INT
      if (pos == dim) {
        std::cerr << "IntegralLeftKernelHermite: more than " << dim
                  << " zero rows\n";
        throw TerminalException{1};
      }
#endif
      Ker.row(pos) = U.row(i);
      pos++;
    }
  }
#ifdef SANITY_CHECK_MATRIX_INT
  if (pos != dim) {
    std::cerr << "IntegralLeftKernelHermite: " << pos << " zero rows where "
              << dim << " were expected\n";
    throw TerminalException{1};
  }
#endif
  return Ker;
}

/*
  A Z-basis of the integral vectors of the rational span of the rows of
  TheSpace, which one being unspecified. They are the integral x orthogonal to
  the orthogonal complement, the integral left kernel of the complement taken
  as columns. Over Z and Q that kernel is read off a Hermite normal form,
  much faster than the general integral kernel, which the other Euclidean
  domains keep.
 */
template <typename T>
MyMatrix<T> IntegralSpaceSaturation(MyMatrix<T> const &TheSpace) {
  int nbRow = TheSpace.rows();
#ifdef SANITY_CHECK_MATRIX_INT
  if (nbRow != RankMat(TheSpace)) {
    std::cerr << "TheSpace should be full dimensional\n";
    throw TerminalException{1};
  }
#endif
  int nbCol = TheSpace.cols();
  if (nbRow == 0) {
    return MyMatrix<T>(0, nbCol);
  }
  if (nbRow == nbCol) {
    return IdentityMat<T>(nbRow);
  }
  MyMatrix<T> eOrth = NullspaceTrMat(TheSpace);
  if constexpr (is_implementation_of_Z<T>::value) {
    MyMatrix<T> K = eOrth.transpose();
    return IntegralLeftKernelHermite(K, nbRow);
  } else if constexpr (is_implementation_of_Q<T>::value) {
    // A positive rescaling of the complement leaves its integral kernel alone,
    // so it is made integral and the normal form is taken over the ring.
    using Tring = typename underlying_ring<T>::ring_type;
    MyMatrix<Tring> K = UniversalMatrixConversion<Tring, T>(
        RemoveFractionMatrix(eOrth).transpose());
    return UniversalMatrixConversion<T, Tring>(
        IntegralLeftKernelHermite(K, nbRow));
  } else {
    return NullspaceIntTrMat(eOrth);
  }
}

template <typename T>
MyMatrix<T> RemoveFractionMatrixRows(MyMatrix<T> const &M) {
  int nbRow = M.rows();
  int nbCol = M.cols();
  MyMatrix<T> Mret(nbRow, nbCol);
  for (int u = 0; u < nbRow; u++) {
    MyVector<T> eV = GetMatrixRow(M, u);
    MyVector<T> fV = RemoveFractionVector(eV);
    AssignMatrixRow(Mret, u, fV);
  }
  return Mret;
}

/*
  Given a vector eVect and a linear space W, we find
  a vector w = v + W * t  such that w has the minimal
  number of coefficients.
 */
template <typename T>
MyVector<T> EliminateSuperfluousPrimeDenominators(MyVector<T> const &eVect,
                                                  MyMatrix<T> const &ListVect) {
  int dim = eVect.size();
  if (ListVect.rows() == 0) {
    // Nothing possible really
    return eVect;
  }
  if (RankMat(ListVect) == dim) {
    return ZeroVector<T>(dim);
  }
  MyMatrix<T> ListVect1 = RemoveFractionMatrixRows(ListVect);
  MyMatrix<T> ListVect2 = NullspaceTrMat(ListVect1);
  MyMatrix<T> ListVect3 = RemoveFractionMatrixRows(ListVect2);
  MyMatrix<T> ListVect4 = NullspaceIntTrMat(ListVect3);
  //
  MyMatrix<T> TheCompl = SubspaceCompletionInt(ListVect4, dim);
  MyMatrix<T> TheBasis = Concatenate(TheCompl, ListVect4);
  MyMatrix<T> TheBasisInv = Inverse(TheBasis);
  MyVector<T> eSol = TheBasisInv.transpose() * eVect;
  int dimCompl = TheCompl.rows();
  MyVector<T> eSolRed(dimCompl);
  for (int u = 0; u < dimCompl; u++) {
    eSolRed(u) = eSol(u);
  }
  MyVector<T> TheRet = TheCompl.transpose() * eSolRed;
  return TheRet;
}

template <typename T>
MyMatrix<T> EliminateSuperfluousPrimeDenominators_Matrix(
    MyMatrix<T> const &eMat, std::vector<MyMatrix<T>> const &ListMat) {
  if (ListMat.size() == 0) {
    return eMat;
  }
  int dim = eMat.rows();
  MyVector<T> eVect = MatrixToVector(eMat);
  std::vector<MyVector<T>> ListVect;
  for (auto &eMat : ListMat) {
    MyVector<T> eV = MatrixToVector(eMat);
    ListVect.push_back(eV);
  }
  MyMatrix<T> MatVect = MatrixFromVectorFamily(ListVect);
  MyVector<T> TheVect = EliminateSuperfluousPrimeDenominators(eVect, MatVect);
  MyMatrix<T> TheMat = VectorToMatrix(TheVect, dim);
  return TheMat;
}

template <typename T>
requires is_ring_field<T>::value
inline SelectionRowCol<T> TMat_SelectRowColRing(MyMatrix<T> const &Input) {
  return TMat_SelectRowCol(Input);
}

template <typename T>
requires (!is_ring_field<T>::value)
inline SelectionRowCol<T> TMat_SelectRowColRing(MyMatrix<T> const &Input) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> InputF = UniversalMatrixConversion<Tfield, T>(Input);
  SelectionRowCol<Tfield> src = TMat_SelectRowColRing(InputF);
  MyMatrix<Tfield> NSP2 = RemoveFractionMatrix(src.NSP);
  MyMatrix<T> NSP3 = UniversalMatrixConversion<T, Tfield>(NSP2);
  return {src.TheRank, NSP3, src.ListColSelect, src.ListRowSelect};
}

// The overloads on an Eigen expression (see EvalMatrix in MatrixTypes.h).
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar> NullspaceIntMat(Derived const &M) {
  return NullspaceIntMat(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar> NullspaceIntTrMat(Derived const &M) {
  return NullspaceIntTrMat(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
bool IsIntegralMatrix(Derived const &M) {
  return IsIntegralMatrix(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar> GetZbasis(Derived const &M) {
  return GetZbasis(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
std::vector<int> ColumnRankProfileModPrime(Derived const &M) {
  return ColumnRankProfileModPrime(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar> ComputeRowHermiteNormalForm_second(Derived const &M) {
  return ComputeRowHermiteNormalForm_second(EvalMatrix(M));
}
template <EigenDenseExpression Derived>
MyMatrix<typename Derived::Scalar>
IntegralLeftKernelHermite(Derived const &M, int const &dim) {
  return IntegralLeftKernelHermite(EvalMatrix(M), dim);
}
template <EigenDenseExpression Derived>
bool IsIntegralVector(Derived const &V) {
  return IsIntegralVector(EvalVector(V));
}
template <EigenDenseExpression Derived>
MyVector<typename Derived::Scalar> RemoveFractionVector(Derived const &V) {
  return RemoveFractionVector(EvalVector(V));
}
template <EigenDenseExpression Derived>
MyVector<typename Derived::Scalar> ScalarCanonicalizationVector(Derived const &V) {
  return ScalarCanonicalizationVector(EvalVector(V));
}

// clang-format off
#endif  // SRC_MATRIX_MAT_MATRIXINT_H_
// clang-format on
