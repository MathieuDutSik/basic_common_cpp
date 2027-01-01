// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MAT_MATRIXMOD_H_
#define SRC_MATRIX_MAT_MATRIXMOD_H_

// clang-format off
#include "MAT_MatrixInt.h"
#include "quadratic_residue.h"
#include "factorizations.h"
#include "NumberTheoryGeneric.h"
#include <vector>
#include <cmath>
#include <map>
#include <type_traits>
#include <algorithm>
#include <limits>
// clang-format on

#ifdef DEBUG
#define DEBUG_MATRIX_MOD
#endif

template <typename T, typename Tmod>
MyMatrix<Tmod> ModuloReductionMatrix(MyMatrix<T> const &M, T const &TheMod) {
  int n_row = M.rows();
  int n_col = M.cols();
  MyMatrix<Tmod> RetMat(n_row, n_col);
  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      T val = ResInt(M(i, j), TheMod);
      RetMat(i, j) = UniversalScalarConversion<Tmod, T>(val);
    }
  }
  return RetMat;
}

template <typename T, typename Tmod>
std::vector<MyMatrix<Tmod>>
ModuloReductionStdVectorMatrix(std::vector<MyMatrix<T>> const &ListM,
                               T const &TheMod) {
  std::vector<MyMatrix<Tmod>> ListRetMat;
  for (auto &M : ListM)
    ListRetMat.push_back(ModuloReductionMatrix<T, Tmod>(M, TheMod));
  return ListRetMat;
}

template <typename T, typename Tmod>
MyVector<Tmod> ModuloReductionVector(MyVector<T> const &V, T const &TheMod) {
  int siz = V.size();
  MyVector<Tmod> retV(siz);
  for (int i = 0; i < siz; i++) {
    T val = ResInt(V(i), TheMod);
    retV(i) = UniversalScalarConversion<Tmod, T>(val);
  }
  return retV;
}

template <typename T>
MyVector<T> VectorMod(MyVector<std::type_identity_t<T>> const &V,
                      T const &TheMod) {
  int n = V.size();
  MyVector<T> Vret(n);
  for (int i = 0; i < n; i++)
    Vret(i) = ResInt(V(i), TheMod);
  return Vret;
}

/*
We want to find the vectors x in Z^n such that
x TheSpace P = x TheSpace + u MOD
 */
template <typename T>
MyMatrix<T> ComputeBasisInvariantSpace(std::vector<MyMatrix<T>> const &ListMat,
                                       MyMatrix<T> const &TheSpace,
                                       T const &TheMod) {
  int n = TheSpace.rows();
  if (ListMat.size() == 0)
    return TheSpace;
  int n_mat = ListMat.size();
  MyMatrix<T> Equa(2 * n, n_mat * n);
  for (int i_mat = 0; i_mat < n_mat; i_mat++) {
    MyMatrix<T> const &eMat = ListMat[i_mat];
    MyMatrix<T> eProd = TheSpace * eMat - TheSpace;
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        Equa(i, j + i_mat * n) = eProd(i, j);
        if (i == j) {
          Equa(i + n, j + i_mat * n) = TheMod;
        } else {
          Equa(i + n, j + i_mat * n) = 0;
        }
      }
    }
  }
  MyMatrix<T> NSP = NullspaceIntMat(Equa);
  int n_row = NSP.rows();
  MyMatrix<T> NSP_red(n, n);
  for (int i = 0; i < n_row; i++)
    for (int j = 0; j < n; j++)
      NSP_red(i, j) = NSP(i, j);
  return NSP_red * TheSpace;
}

/*
Equation to solve is x1 M1 = x2 M2 + u MOD
*/
template <typename T>
MyMatrix<T> IntersectionLatticeMod(MyMatrix<T> const &M1, MyMatrix<T> const &M2,
                                   T const &TheMod) {
  int n_row1 = M1.rows();
  int n_row2 = M2.rows();
  int n = M1.cols();
  MyMatrix<T> Equa(n_row1 + n_row2 + n, n);
  for (int i1 = 0; i1 < n_row1; i1++)
    for (int j = 0; j < n; j++)
      Equa(i1, j) = M1(i1, j);
  for (int i2 = 0; i2 < n_row2; i2++)
    for (int j = 0; j < n; j++)
      Equa(n_row1 + i2, j) = M2(i2, j);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      if (i == j) {
        Equa(n_row1 + n_row2 + i, j) = TheMod;
      } else {
        Equa(n_row1 + n_row2 + i, j) = 0;
      }
    }
  MyMatrix<T> NSP = NullspaceIntMat(Equa);
  MyMatrix<T> NSP_red(NSP.rows(), n_row1);
  for (int i = 0; i < NSP.rows(); i++)
    for (int j = 0; j < n_row1; j++)
      NSP_red(i, j) = NSP(i, j);
  return NSP_red * M1;
}

template <typename T>
bool IsZeroVectorMod(MyVector<T> const &V, T const &TheMod) {
  for (int i = 0; i < V.size(); i++) {
    if (ResInt(V(i), TheMod) != 0) {
      return false;
    }
  }
  return true;
}

template <typename T>
bool Kernel_FindIsotropicVectorModQuadResidue(MyMatrix<T> const &M,
                                              MyVector<T> &V, T const &TheMod) {
  int n = M.rows();
  T cst(0);
  for (int i = 0; i < n - 1; i++) {
    for (int j = 0; j < n - 1; j++) {
      cst += M(i, j) * V(i) * V(j);
    }
  }
  T lin(0);
  for (int i = 0; i < n - 1; i++) {
    lin += M(i, n - 1) * V(i);
  }
  T C = M(n - 1, n - 1);
  // The equation to be solved becomes
  // 0 = cst + 2 lin x_n + C x_n^2
  // If C = 0 then solution is obvious.
  // Otherwise, divide by C and get
  // 0 = cst + 2 lin x_n + x_n^2
  // 0 = cst + (x_n + lin)^2 - lin^2
  // lin^2 - cst = (x_n + lin)^2
  // Completing the square needs 2 to be invertible. Modulo 2 the term
  // 2 lin x_n vanishes and x_n^2 = x_n, so that with C odd the equation
  // is cst + x_n = 0.
  auto get_last_coordinate = [&]() -> std::optional<T> {
    if (TheMod == 2) {
      return ResInt(cst, TheMod);
    }
    T Cinv = mod_inv(C, TheMod);
    T lin_red = lin * Cinv;
    T cst_red = cst * Cinv;
    T a = lin_red * lin_red - cst_red;
    std::optional<T> opt = find_quadratic_residue(a, TheMod);
    if (opt) {
      T const &y = *opt;
      return y - lin_red;
    }
    return {};
  };
  std::optional<T> opt_xn = get_last_coordinate();
  if (opt_xn) {
    V(n - 1) = *opt_xn;
#ifdef SANITY_CHECK_MATRIX_MOD
    T sum = 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        sum += M(i, j) * V(i) * V(j);
    T res = ResInt(sum, TheMod);
    if (res != 0) {
      std::cerr << "We failed to find an isotropic vector\n";
      throw TerminalException{1};
    }
#endif
    return true;
  }
  return false;
}

/*
  Find isotropic vector
  We follow here the paper "Quadratic equations in dimensions 4, 5 and more"
  and in particular Lemma 1.
*/
template <typename T>
MyVector<T> FindIsotropicVectorModRandom(MyMatrix<T> const &M,
                                         T const &TheMod) {
  int n = M.rows();
  MyVector<T> V = ZeroVector<T>(n);
  for (int i = 0; i < n; i++) {
    if (M(i, i) == 0) {
      V(i) = 1;
      return V;
    }
  }
  while (true) {
    // We set up the first n-1 coordinates at random
    // Then we solve the equation for finding the last one.
    for (int i = 0; i < n - 1; i++) {
      int val = random_int();
      T val_T(val);
      V(i) = val_T;
    }
    bool test = Kernel_FindIsotropicVectorModQuadResidue(M, V, TheMod);
    // A vector that is zero modulo TheMod is isotropic but useless: it
    // occurs when all the random coordinates are multiples of TheMod,
    // often for TheMod = 2.
    if (test && !IsZeroVectorMod(V, TheMod)) {
      return V;
    }
  }
}

/*
  About the solution for two-dimensional.
 */
template <typename T>
std::optional<MyVector<T>> FindIsotropicVectorModTwoDim(MyMatrix<T> const &M,
                                                        T const &TheMod) {
  MyVector<T> V(2);
  if (M(1, 1) == 0) {
    V(0) = 0;
    V(1) = 1;
    return V;
  }
  V(0) = 1;
  bool test = Kernel_FindIsotropicVectorModQuadResidue(M, V, TheMod);
  if (test) {
    return V;
  }
  return {};
}

template <typename T>
std::optional<MyVector<T>> FindIsotropicVectorMod_Z(MyMatrix<T> const &M,
                                                    T const &TheMod) {
  static_assert(is_implementation_of_Z<T>::value, "Requires T to be a Z ring");
  int n = M.rows();
  MyMatrix<T> Mred(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      Mred(i, j) = ResInt(M(i, j), TheMod);
    }
  }
  if (n == 1) {
    T val = Mred(0, 0);
    if (val == 0) {
      MyVector<T> V(1);
      V(0) = 1;
      return V;
    }
    return {};
  }
  if (n == 2) {
    return FindIsotropicVectorModTwoDim(Mred, TheMod);
  }
  return FindIsotropicVectorModRandom(Mred, TheMod);
}

template <typename T>
requires is_implementation_of_Q<T>::value
inline std::optional<MyVector<T>> FindIsotropicVectorMod(MyMatrix<T> const &M,
                                                         T const &TheMod) {
  using Tring = typename underlying_ring<T>::ring_type;
  MyMatrix<T> M1 = RemoveFractionMatrix(M);
  MyMatrix<Tring> M2 = UniversalMatrixConversion<Tring, T>(M1);
  Tring TheMod_ring = UniversalScalarConversion<Tring, T>(TheMod);
  std::optional<MyVector<Tring>> opt =
      FindIsotropicVectorMod_Z(M2, TheMod_ring);
  if (opt) {
    MyVector<Tring> const &eV = *opt;
    MyVector<T> eV_T = UniversalVectorConversion<T, Tring>(eV);
    return eV_T;
  }
  return {};
}

template <typename T>
requires (!is_implementation_of_Q<T>::value)
inline std::optional<MyVector<T>> FindIsotropicVectorMod(MyMatrix<T> const &M,
                                                         T const &TheMod) {
  return FindIsotropicVectorMod_Z(M, TheMod);
}

template <typename T>
bool IsMatrixZeroMod(MyMatrix<T> const &M, T const &TheMod) {
  int n_row = M.rows();
  int n_col = M.cols();
  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      T res = ResInt(M(i, j), TheMod);
      if (res != 0) {
        return false;
      }
    }
  }
  return true;
}

/*
  We want to find the solution of M x = 0
  with the operation being modulo p.

  We tried before a number of tricks by extending the matrix
  but that seems not to work.
 */
template <typename T>
SelectionRowCol<T> SelectRowColMatMod(MyMatrix<T> const &M, T const &TheMod) {
  int n_row = M.rows();
  int n_col = M.cols();
  int maxRank = n_row;
  if (n_col < maxRank)
    maxRank = n_col;
  size_t sizMat = maxRank + 1;
#ifdef DEBUG_MATRIX_MOD
  std::cerr << "MATMOD: We have sizMat\n";
#endif
  MyMatrix<T> Mwork(sizMat, n_col);
  int miss_val = -1;
#ifdef DEBUG_MATRIX_MOD
  std::cerr << "MATMOD: We have Mwork\n";
#endif
  std::vector<int> ListColSelect;
  std::vector<uint8_t> ListColSelect01(n_col, 0);
  std::vector<int> ListRowSelect;
  int eRank = 0;
  for (int iRow = 0; iRow < n_row; iRow++) {
#ifdef DEBUG_MATRIX_MOD
    std::cerr << "MATMOD: NullspaceTrMatMod iRow=" << iRow << " eRank=" << eRank
              << "\n";
#endif
    for (int iCol = 0; iCol < n_col; iCol++) {
      T res = ResInt(M(iRow, iCol), TheMod);
      Mwork(eRank, iCol) = res;
    }
    for (int iRank = 0; iRank < eRank; iRank++) {
      int eCol = ListColSelect[iRank];
      T eVal1 = Mwork(eRank, eCol);
      if (eVal1 != 0) {
        for (int iCol = 0; iCol < n_col; iCol++) {
          // Written as an addition of the complement rather than a
          // subtraction: on an unsigned type a negative intermediate wraps
          // to a huge value whose residue is not the one wanted. Both
          // terms are reduced, so the sum stays below twice TheMod.
          T prod_raw = eVal1 * Mwork(iRank, iCol);
          T prod = ResInt(prod_raw, TheMod);
          T val = Mwork(eRank, iCol) + TheMod - prod;
          Mwork(eRank, iCol) = ResInt(val, TheMod);
        }
      }
    }
    auto get_firstnonzero_iife = [&]() -> int {
      for (int iCol = 0; iCol < n_col; iCol++) {
        if (Mwork(eRank, iCol) != 0) {
          return iCol;
        }
      }
      return miss_val;
    };
    int FirstNZ = get_firstnonzero_iife();
    if (FirstNZ != miss_val) {
      ListColSelect.push_back(FirstNZ);
      ListColSelect01[FirstNZ] = 1;
      ListRowSelect.push_back(iRow);
      T eVal1 = Mwork(eRank, FirstNZ);
      T eVal2 = mod_inv(eVal1, TheMod);
      for (int iCol = 0; iCol < n_col; iCol++) {
        T val = Mwork(eRank, iCol) * eVal2;
        Mwork(eRank, iCol) = ResInt(val, TheMod);
      }
      for (int iRank = 0; iRank < eRank; iRank++) {
        T eVal1 = Mwork(iRank, FirstNZ);
        if (eVal1 != 0) {
          int StartCol = ListColSelect[iRank];
          for (int iCol = StartCol; iCol < n_col; iCol++) {
            T prod_raw = eVal1 * Mwork(eRank, iCol);
            T prod = ResInt(prod_raw, TheMod);
            T val = Mwork(iRank, iCol) + TheMod - prod;
            Mwork(iRank, iCol) = ResInt(val, TheMod);
          }
        }
      }
      eRank++;
    }
  }
#ifdef DEBUG_MATRIX_MOD
  std::cerr << "MATMOD: After the main loop\n";
#endif
  int nbVectZero = n_col - eRank;
#ifdef DEBUG_MATRIX_MOD
  std::cerr << "MATMOD: n_col=" << n_col << " eRank=" << eRank
            << " nbVectZero=" << nbVectZero << "\n";
  std::cerr << "MATMOD: ListColSelect01=";
  for (auto &k : ListColSelect01) {
    std::cerr << static_cast<int>(k);
  }
  std::cerr << "\n";
#endif
  MyMatrix<T> NSP = ZeroMatrix<T>(nbVectZero, n_col);
  int nbVect = 0;
  for (int iCol = 0; iCol < n_col; iCol++) {
    if (ListColSelect01[iCol] == 0) {
      NSP(nbVect, iCol) = TheMod - 1;
      for (int iRank = 0; iRank < eRank; iRank++) {
        int eCol = ListColSelect[iRank];
        NSP(nbVect, eCol) = Mwork(iRank, iCol);
      }
      nbVect += 1;
    }
  }
#ifdef DEBUG_MATRIX_MOD
  std::cerr << "MATMOD: NSP built\n";
#endif
#ifdef SANITY_CHECK_MATRIX_MOD
  MyMatrix<T> prod = M * NSP.transpose();
  if (!IsMatrixZeroMod(prod, TheMod)) {
    std::cerr << "SelectRowColMatMod: The matrix prod is not zero\n";
    throw TerminalException{1};
  }
#endif
  return {static_cast<size_t>(eRank), NSP, ListColSelect, ListRowSelect};
}

template <typename T>
MyMatrix<T> NullspaceTrMatMod(MyMatrix<T> const &M, T const &TheMod) {
  SelectionRowCol<T> result = SelectRowColMatMod(M, TheMod);
  return result.NSP;
}

template <typename T>
MyMatrix<T> NullspaceMatMod(MyMatrix<T> const &M, T const &TheMod) {
  MyMatrix<T> Mtr = M.transpose();
  MyMatrix<T> NSP = NullspaceTrMatMod(Mtr, TheMod);
#ifdef SANITY_CHECK_MATRIX_MOD
  MyMatrix<T> prod = NSP * M;
  if (!IsMatrixZeroMod(prod, TheMod)) {
    std::cerr << "NullspaceMatProd: The matrix prod is not zero\n";
    throw TerminalException{1};
  }
#endif
  return NSP;
}

/*
  Membership in a space defined modulo p, asked many times for one space.

  The space is the one spanned by the rows of Space inside (Z/pZ)^n. What
  the structure stores is not that spanning family but the equations
  cutting the space out: the rows of NSP are the linear forms vanishing
  on it, that is the w with Space w^T = 0 modulo p. They are obtained by
  the Gaussian elimination of NullspaceTrMatMod, whose pivots are
  normalized with mod_inv.

  That p is prime is what makes the reformulation legitimate: Z/pZ is
  then a field, the orthogonal of the orthogonal of the space is the
  space itself, and a vector belongs to it if and only if every one of
  those forms vanishes on it. For a composite modulus the equations would
  still be necessary but no longer sufficient.

  Building the equations costs one elimination, after which each
  membership test is a matrix vector product, which is the point of
  keeping the structure around rather than solving a system every time.
 */
template <typename T> struct RecSolutionMatMod {
private:
  T TheMod;
  int n;
  MyMatrix<T> NSP;

public:
  RecSolutionMatMod(MyMatrix<T> const &Space, T const &_TheMod) {
    TheMod = _TheMod;
    n = Space.cols();
    NSP = NullspaceTrMatMod(Space, TheMod);
  }
  bool has_solution_v(MyVector<T> const &V) const {
#ifdef SANITY_CHECK_MATRIX_MOD
    if (V.size() != n) {
      std::cerr << "RECSOLMOD: V has size " << V.size()
                << " but the space lives in dimension " << n << "\n";
      throw TerminalException{1};
    }
#endif
    MyVector<T> Vred = VectorMod(V, TheMod);
    int n_equa = NSP.rows();
    for (int i_equa = 0; i_equa < n_equa; i_equa++) {
      T sum(0);
      for (int i = 0; i < n; i++) {
        // Reduced at every term so that nothing grows past TheMod^2,
        // which is what the small integer types are chosen against.
        T val = sum + NSP(i_equa, i) * Vred(i);
        sum = ResInt(val, TheMod);
      }
      if (sum != 0) {
        return false;
      }
    }
    return true;
  }
  bool is_containing_m(MyMatrix<T> const &M) const {
#ifdef SANITY_CHECK_MATRIX_MOD
    if (M.cols() != n) {
      std::cerr << "RECSOLMOD: M has " << M.cols()
                << " columns but the space lives in dimension " << n << "\n";
      throw TerminalException{1};
    }
#endif
    int n_row = M.rows();
    MyVector<T> V(n);
    for (int i_row = 0; i_row < n_row; i_row++) {
      for (int i = 0; i < n; i++) {
        V(i) = M(i_row, i);
      }
      if (!has_solution_v(V)) {
        return false;
      }
    }
    return true;
  }
};

template <typename T>
T DeterminantMatMod(MyMatrix<T> const &TheMat, T const &TheMod) {
  int n = TheMat.rows();
  if (n != TheMat.cols()) {
    std::cerr << "DeterminantMatMod: Matrix must be square\n";
    throw TerminalException{1};
  }

  if (n == 0) {
    return T(1);
  }

  if (n == 1) {
    return ResInt(TheMat(0, 0), TheMod);
  }

  MyMatrix<T> M(n, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      M(i, j) = ResInt(TheMat(i, j), TheMod);
    }
  }

  T det = T(1);
  for (int i = 0; i < n; i++) {
    // Find pivot
    int pivot_row = -1;
    for (int k = i; k < n; k++) {
      if (M(k, i) != 0) {
        pivot_row = k;
        break;
      }
    }

    if (pivot_row == -1) {
      // No pivot found, determinant is zero
      return T(0);
    }

    // Swap rows if needed
    if (pivot_row != i) {
      for (int j = 0; j < n; j++) {
        T temp = M(i, j);
        M(i, j) = M(pivot_row, j);
        M(pivot_row, j) = temp;
      }
      det = TheMod - det;
    }

    T pivot = M(i, i);
    det *= pivot;
    det = ResInt(det, TheMod);

    // Get multiplicative inverse of pivot
    T pivot_inv = mod_inv(pivot, TheMod);

    // Eliminate column
    for (int k = i + 1; k < n; k++) {
      if (M(k, i) != 0) {
        T val = M(k, i) * pivot_inv;
        T factor = ResInt(val, TheMod);
        for (int j = i; j < n; j++) {
          T val1 = factor * M(i, j);
          T val = M(k, j) - ResInt(val1, TheMod);
          M(k, j) = ResInt(val, TheMod);
        }
      }
    }
  }

  return det;
}

template <typename T>
int DimensionKernelMod(MyMatrix<T> const &M, T const &TheMod) {
  int n_row = M.rows();
  int n_col = M.cols();
  MyMatrix<T> Mbig(n_row + n_col, n_col);
  for (int i = 0; i < n_row; i++) {
    for (int j = 0; j < n_col; j++) {
      Mbig(i, j) = M(i, j);
    }
  }
  for (int i = 0; i < n_col; i++) {
    for (int j = 0; j < n_col; j++) {
      T val(0);
      if (i == j)
        val = TheMod;
      Mbig(i + n_row, j) = val;
    }
  }
  MyMatrix<T> NSP = NullspaceIntMat(Mbig);
  return NSP.rows();
}

// clang-format off
#endif  // SRC_MATRIX_MAT_MATRIXMOD_H_
// clang-format on
