// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MAT_MATRIXHERMITERING_H_
#define SRC_MATRIX_MAT_MATRIXHERMITERING_H_

// clang-format off
#include "MAT_MatrixRing.h"
#include "RingDescription.h"
#include "RingEuclidean.h"
#include <cstddef>
#include <utility>
#include <vector>
// clang-format on

/*
  The row Hermite normal form over a ring R with a Hermite normal form
  (HermiteRingDescription, RingEuclidean.h): the Euclidean rings Z, K[x]
  and the rings of imaginary quadratic integers of class number 1, among
  others. It is the row echelon form H of the row module of M such that
  - the pivot of every row is in normal form (EUnitNormal is 1),
  - an entry above a pivot b is its own representative modulo b R
    (ECanonicalDivRem(x, b).rem = x).
  It is unique: two matrices have the same row module iff they have the
  same H. For R = Z it is the H of ComputeRowHermiteNormalForm
  (MAT_MatrixInt.h): positive pivots, the entries above them in
  [0, pivot).

  The column of the pivot is brought to a gcd above zeros by the row
  operations of EGcdEx, as in RingEliminateInPlace, then the pivot is put
  in normal form and the rows above are reduced by it. The transformation
  is carried by the same operations on the rows of the identity.
 */
template <typename TElt> struct RingHermiteForm {
  // the nonzero rows of the normal form, and the columns of their pivots
  RingMatrix<TElt> H;
  std::vector<size_t> pivots;
  // invertible, U M = H stacked over zero rows (its last rows span the
  // left kernel of M)
  RingMatrix<TElt> U;
};

/*
  The normal form of the first n_col columns of A, the operations applied
  to the whole rows of A (the columns beyond n_col follow). Returns the
  pivots.
 */
template <HermiteRingDescription R>
std::vector<size_t> RingHermiteInPlace(RingMatrix<typename R::Elt> &A,
                                       size_t n_col, R const &ring) {
  using Elt = typename R::Elt;
  size_t nr = A.rows(), nc = A.cols();
  std::vector<size_t> pivots;
  size_t rk = 0;
  for (size_t col = 0; col < n_col && rk < nr; col++) {
    size_t piv = rk;
    while (piv < nr && EIsZero(A(piv, col), ring)) {
      piv++;
    }
    if (piv == nr) {
      continue;
    }
    if (piv != rk) {
      A.swap_rows(piv, rk);
    }
    for (size_t i = rk + 1; i < nr; i++) {
      if (EIsZero(A(i, col), ring)) {
        continue;
      }
      RingGcdEx<Elt> gx = EGcdEx(A(rk, col), A(i, col), ring);
      for (size_t j = col; j < nc; j++) {
        Elt x = A(rk, j), y = A(i, j);
        A(rk, j) = EAdd(EMul(gx.s, x, ring), EMul(gx.t, y, ring), ring);
        A(i, j) = EAdd(EMul(gx.u, x, ring), EMul(gx.v, y, ring), ring);
      }
    }
    Elt u = EUnitNormal(A(rk, col), ring);
    if (!EEqual(u, EOne(ring), ring)) {
      for (size_t j = col; j < nc; j++) {
        A(rk, j) = EMul(u, A(rk, j), ring);
      }
    }
    Elt const pivot = A(rk, col);
    for (size_t i = 0; i < rk; i++) {
      RingDivision<Elt> d = ECanonicalDivRem(A(i, col), pivot, ring);
      if (EIsZero(d.quo, ring)) {
        continue;
      }
      for (size_t j = col; j < nc; j++) {
        A(i, j) = ESub(A(i, j), EMul(d.quo, A(rk, j), ring), ring);
      }
    }
    pivots.push_back(col);
    rk++;
  }
  return pivots;
}

// The row Hermite normal form of M with the transformation U.
template <HermiteRingDescription R>
RingHermiteForm<typename R::Elt>
RingRowHermiteNormalFormTransform(RingMatrix<typename R::Elt> const &M,
                                  R const &ring) {
  size_t nr = M.rows(), nc = M.cols();
  RingMatrix<typename R::Elt> A = RingZeroMatrix(nr, nc + nr, ring);
  for (size_t i = 0; i < nr; i++) {
    for (size_t j = 0; j < nc; j++) {
      A(i, j) = M(i, j);
    }
    A(i, nc + i) = EOne(ring);
  }
  std::vector<size_t> pivots = RingHermiteInPlace(A, nc, ring);
  size_t rk = pivots.size();
  RingHermiteForm<typename R::Elt> res{RingZeroMatrix(rk, nc, ring),
                                       std::move(pivots),
                                       RingZeroMatrix(nr, nr, ring)};
  for (size_t i = 0; i < rk; i++) {
    for (size_t j = 0; j < nc; j++) {
      res.H(i, j) = A(i, j);
    }
  }
  for (size_t i = 0; i < nr; i++) {
    for (size_t j = 0; j < nr; j++) {
      res.U(i, j) = A(i, nc + j);
    }
  }
  return res;
}

// The row Hermite normal form of M: its nonzero rows and their pivots.
template <HermiteRingDescription R>
RingEchelonForm<typename R::Elt>
RingRowHermiteNormalForm(RingMatrix<typename R::Elt> M, R const &ring) {
  std::vector<size_t> pivots = RingHermiteInPlace(M, M.cols(), ring);
  size_t rk = pivots.size();
  M.entries.resize(rk * M.n_cols);
  M.n_rows = rk;
  return {std::move(M), std::move(pivots)};
}

// clang-format off
#endif  // SRC_MATRIX_MAT_MATRIXHERMITERING_H_
// clang-format on
