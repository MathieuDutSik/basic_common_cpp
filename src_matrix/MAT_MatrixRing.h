// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MAT_MATRIXRING_H_
#define SRC_MATRIX_MAT_MATRIXRING_H_

// clang-format off
#include "RingDescription.h"
#include "ExceptionsFunc.h"
#include <algorithm>
#include <cstddef>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_MATRIX_RING
#endif

/*
  Linear algebra over a ring given by a description (RingDescription.h).

  A matrix over the ring is a RingMatrix of its elements. The Gaussian
  elimination is written once, for a Bezout ring (BezoutRingDescription):
  the row operations (x, y) -> (s x + t y, u x + v y) of EGcdEx bring a
  column to a gcd above zeros, so that the result is a row echelon form of
  the same row module, and the determinant follows. A field is a Bezout
  ring; the elimination then takes the inverse of the pivot once per
  column. Over a field there is more: the reduced row echelon form, the
  rank, the kernels, the solutions of a system, the inverse.
 */

template <typename TElt> struct RingMatrix {
  size_t n_rows = 0;
  size_t n_cols = 0;
  // row-major
  std::vector<TElt> entries;

  RingMatrix() = default;
  RingMatrix(size_t r, size_t c, TElt const &x)
      : n_rows(r), n_cols(c), entries(r * c, x) {}
  size_t rows() const { return n_rows; }
  size_t cols() const { return n_cols; }
  TElt &operator()(size_t i, size_t j) { return entries[i * n_cols + j]; }
  TElt const &operator()(size_t i, size_t j) const {
    return entries[i * n_cols + j];
  }
  void swap_rows(size_t a, size_t b) {
    std::swap_ranges(entries.begin() + a * n_cols,
                     entries.begin() + (a + 1) * n_cols,
                     entries.begin() + b * n_cols);
  }
  std::vector<TElt> row(size_t i) const {
    return std::vector<TElt>(entries.begin() + i * n_cols,
                             entries.begin() + (i + 1) * n_cols);
  }
};

template <RingDescription R>
RingMatrix<typename R::Elt> RingZeroMatrix(size_t r, size_t c, R const &ring) {
  return RingMatrix<typename R::Elt>(r, c, EZero(ring));
}

// The matrix of the rows (each of n_cols entries), and back.
template <RingDescription R>
RingMatrix<typename R::Elt>
RingMatrixOfRows(std::vector<std::vector<typename R::Elt>> const &rows,
                 size_t n_cols, R const &ring) {
  RingMatrix<typename R::Elt> M = RingZeroMatrix(rows.size(), n_cols, ring);
  for (size_t i = 0; i < rows.size(); i++) {
#ifdef SANITY_CHECK_MATRIX_RING
    if (rows[i].size() != n_cols) {
      std::cerr << "MATRIXRING: a row of " << rows[i].size()
                << " entries for " << n_cols << " columns\n";
      throw TerminalException{1};
    }
#endif
    for (size_t j = 0; j < n_cols; j++) {
      M(i, j) = rows[i][j];
    }
  }
  return M;
}

template <typename TElt>
std::vector<std::vector<TElt>> RowsOfRingMatrix(RingMatrix<TElt> const &M) {
  std::vector<std::vector<TElt>> rows;
  for (size_t i = 0; i < M.rows(); i++) {
    rows.push_back(M.row(i));
  }
  return rows;
}

template <RingDescription R>
RingMatrix<typename R::Elt> RingIdentityMatrix(size_t n, R const &ring) {
  RingMatrix<typename R::Elt> M = RingZeroMatrix(n, n, ring);
  for (size_t i = 0; i < n; i++) {
    M(i, i) = EOne(ring);
  }
  return M;
}

template <RingDescription R>
RingMatrix<typename R::Elt> RingMatrixProduct(RingMatrix<typename R::Elt> const &X,
                                              RingMatrix<typename R::Elt> const &Y,
                                              R const &ring) {
#ifdef SANITY_CHECK_MATRIX_RING
  if (X.cols() != Y.rows()) {
    std::cerr << "MATRIXRING: a product of a " << X.rows() << " x "
              << X.cols() << " and a " << Y.rows() << " x " << Y.cols()
              << " matrix\n";
    throw TerminalException{1};
  }
#endif
  RingMatrix<typename R::Elt> Z = RingZeroMatrix(X.rows(), Y.cols(), ring);
  for (size_t i = 0; i < X.rows(); i++) {
    for (size_t k = 0; k < X.cols(); k++) {
      if (EIsZero(X(i, k), ring)) {
        continue;
      }
      for (size_t j = 0; j < Y.cols(); j++) {
        Z(i, j) = EAdd(Z(i, j), EMul(X(i, k), Y(k, j), ring), ring);
      }
    }
  }
  return Z;
}

/*
  A row echelon form: rows are its nonzero rows, the row i with its first
  nonzero entry (its pivot) in the column pivots[i], the pivots increasing.
  Over a field, the reduced form has the pivots 1 and zeros above them.
 */
template <typename TElt> struct RingEchelonForm {
  RingMatrix<TElt> rows;
  std::vector<size_t> pivots;
};

/*
  The elimination: M is changed into T M, in row echelon form, with T
  invertible; the result is the pivots and det(T), a unit.
 */
template <typename TElt> struct RingEliminationResult {
  std::vector<size_t> pivots;
  TElt det_transform;
};

template <BezoutRingDescription R>
RingEliminationResult<typename R::Elt>
RingEliminateInPlace(RingMatrix<typename R::Elt> &M, R const &ring) {
  using Elt = typename R::Elt;
  size_t nr = M.rows(), nc = M.cols();
  RingEliminationResult<Elt> res{{}, EOne(ring)};
  size_t rk = 0;
  for (size_t col = 0; col < nc && rk < nr; col++) {
    size_t piv = rk;
    while (piv < nr && EIsZero(M(piv, col), ring)) {
      piv++;
    }
    if (piv == nr) {
      continue;
    }
    if (piv != rk) {
      M.swap_rows(piv, rk);
      res.det_transform = ENeg(res.det_transform, ring);
    }
    if constexpr (FieldDescription<R>) {
      Elt inv = EInv(M(rk, col), ring);
      for (size_t i = rk + 1; i < nr; i++) {
        if (EIsZero(M(i, col), ring)) {
          continue;
        }
        Elt f = EMul(M(i, col), inv, ring);
        for (size_t j = col; j < nc; j++) {
          if (!EIsZero(M(rk, j), ring)) {
            M(i, j) = ESub(M(i, j), EMul(f, M(rk, j), ring), ring);
          }
        }
      }
    } else {
      for (size_t i = rk + 1; i < nr; i++) {
        if (EIsZero(M(i, col), ring)) {
          continue;
        }
        RingGcdEx<Elt> gx = EGcdEx(M(rk, col), M(i, col), ring);
        for (size_t j = col; j < nc; j++) {
          Elt x = M(rk, j), y = M(i, j);
          M(rk, j) = EAdd(EMul(gx.s, x, ring), EMul(gx.t, y, ring), ring);
          M(i, j) = EAdd(EMul(gx.u, x, ring), EMul(gx.v, y, ring), ring);
        }
        res.det_transform = EMul(
            res.det_transform,
            ESub(EMul(gx.s, gx.v, ring), EMul(gx.t, gx.u, ring), ring), ring);
#ifdef SANITY_CHECK_MATRIX_RING
        if (!EIsZero(M(i, col), ring)) {
          std::cerr << "MATRIXRING: EGcdEx did not clear the entry below "
                       "the pivot\n";
          throw TerminalException{1};
        }
#endif
      }
    }
    res.pivots.push_back(col);
    rk++;
  }
  return res;
}

// A row echelon form of the row module of M.
template <BezoutRingDescription R>
RingEchelonForm<typename R::Elt>
RingRowEchelon(RingMatrix<typename R::Elt> M, R const &ring) {
  RingEliminationResult<typename R::Elt> el = RingEliminateInPlace(M, ring);
  size_t rk = el.pivots.size();
  M.entries.resize(rk * M.n_cols);
  M.n_rows = rk;
  return {std::move(M), std::move(el.pivots)};
}

// The determinant of the square matrix M: T M is triangular.
template <BezoutRingDescription R>
typename R::Elt RingDeterminant(RingMatrix<typename R::Elt> M, R const &ring) {
#ifdef SANITY_CHECK_MATRIX_RING
  if (M.rows() != M.cols()) {
    std::cerr << "MATRIXRING: the determinant of a " << M.rows() << " x "
              << M.cols() << " matrix\n";
    throw TerminalException{1};
  }
#endif
  RingEliminationResult<typename R::Elt> el = RingEliminateInPlace(M, ring);
  typename R::Elt det = EOne(ring);
  for (size_t i = 0; i < M.rows(); i++) {
    det = EMul(det, M(i, i), ring);
  }
  if constexpr (FieldDescription<R>) {
    // T is a product of exchanges of rows and of transvections: det T = +-1
    return EMul(det, el.det_transform, ring);
  } else {
    return EMul(det, EInv(el.det_transform, ring), ring);
  }
}

// The reduced row echelon form of M over a field: a basis of its row space.
template <FieldDescription F>
RingEchelonForm<typename F::Elt>
FieldReducedRowEchelon(RingMatrix<typename F::Elt> M, F const &field) {
  using Elt = typename F::Elt;
  RingEchelonForm<Elt> E = RingRowEchelon(std::move(M), field);
  size_t nc = E.rows.cols();
  for (size_t k = 0; k < E.pivots.size(); k++) {
    size_t col = E.pivots[k];
    Elt inv = EInv(E.rows(k, col), field);
    for (size_t j = col; j < nc; j++) {
      E.rows(k, j) = EMul(E.rows(k, j), inv, field);
    }
    for (size_t i = 0; i < k; i++) {
      Elt f = E.rows(i, col);
      if (EIsZero(f, field)) {
        continue;
      }
      for (size_t j = col; j < nc; j++) {
        if (!EIsZero(E.rows(k, j), field)) {
          E.rows(i, j) = ESub(E.rows(i, j), EMul(f, E.rows(k, j), field), field);
        }
      }
    }
  }
  return E;
}

template <FieldDescription F>
size_t FieldRank(RingMatrix<typename F::Elt> M, F const &field) {
  return RingEliminateInPlace(M, field).pivots.size();
}

// The coordinates of a vector of the row space in its reduced echelon basis.
template <typename TElt>
std::vector<TElt> FieldCoordinatesInRowSpace(RingEchelonForm<TElt> const &E,
                                             std::vector<TElt> const &v) {
  std::vector<TElt> c;
  for (size_t col : E.pivots) {
    c.push_back(v[col]);
  }
  return c;
}

/*
  The kernel of the system of the rows of the reduced form E in the first
  n_var unknowns, on the basis of the free unknowns: the vector of the free
  unknown f has a 1 at f, 0 at the other free unknowns, and minus the column
  f of E at the pivots.
 */
template <FieldDescription F>
RingMatrix<typename F::Elt>
FieldFreeKernelBasis(RingEchelonForm<typename F::Elt> const &E, size_t n_var,
                     F const &field) {
  std::vector<bool> is_pivot(n_var, false);
  for (size_t col : E.pivots) {
    if (col < n_var) {
      is_pivot[col] = true;
    }
  }
  std::vector<size_t> free_col;
  for (size_t col = 0; col < n_var; col++) {
    if (!is_pivot[col]) {
      free_col.push_back(col);
    }
  }
  RingMatrix<typename F::Elt> basis = RingZeroMatrix(free_col.size(), n_var, field);
  for (size_t f = 0; f < free_col.size(); f++) {
    basis(f, free_col[f]) = EOne(field);
    for (size_t r = 0; r < E.pivots.size(); r++) {
      if (E.pivots[r] < n_var) {
        basis(f, E.pivots[r]) = ENeg(E.rows(r, free_col[f]), field);
      }
    }
  }
  return basis;
}

// A basis (the rows) of the x with x M = 0.
template <FieldDescription F>
RingMatrix<typename F::Elt> FieldLeftKernel(RingMatrix<typename F::Elt> const &M,
                                            F const &field) {
  size_t r = M.rows(), c = M.cols();
  // the reduced form of [M | I]: its rows with the pivot in I
  RingMatrix<typename F::Elt> aug = RingZeroMatrix(r, c + r, field);
  for (size_t i = 0; i < r; i++) {
    for (size_t j = 0; j < c; j++) {
      aug(i, j) = M(i, j);
    }
    aug(i, c + i) = EOne(field);
  }
  RingEchelonForm<typename F::Elt> E = FieldReducedRowEchelon(std::move(aug), field);
  std::vector<size_t> kept;
  for (size_t i = 0; i < E.pivots.size(); i++) {
    if (E.pivots[i] >= c) {
      kept.push_back(i);
    }
  }
  RingMatrix<typename F::Elt> res = RingZeroMatrix(kept.size(), r, field);
  for (size_t u = 0; u < kept.size(); u++) {
    for (size_t j = 0; j < r; j++) {
      res(u, j) = E.rows(kept[u], c + j);
    }
  }
  return res;
}

// The solution x of x B = v (B with independent rows), if any.
template <FieldDescription F>
std::optional<std::vector<typename F::Elt>>
FieldSolveRows(RingMatrix<typename F::Elt> const &B,
               std::vector<typename F::Elt> const &v, F const &field) {
  size_t r = B.rows(), c = B.cols();
  RingMatrix<typename F::Elt> M = RingZeroMatrix(r + 1, c, field);
  for (size_t i = 0; i < r; i++) {
    for (size_t j = 0; j < c; j++) {
      M(i, j) = B(i, j);
    }
  }
  for (size_t j = 0; j < c; j++) {
    M(r, j) = v[j];
  }
  RingMatrix<typename F::Elt> ker = FieldLeftKernel(M, field);
  for (size_t u = 0; u < ker.rows(); u++) {
    if (!EIsZero(ker(u, r), field)) {
      typename F::Elt inv = EInv(ENeg(ker(u, r), field), field);
      std::vector<typename F::Elt> sol(r);
      for (size_t i = 0; i < r; i++) {
        sol[i] = EMul(ker(u, i), inv, field);
      }
      return sol;
    }
  }
  return {};
}

// The inverse of the square matrix M, if it is invertible.
template <FieldDescription F>
std::optional<RingMatrix<typename F::Elt>>
FieldInverse(RingMatrix<typename F::Elt> const &M, F const &field) {
  size_t n = M.rows();
#ifdef SANITY_CHECK_MATRIX_RING
  if (M.cols() != n) {
    std::cerr << "MATRIXRING: the inverse of a " << n << " x " << M.cols()
              << " matrix\n";
    throw TerminalException{1};
  }
#endif
  RingMatrix<typename F::Elt> aug = RingZeroMatrix(n, 2 * n, field);
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      aug(i, j) = M(i, j);
    }
    aug(i, n + i) = EOne(field);
  }
  RingEchelonForm<typename F::Elt> E = FieldReducedRowEchelon(std::move(aug), field);
  if (E.pivots.size() < n || (n > 0 && E.pivots[n - 1] != n - 1)) {
    return {};
  }
  RingMatrix<typename F::Elt> inv = RingZeroMatrix(n, n, field);
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      inv(i, j) = E.rows(i, n + j);
    }
  }
  return inv;
}

// clang-format off
#endif  // SRC_MATRIX_MAT_MATRIXRING_H_
// clang-format on
