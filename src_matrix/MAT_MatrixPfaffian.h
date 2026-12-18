// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_MATRIX_MAT_MATRIXPFAFFIAN_H_
#define SRC_MATRIX_MAT_MATRIXPFAFFIAN_H_

// Pfaffian of a skew-symmetric matrix A (A^T = -A, zero diagonal).
//
// For n = 2m the Pfaffian is the sum over the perfect matchings
// {i_1 j_1}, ..., {i_m j_m} (i_k < j_k) of {0, ..., n-1}
//     Pf(A) = sum sign(i_1 j_1 ... i_m j_m) A(i_1, j_1) ... A(i_m, j_m),
// the sign being the one of the permutation i_1 j_1 ... i_m j_m. It is zero
// for n odd, Pf of the empty matrix is 1, and Pf(A)^2 = det(A).
//
// Several methods are collected here:
//  --- PfaffianMatCombinatorial: the sum over the perfect matchings, by the
//      expansion along the first row
//          Pf(A) = sum_{j > 0} (-1)^(j+1) A(0, j) Pf(A without rows/cols 0, j).
//      It has (n-1)!! terms, kept as a slow control for consistency checks.
//  --- PfaffianMatKernel: elimination over a field. The elementary operations
//      are done on both sides, A -> E A E^T, which keeps A skew-symmetric and
//      multiplies the Pfaffian by det(E):
//        * exchanging the indices i and j on both sides negates Pf(A),
//        * adding c times row/col j to row/col i (i != j) leaves Pf(A) as is.
//      With the pivot p = A(k, k+1) != 0, the rows/cols k and k+1 clear the
//      rest of the rows/cols k and k+1, giving the block-diagonal matrix
//      [[0, p], [-p, 0]] + B and Pf(A) = p Pf(B), where B is the Schur
//      complement
//          B(i, j) = A(i, j) + (A(k+1, i) A(k, j) - A(k, i) A(k+1, j)) / p.
//      Only the upper triangle is updated, so it costs about n^3 / 3.
//  --- PfaffianMatBareiss: the fraction-free elimination, the analogue of
//      DeterminantMatBareiss, valid over an integral domain. After s steps the
//      entry (i, j), i < j, of the active block is the Pfaffian minor
//      Pf(A[S, i, j]) on the indices S = {0, ..., 2s-1} followed by i, j.
//      Knuth's identity for overlapping Pfaffians, with a = 2s, b = 2s+1,
//          Pf(A[S]) Pf(A[S, a, b, i, j]) = Pf(A[S, a, b]) Pf(A[S, i, j])
//                                        - Pf(A[S, a, i]) Pf(A[S, b, j])
//                                        + Pf(A[S, a, j]) Pf(A[S, b, i]),
//      gives the next step with an exact division by the previous pivot
//      Pf(A[S]). The entries stay minors of A, so their size is controlled,
//      and the last pivot is Pf(A). A zero pivot is replaced by exchanging
//      indices of the active block on both sides.
//  --- PfaffianMatDivisionFree: the analogue of DeterminantMatBerkowitz, with
//      only +, -, * (valid over any commutative ring, also with zero
//      divisors). It computes the polynomial Pf(lambda J + A), J the standard
//      matching (J(2t, 2t+1) = 1), of constant term Pf(A). For
//      A = [[A11, C], [-C^T, D]], A11 of size 2, the Schur complement gives
//          Pf(lambda J + A) = Pf(D') (lambda + A(0, 1) + c0^T D'^{-1} c1),
//      with D' = lambda J' + D and c0, c1 the rows of C. Expanding
//          D'^{-1} = - sum_k lambda^{-k-1} (J' D)^k J'
//      and multiplying by the polynomial Pf(D') (Pf(D') D'^{-1} is
//      polynomial, the negative powers cancel) gives the coefficients from
//      the ones of Pf(D') and g_k = c0^T (J' D)^k J' c1. Peeling the pairs of
//      indices from the bottom-right corner costs O(n^4).
//  --- PfaffianMatUnitReduce: the elimination with unit pivots, for the rings
//      with zero divisors opting into determinant_division_free (jets). The
//      residual block without unit entries is done by PfaffianMatDivisionFree.
//  --- PfaffianMat: the dispatch entry point, selecting the method from the
//      type traits of T, like DeterminantMat: Bareiss for the types opting
//      into it (first tried over TryInt64 for the big integers), the unit
//      pivots for the jets, the elimination for the other fields, and the
//      overlying field for the other rings.
//
// All the functions check that the input is skew-symmetric.

// clang-format off
#include "MAT_MatrixFund.h"
#include "MAT_MatrixDeterminant.h"
#include <utility>
#include <vector>
// clang-format on

template <typename T> bool IsSkewSymmetricMatrix(MyMatrix<T> const &A) {
  int n = A.rows();
  if (A.cols() != n)
    return false;
  for (int i = 0; i < n; i++) {
    if (A(i, i) != 0)
      return false;
    for (int j = i + 1; j < n; j++)
      if (A(i, j) != -A(j, i))
        return false;
  }
  return true;
}

template <typename T> void CheckSkewSymmetricMatrix(MyMatrix<T> const &A) {
  if (!IsSkewSymmetricMatrix(A)) {
    std::cerr << "Pfaffian: the matrix is not skew-symmetric\n";
    throw TerminalException{1};
  }
}

// The sum over the perfect matchings of the indices l_idx[0..m-1], by the
// expansion along the first index. Only the entries A(i, j), i < j, are read.
template <typename T>
T PfaffianMatCombinatorialKernel(MyMatrix<T> const &A,
                                 std::vector<int> const &l_idx) {
  size_t m = l_idx.size();
  if (m == 0)
    return T(1);
  if (m % 2 == 1)
    return T(0);
  int i0 = l_idx[0];
  std::vector<int> l_sub(m - 2);
  T sum(0);
  for (size_t t = 1; t < m; t++) {
    T const &a = A(i0, l_idx[t]);
    if (a == 0)
      continue;
    size_t pos = 0;
    for (size_t u = 1; u < m; u++)
      if (u != t)
        l_sub[pos++] = l_idx[u];
    T term = a * PfaffianMatCombinatorialKernel(A, l_sub);
    // l_idx[t] is at the position t, giving the sign (-1)^(t+1).
    if (t % 2 == 1)
      sum += term;
    else
      sum -= term;
  }
  return sum;
}

template <typename T> T PfaffianMatCombinatorial(MyMatrix<T> const &A) {
  CheckSkewSymmetricMatrix(A);
  int n = A.rows();
  std::vector<int> l_idx(n);
  for (int i = 0; i < n; i++)
    l_idx[i] = i;
  return PfaffianMatCombinatorialKernel(A, l_idx);
}

// Exchanges the indices a and b of the skew-symmetric matrix M on both sides
// (rows and columns). It negates the Pfaffian.
template <typename T> void PfaffianSwapIndices(MyMatrix<T> &M, int a, int b) {
  if (a == b)
    return;
  M.row(a).swap(M.row(b));
  M.col(a).swap(M.col(b));
}

// The elimination over a field, see the header comment. At step k (k even)
// the active block is the indices k, ..., n-1. A pivot A(i, j), i < j, of the
// active block is chosen by f_valid (all non-zero entries over a field, the
// unit ones for the jets) and the cost of SelectBestPivot, and moved to the
// position (k, k+1) by exchanging indices on both sides. If there is no valid
// pivot, f_residual gets the active block and returns its Pfaffian.
template <typename T, typename Fvalid, typename Fresidual>
T PfaffianMatEliminate(MyMatrix<T> const &Input, Fvalid const &f_valid,
                       Fresidual const &f_residual) {
  CheckSkewSymmetricMatrix(Input);
  int n = Input.rows();
  if (n % 2 == 1)
    return T(0);
  MyMatrix<T> M = Input;
  T pf(1);
  bool neg = false;
  for (int k = 0; k < n; k += 2) {
    int pr = -1, pc = -1;
    decltype(f_cost_pivot(std::declval<T>())) best_cost{};
    for (int i = k; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        T const &x = M(i, j);
        if (x == 0 || !f_valid(x))
          continue;
        auto cost = f_cost_pivot(x);
        if (pr == -1 || is_preferable_pivot(cost, best_cost)) {
          pr = i;
          pc = j;
          best_cost = cost;
        }
      }
    if (pr == -1) {
      int d = n - k;
      MyMatrix<T> R(d, d);
      for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
          R(i, j) = M(k + i, k + j);
      pf = pf * f_residual(R);
      return neg ? -pf : pf;
    }
    // Move the pivot to (k, k+1): pr goes to k, then pc to k+1. Since
    // k <= pr < pc, the first exchange does not move pc.
    if (pr != k) {
      PfaffianSwapIndices(M, pr, k);
      neg = !neg;
    }
    if (pc != k + 1) {
      PfaffianSwapIndices(M, pc, k + 1);
      neg = !neg;
    }
    T const p = M(k, k + 1);
    pf = pf * p;
    // The Schur complement on the upper triangle of the indices >= k+2.
    for (int i = k + 2; i < n; i++) {
      T alpha = M(k, i) / p;
      T beta = M(k + 1, i) / p;
      if (alpha == 0 && beta == 0)
        continue;
      for (int j = i + 1; j < n; j++) {
        // M(i, j) += (M(k+1, i) M(k, j) - M(k, i) M(k+1, j)) / p
        AddMul(M(i, j), beta, M(k, j));
        SubMul(M(i, j), alpha, M(k + 1, j));
        M(j, i) = -M(i, j);
      }
    }
  }
  return neg ? -pf : pf;
}

template <typename T> T PfaffianMatKernel(MyMatrix<T> const &Input) {
  static_assert(is_ring_field<T>::value,
                "Requires T to be a field in PfaffianMatKernel");
  auto f_valid = [](T const &) -> bool { return true; };
  // Over a field, no valid pivot means that the active block is zero.
  auto f_residual = [](MyMatrix<T> const &R) -> T {
    return R.rows() == 0 ? T(1) : T(0);
  };
  return PfaffianMatEliminate(Input, f_valid, f_residual);
}

// The fraction-free elimination, see the header comment. Only the entries
// M(i, j), i < j, of the active block are used; M(j, i) = -M(i, j) is kept so
// that the exchanges of indices stay correct.
template <typename T> T PfaffianMatBareiss(MyMatrix<T> const &Input) {
  CheckSkewSymmetricMatrix(Input);
  int n = Input.rows();
  if (n == 0)
    return T(1);
  if (n % 2 == 1)
    return T(0);
  MyMatrix<T> M = Input;
  T prev(1);
  bool neg = false;
  for (int k = 0; k < n; k += 2) {
    if (M(k, k + 1) == 0) {
      int pr = -1, pc = -1;
      for (int i = k; i < n && pr == -1; i++)
        for (int j = i + 1; j < n; j++)
          if (M(i, j) != 0) {
            pr = i;
            pc = j;
            break;
          }
      if (pr == -1)
        return T(0);
      // Since k <= pr < pc, the first exchange does not move pc.
      if (pr != k) {
        PfaffianSwapIndices(M, pr, k);
        neg = !neg;
      }
      if (pc != k + 1) {
        PfaffianSwapIndices(M, pc, k + 1);
        neg = !neg;
      }
    }
    if (k + 2 == n)
      break;
    T const &p = M(k, k + 1);
    for (int i = k + 2; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        T val = p * M(i, j);
        SubMul(val, M(k, i), M(k + 1, j));
        AddMul(val, M(k, j), M(k + 1, i));
        T quot = val / prev; // exact division by Knuth's identity
#ifdef SANITY_CHECK_MAT_MATRIX
        terminate_in_arithmetic_error<T>();
        if (quot * prev != val) {
          std::cerr << "PfaffianMatBareiss: non-exact division, T is not an "
                       "integral domain\n";
          throw TerminalException{1};
        }
#endif
        M(i, j) = quot;
        M(j, i) = -quot;
      }
    prev = p;
    // Deferred overflow check (no-op except for TryInt64-like types).
    terminate_in_arithmetic_error<T>();
  }
  T const &pf = M(n - 2, n - 1);
  return neg ? -pf : pf;
}

// The division-free computation of Pf(lambda J + A), see the header comment.
// q[t] is the coefficient of lambda^(deg - t) of Pf(lambda J' + D) for the
// block D = A[k+2 .., k+2 ..], of degree deg = (n - k - 2) / 2.
template <typename T> T PfaffianMatDivisionFree(MyMatrix<T> const &A) {
  CheckSkewSymmetricMatrix(A);
  int n = A.rows();
  if (n % 2 == 1)
    return T(0);
  int m = n / 2;
  std::vector<T> q(1, T(1));
  std::vector<T> g, y, z, p;
  // v -> J' v: (J' v)(2t) = v(2t+1), (J' v)(2t+1) = -v(2t).
  auto apply_j = [](std::vector<T> &v) -> void {
    for (size_t t = 0; t + 1 < v.size(); t += 2) {
      T tmp = v[t + 1];
      v[t + 1] = -v[t];
      v[t] = std::move(tmp);
    }
  };
  for (int k = n - 2; k >= 0; k -= 2) {
    int d = n - k - 2;
    int deg = d / 2;
    int o = k + 2;
    // g_kk = c0^T (J' D)^kk J' c1 for kk < deg.
    g.assign(deg, T(0));
    if (deg > 0) {
      y.resize(d);
      z.resize(d);
      for (int r = 0; r < d; r++)
        y[r] = A(k + 1, o + r);
      apply_j(y);
      for (int kk = 0; kk < deg; kk++) {
        T w(0);
        for (int r = 0; r < d; r++)
          AddMul(w, A(k, o + r), y[r]);
        g[kk] = w;
        if (kk + 1 < deg) {
          for (int r = 0; r < d; r++) {
            T sum(0);
            for (int c = 0; c < d; c++)
              AddMul(sum, A(o + r, o + c), y[c]);
            z[r] = sum;
          }
          apply_j(z);
          std::swap(y, z);
        }
      }
    }
    // Pf(lambda J + A_k) = (lambda + a) q - sum_{t + kk <= deg - 1}
    //                      q[t] g[kk] lambda^(deg - 1 - t - kk).
    T const &a = A(k, k + 1);
    p.assign(deg + 2, T(0));
    for (int t = 0; t <= deg; t++) {
      p[t] += q[t];
      AddMul(p[t + 1], a, q[t]);
    }
    for (int t = 0; t < deg; t++)
      for (int kk = 0; t + kk < deg; kk++)
        SubMul(p[t + kk + 2], q[t], g[kk]);
    std::swap(q, p);
  }
  return q[m];
}

// Unit pivots (non-zero constant term), so that the divisions are exact. The
// residual block, whose entries are all zero divisors, is done by the
// division-free algorithm: it is typically small (the corank at the
// degeneracy point).
template <typename T> T PfaffianMatUnitReduce(MyMatrix<T> const &Input) {
  using Tct = std::decay_t<decltype(constant_term(std::declval<T const &>()))>;
  auto f_valid = [](T const &x) -> bool { return constant_term(x) != Tct(0); };
  auto f_residual = [](MyMatrix<T> const &R) -> T {
    return PfaffianMatDivisionFree(R);
  };
  return PfaffianMatEliminate(Input, f_valid, f_residual);
}

// Types opting into Bareiss (see DeterminantMat): the integer rings and the
// exact fields. The big integers are first tried over TryInt64, falling back
// to the exact computation on an overflow.
template <typename T>
requires (use_bareiss_for_determinants<T>::value)
inline T PfaffianMat(MyMatrix<T> const &Input) {
  if constexpr (use_try_int64<T>::value) {
    try {
      MyMatrix<TryInt64> M = ConvertMatrixToTryInt64(Input);
      TryInt64 pf = PfaffianMatBareiss(M);
      // Reports an overflow from the last iteration or the final negation.
      terminate_in_arithmetic_error<TryInt64>();
      return ConvertFromTryInt64<T>(pf);
    } catch (TryIntException const &) {
      return PfaffianMatBareiss(Input);
    }
  } else {
    return PfaffianMatBareiss(Input);
  }
}

template <typename T>
requires (!use_bareiss_for_determinants<T>::value &&
          is_ring_field<T>::value && determinant_division_free<T>::value)
inline T PfaffianMat(MyMatrix<T> const &Input) {
  return PfaffianMatUnitReduce(Input);
}

template <typename T>
requires (!use_bareiss_for_determinants<T>::value &&
          is_ring_field<T>::value && !determinant_division_free<T>::value)
inline T PfaffianMat(MyMatrix<T> const &Input) {
  return PfaffianMatKernel(Input);
}

// Any other non-field ring: the elimination is done in the overlying field.
template <typename T>
requires (!use_bareiss_for_determinants<T>::value && !is_ring_field<T>::value)
inline T PfaffianMat(MyMatrix<T> const &Input) {
  using Tfield = typename overlying_field<T>::field_type;
  MyMatrix<Tfield> InputF = UniversalMatrixConversion<Tfield, T>(Input);
  Tfield pf_field = PfaffianMatKernel(InputF);
  return UniversalScalarConversion<T, Tfield>(pf_field);
}

// clang-format off
#endif  // SRC_MATRIX_MAT_MATRIXPFAFFIAN_H_
// clang-format on
