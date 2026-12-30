// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "RingDescription.h"
#include "RingEuclidean.h"
#include "ImagQuadIntegers.h"
#include "RealQuadIntegers.h"
#include "MAT_MatrixRing.h"
#include "MAT_MatrixHermiteRing.h"
#include "MAT_MatrixInt.h"
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// clang-format on

/*
  The checks of the Euclidean, Hermite and factorial rings
  (RingEuclidean.h, ImagQuadIntegers.h) and of the row Hermite normal form
  over them (MAT_MatrixHermiteRing.h), on pseudo-random elements and
  matrices of the rings listed in a file, one per line ('#' starts a
  comment):

    integer          Z (mpz_class, and fmpz_class with flint)
    polynomial p     F_p[x]
    imagquad D       the imaginary quadratic integers of discriminant D:
                     ImagQuadEuclideanRing for D = -3, -4, -7, -8, -11, and
                     ImagQuadFactorialRing for the nine D of class number 1
    realquad D       RealQuadEuclideanRing, the real quadratic integers of
                     discriminant D, for the 16 norm-Euclidean D

  Every result is checked against its definition or an independent
  computation:
  - the Euclidean division (a = q b + r, the size of r below that of b),
    the extended gcd (s a + t b = g, u a + v b = 0, s v - t u a unit, g
    dividing a and b);
  - the representatives: a = q b + r, r unchanged when a changes by a
    multiple of b and b by a unit;
  - the Hermite normal form: U M = H over zeros, U invertible, H in echelon
    form with normalized pivots and reduced entries above them, and the
    same H for V M and for M with redundant rows, V invertible random
    (the uniqueness); for Z the H of ComputeRowHermiteNormalForm;
  - the factorization: the product is the element, the factors are
    normalized, distinct and prime (EIsPrime), the elements for which
    EIsPrime holds are those of one factor of exponent 1, and the
    factorization of a b is the union of those of a and b; for the
    imaginary quadratic integers the primes dividing a rational prime l
    are those of the splitting law (the roots of the
    minimal polynomial of omega modulo l, by trial), the inert l have no
    element of norm l (a search), and the two descriptions agree for the
    Euclidean D; for the real quadratic integers the primes dividing l
    follow the splitting law, the fundamental unit is that of a table,
    and the normal form is the same for the +-eps^k x.
 */

struct TestContext {
  std::string label;
  int n_error = 0;
  std::mt19937_64 gen{12345};
  void fail(std::string const &msg) {
    std::cerr << label << " ERROR: " << msg << "\n";
    n_error += 1;
  }
  int64_t rand_int(int64_t lo, int64_t hi) {
    return std::uniform_int_distribution<int64_t>(lo, hi)(gen);
  }
};

template <typename R>
using EltGen = std::function<typename R::Elt()>;

template <RingDescription R>
bool MatEqual(RingMatrix<typename R::Elt> const &A,
              RingMatrix<typename R::Elt> const &B, R const &ring) {
  if (A.rows() != B.rows() || A.cols() != B.cols()) {
    return false;
  }
  for (size_t i = 0; i < A.entries.size(); i++) {
    if (!EEqual(A.entries[i], B.entries[i], ring)) {
      return false;
    }
  }
  return true;
}

template <BezoutRingDescription R>
void CheckGcdEx(typename R::Elt const &a, typename R::Elt const &b,
                R const &ring, TestContext &ctx) {
  RingGcdEx<typename R::Elt> gx = EGcdEx(a, b, ring);
  if (!EEqual(EAdd(EMul(gx.s, a, ring), EMul(gx.t, b, ring), ring), gx.g,
              ring)) {
    ctx.fail("s a + t b is not g");
  }
  if (!EIsZero(EAdd(EMul(gx.u, a, ring), EMul(gx.v, b, ring), ring), ring)) {
    ctx.fail("u a + v b is not 0");
  }
  if (!EIsUnit(ESub(EMul(gx.s, gx.v, ring), EMul(gx.t, gx.u, ring), ring),
               ring)) {
    ctx.fail("s v - t u is not a unit");
  }
  if constexpr (HermiteRingDescription<R>) {
    if (!EDivides(gx.g, a, ring) || !EDivides(gx.g, b, ring)) {
      ctx.fail("the gcd does not divide a and b");
    }
  }
}

template <EuclideanRingDescription R>
void CheckEuclidean(R const &ring, EltGen<R> const &rnd, TestContext &ctx) {
  for (int iter = 0; iter < 1000; iter++) {
    typename R::Elt a = rnd(), b = rnd();
    if (EIsZero(b, ring)) {
      continue;
    }
    RingDivision<typename R::Elt> d = EDivRem(a, b, ring);
    if (!EEqual(EAdd(EMul(d.quo, b, ring), d.rem, ring), a, ring)) {
      ctx.fail("a is not q b + r");
    }
    if (!EIsZero(d.rem, ring) &&
        !(EEuclideanSize(d.rem, ring) < EEuclideanSize(b, ring))) {
      ctx.fail("the remainder is not smaller than the divisor");
    }
    CheckGcdEx(a, b, ring, ctx);
  }
}

// An invertible matrix: a product of transvections, exchanges and
// multiplications of a row by a unit.
template <HermiteRingDescription R>
RingMatrix<typename R::Elt> RandomInvertible(size_t n, R const &ring,
                                             EltGen<R> const &rnd,
                                             TestContext &ctx) {
  RingMatrix<typename R::Elt> V = RingIdentityMatrix(n, ring);
  for (size_t iter = 0; iter < 3 * n; iter++) {
    size_t i = static_cast<size_t>(ctx.rand_int(0, static_cast<int64_t>(n) - 1));
    size_t j = static_cast<size_t>(ctx.rand_int(0, static_cast<int64_t>(n) - 1));
    int64_t kind = ctx.rand_int(0, 2);
    if (kind == 0 && i != j) {
      typename R::Elt c = rnd();
      for (size_t k = 0; k < n; k++) {
        V(i, k) = EAdd(V(i, k), EMul(c, V(j, k), ring), ring);
      }
    } else if (kind == 1) {
      V.swap_rows(i, j);
    } else {
      typename R::Elt x = rnd();
      typename R::Elt u = EUnitNormal(x, ring);
      for (size_t k = 0; k < n; k++) {
        V(i, k) = EMul(u, V(i, k), ring);
      }
    }
  }
  return V;
}

template <HermiteRingDescription R>
void CheckHermite(R const &ring, EltGen<R> const &rnd, TestContext &ctx) {
  using Elt = typename R::Elt;
  // the representatives
  for (int iter = 0; iter < 1000; iter++) {
    Elt a = rnd(), b = rnd(), c = rnd(), x = rnd();
    if (EIsZero(b, ring)) {
      continue;
    }
    RingDivision<Elt> d = ECanonicalDivRem(a, b, ring);
    if (!EEqual(EAdd(EMul(d.quo, b, ring), d.rem, ring), a, ring)) {
      ctx.fail("a is not q b + r for the representative");
    }
    Elt a2 = EAdd(a, EMul(c, b, ring), ring);
    Elt b2 = EMul(EUnitNormal(x, ring), b, ring);
    if (!EEqual(ECanonicalDivRem(a2, b2, ring).rem, d.rem, ring)) {
      ctx.fail("the representative depends on more than the class");
    }
    if (!EIsZero(ECanonicalDivRem(EMul(c, b, ring), b, ring).rem, ring)) {
      ctx.fail("the representative of 0 is not 0");
    }
    Elt nx = ENormalForm(x, ring);
    Elt ux = EMul(EUnitNormal(c, ring), x, ring);
    if (!EEqual(ENormalForm(ux, ring), nx, ring)) {
      ctx.fail("the normal form is not the same for the associates");
    }
    CheckGcdEx(a, b, ring, ctx);
  }
  // the Hermite normal form
  for (int iter = 0; iter < 200; iter++) {
    size_t nr = static_cast<size_t>(ctx.rand_int(1, 5));
    size_t nc = static_cast<size_t>(ctx.rand_int(1, 5));
    RingMatrix<Elt> M = RingZeroMatrix(nr, nc, ring);
    for (auto &x : M.entries) {
      x = rnd();
    }
    // a rank deficiency: the last row a combination of the others
    if (nr > 1 && ctx.rand_int(0, 2) == 0) {
      Elt c0 = rnd(), c1 = rnd();
      for (size_t j = 0; j < nc; j++) {
        M(nr - 1, j) = EAdd(EMul(c0, M(0, j), ring),
                            EMul(c1, M(nr > 2 ? 1 : 0, j), ring), ring);
      }
    }
    RingHermiteForm<Elt> F = RingRowHermiteNormalFormTransform(M, ring);
    size_t rk = F.pivots.size();
    RingMatrix<Elt> UM = RingMatrixProduct(F.U, M, ring);
    RingMatrix<Elt> Hpad = RingZeroMatrix(nr, nc, ring);
    for (size_t i = 0; i < rk; i++) {
      for (size_t j = 0; j < nc; j++) {
        Hpad(i, j) = F.H(i, j);
      }
    }
    if (!MatEqual(UM, Hpad, ring)) {
      ctx.fail("U M is not H");
    }
    if (!EIsUnit(RingDeterminant(F.U, ring), ring)) {
      ctx.fail("U is not invertible");
    }
    for (size_t i = 0; i < rk; i++) {
      size_t col = F.pivots[i];
      if (i > 0 && F.pivots[i - 1] >= col) {
        ctx.fail("the pivots are not increasing");
      }
      for (size_t j = 0; j < col; j++) {
        if (!EIsZero(F.H(i, j), ring)) {
          ctx.fail("a nonzero entry before the pivot");
        }
      }
      Elt const &piv = F.H(i, col);
      if (EIsZero(piv, ring) ||
          !EEqual(EUnitNormal(piv, ring), EOne(ring), ring)) {
        ctx.fail("a pivot not in normal form");
      }
      for (size_t k = 0; k < i; k++) {
        if (!EEqual(ECanonicalDivRem(F.H(k, col), piv, ring).rem, F.H(k, col),
                    ring)) {
          ctx.fail("an entry above a pivot is not reduced");
        }
        if (!EIsZero(F.H(i, F.pivots[k]), ring)) {
          ctx.fail("a nonzero entry below a pivot");
        }
      }
    }
    RingEchelonForm<Elt> E = RingRowHermiteNormalForm(M, ring);
    if (!MatEqual(E.rows, F.H, ring) || E.pivots != F.pivots) {
      ctx.fail("the forms with and without the transformation differ");
    }
    // the uniqueness: the same module by V M, and with redundant rows
    RingMatrix<Elt> VM =
        RingMatrixProduct(RandomInvertible(nr, ring, rnd, ctx), M, ring);
    if (!MatEqual(RingRowHermiteNormalForm(VM, ring).rows, F.H, ring)) {
      ctx.fail("the normal form of V M is not that of M");
    }
    RingMatrix<Elt> M2 = RingZeroMatrix(nr + 2, nc, ring);
    for (size_t i = 0; i < nr; i++) {
      for (size_t j = 0; j < nc; j++) {
        M2(i + 2, j) = M(i, j);
      }
    }
    for (size_t extra = 0; extra < 2; extra++) {
      for (size_t i = 0; i < nr; i++) {
        Elt c = rnd();
        for (size_t j = 0; j < nc; j++) {
          M2(extra, j) = EAdd(M2(extra, j), EMul(c, M(i, j), ring), ring);
        }
      }
    }
    if (!MatEqual(RingRowHermiteNormalForm(M2, ring).rows, F.H, ring)) {
      ctx.fail("the normal form with redundant rows is not that of M");
    }
  }
}

/*
  The factorization and the primality test EIsPrime, against each other
  and against the definition.
 */
template <FactorialRingDescription R>
void CheckFactorial(R const &ring, EltGen<R> const &rnd, TestContext &ctx) {
  using Elt = typename R::Elt;
  using Fac = RingFactorization<Elt>;
  // the factors of fac, each e times as one list
  auto f_expand = [&](Fac const &fac) -> std::vector<Elt> {
    std::vector<Elt> l;
    for (auto const &[p, e] : fac.factors) {
      for (size_t k = 0; k < e; k++) {
        l.push_back(p);
      }
    }
    return l;
  };
  auto f_same_multiset = [&](std::vector<Elt> l1,
                             std::vector<Elt> l2) -> bool {
    if (l1.size() != l2.size()) {
      return false;
    }
    for (auto const &x : l1) {
      bool found = false;
      for (size_t i = 0; i < l2.size(); i++) {
        if (EEqual(x, l2[i], ring)) {
          l2.erase(l2.begin() + static_cast<std::ptrdiff_t>(i));
          found = true;
          break;
        }
      }
      if (!found) {
        return false;
      }
    }
    return true;
  };
  for (int iter = 0; iter < 300; iter++) {
    Elt a = rnd(), b = rnd();
    if (EIsZero(a, ring) || EIsZero(b, ring)) {
      continue;
    }
    Fac fa = EFactorize(a, ring);
    if (!EIsUnit(fa.unit, ring)) {
      ctx.fail("the unit of the factorization is not a unit");
    }
    if (!EEqual(EFactorizationProduct(fa, ring), a, ring)) {
      ctx.fail("the product of the factors is not the element");
    }
    for (size_t i = 0; i < fa.factors.size(); i++) {
      auto const &[p, e] = fa.factors[i];
      if (e == 0 || !EEqual(EUnitNormal(p, ring), EOne(ring), ring)) {
        ctx.fail("a factor is not normalized, or of exponent 0");
      }
      if (!EIsPrime(p, ring)) {
        ctx.fail("a factor is not prime");
      }
      for (size_t j = 0; j < i; j++) {
        if (EEqual(fa.factors[j].first, p, ring)) {
          ctx.fail("a prime is repeated");
        }
      }
    }
    bool single = fa.factors.size() == 1 && fa.factors[0].second == 1;
    if (EIsPrime(a, ring) != single) {
      ctx.fail("EIsPrime disagrees with the factorization");
    }
    Fac fb = EFactorize(b, ring);
    Fac fab = EFactorize(EMul(a, b, ring), ring);
    std::vector<Elt> l_ab = f_expand(fa);
    for (auto const &x : f_expand(fb)) {
      l_ab.push_back(x);
    }
    if (!f_same_multiset(l_ab, f_expand(fab))) {
      ctx.fail("the factorization of a b is not the union of those of a, b");
    }
  }
}

template <typename T> int ProcessInteger() {
  using R = IntegerRing<T>;
  static_assert(EuclideanRingDescription<R>);
  static_assert(HermiteRingDescription<R>);
  static_assert(FactorialRingDescription<R>);
  R ring;
  TestContext ctx{"integer", 0, std::mt19937_64(1)};
  EltGen<R> rnd = [&]() -> T { return UniversalScalarConversion<T, int64_t>(ctx.rand_int(-60, 60)); };
  CheckEuclidean(ring, rnd, ctx);
  CheckHermite(ring, rnd, ctx);
  EltGen<R> rnd_big = [&]() -> T {
    return UniversalScalarConversion<T, int64_t>(ctx.rand_int(-1000000, 1000000));
  };
  CheckFactorial(ring, rnd_big, ctx);
  // the normal form of ComputeRowHermiteNormalForm
  for (int iter = 0; iter < 200; iter++) {
    size_t nr = static_cast<size_t>(ctx.rand_int(1, 5));
    size_t nc = static_cast<size_t>(ctx.rand_int(1, 5));
    RingMatrix<T> M = RingZeroMatrix(nr, nc, ring);
    MyMatrix<T> M2(nr, nc);
    for (size_t i = 0; i < nr; i++) {
      for (size_t j = 0; j < nc; j++) {
        M(i, j) = rnd();
        M2(i, j) = M(i, j);
      }
    }
    RingEchelonForm<T> E = RingRowHermiteNormalForm(M, ring);
    MyMatrix<T> H2 = ComputeRowHermiteNormalForm(M2).second;
    for (size_t i = 0; i < nr; i++) {
      for (size_t j = 0; j < nc; j++) {
        T val = (i < E.rows.rows()) ? E.rows(i, j) : T(0);
        if (val != H2(i, j)) {
          ctx.fail("the normal form is not that of ComputeRowHermiteNormalForm");
          i = nr;
          break;
        }
      }
    }
  }
  std::cerr << "integer n_error=" << ctx.n_error << "\n";
  return ctx.n_error;
}

int ProcessPolynomial(T_small_prime const &p) {
  using R = PolynomialRing<PrimeField>;
  static_assert(EuclideanRingDescription<R>);
  static_assert(HermiteRingDescription<R>);
  R ring{PrimeField{p}};
  TestContext ctx{"polynomial " + std::to_string(p), 0,
                  std::mt19937_64(static_cast<uint64_t>(p))};
  EltGen<R> rnd = [&]() -> Polynomial<T_residue> {
    int64_t deg = ctx.rand_int(-1, 3);
    std::vector<T_residue> c;
    for (int64_t k = 0; k <= deg; k++) {
      c.push_back(static_cast<T_residue>(
          ctx.rand_int(0, static_cast<int64_t>(p) - 1)));
    }
    return PolyFromCoeffs(std::move(c), ring);
  };
  CheckEuclidean(ring, rnd, ctx);
  CheckHermite(ring, rnd, ctx);
  std::cerr << "polynomial p=" << p << " n_error=" << ctx.n_error << "\n";
  return ctx.n_error;
}

/*
  The checks proper to the imaginary quadratic integers: the primes
  dividing a rational prime l against the roots modulo l found by trial,
  and the inert l without an element of norm l.
 */
template <typename T, bool E> int ProcessImagQuadRing(int const &D) {
  using R = ImagQuadIntegers<T, E>;
  using Elt = typename R::Elt;
  static_assert(HermiteRingDescription<R>);
  static_assert(FactorialRingDescription<R>);
  static_assert(EuclideanRingDescription<R> == E);
  R ring(D);
  TestContext ctx{std::string(E ? "euclidean" : "factorial") + " D=" +
                      std::to_string(D),
                  0, std::mt19937_64(static_cast<uint64_t>(-D))};
  EltGen<R> rnd = [&]() -> Elt {
    return {UniversalScalarConversion<T, int64_t>(ctx.rand_int(-12, 12)),
            UniversalScalarConversion<T, int64_t>(ctx.rand_int(-12, 12))};
  };
  // the existence of an element of norm n, by a search on
  // 4 N = (2 a + s b)^2 + (4 p - s^2) b^2
  auto has_norm = [&](int64_t n) -> bool {
    int64_t s = (D % 4 == 0) ? 0 : 1;
    int64_t c = -D;
    for (int64_t b = 0; c * b * b <= 4 * n; b++) {
      int64_t rest = 4 * n - c * b * b;
      for (int64_t w = 0; w * w <= rest; w++) {
        if (w * w == rest && (w - s * b) % 2 == 0) {
          return true;
        }
      }
    }
    return false;
  };
  // the splitting law
  for (int64_t l = 2; l < 400; l++) {
    if (!IsPrime(l)) {
      continue;
    }
    int64_t s = (D % 4 == 0) ? 0 : 1;
    int64_t p = (D % 4 == 0) ? -D / 4 : (1 - D) / 4;
    size_t n_root = 0;
    for (int64_t r = 0; r < l; r++) {
      if ((r * r - s * r + p) % l == 0) {
        n_root += 1;
      }
    }
    bool ramified = (D % l == 0);
    T l_T = UniversalScalarConversion<T, int64_t>(l);
    std::vector<Elt> l_prime = ring.primes_dividing_rational_prime(l_T);
    size_t n_expected = (n_root == 2) ? 2 : 1;
    if (l_prime.size() != n_expected) {
      ctx.fail("wrong number of primes above " + std::to_string(l));
      continue;
    }
    if (ramified != (n_root == 1)) {
      ctx.fail("the ramification at " + std::to_string(l));
    }
    RingFactorization<Elt> fac = EFactorize(Elt{l_T, T(0)}, ring);
    size_t e_expected = ramified ? 2 : 1;
    if (fac.factors.size() != n_expected) {
      ctx.fail("wrong factorization of " + std::to_string(l));
      continue;
    }
    for (auto const &[pi, e] : fac.factors) {
      T n_expected_pi = (n_root == 0) ? T(l_T * l_T) : l_T;
      if (e != e_expected || ring.norm(pi) != n_expected_pi) {
        ctx.fail("wrong prime above " + std::to_string(l));
      }
    }
    if (n_root == 0 && has_norm(l)) {
      ctx.fail("an inert prime is the norm of an element");
    }
  }
  if constexpr (E) {
    CheckEuclidean(ring, rnd, ctx);
  }
  CheckHermite(ring, rnd, ctx);
  CheckFactorial(ring, rnd, ctx);
  // the two descriptions agree
  if constexpr (E) {
    ImagQuadFactorialRing<T> ring_f(D);
    for (int iter = 0; iter < 300; iter++) {
      Elt a = rnd(), b = rnd();
      if (!EEqual(EGcd(a, b, ring), EGcd(a, b, ring_f), ring)) {
        ctx.fail("the gcd of the two descriptions differ");
      }
      if (EIsZero(a, ring)) {
        continue;
      }
      RingFactorization<Elt> f1 = EFactorize(a, ring);
      RingFactorization<Elt> f2 = EFactorize(a, ring_f);
      if (f1.unit != f2.unit || f1.factors != f2.factors) {
        ctx.fail("the factorization of the two descriptions differ");
      }
    }
  }
  std::cerr << ctx.label << " T=" << (std::is_same_v<T, mpz_class> ? "mpz" : "other")
            << " n_error=" << ctx.n_error << "\n";
  return ctx.n_error;
}

template <typename T> int ProcessImagQuad(int const &D) {
  int n_error = 0;
  if (ImagQuadEuclideanRing<T>::is_admissible(D)) {
    n_error += ProcessImagQuadRing<T, true>(D);
  }
  if (!ImagQuadFactorialRing<T>::is_admissible(D)) {
    std::cerr << "imagquad D=" << D << " ERROR: not of class number 1\n";
    return n_error + 1;
  }
  n_error += ProcessImagQuadRing<T, false>(D);
  return n_error;
}

/*
  The real quadratic integers: the fundamental unit against a table, the
  normal form of the associates +-eps^k x, and the splitting law.
 */
template <typename T> int ProcessRealQuadRing(int const &D) {
  using R = RealQuadEuclideanRing<T>;
  using Elt = typename R::Elt;
  static_assert(EuclideanRingDescription<R>);
  static_assert(HermiteRingDescription<R>);
  static_assert(FactorialRingDescription<R>);
  R ring(D);
  TestContext ctx{"realquad D=" + std::to_string(D), 0,
                  std::mt19937_64(static_cast<uint64_t>(D))};
  EltGen<R> rnd = [&]() -> Elt {
    return {UniversalScalarConversion<T, int64_t>(ctx.rand_int(-12, 12)),
            UniversalScalarConversion<T, int64_t>(ctx.rand_int(-12, 12))};
  };
  int64_t s = (D % 4 == 0) ? 0 : 1;
  // the fundamental units (u + v sqrt(D)) / 2 of the tables of the
  // literature, e.g. 170 + 39 sqrt(19) for D = 76
  std::vector<std::vector<int64_t>> l_unit_table{
      {5, 1, 1},    {8, 2, 1},     {12, 4, 1},   {13, 3, 1},
      {17, 8, 2},   {21, 5, 1},    {24, 10, 2},  {28, 16, 3},
      {29, 5, 1},   {33, 46, 8},   {37, 12, 2},  {41, 64, 10},
      {44, 20, 3},  {57, 302, 40}, {73, 2136, 250}, {76, 340, 39}};
  bool found = false;
  for (auto const &e : l_unit_table) {
    if (e[0] == D) {
      found = true;
      Elt eps{UniversalScalarConversion<T, int64_t>((e[1] - s * e[2]) / 2),
              UniversalScalarConversion<T, int64_t>(e[2])};
      if (!EEqual(ring.eps, eps, ring)) {
        ctx.fail("the fundamental unit is not that of the table");
      }
    }
  }
  if (!found) {
    ctx.fail("no fundamental unit in the table");
  }
  if (!EIsUnit(ring.eps, ring) ||
      !EEqual(EMul(ring.eps, ring.eps_inv, ring), EOne(ring), ring)) {
    ctx.fail("eps is not a unit of inverse eps_inv");
  }
  // the normal form of the associates
  for (int iter = 0; iter < 300; iter++) {
    Elt x = rnd();
    if (EIsZero(x, ring)) {
      continue;
    }
    Elt nx = ENormalForm(x, ring);
    if (!EEqual(EUnitNormal(nx, ring), EOne(ring), ring)) {
      ctx.fail("the normal form is not in normal form");
    }
    int64_t k = ctx.rand_int(-4, 4);
    Elt y = x;
    for (int64_t i = 0; i < k; i++) {
      y = EMul(ring.eps, y, ring);
    }
    for (int64_t i = 0; i < -k; i++) {
      y = EMul(ring.eps_inv, y, ring);
    }
    if (ctx.rand_int(0, 1) == 1) {
      y = ENeg(y, ring);
    }
    if (!EEqual(ENormalForm(y, ring), nx, ring)) {
      ctx.fail("the normal form differs for +-eps^k x");
    }
  }
  // the splitting law
  int64_t p = (D % 4 == 0) ? -D / 4 : (1 - D) / 4;
  for (int64_t l = 2; l < 400; l++) {
    if (!IsPrime(l)) {
      continue;
    }
    size_t n_root = 0;
    for (int64_t r = 0; r < l; r++) {
      if ((((r * r - s * r + p) % l) + l) % l == 0) {
        n_root += 1;
      }
    }
    bool ramified = (D % l == 0);
    T l_T = UniversalScalarConversion<T, int64_t>(l);
    std::vector<Elt> l_prime = ring.primes_dividing_rational_prime(l_T);
    size_t n_expected = (n_root == 2) ? 2 : 1;
    if (l_prime.size() != n_expected || ramified != (n_root == 1)) {
      ctx.fail("the primes dividing " + std::to_string(l));
      continue;
    }
    RingFactorization<Elt> fac = EFactorize(Elt{l_T, T(0)}, ring);
    size_t e_expected = ramified ? 2 : 1;
    if (fac.factors.size() != n_expected) {
      ctx.fail("wrong factorization of " + std::to_string(l));
      continue;
    }
    for (auto const &[pi, e] : fac.factors) {
      T n_expected_pi = (n_root == 0) ? T(l_T * l_T) : l_T;
      if (e != e_expected || T_abs(ring.norm(pi)) != n_expected_pi) {
        ctx.fail("wrong prime above " + std::to_string(l));
      }
    }
  }
  CheckEuclidean(ring, rnd, ctx);
  CheckHermite(ring, rnd, ctx);
  CheckFactorial(ring, rnd, ctx);
  std::cerr << ctx.label << " T=" << (std::is_same_v<T, mpz_class> ? "mpz" : "other")
            << " n_error=" << ctx.n_error << "\n";
  return ctx.n_error;
}

int main(int argc, char *argv[]) {
  try {
    if (argc != 2) {
      std::cerr << "Test_EuclideanRings [cases_file]\n";
      return 1;
    }
    std::ifstream is(argv[1]);
    if (!is) {
      std::cerr << "Test_EuclideanRings: cannot open " << argv[1] << "\n";
      return 1;
    }
    int n_error = 0;
    int n_case = 0;
    std::string line;
    while (std::getline(is, line)) {
      size_t pos = line.find('#');
      if (pos != std::string::npos) {
        line = line.substr(0, pos);
      }
      std::istringstream iss(line);
      std::string kind;
      if (!(iss >> kind)) {
        continue;
      }
      n_case += 1;
      if (kind == "integer") {
        n_error += ProcessInteger<mpz_class>();
#ifdef ENABLE_FLINT_SUPPORT
        n_error += ProcessInteger<fmpz_class>();
#endif
      } else if (kind == "polynomial") {
        T_small_prime p;
        iss >> p;
        n_error += ProcessPolynomial(p);
      } else if (kind == "imagquad") {
        int D;
        iss >> D;
        n_error += ProcessImagQuad<mpz_class>(D);
#ifdef ENABLE_FLINT_SUPPORT
        n_error += ProcessImagQuad<fmpz_class>(D);
#endif
      } else if (kind == "realquad") {
        int D;
        iss >> D;
        n_error += ProcessRealQuadRing<mpz_class>(D);
#ifdef ENABLE_FLINT_SUPPORT
        n_error += ProcessRealQuadRing<fmpz_class>(D);
#endif
      } else {
        std::cerr << "Test_EuclideanRings: unknown case " << kind << "\n";
        return 1;
      }
    }
    if (n_case == 0) {
      std::cerr << "Test_EuclideanRings: no case in " << argv[1] << "\n";
      return 1;
    }
    if (n_error > 0) {
      std::cerr << "Test_EuclideanRings: " << n_error << " errors\n";
      return 1;
    }
    std::cerr << "Normal termination of Test_EuclideanRings\n";
    return 0;
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of Test_EuclideanRings\n";
    exit(e.eVal);
  }
}
