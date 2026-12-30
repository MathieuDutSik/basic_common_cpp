// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_RINGALGEBRA_H_
#define SRC_NUMBER_PARAM_RINGALGEBRA_H_
// clang-format off
#include "RingDescription.h"
#include "RingPolynomial.h"
#include "ExceptionsFunc.h"
#include <concepts>
#include <cstddef>
#include <iostream>
#include <vector>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_RING_ALGEBRA
#endif

/*
  The finite dimensional algebras over a field K, as ring descriptions
  (RingDescription.h): an element is its vector of coordinates on a basis
  of the algebra over K.

  A description A of such an algebra has
  - A::Elt = std::vector<K::Elt>, A::is_algebra = true;
  - A.base, the description of K, and A.dim, the dimension;
  - EOne(A) and EMul(a, b, A), which depend on how the algebra is given.
  The operations of the vector space (EZero, EAdd, ESub, ENeg, EIsZero,
  EEqual and the product EScale by a scalar of K) are the same for all, and
  written once below, for the concept CoordinateAlgebra.

  StructureConstantAlgebra is the algebra given by its structure constants:
  the products e_i e_j of the basis elements. An algebra spanned by
  matrices, whose products are cheaper as matrices, is another description
  of the same kind (MatrixAlgebraModP in src_genera).
 */
template <typename A>
concept CoordinateAlgebra =
    A::is_algebra && FieldDescription<decltype(A::base)> &&
    std::same_as<typename A::Elt,
                 std::vector<typename decltype(A::base)::Elt>> &&
    requires(A const &a) {
      { a.dim } -> std::convertible_to<size_t>;
    };

template <CoordinateAlgebra A> typename A::Elt EZero(A const &alg) {
  return typename A::Elt(alg.dim, EZero(alg.base));
}

template <CoordinateAlgebra A>
typename A::Elt EAdd(typename A::Elt a, typename A::Elt const &b,
                     A const &alg) {
  for (size_t i = 0; i < alg.dim; i++) {
    a[i] = EAdd(a[i], b[i], alg.base);
  }
  return a;
}

template <CoordinateAlgebra A>
typename A::Elt ESub(typename A::Elt a, typename A::Elt const &b,
                     A const &alg) {
  for (size_t i = 0; i < alg.dim; i++) {
    a[i] = ESub(a[i], b[i], alg.base);
  }
  return a;
}

template <CoordinateAlgebra A>
typename A::Elt ENeg(typename A::Elt a, A const &alg) {
  for (auto &x : a) {
    x = ENeg(x, alg.base);
  }
  return a;
}

template <CoordinateAlgebra A>
bool EIsZero(typename A::Elt const &a, A const &alg) {
  for (auto const &x : a) {
    if (!EIsZero(x, alg.base)) {
      return false;
    }
  }
  return true;
}

template <CoordinateAlgebra A>
bool EEqual(typename A::Elt const &a, typename A::Elt const &b,
            A const &alg) {
  for (size_t i = 0; i < alg.dim; i++) {
    if (!EEqual(a[i], b[i], alg.base)) {
      return false;
    }
  }
  return true;
}

// c a, c in the base field.
template <CoordinateAlgebra A>
typename A::Elt EScale(typename decltype(A::base)::Elt const &c,
                       typename A::Elt a, A const &alg) {
  for (auto &x : a) {
    x = EMul(c, x, alg.base);
  }
  return a;
}

// The basis element e_i.
template <CoordinateAlgebra A>
typename A::Elt AlgebraBasisElement(size_t i, A const &alg) {
  typename A::Elt e = EZero(alg);
  e[i] = EOne(alg.base);
  return e;
}

// g(z) for a polynomial g over the base field, by Horner.
template <CoordinateAlgebra A>
typename A::Elt
AlgebraEvalPolynomial(Polynomial<typename decltype(A::base)::Elt> const &g,
                      typename A::Elt const &z, A const &alg) {
  typename A::Elt res = EZero(alg);
  typename A::Elt one = EOne(alg);
  for (size_t k = g.size(); k-- > 0;) {
    res = EAdd(EMul(res, z, alg), EScale(g[k], one, alg), alg);
  }
  return res;
}

/*
  The algebra of dimension dim over the field K given by its structure
  constants: table[i * dim + j] is e_i e_j, and one is the unit. It is
  associative with unit; it need not be commutative. Built by
  MakeStructureConstantAlgebra, which checks the unit (and, under
  SANITY_CHECK_RING_ALGEBRA_EXTENSIVE, the associativity).
 */
template <FieldDescription K> struct StructureConstantAlgebra {
  using Elt = std::vector<typename K::Elt>;
  static constexpr bool is_field = false;
  static constexpr bool is_algebra = true;
  K base;
  size_t dim;
  std::vector<Elt> table;
  Elt one;
};

template <FieldDescription K>
typename StructureConstantAlgebra<K>::Elt
EOne(StructureConstantAlgebra<K> const &alg) {
  return alg.one;
}

template <FieldDescription K>
typename StructureConstantAlgebra<K>::Elt
EMul(typename StructureConstantAlgebra<K>::Elt const &a,
     typename StructureConstantAlgebra<K>::Elt const &b,
     StructureConstantAlgebra<K> const &alg) {
  size_t n = alg.dim;
  typename StructureConstantAlgebra<K>::Elt c(n, EZero(alg.base));
  for (size_t i = 0; i < n; i++) {
    if (EIsZero(a[i], alg.base)) {
      continue;
    }
    for (size_t j = 0; j < n; j++) {
      if (EIsZero(b[j], alg.base)) {
        continue;
      }
      auto f = EMul(a[i], b[j], alg.base);
      auto const &t = alg.table[i * n + j];
      for (size_t l = 0; l < n; l++) {
        if (!EIsZero(t[l], alg.base)) {
          c[l] = EAdd(c[l], EMul(f, t[l], alg.base), alg.base);
        }
      }
    }
  }
  return c;
}

template <FieldDescription K>
StructureConstantAlgebra<K>
MakeStructureConstantAlgebra(K const &base, size_t dim,
                             std::vector<std::vector<typename K::Elt>> table,
                             std::vector<typename K::Elt> one) {
  StructureConstantAlgebra<K> alg{base, dim, std::move(table), std::move(one)};
#ifdef SANITY_CHECK_RING_ALGEBRA
  if (alg.table.size() != dim * dim || alg.one.size() != dim) {
    std::cerr << "RINGALGEBRA: " << alg.table.size()
              << " structure constants and a unit of size " << alg.one.size()
              << " for the dimension " << dim << "\n";
    throw TerminalException{1};
  }
  for (size_t i = 0; i < dim; i++) {
    auto e = AlgebraBasisElement(i, alg);
    if (!EEqual(EMul(alg.one, e, alg), e, alg) ||
        !EEqual(EMul(e, alg.one, alg), e, alg)) {
      std::cerr << "RINGALGEBRA: the unit is not a unit for e_" << i << "\n";
      throw TerminalException{1};
    }
  }
#endif
#ifdef SANITY_CHECK_RING_ALGEBRA_EXTENSIVE
  std::cerr << "RINGALGEBRA: SANITY_CHECK_RING_ALGEBRA_EXTENSIVE, the "
               "associativity on the basis of dimension "
            << dim << "\n";
  for (size_t i = 0; i < dim; i++) {
    auto ei = AlgebraBasisElement(i, alg);
    for (size_t j = 0; j < dim; j++) {
      auto eij = EMul(ei, AlgebraBasisElement(j, alg), alg);
      for (size_t k = 0; k < dim; k++) {
        auto ek = AlgebraBasisElement(k, alg);
        if (!EEqual(EMul(eij, ek, alg),
                    EMul(ei, EMul(AlgebraBasisElement(j, alg), ek, alg), alg),
                    alg)) {
          std::cerr << "RINGALGEBRA: (e_" << i << " e_" << j << ") e_" << k
                    << " != e_" << i << " (e_" << j << " e_" << k << ")\n";
          throw TerminalException{1};
        }
      }
    }
  }
  std::cerr << "RINGALGEBRA: SANITY_CHECK_RING_ALGEBRA_EXTENSIVE, done\n";
#endif
  return alg;
}

static_assert(HashableRingDescription<StructureConstantAlgebra<PrimeField>>);
static_assert(RingDescription<StructureConstantAlgebra<PrimeField>>);
static_assert(CoordinateAlgebra<StructureConstantAlgebra<PrimeField>>);

// clang-format off
#endif  // SRC_NUMBER_PARAM_RINGALGEBRA_H_
// clang-format on
