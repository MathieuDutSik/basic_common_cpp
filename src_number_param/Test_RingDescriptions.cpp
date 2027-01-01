// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "RingDescription.h"
#include "RingAutomorphism.h"
#include "RingPolynomial.h"
#include "RingAlgebra.h"
#include "ScalarPolynomialModQ.h"
#include "ScalarFiniteField.h"
#include "ScalarNumberField.h"
#include "ImagQuadRing.h"
#include "RingEuclidean.h"
#include "ImagQuadIntegers.h"
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>
// clang-format on

/*
  The axioms of the ring descriptions (RingDescription.h), on random
  elements of the rings listed in a file, one per line ('#' starts a
  comment):

    residue m                      Z / m
    prime p                        F_p
    finite p c_0 ... c_f           F_p[x] / (c_0 + ... + c_f x^f), irreducible
    polynomial p                   F_p[x]
    quotient p c_0 ... c_f         F_p[x] / (c_0 + ... + c_f x^f)
    matrix p k                     M_k(F_p), by its structure constants
    cyclotomic d                   Q(zeta_d), with its Galois group
    numberfield c_0 ... c_n conj g_0 ... g_{n-1}
                                   Q(theta), theta a root of the monic
                                   integral c_0 + ... + c_n x^n, with the
                                   involution theta -> g_0 + ... + g_{n-1}
                                   theta^{n-1}
    bigprime p c_0 ... c_n         F_p for a prime p of any size
                                   (PrimeFieldInt of mpz_class), and
                                   the factorization of c_0 + ... + c_n
                                   x^n modulo p (below)
    imagquad D                     the imaginary quadratic field of
                                   discriminant D < 0, with its conjugation
    integer                        Z (IntegerRing of mpz_class)
    imagquadint D                  the imaginary quadratic integers of
                                   discriminant D, of class number 1
                                   (ImagQuadFactorialRing, and
                                   ImagQuadEuclideanRing for the Euclidean
                                   D)

  For every ring: the associativity, the commutativity of the sum, the
  distributivity, the units, the opposite and the difference, the
  commutativity of the product (all but M_k), EPow against the repeated
  products. For every ring, its hash (RingSeededHash): equal for the elements
  equal by EEqual and computed differently, changing with the seed, with
  no collision among the distinct sums and products of the elements, and
  a std::unordered_set of them with RingEltHash and RingEltEqual of the
  size of the number of distinct ones. For a field: EInv. For a Bezout ring: EGcdEx. For a ring with
  automorphisms (RingAutomorphism.h): that each of them is a ring morphism
  on the elements, the composition against EApply, and the group: the
  Frobenius of F_q of order f, the involution of a number field and of an
  imaginary quadratic field, the Galois group (Z / d)^* of Q(zeta_d).
  For bigprime: the factors of the polynomial by FactorModQWithMultiplicity
  are monic, irreducible (IsIrreducibleModP) and their product with the
  multiplicities is the polynomial made monic; for p < 2^64 they are those
  of PrimeField; the resultant is multiplicative (Res(g, a b) = Res(g, a)
  Res(g, b)), Res(g, a) is zero exactly when the factor g divides a, and
  Res(g, c) = c^(deg g) for a constant c.

  Usage: Test_RingDescriptions <case file> [elements per ring, default 12]
 */

struct TestState {
  std::mt19937_64 gen{20261228};
  size_t n_fail = 0;
  std::string name;
  void check(bool ok, std::string const &what) {
    if (!ok) {
      std::cerr << "FAIL " << name << ": " << what << "\n";
      n_fail++;
    }
  }
  int64_t uniform(int64_t a, int64_t b) {
    return std::uniform_int_distribution<int64_t>(a, b)(gen);
  }
};

template <RingDescription R>
void CheckRingAxioms(R const &r, std::vector<typename R::Elt> const &l,
                     bool commutative, TestState &st) {
  auto eq = [&](typename R::Elt const &a, typename R::Elt const &b) {
    return EEqual(a, b, r);
  };
  typename R::Elt const zero = EZero(r), one = EOne(r);
  st.check(EIsZero(zero, r), "EIsZero(EZero)");
  for (auto const &a : l) {
    st.check(eq(EAdd(a, zero, r), a), "a + 0 = a");
    st.check(eq(EMul(a, one, r), a) && eq(EMul(one, a, r), a), "a 1 = 1 a = a");
    st.check(EIsZero(EAdd(a, ENeg(a, r), r), r), "a + (-a) = 0");
    st.check(EIsZero(EMul(a, zero, r), r), "a 0 = 0");
    st.check(EIsZero(a, r) == eq(a, zero), "EIsZero against EEqual");
    typename R::Elt pw = one;
    for (uint64_t e = 0; e < 6; e++) {
      st.check(eq(EPow(a, e, r), pw), "EPow against the products");
      pw = EMul(pw, a, r);
    }
    for (auto const &b : l) {
      st.check(eq(EAdd(a, b, r), EAdd(b, a, r)), "a + b = b + a");
      st.check(eq(ESub(a, b, r), EAdd(a, ENeg(b, r), r)), "a - b = a + (-b)");
      if (commutative) {
        st.check(eq(EMul(a, b, r), EMul(b, a, r)), "a b = b a");
      }
      for (auto const &c : l) {
        st.check(eq(EAdd(EAdd(a, b, r), c, r), EAdd(a, EAdd(b, c, r), r)),
                 "(a + b) + c = a + (b + c)");
        st.check(eq(EMul(EMul(a, b, r), c, r), EMul(a, EMul(b, c, r), r)),
                 "(a b) c = a (b c)");
        st.check(eq(EMul(a, EAdd(b, c, r), r),
                    EAdd(EMul(a, b, r), EMul(a, c, r), r)),
                 "a (b + c) = a b + a c");
        st.check(eq(EMul(EAdd(a, b, r), c, r),
                    EAdd(EMul(a, c, r), EMul(b, c, r), r)),
                 "(a + b) c = a c + b c");
      }
    }
  }
}

/*
  The hash. The seeds are arbitrary: 0 and 1, a large one and a date. The
  distinct elements are the sums and products of the pairs of l, found by
  comparing each with the ones before (EEqual).
 */
template <HashableRingDescription R>
void CheckHash(R const &r, std::vector<typename R::Elt> const &l,
               TestState &st) {
  using Elt = typename R::Elt;
  std::vector<size_t> l_seed{0, 1, 11400714819323198485ULL, 20261230};
  Elt const one = EOne(r);
  for (auto const &a : l) {
    for (size_t seed : l_seed) {
      size_t h = RingSeededHash(a, seed, r);
      st.check(RingSeededHash(EMul(a, one, r), seed, r) == h &&
                   RingSeededHash(ENeg(ENeg(a, r), r), seed, r) == h,
               "the hash of a 1 and of -(-a) is that of a");
      for (auto const &b : l) {
        st.check(RingSeededHash(ESub(EAdd(a, b, r), b, r), seed, r) == h,
                 "the hash of (a + b) - b is that of a");
      }
    }
    std::vector<size_t> l_h;
    for (size_t seed = 0; seed < 16; seed++) {
      l_h.push_back(RingSeededHash(a, seed, r));
    }
    std::sort(l_h.begin(), l_h.end());
    st.check(std::adjacent_find(l_h.begin(), l_h.end()) == l_h.end(),
             "the hash changes with the seed");
  }
  std::vector<Elt> l_all;
  for (auto const &a : l) {
    for (auto const &b : l) {
      l_all.push_back(EAdd(a, b, r));
      l_all.push_back(EMul(a, b, r));
    }
  }
  std::vector<Elt> l_dist;
  for (auto const &x : l_all) {
    bool found = false;
    for (auto const &y : l_dist) {
      if (EEqual(x, y, r)) {
        found = true;
        break;
      }
    }
    if (!found) {
      l_dist.push_back(x);
    }
  }
  for (size_t seed : l_seed) {
    std::vector<size_t> l_h;
    for (auto const &x : l_dist) {
      l_h.push_back(RingSeededHash(x, seed, r));
    }
    std::sort(l_h.begin(), l_h.end());
    st.check(std::adjacent_find(l_h.begin(), l_h.end()) == l_h.end(),
             "two distinct elements with the same hash");
    std::unordered_set<Elt, RingEltHash<R>, RingEltEqual<R>> set(
        0, RingEltHash<R>{std::cref(r), seed}, RingEltEqual<R>{std::cref(r)});
    for (auto const &x : l_all) {
      set.insert(x);
    }
    st.check(set.size() == l_dist.size(),
             "the hash table does not have the distinct elements");
  }
}

template <FieldDescription R>
void CheckFieldAxioms(R const &r, std::vector<typename R::Elt> const &l,
                      TestState &st) {
  for (auto const &a : l) {
    if (!EIsZero(a, r)) {
      st.check(EEqual(EMul(a, EInv(a, r), r), EOne(r), r), "a a^-1 = 1");
    }
  }
}

template <BezoutRingDescription R>
void CheckBezout(R const &r, std::vector<typename R::Elt> const &l,
                 TestState &st) {
  for (auto const &a : l) {
    for (auto const &b : l) {
      RingGcdEx<typename R::Elt> x = EGcdEx(a, b, r);
      st.check(EEqual(EAdd(EMul(x.s, a, r), EMul(x.t, b, r), r), x.g, r),
               "EGcdEx: s a + t b = g");
      st.check(EIsZero(EAdd(EMul(x.u, a, r), EMul(x.v, b, r), r), r),
               "EGcdEx: u a + v b = 0");
      typename R::Elt det = ESub(EMul(x.s, x.v, r), EMul(x.t, x.u, r), r);
      st.check(EEqual(EMul(det, EInv(det, r), r), EOne(r), r),
               "EGcdEx: s v - t u is a unit");
    }
  }
}

/*
  The automorphisms l_aut: each a ring morphism on the elements, the
  composition against EApply, and order = the order of the group they are
  the powers of (or 0 not to check it), on l_aut[1].
 */
template <RingWithAutomorphisms R>
void CheckAutomorphisms(R const &r, std::vector<typename R::Elt> const &l,
                        std::vector<typename R::Aut> const &l_aut,
                        TestState &st) {
  for (auto const &s : l_aut) {
    st.check(RingMorphismOnElements(s, l, r), "an automorphism is a ring morphism");
    for (auto const &t : l_aut) {
      typename R::Aut st_comp = EAutCompose(s, t, r);
      for (auto const &a : l) {
        st.check(EEqual(EApply(st_comp, a, r), EApply(s, EApply(t, a, r), r), r),
                 "EApply(s o t, a) = s(t(a))");
      }
    }
  }
  for (auto const &a : l) {
    st.check(EEqual(EApply(EAutIdentity(r), a, r), a, r), "the identity");
  }
}

template <typename T>
std::vector<T> ReadNumbers(std::istringstream &is, std::string const &stop) {
  std::vector<T> res;
  std::string tok;
  while (is >> tok) {
    if (tok == stop) {
      break;
    }
    res.push_back(T(tok));
  }
  return res;
}

std::vector<T_residue> RandomResidues(size_t n, T_residue m, TestState &st) {
  std::vector<T_residue> res(n);
  for (auto &x : res) {
    x = std::uniform_int_distribution<T_residue>(0, m - 1)(st.gen);
  }
  return res;
}

PolyQ PolyOfCoeffs(std::vector<int64_t> const &c, PolyRingQ const &R) {
  std::vector<T_residue> cr;
  T_small_prime p = R.base.p;
  for (int64_t x : c) {
    int64_t pr = static_cast<int64_t>(p);
    cr.push_back(static_cast<T_residue>(((x % pr) + pr) % pr));
  }
  return PolyFromCoeffs(std::move(cr), R);
}

std::vector<mpz_class> RandomBigResidues(size_t n, mpz_class const &p,
                                         TestState &st) {
  std::vector<mpz_class> res(n);
  for (auto &x : res) {
    // a combination of 64-bit draws, reduced modulo p
    mpz_class v(0);
    for (int i = 0; i < 4; i++) {
      v = v * mpz_class("18446744073709551616") +
          mpz_class(std::to_string(st.gen()));
    }
    x = EFromInteger(v, PrimeFieldInt<mpz_class>{p});
  }
  return res;
}

void TestBigPrime(mpz_class const &p, std::vector<mpz_class> const &c,
                  size_t n_elt, TestState &st) {
  using TPoly = Polynomial<mpz_class>;
  PrimeFieldInt<mpz_class> F{p};
  std::vector<mpz_class> l = RandomBigResidues(n_elt, p, st);
  l.push_back(mpz_class(0));
  CheckRingAxioms(F, l, true, st);
  CheckHash(F, l, st);
  CheckFieldAxioms(F, l, st);
  if (c.size() < 2) {
    return;
  }
  PolynomialRing<PrimeFieldInt<mpz_class>> R{F};
  std::vector<mpz_class> cr;
  for (auto const &x : c) {
    cr.push_back(EFromInteger(x, F));
  }
  TPoly f = PolyFromCoeffs(std::move(cr), R);
  std::vector<PolyFactorMult<mpz_class>> fac = FactorModQWithMultiplicity(f, R);
  TPoly prod = EOne(R);
  for (auto const &fm : fac) {
    st.check(fm.factor.lead() == 1, "a factor is monic");
    st.check(IsIrreducibleModP(fm.factor, R), "a factor is irreducible");
    for (int i = 0; i < fm.mult; i++) {
      prod = EMul(prod, fm.factor, R);
    }
  }
  st.check(EEqual(prod, PolyMonic(f, R), R),
           "the product of the factors is the polynomial");
  if (p < mpz_class("18446744073709551616")) {
    // the same factors as over PrimeField
    T_small_prime p_u = std::stoull(p.get_str());
    PolyRingQ Rq = MakePolyRingQ(p_u);
    std::vector<T_residue> cq;
    for (auto const &x : f) {
      cq.push_back(std::stoull(x.get_str()));
    }
    std::vector<PolyQFactor> facq =
        FactorModQWithMultiplicity(PolyFromCoeffs(std::move(cq), Rq), Rq);
    auto key = [](std::vector<std::string> v) {
      std::sort(v.begin(), v.end());
      return v;
    };
    std::vector<std::string> s1, s2;
    for (auto const &fm : fac) {
      std::string w = std::to_string(fm.mult);
      for (auto const &x : fm.factor) {
        w += " " + x.get_str();
      }
      s1.push_back(w);
    }
    for (auto const &fm : facq) {
      std::string w = std::to_string(fm.mult);
      for (auto const &x : fm.factor) {
        w += " " + std::to_string(x);
      }
      s2.push_back(w);
    }
    st.check(key(s1) == key(s2), "the factors of PrimeFieldInt and PrimeField");
  }
  for (auto const &fm : fac) {
    TPoly const &g = fm.factor;
    std::vector<TPoly> l_a;
    for (size_t i = 0; i < n_elt; i++) {
      l_a.push_back(PolyFromCoeffs(
          RandomBigResidues(static_cast<size_t>(st.uniform(1, g.degree() + 2)), p, st), R));
    }
    for (auto const &a : l_a) {
      if (a.size() == 0) {
        continue;
      }
      mpz_class ra = PolyResultant(g, a, R);
      st.check(ra == 0 || ra == EFromInteger(ra, F), "the resultant is reduced");
      st.check((ra == 0) == (PolyRem(a, g, R).size() == 0),
               "Res(g, a) = 0 iff g divides a");
      for (auto const &b : l_a) {
        if (b.size() == 0) {
          continue;
        }
        st.check(PolyResultant(g, EMul(a, b, R), R) ==
                     EMul(ra, PolyResultant(g, b, R), F),
                 "Res(g, a b) = Res(g, a) Res(g, b)");
      }
    }
    mpz_class c0 = l[0];
    if (c0 != 0) {
      st.check(PolyResultant(g, PolyConstant(c0, R), R) ==
                   EPow(c0, static_cast<uint64_t>(g.degree()), F),
               "Res(g, c) = c^(deg g)");
    }
  }
}

void TestNumberField(NumberField<mpq_class> const &K,
                     std::vector<FieldAutomorphism<mpq_class>> const &l_aut,
                     size_t n_elt, TestState &st) {
  std::vector<ElemE<mpq_class>> l{EZero(K), EOne(K)};
  for (size_t i = 0; i < n_elt; i++) {
    ElemE<mpq_class> x(static_cast<size_t>(K.deg));
    for (auto &c : x) {
      c = mpq_class(static_cast<long>(st.uniform(-6, 6)),
                    static_cast<long>(st.uniform(1, 3)));
      c.canonicalize();
    }
    l.push_back(x);
  }
  CheckRingAxioms(K, l, true, st);
  CheckHash(K, l, st);
  CheckFieldAxioms(K, l, st);
  CheckBezout(K, l, st);
  CheckAutomorphisms(K, l, l_aut, st);
  st.check(EAutIsInvolution(K.conj, K), "the involution of the field");
}

void RunCase(std::string const &line, size_t n_elt, TestState &st) {
  std::istringstream is(line);
  std::string kind;
  is >> kind;
  st.name = line;
  if (kind == "residue" || kind == "prime") {
    uint64_t m;
    is >> m;
    std::vector<T_residue> l = RandomResidues(n_elt, m, st);
    l.push_back(0);
    if (kind == "residue") {
      ResidueRing R{m};
      CheckRingAxioms(R, l, true, st);
      CheckHash(R, l, st);
      CheckBezout(R, l, st);
    } else {
      PrimeField F{m};
      CheckRingAxioms(F, l, true, st);
      CheckHash(F, l, st);
      CheckFieldAxioms(F, l, st);
      CheckBezout(F, l, st);
    }
    return;
  }
  if (kind == "bigprime") {
    std::string tok;
    is >> tok;
    mpz_class p(tok);
    std::vector<mpz_class> c;
    while (is >> tok) {
      c.push_back(mpz_class(tok));
    }
    TestBigPrime(p, c, n_elt, st);
    return;
  }
  if (kind == "finite" || kind == "quotient" || kind == "polynomial") {
    uint64_t p;
    is >> p;
    PolyRingQ R = MakePolyRingQ(p);
    std::vector<int64_t> c;
    int64_t x;
    while (is >> x) {
      c.push_back(x);
    }
    if (kind == "polynomial") {
      std::vector<PolyQ> l{EZero(R)};
      for (size_t i = 0; i < n_elt; i++) {
        l.push_back(PolyFromCoeffs(RandomResidues(st.uniform(0, 5), p, st), R));
      }
      CheckRingAxioms(R, l, true, st);
      CheckHash(R, l, st);
      return;
    }
    PolyQ mu = PolyOfCoeffs(c, R);
    if (kind == "quotient") {
      PolynomialQuotient<PrimeField> Q{R, mu};
      std::vector<PolyQ> l{EZero(Q)};
      for (size_t i = 0; i < n_elt; i++) {
        PolyQ a = PolyFromCoeffs(RandomResidues(c.size() + 2, p, st), R);
        l.push_back(PolyRem(a, mu, R));
      }
      CheckRingAxioms(Q, l, true, st);
      CheckHash(Q, l, st);
      return;
    }
    std::vector<PolyQFactor> fac = FactorModQWithMultiplicity(mu, R);
    st.check(fac.size() == 1 && fac[0].mult == 1 &&
                 fac[0].factor.degree() == mu.degree(),
             "the modulus of a finite field is irreducible");
    FiniteField F = MakeFiniteField(p, mu);
    std::vector<FqElt> l{EZero(F), EOne(F)};
    for (size_t i = 0; i < n_elt; i++) {
      l.push_back(FqFromCoeffs(RandomResidues(F.f, p, st), F));
    }
    CheckRingAxioms(F, l, true, st);
    CheckHash(F, l, st);
    CheckFieldAxioms(F, l, st);
    CheckBezout(F, l, st);
    // the same field on the codes and on the tables
    if (F.q != 0 && F.q <= fq_tables_max_q) {
      FiniteFieldCodes C = MakeFiniteFieldCodes(F);
      FqTables tb = BuildFqTables(F);
      std::vector<uint64_t> l_code{0, 1};
      std::vector<int> l_tab{0, 1};
      for (size_t i = 0; i < n_elt; i++) {
        uint64_t x = static_cast<uint64_t>(st.uniform(0, static_cast<int64_t>(F.q) - 1));
        l_code.push_back(x);
        l_tab.push_back(static_cast<int>(x));
      }
      CheckHash(C, l_code, st);
      CheckHash(tb, l_tab, st);
    }
    std::vector<FrobeniusPower> l_aut;
    for (int k = 0; k < F.f; k++) {
      l_aut.push_back({k});
    }
    CheckAutomorphisms(F, l, l_aut, st);
    st.check(EAutIsIdentity(EAutPow(FrobeniusPower{1}, F.f, F), F),
             "the Frobenius is of order f");
    for (auto const &a : l) {
      st.check(EEqual(EApply(FrobeniusPower{1}, a, F), EPow(a, p, F), F),
               "the Frobenius is a -> a^p");
    }
    return;
  }
  if (kind == "matrix") {
    uint64_t p;
    size_t k;
    is >> p >> k;
    PrimeField F{p};
    size_t dim = k * k;
    // the matrix units e_(a,b) = e_{a k + b}: e_(a,b) e_(c,d) = [b = c] e_(a,d)
    std::vector<std::vector<T_residue>> table(dim * dim,
                                              std::vector<T_residue>(dim, 0));
    std::vector<T_residue> one(dim, 0);
    for (size_t a = 0; a < k; a++) {
      one[a * k + a] = 1;
      for (size_t b = 0; b < k; b++) {
        for (size_t d = 0; d < k; d++) {
          table[(a * k + b) * dim + (b * k + d)][a * k + d] = 1;
        }
      }
    }
    StructureConstantAlgebra<PrimeField> A =
        MakeStructureConstantAlgebra(F, dim, table, one);
    std::vector<std::vector<T_residue>> l{EZero(A), EOne(A)};
    for (size_t i = 0; i < n_elt; i++) {
      l.push_back(RandomResidues(dim, p, st));
    }
    CheckRingAxioms(A, l, k == 1, st);
    CheckHash(A, l, st);
    return;
  }
  if (kind == "cyclotomic") {
    int64_t d;
    is >> d;
    NumberField<mpq_class> K = NumberFieldCyclotomic<mpq_class>(d);
    std::vector<FieldAutomorphism<mpq_class>> l_aut;
    for (int64_t a = 1; a < d; a++) {
      if (std::gcd(a, d) == 1) {
        std::optional<FieldAutomorphism<mpq_class>> opt =
            FieldAutomorphismOfThetaImage(EZetaPower(a, K), K);
        st.check(opt.has_value(), "zeta -> zeta^a is an automorphism");
        if (opt) {
          l_aut.push_back(*opt);
        }
      }
    }
    TestNumberField(K, l_aut, n_elt, st);
    for (auto const &s : l_aut) {
      for (auto const &t : l_aut) {
        st.check(EAutCompose(s, t, K).zeta_power ==
                     (s.zeta_power * t.zeta_power) % d,
                 "the Galois group is (Z / d)^*");
      }
    }
    return;
  }
  if (kind == "numberfield") {
    std::vector<mpz_class> Phi = ReadNumbers<mpz_class>(is, "conj");
    std::vector<mpq_class> g = ReadNumbers<mpq_class>(is, "");
    NumberField<mpq_class> K0 = NumberFieldOfPolynomial<mpq_class>(Phi);
    std::optional<FieldAutomorphism<mpq_class>> opt =
        FieldAutomorphismOfThetaImage(ElemE<mpq_class>(g), K0);
    if (!opt) {
      std::cerr << "the image of theta of " << line
                << " is not a root of the polynomial\n";
      throw TerminalException{1};
    }
    NumberField<mpq_class> K =
        NumberFieldOfPolynomial<mpq_class>(Phi, ElemE<mpq_class>(g));
    TestNumberField(K, {EAutIdentity(K), K.conj}, n_elt, st);
    return;
  }
  if (kind == "imagquad") {
    int D;
    is >> D;
    using Ring = ImagQuadRing<mpq_class>;
    Ring R = Ring::from_discriminant(D);
    std::vector<Ring::Elt> l{EZero(R), EOne(R)};
    for (size_t i = 0; i < n_elt; i++) {
      mpq_class a(static_cast<long>(st.uniform(-6, 6)),
                  static_cast<long>(st.uniform(1, 3)));
      mpq_class b(static_cast<long>(st.uniform(-6, 6)),
                  static_cast<long>(st.uniform(1, 3)));
      a.canonicalize();
      b.canonicalize();
      l.push_back({a, b});
    }
    CheckRingAxioms(R, l, true, st);
    CheckHash(R, l, st);
    CheckFieldAxioms(R, l, st);
    CheckBezout(R, l, st);
    CheckAutomorphisms(R, l, {EAutIdentity(R), R.conj}, st);
    st.check(EAutIsInvolution(R.conj, R) && !EAutIsIdentity(R.conj, R),
             "the conjugation is of order 2");
    return;
  }
  if (kind == "integer") {
    IntegerRing<mpz_class> Z;
    std::vector<mpz_class> l{EZero(Z), EOne(Z)};
    for (size_t i = 0; i < n_elt; i++) {
      l.push_back(mpz_class(static_cast<long>(st.uniform(-1000, 1000))));
    }
    CheckRingAxioms(Z, l, true, st);
    CheckHash(Z, l, st);
    CheckBezout(Z, l, st);
    return;
  }
  if (kind == "imagquadint") {
    int D;
    is >> D;
    auto f_test = [&](auto const &R) -> void {
      std::vector<std::pair<mpz_class, mpz_class>> l{EZero(R), EOne(R)};
      for (size_t i = 0; i < n_elt; i++) {
        l.push_back({mpz_class(static_cast<long>(st.uniform(-20, 20))),
                     mpz_class(static_cast<long>(st.uniform(-20, 20)))});
      }
      CheckRingAxioms(R, l, true, st);
      CheckHash(R, l, st);
      CheckBezout(R, l, st);
    };
    f_test(ImagQuadFactorialRing<mpz_class>(D));
    if (ImagQuadEuclideanRing<mpz_class>::is_admissible(D)) {
      f_test(ImagQuadEuclideanRing<mpz_class>(D));
    }
    return;
  }
  std::cerr << "unknown kind of ring: " << line << "\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  try {
    if (argc != 2 && argc != 3) {
      std::cerr << "Test_RingDescriptions <case file> [elements per ring]\n";
      return 1;
    }
    size_t n_elt = (argc == 3) ? std::stoul(argv[2]) : 12;
    std::ifstream is(argv[1]);
    if (!is) {
      std::cerr << "cannot read " << argv[1] << "\n";
      return 1;
    }
    TestState st;
    size_t n_case = 0;
    std::string line;
    while (std::getline(is, line)) {
      line = line.substr(0, line.find('#'));
      if (line.find_first_not_of(" \t") == std::string::npos) {
        continue;
      }
      size_t before = st.n_fail;
      RunCase(line, n_elt, st);
      std::cerr << (st.n_fail == before ? "ok   " : "FAIL ") << line << "\n";
      n_case++;
    }
    std::cerr << n_case << " rings, " << st.n_fail << " failures\n";
    return (st.n_fail == 0) ? 0 : 1;
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of the program\n";
    return 1;
  }
}
