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
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <string>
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
    imagquad D                     the imaginary quadratic field of
                                   discriminant D < 0, with its conjugation

  For every ring: the associativity, the commutativity of the sum, the
  distributivity, the units, the opposite and the difference, the
  commutativity of the product (all but M_k), EPow against the repeated
  products. For a field: EInv. For a Bezout ring: EGcdEx. For a ring with
  automorphisms (RingAutomorphism.h): that each of them is a ring morphism
  on the elements, the composition against EApply, and the group: the
  Frobenius of F_q of order f, the involution of a number field and of an
  imaginary quadratic field, the Galois group (Z / d)^* of Q(zeta_d).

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
      CheckBezout(R, l, st);
    } else {
      PrimeField F{m};
      CheckRingAxioms(F, l, true, st);
      CheckFieldAxioms(F, l, st);
      CheckBezout(F, l, st);
    }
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
    CheckFieldAxioms(F, l, st);
    CheckBezout(F, l, st);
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
    CheckFieldAxioms(R, l, st);
    CheckBezout(R, l, st);
    CheckAutomorphisms(R, l, {EAutIdentity(R), R.conj}, st);
    st.check(EAutIsInvolution(R.conj, R) && !EAutIsIdentity(R.conj, R),
             "the conjugation is of order 2");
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
