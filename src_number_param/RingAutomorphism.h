// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_RINGAUTOMORPHISM_H_
#define SRC_NUMBER_PARAM_RINGAUTOMORPHISM_H_
// clang-format off
#include "RingDescription.h"
#include <concepts>
#include <cstdint>
#include <vector>
// clang-format on

/*
  The automorphisms of a ring given by a description (RingDescription.h).

  A description R whose automorphisms are used declares their type,
  R::Aut, and the operations, the description last as for the elements:

    EApply(s, x, R)         the image s(x)
    EAutIdentity(R)
    EAutCompose(s, t, R)    s o t, so that EApply of it on x is s(t(x))
    EAutEqual(s, t, R)

  An automorphism is stored in the form that determines it in its ring: a
  field automorphism of Q(theta) by the image of theta, an automorphism of
  an order by the images of a Z-basis, a power of the Frobenius of F_q by
  its exponent. The axioms (EApply(s, ., R) is additive, multiplicative,
  bijective and sends 1 to 1) are checked where an automorphism is built,
  on generators, by RingMorphismOnElements below: the image of theta is a
  root of its minimal polynomial, the images of a basis multiply as the
  basis does.

  An involution is not a type of its own: it is an automorphism s with
  s o s the identity (EAutIsInvolution), the complex conjugation of a CM
  field, or the identity itself for the quadratic forms. A ring with an
  involution is the pair of the description and of that automorphism.
 */
template <typename R>
concept RingWithAutomorphisms =
    RingDescription<R> &&
    requires(R const &r, typename R::Aut const &s, typename R::Aut const &t,
             typename R::Elt const &x) {
      { EApply(s, x, r) } -> std::same_as<typename R::Elt>;
      { EAutIdentity(r) } -> std::same_as<typename R::Aut>;
      { EAutCompose(s, t, r) } -> std::same_as<typename R::Aut>;
      { EAutEqual(s, t, r) } -> std::same_as<bool>;
    };

template <RingWithAutomorphisms R>
bool EAutIsIdentity(typename R::Aut const &s, R const &r) {
  return EAutEqual(s, EAutIdentity(r), r);
}

template <RingWithAutomorphisms R>
bool EAutIsInvolution(typename R::Aut const &s, R const &r) {
  return EAutIsIdentity(EAutCompose(s, s, r), r);
}

// s^e, by binary exponentiation (s^0 the identity)
template <RingWithAutomorphisms R>
typename R::Aut EAutPow(typename R::Aut s, uint64_t e, R const &r) {
  typename R::Aut res = EAutIdentity(r);
  while (e > 0) {
    if (e & 1) {
      res = EAutCompose(res, s, r);
    }
    e >>= 1;
    if (e > 0) {
      s = EAutCompose(s, s, r);
    }
  }
  return res;
}

/*
  Whether x -> EApply(s, x, R) is a ring morphism on the elements gens:
  s(1) = 1, and s(x + y) = s(x) + s(y) and s(x y) = s(x) s(y) for every
  pair of them. On a Z-basis (or a Q-basis) of the ring, with the map
  linear by construction, this is the whole of the axioms but the
  bijectivity, which a morphism of a field, or of an order of finite rank
  onto itself, has.
 */
template <RingWithAutomorphisms R>
bool RingMorphismOnElements(typename R::Aut const &s,
                            std::vector<typename R::Elt> const &gens,
                            R const &r) {
  if (!EEqual(EApply(s, EOne(r), r), EOne(r), r)) {
    return false;
  }
  std::vector<typename R::Elt> img;
  for (auto const &x : gens) {
    img.push_back(EApply(s, x, r));
  }
  for (size_t i = 0; i < gens.size(); i++) {
    for (size_t j = i; j < gens.size(); j++) {
      if (!EEqual(EApply(s, EAdd(gens[i], gens[j], r), r),
                  EAdd(img[i], img[j], r), r)) {
        return false;
      }
      if (!EEqual(EApply(s, EMul(gens[i], gens[j], r), r),
                  EMul(img[i], img[j], r), r)) {
        return false;
      }
    }
  }
  return true;
}

// clang-format off
#endif  // SRC_NUMBER_PARAM_RINGAUTOMORPHISM_H_
// clang-format on
