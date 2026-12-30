// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_PARAM_RINGDESCRIPTION_H_
#define SRC_NUMBER_PARAM_RINGDESCRIPTION_H_
// clang-format off
#include "ResidueArithmetic.h"
#include "RustHash.h"
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
// clang-format on

/*
  The rings given by a description.

  The integers and the rationals are each one ring, and their arithmetic is
  that of the operators +, - and *. A residue field F_p, a finite field
  F_p[x] / (mu), a number field Q[x] / (f) or an algebra given by its
  structure constants is one ring among many of its kind: the elements do not
  say which, a description does (p, mu, f, the structure constants). Their
  operations take it, always last:

    EZero(R)          EOne(R)
    EAdd(a, b, R)     ESub(a, b, R)     ENeg(a, R)     EMul(a, b, R)
    EIsZero(a, R)     EEqual(a, b, R)

  and, for a field, EInv(a, R) of a nonzero a. The type of the elements is
  R::Elt. The functions are overloaded on the type of the description, so
  that two descriptions may have the same type of elements (the residues
  T_residue of F_p and of Z / m), and are found by argument-dependent lookup:
  they are declared in the namespace of the description, next to it.

  A description is cheap to pass (a reference) and is never copied into the
  elements: an element alone has no arithmetic, even the sum, so that the
  code reads the same whatever the ring.

  The algorithms written for every description (EPow below, the linear
  algebra over a FieldDescription) take the description as a template
  parameter constrained by the concepts.
 */
template <typename R>
concept RingDescription =
    requires(R const &r, typename R::Elt const &a, typename R::Elt const &b) {
      { EZero(r) } -> std::same_as<typename R::Elt>;
      { EOne(r) } -> std::same_as<typename R::Elt>;
      { EAdd(a, b, r) } -> std::same_as<typename R::Elt>;
      { ESub(a, b, r) } -> std::same_as<typename R::Elt>;
      { ENeg(a, r) } -> std::same_as<typename R::Elt>;
      { EMul(a, b, r) } -> std::same_as<typename R::Elt>;
      { EIsZero(a, r) } -> std::same_as<bool>;
      { EEqual(a, b, r) } -> std::same_as<bool>;
    };

/*
  A field: R::is_field is true and every nonzero element has its inverse
  EInv(a, R). A ring that is not a field may have an EInv for its units
  (Z / m), and does not satisfy the concept.
 */
template <typename R>
concept FieldDescription =
    RingDescription<R> && R::is_field &&
    requires(R const &r, typename R::Elt const &a) {
      { EInv(a, r) } -> std::same_as<typename R::Elt>;
    };

// a^e, by binary exponentiation (a^0 = 1)
template <RingDescription R>
typename R::Elt EPow(typename R::Elt a, uint64_t e, R const &r) {
  typename R::Elt res = EOne(r);
  while (e > 0) {
    if (e & 1) {
      res = EMul(res, a, r);
    }
    e >>= 1;
    if (e > 0) {
      a = EMul(a, a, r);
    }
  }
  return res;
}

/*
  Z / m, 1 <= m < 2^64, its elements the residues in [0, m)
  (ResidueArithmetic.h). EInv is the inverse of a unit, an error otherwise.
 */
struct ResidueRing {
  using Elt = T_residue;
  static constexpr bool is_field = false;
  T_residue m;
};

/*
  F_p, p a prime below 2^64, its elements the residues in [0, p). The
  primality is not checked: it is that of the code giving p.
 */
struct PrimeField {
  using Elt = T_residue;
  static constexpr bool is_field = true;
  T_small_prime p;
};

inline T_residue EZero(ResidueRing const &) { return 0; }
inline T_residue EOne(ResidueRing const &R) { return (R.m == 1) ? 0 : 1; }
inline T_residue EAdd(T_residue a, T_residue b, ResidueRing const &R) {
  return ResAdd(a, b, R.m);
}
inline T_residue ESub(T_residue a, T_residue b, ResidueRing const &R) {
  return ResSub(a, b, R.m);
}
inline T_residue ENeg(T_residue a, ResidueRing const &R) {
  return ResNeg(a, R.m);
}
inline T_residue EMul(T_residue a, T_residue b, ResidueRing const &R) {
  return ResMul(a, b, R.m);
}
inline T_residue EInv(T_residue a, ResidueRing const &R) {
  return ResInv(a, R.m);
}
inline bool EIsZero(T_residue a, ResidueRing const &) { return a == 0; }
inline bool EEqual(T_residue a, T_residue b, ResidueRing const &) {
  return a == b;
}
// the residue of an integer of any type and sign
template <typename Tint>
T_residue EFromInteger(Tint const &x, ResidueRing const &R) {
  return ResModOf(x, R.m);
}

inline T_residue EZero(PrimeField const &) { return 0; }
inline T_residue EOne(PrimeField const &) { return 1; }
inline T_residue EAdd(T_residue a, T_residue b, PrimeField const &F) {
  return ResAdd(a, b, F.p);
}
inline T_residue ESub(T_residue a, T_residue b, PrimeField const &F) {
  return ResSub(a, b, F.p);
}
inline T_residue ENeg(T_residue a, PrimeField const &F) {
  return ResNeg(a, F.p);
}
inline T_residue EMul(T_residue a, T_residue b, PrimeField const &F) {
  return ResMul(a, b, F.p);
}
inline T_residue EInv(T_residue a, PrimeField const &F) {
  return ResInv(a, F.p);
}
inline bool EIsZero(T_residue a, PrimeField const &) { return a == 0; }
inline bool EEqual(T_residue a, T_residue b, PrimeField const &) {
  return a == b;
}
template <typename Tint>
T_residue EFromInteger(Tint const &x, PrimeField const &F) {
  return ResModOf(x, F.p);
}

/*
  The hash of the elements: rust_hash_ring(a, h, R) writes the element a
  into the hasher h (RustHash.h). By default it is rust_hash(a, h), the
  hash of the representation of a, which is right when the representation
  is canonical: then the elements equal for EEqual have the same
  representation. All the descriptions here have one representation per
  element (the residues in [0, m), the trimmed polynomials, the reduced
  elements of a number field, ...); a description with several
  representations of an element overloads rust_hash_ring.

  RingSeededHash(a, seed, R) is the hash by FoldHasher(seed), and
  RingEltHash, RingEltEqual the hash and the equality of the elements for
  std::unordered_map and std::unordered_set.
 */
template <typename R, RustHasher H>
  requires RustHashableWith<typename R::Elt, H>
void rust_hash_ring(typename R::Elt const &a, H &h, R const &) {
  rust_hash(a, h);
}

template <typename R>
concept HashableRingDescription =
    RingDescription<R> &&
    requires(R const &r, typename R::Elt const &a, FoldHasher &h) {
      rust_hash_ring(a, h, r);
    };

template <HashableRingDescription R>
size_t RingSeededHash(typename R::Elt const &a, size_t seed, R const &ring) {
  FoldHasher h(static_cast<uint64_t>(seed));
  rust_hash_ring(a, h, ring);
  return h.finish();
}

template <typename R> struct RingEltHash {
  // the description, which outlives the table
  std::reference_wrapper<R const> ring;
  size_t seed;
  size_t operator()(typename R::Elt const &a) const {
    return RingSeededHash(a, seed, ring.get());
  }
};

template <typename R> struct RingEltEqual {
  std::reference_wrapper<R const> ring;
  bool operator()(typename R::Elt const &a, typename R::Elt const &b) const {
    return EEqual(a, b, ring.get());
  }
};

// As for the Res functions: no signed argument, a negative value would be
// read as a huge residue (EFromInteger reduces it).
template <typename R>
concept ResidueDescription =
    std::same_as<R, ResidueRing> || std::same_as<R, PrimeField>;
template <typename A, typename B, ResidueDescription R>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B>)
T_residue EAdd(A, B, R const &) = delete;
template <typename A, typename B, ResidueDescription R>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B>)
T_residue ESub(A, B, R const &) = delete;
template <typename A, typename B, ResidueDescription R>
  requires(ResidueSignedArgument<A> || ResidueSignedArgument<B>)
T_residue EMul(A, B, R const &) = delete;
template <typename A, ResidueDescription R>
  requires ResidueSignedArgument<A>
T_residue ENeg(A, R const &) = delete;
template <typename A, ResidueDescription R>
  requires ResidueSignedArgument<A>
T_residue EInv(A, R const &) = delete;

/*
  A Bezout ring: every pair (a, b) has its EGcdEx(a, b, R) = {g, s, t, u, v}
  with s a + t b = g, u a + v b = 0 and s v - t u a unit, so that the row
  operation (x, y) -> (s x + t y, u x + v y) is invertible and puts g, a gcd
  of a and b, above a zero. With EInv on the units, it is what the Gaussian
  elimination over a ring needs (MAT_MatrixRing.h). The fields are Bezout
  rings (below); so is Z / m.
 */
template <typename TElt> struct RingGcdEx {
  TElt g, s, t, u, v;
};

template <typename R>
concept BezoutRingDescription =
    RingDescription<R> &&
    requires(R const &r, typename R::Elt const &a, typename R::Elt const &b) {
      { EGcdEx(a, b, r) } -> std::same_as<RingGcdEx<typename R::Elt>>;
      { EInv(a, r) } -> std::same_as<typename R::Elt>;
    };

// In a field: g = a and the row of a unchanged when a != 0, the exchange
// when a = 0 != b.
template <FieldDescription F>
RingGcdEx<typename F::Elt> EGcdEx(typename F::Elt const &a,
                                  typename F::Elt const &b, F const &f) {
  if (!EIsZero(a, f)) {
    return {a, EOne(f), EZero(f), ENeg(EMul(b, EInv(a, f), f), f), EOne(f)};
  }
  if (!EIsZero(b, f)) {
    return {b, EZero(f), EOne(f), EOne(f), EZero(f)};
  }
  return {EZero(f), EOne(f), EZero(f), EZero(f), EOne(f)};
}

// In Z / m: the extended Euclid on the representatives in [0, m).
inline RingGcdEx<T_residue> EGcdEx(T_residue a, T_residue b,
                                   ResidueRing const &R) {
  __int128 m = static_cast<__int128>(R.m);
  __int128 r0 = static_cast<__int128>(a % R.m), r1 = static_cast<__int128>(b % R.m);
  __int128 s0 = 1, t0 = 0, s1 = 0, t1 = 1;
  while (r1 != 0) {
    __int128 q = r0 / r1;
    __int128 r2 = r0 - q * r1;
    __int128 s2 = s0 - q * s1;
    __int128 t2 = t0 - q * t1;
    r0 = r1;
    r1 = r2;
    s0 = s1;
    s1 = s2;
    t0 = t1;
    t1 = t2;
  }
  // r0 = s0 a + t0 b = gcd(a, b) and s1 a + t1 b = 0 with s0 t1 - t0 s1 = +-1
  auto red = [&](__int128 x) -> T_residue {
    __int128 y = x % m;
    return static_cast<T_residue>((y < 0) ? y + m : y);
  };
  return {red(r0), red(s0), red(t0), red(s1), red(t1)};
}

static_assert(BezoutRingDescription<ResidueRing>);
static_assert(BezoutRingDescription<PrimeField>);

static_assert(HashableRingDescription<ResidueRing>);
static_assert(HashableRingDescription<PrimeField>);
static_assert(RingDescription<ResidueRing>);
static_assert(!FieldDescription<ResidueRing>);
static_assert(FieldDescription<PrimeField>);

// clang-format off
#endif  // SRC_NUMBER_PARAM_RINGDESCRIPTION_H_
// clang-format on
