// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_NUMBER_VALUATION_H_
#define SRC_NUMBER_VALUATION_H_

// clang-format off
#include "ExceptionsFunc.h"
#include "RustHash.h"
#include <compare>
#include <iostream>
// clang-format on

#ifdef SANITY_CHECK
# define SANITY_CHECK_VALUATION
#endif

/*
  A valuation, an element of Z u {+infinity}: v(0) = +infinity, and the
  quadratic defect of a square is +infinity too.

  - It is made from an int implicitly (v = LocalVal(x, P)), and from
    Valuation::infinite() for v(0); it never converts back implicitly:
    value() gives the int, and refuses +infinity under SANITY_CHECK.
  - +infinity is above every integer, so that std::min and the minimum of
    an empty family (Valuation::infinite()) are correct as they are written.
  - The sums: +infinity absorbs, v + k and v - k for an int k shift a
    finite valuation only. There is no difference of two valuations (the
    infinite minus the infinite): it is taken on the values.

  The finite values are those of the valuations met (of the elements, of
  the norms, of the ideals, of the defects), far from the bounds of int.
 */
class Valuation {
public:
  constexpr Valuation(int v) : val_(v), infinite_(false) {}
  static constexpr Valuation infinite() { return Valuation(); }
  constexpr bool is_infinite() const { return infinite_; }
  constexpr bool is_finite() const { return !infinite_; }
  int value() const {
#ifdef SANITY_CHECK_VALUATION
    if (infinite_) {
      std::cerr << "VALUATION: the value of the infinite valuation\n";
      throw TerminalException{1};
    }
#endif
    return val_;
  }
  constexpr bool operator==(Valuation const &b) const {
    return infinite_ == b.infinite_ && (infinite_ || val_ == b.val_);
  }
  constexpr std::strong_ordering operator<=>(Valuation const &b) const {
    if (infinite_ || b.infinite_) {
      return infinite_ <=> b.infinite_;
    }
    return val_ <=> b.val_;
  }
  friend constexpr Valuation operator+(Valuation const &a, Valuation const &b) {
    if (a.infinite_ || b.infinite_) {
      return infinite();
    }
    return Valuation(a.val_ + b.val_);
  }
  friend constexpr Valuation operator-(Valuation const &a, int k) {
    if (a.infinite_) {
      return a;
    }
    return Valuation(a.val_ - k);
  }
  Valuation &operator+=(Valuation const &b) {
    *this = *this + b;
    return *this;
  }

private:
  constexpr Valuation() : val_(0), infinite_(true) {}
  int val_;
  bool infinite_;
};

inline std::ostream &operator<<(std::ostream &os, Valuation const &v) {
  if (v.is_infinite()) {
    return os << "inf";
  }
  return os << v.value();
}

// As Rust's Option<i32>: 0 for +infinity, 1 then the value.
template <RustHasher H> void rust_hash(Valuation const &v, H &h) {
  if (v.is_infinite()) {
    h.write_isize(0);
  } else {
    h.write_isize(1);
    h.write_i32(v.value());
  }
}

// clang-format off
#endif  // SRC_NUMBER_VALUATION_H_
// clang-format on
