// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_BASIC_RUSTHASHER_H_
#define SRC_BASIC_RUSTHASHER_H_

// clang-format off
#include <concepts>
#include <cstddef>
#include <cstdint>
// clang-format on

/*
  The hashers, after the trait Hasher of Rust (core::hash::Hasher).

  A hasher is a state that the parts of an object are written into, in
  order, and whose finish() is the hash, a size_t. The objects only say
  what to write (rust_hash(x, h), RustHash.h); how it is mixed is the
  hasher's. The parts are
  - the bytes: write(p, len), len bytes at p;
  - the integers: write_u8, write_u16, write_u32, write_u64, write_u128,
    write_usize (size_t) and their signed versions, which the hasher may
    mix differently from bytes;
  - write_length_prefix(n), written before the n elements of a sequence
    so that the encoding is prefix free ((a b) (c) is not (a) (b c));
  - write_str(p, len), the bytes of a string followed by 0xff, for the
    same reason.

  A hasher defines write, the unsigned writes, write_usize and finish; the
  signed writes, write_length_prefix and write_str have default
  definitions in RustHasherDefaults (by CRTP), those of Rust: a signed
  integer is written as the unsigned one of the same bits, the length
  prefix as a usize.

  The hashers are not cryptographic: they are for the hash tables and the
  partitions of the data. FoldHasher (FoldHash.h) is the default.
 */
template <typename H>
concept RustHasher = requires(H &h, H const &hc, uint8_t const *p, size_t n) {
  h.write(p, n);
  h.write_u8(uint8_t{});
  h.write_u16(uint16_t{});
  h.write_u32(uint32_t{});
  h.write_u64(uint64_t{});
  h.write_u128(static_cast<unsigned __int128>(0));
  h.write_usize(size_t{});
  h.write_i8(int8_t{});
  h.write_i16(int16_t{});
  h.write_i32(int32_t{});
  h.write_i64(int64_t{});
  h.write_i128(static_cast<__int128>(0));
  h.write_isize(std::ptrdiff_t{});
  h.write_length_prefix(size_t{});
  h.write_str(p, n);
  { hc.finish() } -> std::same_as<size_t>;
};

// The default methods of the trait, for a hasher H deriving from
// RustHasherDefaults<H>.
template <typename H> struct RustHasherDefaults {
  void write_i8(int8_t x) { self().write_u8(static_cast<uint8_t>(x)); }
  void write_i16(int16_t x) { self().write_u16(static_cast<uint16_t>(x)); }
  void write_i32(int32_t x) { self().write_u32(static_cast<uint32_t>(x)); }
  void write_i64(int64_t x) { self().write_u64(static_cast<uint64_t>(x)); }
  void write_i128(__int128 x) {
    self().write_u128(static_cast<unsigned __int128>(x));
  }
  void write_isize(std::ptrdiff_t x) {
    self().write_usize(static_cast<size_t>(x));
  }
  void write_length_prefix(size_t n) { self().write_usize(n); }
  void write_str(uint8_t const *p, size_t len) {
    self().write(p, len);
    self().write_u8(0xff);
  }

private:
  H &self() { return static_cast<H &>(*this); }
};

// clang-format off
#endif  // SRC_BASIC_RUSTHASHER_H_
// clang-format on
