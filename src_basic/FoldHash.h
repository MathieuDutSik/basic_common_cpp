// Copyright (c) 2024 Orson Peters
//
// This software is provided 'as-is', without any express or implied warranty.
// In no event will the authors be held liable for any damages arising from the
// use of this software.
//
// Permission is granted to anyone to use this software for any purpose,
// including commercial applications, and to alter it and redistribute it
// freely, subject to the following restrictions:
//
// 1. The origin of this software must not be misrepresented; you must not
//    claim that you wrote the original software. If you use this software in a
//    product, an acknowledgment in the product documentation would be
//    appreciated but is not required.
//
// 2. Altered source versions must be plainly marked as such, and must not be
//    misrepresented as being the original software.
//
// 3. This notice may not be removed or altered from any source distribution.
//
// ALTERED SOURCE VERSION: a C++ port by Mathieu Dutour Sikiric (2026) of
// foldhash::fast::FoldHasher of the Rust crate foldhash 0.2.0
// (https://github.com/orlp/foldhash), with the seeding of
// foldhash::fast::FixedState only (no random state). For the same seed it
// gives the same values as the Rust crate on a 64-bit platform, which
// CI_tests/RustHash checks.
#ifndef SRC_BASIC_FOLDHASH_H_
#define SRC_BASIC_FOLDHASH_H_

// clang-format off
#include "RustHasher.h"
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
// clang-format on

namespace foldhash_detail {

// Arbitrary constants with high entropy: hexadecimal digits of pi
// (lib.rs of foldhash). ARBITRARY3 is the default per-hasher seed and
// ARBITRARY6 .. ARBITRARY11 the fixed shared seed (seed.rs).
inline constexpr uint64_t ARBITRARY3 = 0x082efa98ec4e6c89ULL;
inline constexpr uint64_t FIXED_SEEDS[6] = {
    0xc0ac29b7c97c50ddULL, 0x3f84d5b5b5470917ULL, 0x9216d5d98979fb1bULL,
    0xd1310ba698dfb5acULL, 0x2ffd72dbd01adfb7ULL, 0xb8e1afed6a267e96ULL};

/*
  The folded multiply: the 128-bit product of x and y, its two halves
  XOR'ed. The middle bits of the product, the top of the low half and the
  bottom of the high half, change the most with small changes of the
  input. Without a 128-bit type it is approximated as in foldhash, by
  replacing the carries of the four partial products by XORs.
 */
inline uint64_t folded_multiply(uint64_t x, uint64_t y) {
#ifdef __SIZEOF_INT128__
  unsigned __int128 full =
      static_cast<unsigned __int128>(x) * static_cast<unsigned __int128>(y);
  return static_cast<uint64_t>(full) ^ static_cast<uint64_t>(full >> 64);
#else
  uint64_t lx = static_cast<uint32_t>(x), ly = static_cast<uint32_t>(y);
  uint64_t hx = x >> 32, hy = y >> 32;
  uint64_t ll = lx * ly, lh = lx * hy, hl = hx * ly, hh = hx * hy;
  return (hh ^ ll) ^ std::rotr(hl ^ lh, 32);
#endif
}

// The 8 (or 4) bytes at p, in the native byte order, p unaligned.
inline uint64_t load64(uint8_t const *p) {
  uint64_t v;
  std::memcpy(&v, p, sizeof(v));
  return v;
}
inline uint64_t load32(uint8_t const *p) {
  uint32_t v;
  std::memcpy(&v, p, sizeof(v));
  return v;
}

// The hash of len <= 16 bytes.
inline uint64_t hash_bytes_short(uint8_t const *p, size_t len,
                                 uint64_t accumulator, uint64_t const *seeds) {
  uint64_t s0 = accumulator;
  uint64_t s1 = seeds[1];
  if (len >= 8) {
    s0 ^= load64(p);
    s1 ^= load64(p + len - 8);
  } else if (len >= 4) {
    s0 ^= load32(p);
    s1 ^= load32(p + len - 4);
  } else if (len > 0) {
    uint64_t lo = p[0];
    uint64_t mid = p[len / 2];
    uint64_t hi = p[len - 1];
    s0 ^= lo;
    s1 ^= (hi << 8) | mid;
  }
  return folded_multiply(s0, s1);
}

// The hash of len > 16 bytes: 6, then 4, then 2 lanes, the last 16 to 128
// bytes read from both ends.
inline uint64_t hash_bytes_long(uint8_t const *v, size_t len,
                                uint64_t accumulator, uint64_t const *seeds) {
  uint64_t s0 = accumulator;
  uint64_t s1 = s0 + seeds[1];
  if (len > 128) {
    uint64_t s2 = s0 + seeds[2];
    uint64_t s3 = s0 + seeds[3];
    if (len > 256) {
      uint64_t s4 = s0 + seeds[4];
      uint64_t s5 = s0 + seeds[5];
      do {
        s0 = folded_multiply(load64(v) ^ s0, load64(v + 48) ^ seeds[0]);
        s1 = folded_multiply(load64(v + 8) ^ s1, load64(v + 56) ^ seeds[0]);
        s2 = folded_multiply(load64(v + 16) ^ s2, load64(v + 64) ^ seeds[0]);
        s3 = folded_multiply(load64(v + 24) ^ s3, load64(v + 72) ^ seeds[0]);
        s4 = folded_multiply(load64(v + 32) ^ s4, load64(v + 80) ^ seeds[0]);
        s5 = folded_multiply(load64(v + 40) ^ s5, load64(v + 88) ^ seeds[0]);
        v += 96;
        len -= 96;
      } while (len > 256);
      s0 ^= s4;
      s1 ^= s5;
    }
    do {
      s0 = folded_multiply(load64(v) ^ s0, load64(v + 32) ^ seeds[0]);
      s1 = folded_multiply(load64(v + 8) ^ s1, load64(v + 40) ^ seeds[0]);
      s2 = folded_multiply(load64(v + 16) ^ s2, load64(v + 48) ^ seeds[0]);
      s3 = folded_multiply(load64(v + 24) ^ s3, load64(v + 56) ^ seeds[0]);
      v += 64;
      len -= 64;
    } while (len > 128);
    s0 ^= s2;
    s1 ^= s3;
  }
  s0 = folded_multiply(load64(v) ^ s0, load64(v + len - 16) ^ seeds[0]);
  s1 = folded_multiply(load64(v + 8) ^ s1, load64(v + len - 8) ^ seeds[0]);
  if (len >= 32) {
    s0 = folded_multiply(load64(v + 16) ^ s0, load64(v + len - 32) ^ seeds[0]);
    s1 = folded_multiply(load64(v + 24) ^ s1, load64(v + len - 24) ^ seeds[0]);
    if (len >= 64) {
      s0 = folded_multiply(load64(v + 32) ^ s0, load64(v + len - 48) ^ seeds[0]);
      s1 = folded_multiply(load64(v + 40) ^ s1, load64(v + len - 40) ^ seeds[0]);
      if (len >= 96) {
        s0 = folded_multiply(load64(v + 48) ^ s0,
                             load64(v + len - 64) ^ seeds[0]);
        s1 = folded_multiply(load64(v + 56) ^ s1,
                             load64(v + len - 56) ^ seeds[0]);
      }
    }
  }
  return s0 ^ s1;
}

}  // namespace foldhash_detail

/*
  The hasher foldhash::fast (a RustHasher, RustHasher.h). The integers are
  gathered in a 128-bit sponge, folded into the accumulator when it is
  full and by finish(); a 128-bit integer is folded at once; the bytes are
  hashed into the accumulator, after a rotation by their length (against
  the length extensions of the overlapping reads). FoldHasher(seed) is the
  hasher of foldhash::fast::FixedState::with_seed(seed).
 */
class FoldHasher : public RustHasherDefaults<FoldHasher> {
public:
  explicit FoldHasher(uint64_t seed)
      : accumulator(seed ^ foldhash_detail::ARBITRARY3) {}

  void write(uint8_t const *bytes, size_t len) {
    accumulator = std::rotr(accumulator, static_cast<int>(len % 64));
    if (len <= 16) {
      accumulator = foldhash_detail::hash_bytes_short(bytes, len, accumulator,
                                                      foldhash_detail::FIXED_SEEDS);
    } else {
      accumulator = foldhash_detail::hash_bytes_long(bytes, len, accumulator,
                                                     foldhash_detail::FIXED_SEEDS);
    }
  }
  void write_u8(uint8_t x) { write_num(x, 8); }
  void write_u16(uint16_t x) { write_num(x, 16); }
  void write_u32(uint32_t x) { write_num(x, 32); }
  void write_u64(uint64_t x) { write_num(x, 64); }
  void write_u128(unsigned __int128 x) {
    accumulator = foldhash_detail::folded_multiply(
        static_cast<uint64_t>(x) ^ accumulator,
        static_cast<uint64_t>(x >> 64) ^ foldhash_detail::FIXED_SEEDS[0]);
  }
  void write_usize(size_t x) {
    if constexpr (sizeof(size_t) == 8) {
      write_u64(static_cast<uint64_t>(x));
    } else {
      write_u32(static_cast<uint32_t>(x));
    }
  }
  size_t finish() const {
    if (sponge_len > 0) {
      return static_cast<size_t>(foldhash_detail::folded_multiply(
          static_cast<uint64_t>(sponge) ^ accumulator,
          static_cast<uint64_t>(sponge >> 64) ^
              foldhash_detail::FIXED_SEEDS[0]));
    }
    return static_cast<size_t>(accumulator);
  }

private:
  uint64_t accumulator;
  unsigned __int128 sponge = 0;
  // the number of bits of the sponge in use, at most 128
  unsigned sponge_len = 0;

  void write_num(uint64_t x, unsigned bits) {
    if (sponge_len + bits > 128) {
      accumulator = foldhash_detail::folded_multiply(
          static_cast<uint64_t>(sponge) ^ accumulator,
          static_cast<uint64_t>(sponge >> 64) ^
              foldhash_detail::FIXED_SEEDS[0]);
      sponge = x;
      sponge_len = bits;
    } else {
      sponge |= static_cast<unsigned __int128>(x) << sponge_len;
      sponge_len += bits;
    }
  }
};

static_assert(RustHasher<FoldHasher>);

// clang-format off
#endif  // SRC_BASIC_FOLDHASH_H_
// clang-format on
