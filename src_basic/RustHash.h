// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_BASIC_RUSTHASH_H_
#define SRC_BASIC_RUSTHASH_H_

// clang-format off
#include "RustHasher.h"
#include "FoldHash.h"
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
// clang-format on

/*
  The hashing of the objects, after the trait Hash of Rust
  (core::hash::Hash): rust_hash(x, h) writes the parts of x into the
  hasher h (a RustHasher, RustHasher.h). A type is RustHashable when it has
  its rust_hash, a free function found by argument-dependent lookup,
  written next to the type (the number types in src_number, the matrices
  in src_matrix, ...). Equal objects must write the same parts; the
  objects of different types need not have the same hash, even when they
  represent the same value.

  The types of the standard library are written as Rust writes their
  analogues, so that the hashes of FoldHasher are those of the Rust crate
  foldhash (CI_tests/RustHash):
  - an integer: by its write_u* (write_i* for the signed ones), a bool as
    a u8, an enum as its underlying integer;
  - a std::vector, std::array: the length prefix, then the elements; the
    elements that are integers (but bool) as one block of bytes (Rust's
    hash_slice);
  - a std::string, std::string_view: write_str (its bytes and 0xff);
  - a std::pair, std::tuple: the elements;
  - a std::optional: 0, or 1 then the value, as an isize (the
    discriminant of Rust's Option);
  - a std::map, std::set (and the multi- versions): the length prefix,
    then the elements in their order (the pairs for a map).
  The unordered containers have no rust_hash (no order to write them in),
  nor the floating point numbers (equality and representation differ).

  Then:
  - seeded_hash(x, seed): the hash of x by FoldHasher(seed);
  - std::hash<T> for every RustHashable T, through FoldHasher with the
    seed kRustStdHashSeed, so that the hash tables of the standard library
    use it. The types that the standard library (or another library, such
    as boost::dynamic_bitset) already hashes are excluded by
    rust_hash_std_excluded: two specializations would be ambiguous.
 */

template <typename T>
concept RustHashInteger = std::integral<T> || std::same_as<T, __int128> ||
                          std::same_as<T, unsigned __int128>;

template <typename T, typename H>
concept RustHashableWith = requires(T const &x, H &h) { rust_hash(x, h); };

template <typename T, RustHasher H>
  requires RustHashInteger<T>
void rust_hash(T const &x, H &h) {
  if constexpr (std::same_as<T, bool>) {
    h.write_u8(x ? 1 : 0);
  } else if constexpr (std::is_signed_v<T> || std::same_as<T, __int128>) {
    if constexpr (sizeof(T) == 1) {
      h.write_i8(static_cast<int8_t>(x));
    } else if constexpr (sizeof(T) == 2) {
      h.write_i16(static_cast<int16_t>(x));
    } else if constexpr (sizeof(T) == 4) {
      h.write_i32(static_cast<int32_t>(x));
    } else if constexpr (sizeof(T) == 8) {
      h.write_i64(static_cast<int64_t>(x));
    } else {
      h.write_i128(static_cast<__int128>(x));
    }
  } else {
    if constexpr (sizeof(T) == 1) {
      h.write_u8(static_cast<uint8_t>(x));
    } else if constexpr (sizeof(T) == 2) {
      h.write_u16(static_cast<uint16_t>(x));
    } else if constexpr (sizeof(T) == 4) {
      h.write_u32(static_cast<uint32_t>(x));
    } else if constexpr (sizeof(T) == 8) {
      h.write_u64(static_cast<uint64_t>(x));
    } else {
      h.write_u128(static_cast<unsigned __int128>(x));
    }
  }
}

template <typename T, RustHasher H>
  requires std::is_enum_v<T>
void rust_hash(T const &x, H &h) {
  rust_hash(static_cast<std::underlying_type_t<T>>(x), h);
}

// The n elements at p, without their number: a block of bytes for the
// integers.
template <typename T, RustHasher H>
  requires RustHashableWith<T, H>
void rust_hash_slice(T const *p, size_t n, H &h) {
  if constexpr (RustHashInteger<T> && !std::same_as<T, bool>) {
    h.write(reinterpret_cast<uint8_t const *>(p), n * sizeof(T));
  } else {
    for (size_t i = 0; i < n; i++) {
      rust_hash(p[i], h);
    }
  }
}

template <typename T, typename A, RustHasher H>
  requires(RustHashableWith<T, H> && !std::same_as<T, bool>)
void rust_hash(std::vector<T, A> const &v, H &h) {
  h.write_length_prefix(v.size());
  rust_hash_slice(v.data(), v.size(), h);
}

template <typename A, RustHasher H>
void rust_hash(std::vector<bool, A> const &v, H &h) {
  h.write_length_prefix(v.size());
  for (bool b : v) {
    h.write_u8(b ? 1 : 0);
  }
}

template <typename T, size_t N, RustHasher H>
  requires RustHashableWith<T, H>
void rust_hash(std::array<T, N> const &v, H &h) {
  h.write_length_prefix(N);
  rust_hash_slice(v.data(), N, h);
}

template <RustHasher H> void rust_hash(std::string_view s, H &h) {
  h.write_str(reinterpret_cast<uint8_t const *>(s.data()), s.size());
}

template <typename Tr, typename A, RustHasher H>
void rust_hash(std::basic_string<char, Tr, A> const &s, H &h) {
  h.write_str(reinterpret_cast<uint8_t const *>(s.data()), s.size());
}

template <typename T1, typename T2, RustHasher H>
  requires(RustHashableWith<T1, H> && RustHashableWith<T2, H>)
void rust_hash(std::pair<T1, T2> const &x, H &h) {
  rust_hash(x.first, h);
  rust_hash(x.second, h);
}

template <typename... Ts, RustHasher H>
  requires(RustHashableWith<Ts, H> && ...)
void rust_hash(std::tuple<Ts...> const &x, H &h) {
  std::apply([&h](Ts const &...xs) -> void { (rust_hash(xs, h), ...); }, x);
}

template <typename T, RustHasher H>
  requires RustHashableWith<T, H>
void rust_hash(std::optional<T> const &x, H &h) {
  if (x) {
    h.write_isize(1);
    rust_hash(*x, h);
  } else {
    h.write_isize(0);
  }
}

// The length prefix, then the elements in their order.
template <typename Tcont, RustHasher H>
void rust_hash_ordered_container(Tcont const &c, H &h) {
  h.write_length_prefix(c.size());
  for (auto const &x : c) {
    rust_hash(x, h);
  }
}

template <typename K, typename V, typename C, typename A, RustHasher H>
  requires(RustHashableWith<K, H> && RustHashableWith<V, H>)
void rust_hash(std::map<K, V, C, A> const &m, H &h) {
  rust_hash_ordered_container(m, h);
}

template <typename K, typename V, typename C, typename A, RustHasher H>
  requires(RustHashableWith<K, H> && RustHashableWith<V, H>)
void rust_hash(std::multimap<K, V, C, A> const &m, H &h) {
  rust_hash_ordered_container(m, h);
}

template <typename K, typename C, typename A, RustHasher H>
  requires RustHashableWith<K, H>
void rust_hash(std::set<K, C, A> const &s, H &h) {
  rust_hash_ordered_container(s, h);
}

template <typename K, typename C, typename A, RustHasher H>
  requires RustHashableWith<K, H>
void rust_hash(std::multiset<K, C, A> const &s, H &h) {
  rust_hash_ordered_container(s, h);
}

// A type is RustHashable when the default hasher can hash it.
template <typename T>
concept RustHashable = RustHashableWith<T, FoldHasher>;

// The hash of x by FoldHasher(seed).
template <RustHashable T> size_t seeded_hash(T const &x, size_t seed) {
  FoldHasher h(static_cast<uint64_t>(seed));
  rust_hash(x, h);
  return h.finish();
}

/*
  The types already hashed by the standard library (or by another library
  that specializes std::hash: such a library specializes this trait next
  to the rust_hash of its types).
 */
template <typename T>
struct rust_hash_std_excluded
    : std::bool_constant<RustHashInteger<T> || std::is_enum_v<T> ||
                         std::is_pointer_v<T>> {};
template <typename Tr, typename A>
struct rust_hash_std_excluded<std::basic_string<char, Tr, A>> : std::true_type {
};
template <> struct rust_hash_std_excluded<std::string_view> : std::true_type {};
template <typename T>
struct rust_hash_std_excluded<std::optional<T>> : std::true_type {};
template <typename A>
struct rust_hash_std_excluded<std::vector<bool, A>> : std::true_type {};

// The seed of std::hash: arbitrary, and fixed so that the runs, and the
// orders of traversal of the hash tables, are reproducible.
inline constexpr size_t kRustStdHashSeed = 42;

namespace std {
template <typename T>
  requires(RustHashable<T> && !rust_hash_std_excluded<T>::value)
struct hash<T> {
  size_t operator()(T const &x) const {
    return seeded_hash(x, kRustStdHashSeed);
  }
};
// clang-format off
}  // namespace std
// clang-format on

// clang-format off
#endif  // SRC_BASIC_RUSTHASH_H_
// clang-format on
