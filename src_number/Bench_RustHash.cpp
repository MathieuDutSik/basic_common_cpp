// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "MAT_MatrixFund.h"
#include "RustHash.h"
#include "hash_functions.h"
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>
// clang-format on

/*
  The timings of the hashing:
  - the bytes, by FoldHasher (the port of foldhash::fast, FoldHash.h), by
    robin_hood_hash_bytes and by murmur3_32 (hash_functions.h), for the
    lengths 8 to 4096;
  - the u64 by FoldHasher and by std::hash<uint64_t> of the standard
    library (the identity in libc++ and libstdc++: no hashing at all, the
    floor);
  - the vectors of mpz_class and the matrices of mpz_class by rust_hash,
    and the insertion of the vectors of mpz_class in a std::unordered_set,
    which uses it.
  The Rust timings of the same inputs: `cargo run --release -- bench` in
  CI_tests/RustHash/foldhash_reference. The time is in ns per hash.

  Usage: Bench_RustHash [n_repeat]
 */

struct Timer {
  std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  double ns() const {
    return static_cast<double>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start)
            .count());
  }
};

// sink: the sum of the hashes, printed so that they are computed
size_t g_sink = 0;

template <typename F>
void Time(std::string const &what, size_t n_op, F const &f) {
  Timer t;
  f();
  std::cout << what << ": " << t.ns() / static_cast<double>(n_op)
            << " ns/hash\n";
}

int main(int argc, char *argv[]) {
  try {
    size_t n_repeat = 1;
    if (argc == 2) {
      n_repeat = std::stoul(argv[1]);
    }
    std::mt19937_64 gen(20261230);
    // the bytes
    for (size_t len : {8, 16, 32, 64, 256, 1024, 4096}) {
      size_t n_op = n_repeat * (size_t(1) << 26) / (len + 32);
      std::vector<uint8_t> buf(len);
      for (auto &b : buf) {
        b = static_cast<uint8_t>(gen());
      }
      std::string slen = std::to_string(len);
      Time("FoldHasher bytes " + slen, n_op, [&]() -> void {
        for (size_t i = 0; i < n_op; i++) {
          buf[0] = static_cast<uint8_t>(i);
          FoldHasher h(0);
          h.write(buf.data(), len);
          g_sink += h.finish();
        }
      });
      Time("robin_hood_hash_bytes " + slen, n_op, [&]() -> void {
        for (size_t i = 0; i < n_op; i++) {
          buf[0] = static_cast<uint8_t>(i);
          g_sink += robin_hood_hash_bytes(buf.data(), len, 0);
        }
      });
      Time("murmur3_32 " + slen, n_op, [&]() -> void {
        for (size_t i = 0; i < n_op; i++) {
          buf[0] = static_cast<uint8_t>(i);
          g_sink += murmur3_32(buf.data(), len, 0);
        }
      });
    }
    // the u64
    size_t n_u64 = n_repeat * (size_t(1) << 26);
    Time("FoldHasher u64", n_u64, [&]() -> void {
      for (uint64_t i = 0; i < n_u64; i++) {
        g_sink += seeded_hash(i, 0);
      }
    });
    Time("std::hash<uint64_t> (identity)", n_u64, [&]() -> void {
      for (uint64_t i = 0; i < n_u64; i++) {
        g_sink += std::hash<uint64_t>()(i);
      }
    });
    // the vectors of mpz_class: 10 entries, small and of 3 limbs
    for (unsigned bits : {20, 190}) {
      size_t n_vec = 4096;
      std::vector<std::vector<mpz_class>> l_v(n_vec);
      for (auto &v : l_v) {
        for (int i = 0; i < 10; i++) {
          mpz_class x = 0;
          for (unsigned b = 0; b < bits; b += 32) {
            x = (x << 32) + static_cast<unsigned long>(gen() & 0xffffffff);
          }
          v.push_back(x >> (((bits + 31) / 32) * 32 - bits));
        }
      }
      size_t n_op = n_repeat * 512 * n_vec;
      std::string sbits = std::to_string(bits);
      Time("rust_hash vector<mpz_class>(10) of " + sbits + " bits", n_op,
           [&]() -> void {
             for (size_t i = 0; i < n_op; i++) {
               g_sink += seeded_hash(l_v[i % n_vec], 0);
             }
           });
      MyMatrix<mpz_class> M(4, 10);
      for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 10; j++) {
          M(i, j) = l_v[i][j];
        }
      }
      size_t n_mat = n_repeat * (size_t(1) << 19);
      Time("Matrix_Hash MyMatrix<mpz_class>(4,10) of " + sbits + " bits",
           n_mat, [&]() -> void {
             for (size_t i = 0; i < n_mat; i++) {
               g_sink += Matrix_Hash(M, i);
             }
           });
      size_t n_ins = n_repeat * 16;
      Time("unordered_set insertion of vector<mpz_class>(10) of " + sbits +
               " bits",
           n_ins * n_vec, [&]() -> void {
             for (size_t r = 0; r < n_ins; r++) {
               std::unordered_set<std::vector<mpz_class>> s;
               for (auto const &v : l_v) {
                 s.insert(v);
               }
               g_sink += s.size();
             }
           });
    }
    std::cout << "sink=" << g_sink << "\n";
    std::cerr << "Normal termination of Bench_RustHash\n";
    return 0;
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of Bench_RustHash\n";
    exit(e.eVal);
  }
}
