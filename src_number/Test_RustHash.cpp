// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "NumberTheorySafeInt.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "MAT_MatrixFund.h"
#include "RustHash.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>
// clang-format on

/*
  The checks of the hashing (src_basic/RustHasher.h, FoldHash.h,
  RustHash.h) and of the rust_hash of the number types and the matrices.

  1. The reference values (the argument, CI_tests/RustHash/
     foldhash_reference.txt, written by the Rust program next to it): each
     line "<seed> <kind> <value> <hash>" is the hash by the Rust crate
     foldhash of a value of the kind; the value is rebuilt as the C++ type
     that RustHash.h writes as Rust writes the kind, and its hash by
     FoldHasher(seed) must be the same.
  2. The number types and the matrices: the equal values built by
     different computations (an mpz whose limbs shrank, an fmpz back to a
     small value, ...) have the same hash; the distinct values of
     structured families (the integers around the limb and small / large
     boundaries, the small fractions, the vectors of vectors that differ by
     where an element is) have distinct hashes; TryInt has the hashes of
     mpz_class; std::hash is seeded_hash with kRustStdHashSeed.
  3. The statistics: the average number of output bits that flip when one
     input bit does, near 32, and the use of the low bits by consecutive
     integers, which a hash table indexes with.

  Usage: Test_RustHash <reference file>
 */

struct TestState {
  size_t n_check = 0;
  size_t n_fail = 0;
  void check(bool ok, std::string const &what) {
    n_check++;
    if (!ok) {
      if (n_fail < 20) {
        std::cerr << "FAIL: " << what << "\n";
      }
      n_fail++;
    }
  }
};

template <typename T> size_t hash_of(T const &x, uint64_t seed) {
  FoldHasher h(seed);
  rust_hash(x, h);
  return h.finish();
}

unsigned __int128 parse_u128(std::string const &s) {
  unsigned __int128 v = 0;
  for (char c : s) {
    v = v * 10 + static_cast<unsigned>(c - '0');
  }
  return v;
}

__int128 parse_i128(std::string const &s) {
  if (s[0] == '-') {
    // -(2^127) is not representable as a positive __int128
    unsigned __int128 u = parse_u128(s.substr(1));
    return static_cast<__int128>(static_cast<unsigned __int128>(0) - u);
  }
  return static_cast<__int128>(parse_u128(s));
}

std::vector<uint8_t> parse_hex(std::string const &s) {
  std::vector<uint8_t> v;
  if (s == "-") {
    return v;
  }
  for (size_t i = 0; i + 1 < s.size(); i += 2) {
    v.push_back(static_cast<uint8_t>(std::stoul(s.substr(i, 2), nullptr, 16)));
  }
  return v;
}

std::string str_of_hex(std::string const &s) {
  std::vector<uint8_t> v = parse_hex(s);
  return std::string(v.begin(), v.end());
}

template <typename T> std::vector<T> read_list(std::istringstream &is) {
  size_t n;
  is >> n;
  std::vector<T> v;
  for (size_t i = 0; i < n; i++) {
    std::string tok;
    is >> tok;
    if constexpr (std::is_signed_v<T>) {
      v.push_back(static_cast<T>(std::stoll(tok)));
    } else {
      v.push_back(static_cast<T>(std::stoull(tok)));
    }
  }
  return v;
}

// The hash of a value of the kind read from is.
std::optional<size_t> ReferenceHash(std::string const &kind,
                                    std::istringstream &is, uint64_t seed) {
  std::string tok;
  if (kind == "u8" || kind == "u16" || kind == "u32" || kind == "u64" ||
      kind == "usize") {
    is >> tok;
    uint64_t v = std::stoull(tok);
    if (kind == "u8") {
      return hash_of(static_cast<uint8_t>(v), seed);
    }
    if (kind == "u16") {
      return hash_of(static_cast<uint16_t>(v), seed);
    }
    if (kind == "u32") {
      return hash_of(static_cast<uint32_t>(v), seed);
    }
    if (kind == "u64") {
      return hash_of(v, seed);
    }
    return hash_of(static_cast<size_t>(v), seed);
  }
  if (kind == "i8" || kind == "i16" || kind == "i32" || kind == "i64" ||
      kind == "isize") {
    is >> tok;
    int64_t v = std::stoll(tok);
    if (kind == "i8") {
      return hash_of(static_cast<int8_t>(v), seed);
    }
    if (kind == "i16") {
      return hash_of(static_cast<int16_t>(v), seed);
    }
    if (kind == "i32") {
      return hash_of(static_cast<int32_t>(v), seed);
    }
    if (kind == "i64") {
      return hash_of(v, seed);
    }
    return hash_of(static_cast<std::ptrdiff_t>(v), seed);
  }
  if (kind == "u128") {
    is >> tok;
    return hash_of(parse_u128(tok), seed);
  }
  if (kind == "i128") {
    is >> tok;
    return hash_of(parse_i128(tok), seed);
  }
  if (kind == "bool") {
    is >> tok;
    return hash_of(tok == "1", seed);
  }
  if (kind == "bytes") {
    is >> tok;
    std::vector<uint8_t> v = parse_hex(tok);
    FoldHasher h(seed);
    h.write(v.data(), v.size());
    return h.finish();
  }
  if (kind == "str") {
    is >> tok;
    return hash_of(str_of_hex(tok), seed);
  }
  if (kind == "vec_u8") {
    return hash_of(read_list<uint8_t>(is), seed);
  }
  if (kind == "vec_u32") {
    return hash_of(read_list<uint32_t>(is), seed);
  }
  if (kind == "vec_i64") {
    return hash_of(read_list<int64_t>(is), seed);
  }
  if (kind == "vec_bool") {
    std::vector<uint8_t> v8 = read_list<uint8_t>(is);
    std::vector<bool> vb;
    for (uint8_t x : v8) {
      vb.push_back(x == 1);
    }
    return hash_of(vb, seed);
  }
  if (kind == "vec_str") {
    size_t n;
    is >> n;
    std::vector<std::string> v;
    for (size_t i = 0; i < n; i++) {
      is >> tok;
      v.push_back(str_of_hex(tok));
    }
    return hash_of(v, seed);
  }
  if (kind == "vec_vec_u32") {
    size_t n;
    is >> n;
    std::vector<std::vector<uint32_t>> v;
    for (size_t i = 0; i < n; i++) {
      v.push_back(read_list<uint32_t>(is));
    }
    return hash_of(v, seed);
  }
  if (kind == "array_u16_3") {
    std::array<uint16_t, 3> a;
    for (auto &x : a) {
      is >> tok;
      x = static_cast<uint16_t>(std::stoul(tok));
    }
    return hash_of(a, seed);
  }
  if (kind == "tuple_mix") {
    std::string t0, t1, t2, t3, t4, t5, t6, t7;
    is >> t0 >> t1 >> t2 >> t3 >> t4 >> t5 >> t6 >> t7;
    std::tuple<uint8_t, uint16_t, uint32_t, uint64_t, uint8_t,
               unsigned __int128, int32_t, uint64_t>
        t{static_cast<uint8_t>(std::stoul(t0)),
          static_cast<uint16_t>(std::stoul(t1)),
          static_cast<uint32_t>(std::stoul(t2)),
          std::stoull(t3),
          static_cast<uint8_t>(std::stoul(t4)),
          parse_u128(t5),
          static_cast<int32_t>(std::stol(t6)),
          std::stoull(t7)};
    return hash_of(t, seed);
  }
  if (kind == "tuple_u32_str_i64") {
    std::string a, b, c;
    is >> a >> b >> c;
    std::tuple<uint32_t, std::string, int64_t> t{
        static_cast<uint32_t>(std::stoul(a)), str_of_hex(b), std::stoll(c)};
    return hash_of(t, seed);
  }
  if (kind == "option_u64") {
    is >> tok;
    std::optional<uint64_t> o;
    if (tok != "none") {
      o = std::stoull(tok);
    }
    return hash_of(o, seed);
  }
  if (kind == "map_u32_i64") {
    size_t n;
    is >> n;
    std::map<uint32_t, int64_t> m;
    for (size_t i = 0; i < n; i++) {
      std::string k, v;
      is >> k >> v;
      m[static_cast<uint32_t>(std::stoul(k))] = std::stoll(v);
    }
    return hash_of(m, seed);
  }
  if (kind == "set_u64") {
    std::vector<uint64_t> v = read_list<uint64_t>(is);
    std::set<uint64_t> s(v.begin(), v.end());
    return hash_of(s, seed);
  }
  return {};
}

void CheckReference(std::string const &file, TestState &st) {
  std::ifstream is(file);
  if (!is) {
    std::cerr << "cannot read " << file << "\n";
    throw TerminalException{1};
  }
  std::string line;
  size_t n_line = 0;
  while (std::getline(is, line)) {
    // the value is between the kind and the hash, the last token
    size_t pos = line.find_last_of(' ');
    size_t expected = std::stoull(line.substr(pos + 1));
    std::istringstream ls(line.substr(0, pos));
    uint64_t seed;
    std::string kind;
    ls >> seed >> kind;
    std::optional<size_t> opt = ReferenceHash(kind, ls, seed);
    if (!opt) {
      std::cerr << "unknown kind " << kind << " in " << file << "\n";
      throw TerminalException{1};
    }
    st.check(*opt == expected, "the reference value of: " + line);
    n_line++;
  }
  st.check(n_line > 0, "no reference value in " + file);
  std::cerr << "reference values: " << n_line << "\n";
}

// The values of l pairwise distinct (the caller ensures they are) have
// distinct hashes.
template <typename T>
void CheckDistinct(std::vector<T> const &l, std::string const &what,
                   TestState &st) {
  std::vector<size_t> l_h;
  for (auto const &x : l) {
    l_h.push_back(hash_of(x, 0));
  }
  std::sort(l_h.begin(), l_h.end());
  size_t n_coll = 0;
  for (size_t i = 1; i < l_h.size(); i++) {
    if (l_h[i] == l_h[i - 1]) {
      n_coll++;
    }
  }
  st.check(n_coll == 0, what + ": " + std::to_string(n_coll) +
                            " collisions among " + std::to_string(l.size()));
}

// The integers around 0 and around the powers of 2 up to 2^130 (the limb
// and the small / large boundaries), with both signs.
std::vector<mpz_class> StructuredIntegers() {
  std::set<mpz_class> s;
  for (int64_t i = -1000; i <= 1000; i++) {
    s.insert(mpz_class(static_cast<long>(i)));
  }
  for (unsigned e = 1; e <= 130; e++) {
    mpz_class p2 = mpz_class(1) << e;
    for (int d = -3; d <= 3; d++) {
      s.insert(p2 + d);
      s.insert(-p2 + d);
    }
  }
  return std::vector<mpz_class>(s.begin(), s.end());
}

template <typename Tint> Tint IntOfMpz(mpz_class const &x) {
  return UniversalScalarConversion<Tint, mpz_class>(x);
}

void CheckNumbers(TestState &st) {
  std::vector<mpz_class> l_z = StructuredIntegers();
  CheckDistinct(l_z, "mpz_class", st);
  // an mpz with more limbs allocated than used, and an mpz parsed
  for (auto const &x : l_z) {
    mpz_class big = x * (mpz_class(1) << 200);
    mpz_class back = big >> 200;
    if (x < 0) {
      // the shift rounds towards minus infinity: exact here
      back = -((-big) >> 200);
    }
    st.check(hash_of(back, 7) == hash_of(x, 7),
             "mpz_class: the hash depends on the computation");
    st.check(hash_of(mpz_class(x.get_str()), 7) == hash_of(x, 7),
             "mpz_class: the hash of the parsed value");
  }
  // the fractions p / q, |p| <= 30, 1 <= q <= 30, distinct once reduced
  std::set<mpq_class> s_q;
  for (long p = -30; p <= 30; p++) {
    for (long q = 1; q <= 30; q++) {
      mpq_class r(p, q);
      r.canonicalize();
      s_q.insert(r);
    }
  }
  std::vector<mpq_class> l_q(s_q.begin(), s_q.end());
  CheckDistinct(l_q, "mpq_class", st);
  for (auto const &r : l_q) {
    mpq_class r2 = (r * mpq_class(7, 3)) / mpq_class(7, 3);
    st.check(hash_of(r2, 3) == hash_of(r, 3),
             "mpq_class: the hash depends on the computation");
  }
  // TryInt has the hashes of mpz_class (NumberTheoryTryInt.h)
  for (auto const &x : l_z) {
    if (mpz_fits_slong_p(x.get_mpz_t())) {
      TryInt64 t(static_cast<int64_t>(x.get_si()));
      st.check(hash_of(t, 11) == hash_of(x, 11),
               "TryInt does not have the hash of mpz_class");
    }
  }
  // SafeInt64 and Rational<SafeInt64>
  std::vector<SafeInt64> l_s;
  std::vector<Rational<SafeInt64>> l_rs;
  for (int64_t i = -500; i <= 500; i++) {
    l_s.push_back(SafeInt64(i));
  }
  for (auto const &r : l_q) {
    l_rs.push_back(Rational<SafeInt64>(SafeInt64(r.get_num().get_si()),
                                       SafeInt64(r.get_den().get_si())));
  }
  CheckDistinct(l_s, "SafeInt64", st);
  CheckDistinct(l_rs, "Rational<SafeInt64>", st);
#ifdef ENABLE_FLINT_SUPPORT
  std::vector<fmpz_class> l_f;
  for (auto const &x : l_z) {
    l_f.push_back(fmpz_class(x.get_str()));
  }
  CheckDistinct(l_f, "fmpz_class", st);
  // a large fmpz back to a small value is small again
  for (auto const &x : l_f) {
    fmpz_class big = x * fmpz_class(mpz_class(mpz_class(1) << 100).get_str());
    fmpz_class back = big / fmpz_class(mpz_class(mpz_class(1) << 100).get_str());
    st.check(hash_of(back, 5) == hash_of(x, 5),
             "fmpz_class: the hash depends on the computation");
  }
  std::vector<fmpq_class> l_fq;
  for (auto const &r : l_q) {
    l_fq.push_back(fmpq_class(fmpz_class(r.get_num().get_str()),
                              fmpz_class(r.get_den().get_str())));
  }
  CheckDistinct(l_fq, "fmpq_class", st);
#endif
}

// The vectors of vectors that differ by the place of their elements, the
// vectors and the matrices.
void CheckContainers(TestState &st) {
  std::vector<std::vector<std::vector<int>>> l_vv;
  // all the splittings of (1, 2, 3, 4) into consecutive parts, empty
  // parts included at the ends
  for (int mask = 0; mask < 8; mask++) {
    std::vector<std::vector<int>> vv(1);
    for (int i = 1; i <= 4; i++) {
      vv.back().push_back(i);
      if (i < 4 && ((mask >> (i - 1)) & 1)) {
        vv.push_back({});
      }
    }
    l_vv.push_back(vv);
    std::vector<std::vector<int>> vv2 = vv;
    vv2.push_back({});
    l_vv.push_back(vv2);
  }
  CheckDistinct(l_vv, "the splittings of a vector", st);
  std::vector<std::vector<int>> l_v;
  for (int len = 0; len <= 4; len++) {
    int n = 1;
    for (int i = 0; i < len; i++) {
      n *= 5;
    }
    for (int code = 0; code < n; code++) {
      std::vector<int> v;
      int c = code;
      for (int i = 0; i < len; i++) {
        v.push_back(c % 5 - 2);
        c /= 5;
      }
      l_v.push_back(v);
    }
  }
  CheckDistinct(l_v, "the small vectors of int", st);
  std::vector<MyMatrix<mpz_class>> l_m;
  std::vector<MyMatrix<int>> l_mi;
  for (int r = 1; r <= 3; r++) {
    for (int c = 1; c <= 3; c++) {
      for (int code = 0; code < 64; code++) {
        MyMatrix<mpz_class> M(r, c);
        MyMatrix<int> Mi(r, c);
        for (int i = 0; i < r * c; i++) {
          int val = ((code >> (i % 6)) & 1) - ((i * 7 + code) % 3 == 0);
          M(i % r, i / r) = val;
          Mi(i % r, i / r) = val;
        }
        l_m.push_back(M);
        l_mi.push_back(Mi);
      }
    }
  }
  std::sort(l_mi.begin(), l_mi.end(), [](auto const &A, auto const &B) {
    if (A.rows() != B.rows()) return A.rows() < B.rows();
    if (A.cols() != B.cols()) return A.cols() < B.cols();
    return std::lexicographical_compare(A.data(), A.data() + A.size(), B.data(),
                                        B.data() + B.size());
  });
  l_mi.erase(std::unique(l_mi.begin(), l_mi.end(),
                         [](auto const &A, auto const &B) {
                           return A.rows() == B.rows() && A.cols() == B.cols() &&
                                  A == B;
                         }),
             l_mi.end());
  CheckDistinct(l_mi, "the small matrices of int", st);
  // std::hash is seeded_hash, and the hash tables work
  std::unordered_set<MyMatrix<mpz_class>> set_m(l_m.begin(), l_m.end());
  std::set<std::vector<mpz_class>> distinct;
  for (auto const &M : l_m) {
    std::vector<mpz_class> key{mpz_class(static_cast<long>(M.rows())),
                               mpz_class(static_cast<long>(M.cols()))};
    for (int i = 0; i < M.size(); i++) {
      key.push_back(M.data()[i]);
    }
    distinct.insert(key);
  }
  st.check(set_m.size() == distinct.size(),
           "the hash table of matrices does not have the distinct ones");
  for (auto const &M : l_m) {
    st.check(std::hash<MyMatrix<mpz_class>>()(M) ==
                 seeded_hash(M, kRustStdHashSeed),
             "std::hash is not seeded_hash");
  }
  std::vector<int> v{3, -1, 4};
  st.check(std::hash<std::vector<int>>()(v) == seeded_hash(v, kRustStdHashSeed),
           "std::hash of a vector is not seeded_hash");
  st.check(seeded_hash(v, 1) != seeded_hash(v, 2), "the seed is not used");
}

/*
  The statistics of the hash of the u64, by FoldHasher(0). The bounds are
  loose: foldhash::fast does not avalanche every bit (its README), but the
  average over the bits is near 32, and consecutive integers fill the
  buckets of a power of 2 evenly.
 */
void CheckStatistics(TestState &st) {
  std::mt19937_64 gen(20261230);
  double sum_flip = 0;
  size_t n_trial = 0;
  for (int iter = 0; iter < 2000; iter++) {
    uint64_t x = gen();
    size_t hx = hash_of(x, 0);
    for (int b = 0; b < 64; b++) {
      size_t hy = hash_of(x ^ (uint64_t(1) << b), 0);
      sum_flip += std::popcount(static_cast<uint64_t>(hx ^ hy));
      n_trial++;
    }
  }
  double avg = sum_flip / static_cast<double>(n_trial);
  std::cerr << "average number of output bits flipped by one input bit: "
            << avg << "\n";
  st.check(avg > 28 && avg < 36, "the average avalanche is far from 32");
  // 2^20 consecutive integers in 1024 buckets: 1024 per bucket on average
  size_t n_bucket = 1024;
  std::vector<size_t> count(n_bucket, 0);
  for (uint64_t x = 0; x < (uint64_t(1) << 20); x++) {
    count[hash_of(x, 0) % n_bucket]++;
  }
  size_t c_min = *std::min_element(count.begin(), count.end());
  size_t c_max = *std::max_element(count.begin(), count.end());
  std::cerr << "consecutive integers in " << n_bucket
            << " buckets: min=" << c_min << " max=" << c_max << "\n";
  // a uniform hash has a standard deviation of 32 per bucket here: the
  // bounds are 6 standard deviations away
  st.check(c_min > 1024 - 192 && c_max < 1024 + 192,
           "the low bits are not used evenly");
}

int main(int argc, char *argv[]) {
  try {
    if (argc != 2) {
      std::cerr << "Test_RustHash <reference file>\n";
      return 1;
    }
    TestState st;
    CheckReference(argv[1], st);
    CheckNumbers(st);
    CheckContainers(st);
    CheckStatistics(st);
    std::cerr << st.n_check << " checks, " << st.n_fail << " failures\n";
    if (st.n_fail > 0) {
      return 1;
    }
    std::cerr << "Normal termination of Test_RustHash\n";
    return 0;
  } catch (TerminalException const &e) {
    std::cerr << "Erroneous termination of Test_RustHash\n";
    exit(e.eVal);
  }
}
