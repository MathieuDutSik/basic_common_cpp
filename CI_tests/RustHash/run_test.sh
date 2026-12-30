#!/bin/bash
# The hashing (src_basic/RustHasher.h, FoldHash.h, RustHash.h), by
# src_number/Test_RustHash: FoldHasher against the hashes of the Rust crate
# foldhash 0.2.0 (foldhash_reference.txt, written by the Rust program in
# foldhash_reference/), the rust_hash of the number types and of the
# matrices, and the statistics of the hash. With ENABLE_FLINT_SUPPORT=1 the
# rust_hash of fmpz_class / fmpq_class is checked as well.
#
# Any failure aborts the script with a non-zero exit status.
#
# Honours the same environment variables as src_number/Makefile
# (CXX, GMP_INCDIR, BOOST_INCDIR, EIGEN_PATH, GMP_CXX_LINK, and with
# ENABLE_FLINT_SUPPORT=1, FLINT_INCDIR and FLINT_LINK); Homebrew defaults
# are used when they are unset.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$HERE/../.."

: "${CXX:=g++}"
: "${GMP_INCDIR:=/opt/homebrew/include}"
: "${BOOST_INCDIR:=/opt/homebrew/include}"
: "${EIGEN_PATH:=/opt/homebrew/include/eigen3}"
: "${GMP_LIBDIR:=/opt/homebrew/lib}"
: "${GMP_CXX_LINK:=-L${GMP_LIBDIR} -lgmp -lgmpxx}"
: "${BOOST_LINK:=-L${GMP_LIBDIR} -lboost_serialization}"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

CXXFLAGS="-std=c++20 -Wall -Wextra -O3 -I${ROOT}/src_basic -I${ROOT}/src_number -I${ROOT}/src_matrix -I${GMP_INCDIR} -I${BOOST_INCDIR} -I${EIGEN_PATH}"
LDFLAGS="-lm ${GMP_CXX_LINK} ${BOOST_LINK} -pthread"
if [ "${ENABLE_FLINT_SUPPORT:-0}" = "1" ]; then
  : "${FLINT_INCDIR:=${GMP_INCDIR}}"
  : "${FLINT_LINK:=-lflint}"
  CXXFLAGS="${CXXFLAGS} -DENABLE_FLINT_SUPPORT -I${FLINT_INCDIR}"
  LDFLAGS="${LDFLAGS} ${FLINT_LINK}"
  echo "With the flint types"
fi

echo "Building Test_RustHash ..."
"$CXX" $CXXFLAGS "$ROOT/src_number/Test_RustHash.cpp" -o "$WORK/Test_RustHash" $LDFLAGS

echo
echo "===== Test_RustHash ====="
"$WORK/Test_RustHash" "$HERE/foldhash_reference.txt"

echo
echo "All the hashing tests passed"
