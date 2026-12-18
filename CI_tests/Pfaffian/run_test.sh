#!/bin/bash
# Correctness tests of the Pfaffian computations of
# src_matrix/MAT_MatrixPfaffian.h:
#   * src_matrix/PfaffianMat on random skew-symmetric matrices (dense ones and
#     sparse ones, which need the exchanges of indices), over the integer
#     rings and the rational fields. The program checks that the dispatch,
#     the Bareiss fraction-free elimination, the division-free algorithm and
#     (over a field) the elimination agree, that Pf^2 = det, and for size at
#     most 16 the agreement with the combinatorial formula. It is built with
#     SANITY_CHECK_MAT_MATRIX, which checks that every Bareiss division is
#     exact.
#   * src_number/TEST_jet_number, whose Pfaffian tests cover the unit pivots
#     and the division-free residual over a ring with zero divisors.
#
# Any failure aborts the script with a non-zero exit status.
#
# Usage:  ./run_test.sh [n1 n2 ...]        (default sizes: 0 1 2 5 6 8 12 16 30)
#
# Honours the same environment variables as src_matrix/Makefile
# (CXX, GMP_INCDIR, BOOST_INCDIR, EIGEN_PATH, GMP_CXX_LINK); Homebrew
# defaults are used when they are unset.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$HERE/../.."
SRC="$ROOT/src_matrix"

: "${CXX:=g++}"
: "${GMP_INCDIR:=/opt/homebrew/include}"
: "${BOOST_INCDIR:=/opt/homebrew/include}"
: "${EIGEN_PATH:=/opt/homebrew/include/eigen3}"
: "${GMP_LIBDIR:=/opt/homebrew/lib}"
: "${GMP_CXX_LINK:=-L${GMP_LIBDIR} -lgmp -lgmpxx}"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

CXXFLAGS="-std=c++20 -Wall -Wextra -O2 -DSANITY_CHECK_MAT_MATRIX -I${SRC} -I${ROOT}/src_basic -I${ROOT}/src_number -I${ROOT}/src_comb -I${GMP_INCDIR} -I${BOOST_INCDIR} -I${EIGEN_PATH}"
LDFLAGS="-lm ${GMP_CXX_LINK} -pthread"

echo "Building PfaffianMat ..."
"$CXX" $CXXFLAGS "$SRC/PfaffianMat.cpp" -o "$WORK/PfaffianMat" $LDFLAGS
echo "Building TEST_jet_number ..."
"$CXX" $CXXFLAGS "$ROOT/src_number/TEST_jet_number.cpp" -o "$WORK/TEST_jet_number" $LDFLAGS

# A random n x n skew-symmetric matrix with entries in [-r, r], an entry
# above the diagonal being zero with probability z (in percent).
gen_skew() {
  awk -v n="$1" -v r="$2" -v z="$3" -v seed="$4" 'BEGIN {
    srand(seed);
    for (i = 0; i < n; i++) {
      A[i, i] = 0;
      for (j = i + 1; j < n; j++) {
        v = (100 * rand() < z) ? 0 : int((2 * r + 1) * rand()) - r;
        A[i, j] = v;
        A[j, i] = -v;
      }
    }
    print n, n;
    for (i = 0; i < n; i++) {
      line = "";
      for (j = 0; j < n; j++)
        line = line (j > 0 ? " " : "") A[i, j];
      print line;
    }
  }'
}

SIZES="${*:-0 1 2 5 6 8 12 16 30}"
seed=1
for n in $SIZES; do
  for kind in dense sparse; do
    if [ "$kind" = dense ]; then z=0; r=9; else z=60; r=2; fi
    seed=$((seed + 1))
    gen_skew "$n" "$r" "$z" "$seed" > "$WORK/mat"
    for arith in integer rational cpp_rational; do
      echo "----- n = $n $kind arith = $arith -----"
      "$WORK/PfaffianMat" "$arith" "$WORK/mat"
    done
  done
done

echo "----- TEST_jet_number -----"
"$WORK/TEST_jet_number"
echo "All the Pfaffian tests passed"
