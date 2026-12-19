#!/bin/bash
# Correctness tests of src_graph/GRAPH_PfaffianOrientation.h: the Pfaffian
# orientations of Kasteleyn for planar graphs and the counting of the
# perfect matchings (domino tilings) by a determinant or a Pfaffian.
#
# This builds and drives src_graph/GRAPH_TestPfaffianOrientation:
#   * examples: the domino tilings of the rectangles up to 8 x 12 against a
#               transfer matrix computation, known values (8 x 8, 10 x 10,
#               12 x 12, 2 x 20), the Aztec diamonds (2^(n(n+1)/2) tilings),
#               small graphs, disconnected graphs, regions with holes, and
#               the determinant by DeterminantMatHadamard;
#   * random:   small random planar graphs, bipartite or not, against a
#               brute force enumeration of the perfect matchings, both by
#               the determinant and by the Pfaffian.
# It also runs src_graph/CountDominoTilings on a rectangle and on a region
# drawn in a file.
#
# Any failure aborts the script with a non-zero exit status.
#
# Usage:  ./run_test.sh
#
# Honours the same environment variables as src_graph/Makefile
# (CXX, GMP_INCDIR, BOOST_INCDIR, EIGEN_PATH, GMP_CXX_LINK); Homebrew
# defaults are used when they are unset.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$HERE/../.."
SRC="$ROOT/src_graph"

: "${CXX:=g++}"
: "${GMP_INCDIR:=/opt/homebrew/include}"
: "${BOOST_INCDIR:=/opt/homebrew/include}"
: "${EIGEN_PATH:=/opt/homebrew/include/eigen3}"
: "${GMP_LIBDIR:=/opt/homebrew/lib}"
: "${GMP_CXX_LINK:=-L${GMP_LIBDIR} -lgmp -lgmpxx}"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

CXXFLAGS="-std=c++20 -Wall -Wextra -O3 -I${SRC} -I${ROOT}/src_basic -I${ROOT}/src_number -I${ROOT}/src_matrix -I${ROOT}/src_comb -I${GMP_INCDIR} -I${BOOST_INCDIR} -I${EIGEN_PATH}"
LDFLAGS="-lm ${GMP_CXX_LINK} -pthread"

echo "Building GRAPH_TestPfaffianOrientation ..."
"$CXX" $CXXFLAGS "$SRC/GRAPH_TestPfaffianOrientation.cpp" -o "$WORK/GRAPH_TestPfaffianOrientation" $LDFLAGS
echo "Building CountDominoTilings ..."
"$CXX" $CXXFLAGS "$SRC/CountDominoTilings.cpp" -o "$WORK/CountDominoTilings" $LDFLAGS

PROG="$WORK/GRAPH_TestPfaffianOrientation"
echo "----- examples -----"
"$PROG" examples
for seed in 1 2 3; do
  echo "----- random seed=$seed -----"
  "$PROG" random "$seed" 1000
done

echo "----- CountDominoTilings -----"
expect() {
  if [ "$1" != "$2" ]; then
    echo "FAIL: $3: got $1, expected $2"
    exit 1
  fi
  echo "ok   $3 = $2"
}
expect "$("$WORK/CountDominoTilings" rectangle 8 8 2> /dev/null)" 12988816 "8 x 8 board"
# The Aztec diamond of order 3: 2^6 tilings.
cat > "$WORK/aztec3" <<EOF
  ##
 ####
######
######
 ####
  ##
EOF
expect "$("$WORK/CountDominoTilings" region "$WORK/aztec3" 2> /dev/null)" 64 "Aztec diamond of order 3"
echo "All the Pfaffian orientation tests passed"
