#!/bin/bash
# Correctness tests of src_graph/GRAPH_Planarity.h: the planarity test, the
# planar embeddings and the Kuratowski subgraphs.
#
# This builds and drives src_graph/GRAPH_TestPlanarity, where every answer
# is certified independently of boost (Euler's formula for an embedding, a
# subdivision of K_5 or K_{3,3} otherwise):
#   * examples: graphs whose planarity is known (complete and complete
#               multipartite graphs, grids, cubes, Petersen, Wagner,
#               Heawood, toroidal grids, outerplanar graphs plus apices,
#               subdivisions, disconnected graphs), and wrong certificates
#               that must be rejected;
#   * random:   small random graphs compared with Wagner's theorem (no
#               minor K_5 or K_{3,3}, computed by GRAPH_Minor.h);
#   * large:    large triangulated grids, their subgraphs, the triangulations
#               of the sphere obtained by closing the outer face, and those
#               plus one edge (not planar).
# It also runs src_graph/FindPlanarEmbedding on the Petersen family of
# CI_tests/GraphMinor (all of them are non-planar) and on a planar graph.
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

echo "Building GRAPH_TestPlanarity ..."
"$CXX" $CXXFLAGS "$SRC/GRAPH_TestPlanarity.cpp" -o "$WORK/GRAPH_TestPlanarity" $LDFLAGS
echo "Building FindPlanarEmbedding ..."
"$CXX" $CXXFLAGS "$SRC/FindPlanarEmbedding.cpp" -o "$WORK/FindPlanarEmbedding" $LDFLAGS

PROG="$WORK/GRAPH_TestPlanarity"
echo "----- examples -----"
"$PROG" examples
for seed in 1 2; do
  echo "----- random seed=$seed -----"
  "$PROG" random "$seed" 2000
done
echo "----- large -----"
"$PROG" large 1 30

echo "----- FindPlanarEmbedding -----"
for f in "$ROOT"/CI_tests/GraphMinor/PetersenFamily/PF_*; do
  "$WORK/FindPlanarEmbedding" "$f" text "$WORK/out" 2> /dev/null
  if ! grep -q "^not planar" "$WORK/out"; then
    echo "FAIL: $f should not be planar"
    exit 1
  fi
done
# The cube Q_3, planar with 6 faces, in the format of GRAPH_Read.
cat > "$WORK/cube" <<EOF
8 0
3 1 2 4
3 0 3 5
3 0 3 6
3 1 2 7
3 0 5 6
3 1 4 7
3 2 4 7
3 3 5 6
EOF
"$WORK/FindPlanarEmbedding" "$WORK/cube" text "$WORK/out" 2> /dev/null
if ! grep -q "^6 faces" "$WORK/out"; then
  echo "FAIL: the cube should be planar with 6 faces"
  exit 1
fi
"$WORK/FindPlanarEmbedding" "$WORK/cube" GAP "$WORK/out" 2> /dev/null
grep -q "isPlanar:=true" "$WORK/out"
echo "All the planarity tests passed"
