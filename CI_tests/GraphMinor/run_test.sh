#!/bin/bash
# Correctness tests of src_graph/GRAPH_Minor.h: minors, induced minors and
# topological minors.
#
# This builds and drives src_graph/GRAPH_TestMinorCorrectness:
#   * examples:  small instances with known answers, among them the doctests
#                of Graph.minor and Graph.topological_minor in SageMath, the
#                cycles, the chordal graphs (which have no induced minor C_4),
#                subdivisions of complete graphs and stars;
#   * random:    random small graphs compared with a brute force
#                enumeration, for minors, induced minors and topological
#                minors;
#   * literature: instances whose answers come from theorems of the books
#                and papers on graph minors (Kuratowski, Wagner, Hall,
#                Hadwiger and Hajos for small t, apex, outerplanar and
#                toroidal graphs, grids, doubled cycles, excluded minors of
#                treewidth 3 and pathwidth 1);
#   * families:  two families of minor-minimal graphs. For each family
#                (X_i), X_i is not a minor of X_j for i != j, and X_i - e and
#                X_i / e contain no X_j as a minor.
# The random and literature modes are also run with --no-shortcuts, which
# disables the shortcuts before the constraint search (subgraph search,
# rejections by outerplanarity and apex number), so that the constraint
# search itself is tested on all the instances.
#
# The families come from SageMath (src/sage/graphs/generators/families.py),
# in the format of GRAPH_Read, with the same ordering:
#   * PetersenFamily/PF_0 ... PF_6: petersen_family(), the 7 forbidden
#     minors of the linklessly embeddable graphs;
#   * ProjectivePlane/P2_00 ... P2_34: p2_forbidden_minors(), the 35 forbidden
#     minors of the projective plane (Archdeacon, Theorem 6.5.1 of Mohar and
#     Thomassen, Graphs on surfaces).
#
# Harder instances of the same kind are in run_benchmark.sh.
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

echo "Building GRAPH_TestMinorCorrectness ..."
"$CXX" $CXXFLAGS "$SRC/GRAPH_TestMinorCorrectness.cpp" -o "$WORK/GRAPH_TestMinorCorrectness" $LDFLAGS

PROG="$WORK/GRAPH_TestMinorCorrectness"
echo "----- examples -----"
"$PROG" examples
for seed in 1 2; do
  echo "----- random seed=$seed -----"
  "$PROG" random "$seed" 1000
done
echo "----- random seed=3, without the shortcuts -----"
"$PROG" random 3 1000 --no-shortcuts
echo "----- literature -----"
"$PROG" literature
echo "----- literature, without the shortcuts -----"
"$PROG" literature --no-shortcuts
echo "----- families: Petersen family -----"
"$PROG" families "$HERE"/PetersenFamily/PF_*
echo "----- families: forbidden minors of the projective plane -----"
"$PROG" families "$HERE"/ProjectivePlane/P2_*
echo "All the graph minor tests passed"
