#!/bin/bash
# Correctness tests of src_graph/GRAPH_Domination.h: minimum dominating sets
# (usual, total and distance-k domination) and minimum set covers, and of
# src_graph/GRAPH_Stability.h: maximum stable sets, through the vertex
# covers and the same set cover solver, and maximum weight stable sets.
#
# This builds and drives src_graph/GRAPH_TestDominationCorrectness:
#   * examples:  graphs with known domination numbers, among them the
#                doctests of Graph.dominating_set in SageMath, paths, cycles,
#                grids, hypercubes and complete (bipartite) graphs;
#   * random:    random small graphs and random set cover instances,
#                compared with a brute force enumeration of the subsets;
#   * stability_examples: graphs with known stability numbers (paths,
#                cycles and their complements, grids, hypercubes, Petersen,
#                Kneser and Paley graphs, loops);
#   * stability_random: random sparse and dense graphs, compared with a
#                brute force enumeration of the subsets.
#   * weighted_stability_examples: maximum weight stable sets with known
#                values and numbers of optimal sets (cycles, Kneser graphs,
#                stars, complete bipartite graphs, disjoint triangles);
#   * weighted_stability_random: random graphs with integral and rational
#                weights, compared with a brute force enumeration.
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

CXXFLAGS="-std=c++20 -Wall -Wextra -O3 -DSANITY_CHECK_WEIGHTED_STABILITY -I${SRC} -I${ROOT}/src_basic -I${ROOT}/src_number -I${ROOT}/src_matrix -I${ROOT}/src_comb -I${GMP_INCDIR} -I${BOOST_INCDIR} -I${EIGEN_PATH}"
LDFLAGS="-lm ${GMP_CXX_LINK} -pthread"

echo "Building GRAPH_TestDominationCorrectness ..."
"$CXX" $CXXFLAGS "$SRC/GRAPH_TestDominationCorrectness.cpp" -o "$WORK/GRAPH_TestDominationCorrectness" $LDFLAGS

PROG="$WORK/GRAPH_TestDominationCorrectness"
echo "----- examples -----"
"$PROG" examples
for seed in 1 2; do
  echo "----- random seed=$seed -----"
  "$PROG" random "$seed" 2000
done
echo "----- stability examples -----"
"$PROG" stability_examples
for seed in 1 2; do
  echo "----- stability random seed=$seed -----"
  "$PROG" stability_random "$seed" 2000
done
echo "----- weighted stability examples -----"
"$PROG" weighted_stability_examples
for seed in 1 2; do
  echo "----- weighted stability random seed=$seed -----"
  "$PROG" weighted_stability_random "$seed" 1000
done
echo "All the graph domination and stability tests passed"
