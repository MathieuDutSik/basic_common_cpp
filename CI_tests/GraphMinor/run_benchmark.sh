#!/bin/bash
# Benchmark of src_graph/GRAPH_Minor.h on minors and topological minors.
#
# This builds src_graph/GRAPH_BenchMinor and runs its instances, each in its
# own process with a timeout (the search has no time limit). The instances
# come from theorems of the literature (planar, apex, outerplanar and
# toroidal graphs, clique-sums, Catlin graph, doubled cycles, grids), so most
# answers are known; a wrong answer or an incorrect model is reported and
# makes the script exit with a non-zero status. A timeout is only reported.
#
# Usage:  ./run_benchmark.sh [--level quick|medium|hard] [--timeout SEC]
#                            [--no-shortcuts] [NAME ...]
#   --level   run the instances up to this level (default: medium)
#   --timeout seconds per instance (default: 60)
#   --no-shortcuts  disable the shortcuts before the constraint search
#             (subgraph search, rejections by outerplanarity and apex
#             number), to measure the constraint search itself
#   NAME ...  run only these instances (see "GRAPH_BenchMinor list")
#
# Honours the same environment variables as src_graph/Makefile
# (CXX, GMP_INCDIR, BOOST_INCDIR, EIGEN_PATH, GMP_CXX_LINK); Homebrew
# defaults are used when they are unset.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$HERE/../.."
SRC="$ROOT/src_graph"

LEVEL=medium
TIMEOUT=60
NAMES=()
EXTRA=()
while [ $# -gt 0 ]; do
  case "$1" in
    --level) LEVEL="$2"; shift 2 ;;
    --timeout) TIMEOUT="$2"; shift 2 ;;
    --no-shortcuts) EXTRA+=(--no-shortcuts); shift ;;
    *) NAMES+=("$1"); shift ;;
  esac
done
case "$LEVEL" in
  quick) LEVELS="quick" ;;
  medium) LEVELS="quick medium" ;;
  hard) LEVELS="quick medium hard" ;;
  *) echo "Unknown level $LEVEL"; exit 1 ;;
esac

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

echo "Building GRAPH_BenchMinor ..."
"$CXX" $CXXFLAGS "$SRC/GRAPH_BenchMinor.cpp" -o "$WORK/GRAPH_BenchMinor" $LDFLAGS
PROG="$WORK/GRAPH_BenchMinor"

# The timeout, portable (no coreutils timeout on macOS).
run_with_timeout() {
  perl -e 'alarm shift; exec @ARGV' "$@"
}

if [ ${#NAMES[@]} -eq 0 ]; then
  while read -r name level expected; do
    for l in $LEVELS; do
      [ "$level" = "$l" ] && NAMES+=("$name")
    done
  done < <("$PROG" list)
fi

printf "%-28s %4s %5s %3s %4s %-5s %s %2s %10s %s\n" \
  instance nG mG nH mH type res exp time status
n_ok=0
n_timeout=0
n_error=0
for name in "${NAMES[@]}"; do
  set +e
  # In a subshell, so that bash does not report the "Alarm clock".
  (run_with_timeout "$TIMEOUT" "$PROG" run "$name" "${EXTRA[@]}") 2>/dev/null
  status=$?
  set -e
  if [ $status -eq 0 ]; then
    n_ok=$((n_ok + 1))
  elif [ $status -eq 142 ]; then
    printf "%-28s %s\n" "$name" "TIMEOUT (${TIMEOUT}s)"
    n_timeout=$((n_timeout + 1))
  else
    n_error=$((n_error + 1))
  fi
done
echo "ok=$n_ok timeout=$n_timeout error=$n_error"
if [ $n_error -gt 0 ]; then
  echo "Some instances gave a wrong answer or an incorrect model"
  exit 1
fi
