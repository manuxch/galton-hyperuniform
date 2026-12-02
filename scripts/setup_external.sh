#!/usr/bin/env bash
# Fetch and build the external tools used by the paper-1 workflows, under external/.
# Nothing is installed system-wide: sources are the git submodules in external/, build trees are
# in external/build/<name>, executables end up in external/build/<name>/ as well.
#
#   scripts/setup_external.sh [hyperuniform2D|persistence2D|all]     (default: all)
#
# hyperuniform2D  (hyper2D): generator of stealthy hyperuniform patterns, pinned at tag v2.2.0.
#                 Needs only g++ and cmake.
# persistence2D   persistent homology of the free space of an arrangement (stage T2), pinned at
#                 tag v0.4.2 (height_exact bars identical to 0.2.0 at 40a973b, the version used for the published data). Needs the GUDHI headers (>= 3.10; not packaged in Debian) and the
#                 Boost headers (libboost-dev). If GUDHI is not in a standard prefix, point CMake
#                 to it with GUDHI_DIR=<dir with GUDHIConfig.cmake> or GUDHI_INCLUDE_DIRS=<include
#                 dir> in the environment. With "all", a failure to configure persistence2D is a
#                 warning, not an error; asked for by name, it is an error.
#
# GUDHI also exists as a Python module (pip install gudhi==3.13.0; not installed by this script).
# It is needed only by the stage-T2 cross-check and by the "cells" descriptor of stage HP2.
#
# Environment: JOBS (parallel build jobs, default: all cores), GUDHI_DIR, GUDHI_INCLUDE_DIRS.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
what="${1:-all}"
jobs="${JOBS:-$(nproc)}"

case "$what" in
  hyperuniform2D|persistence2D|all) ;;
  *) echo "usage: $0 [hyperuniform2D|persistence2D|all]" >&2; exit 2 ;;
esac

cd "$root"
git submodule update --init --recursive external/hyperuniform2D external/persistence2D

build_one() {  # build_one NAME [extra cmake options...]
  local name="$1"; shift
  local src="$root/external/$name" bld="$root/external/build/$name"
  cmake -S "$src" -B "$bld" -DCMAKE_BUILD_TYPE=Release "$@"
  cmake --build "$bld" -j "$jobs"
}

if [[ "$what" == hyperuniform2D || "$what" == all ]]; then
  build_one hyperuniform2D
  echo "hyper2D: $root/external/build/hyperuniform2D/hyper2D"
fi

if [[ "$what" == persistence2D || "$what" == all ]]; then
  opts=()
  [[ -n "${GUDHI_DIR:-}" ]] && opts+=("-DGUDHI_DIR=$GUDHI_DIR")
  [[ -n "${GUDHI_INCLUDE_DIRS:-}" ]] && opts+=("-DGUDHI_INCLUDE_DIRS=$GUDHI_INCLUDE_DIRS")
  if build_one persistence2D "${opts[@]}"; then
    echo "persistence2D: $root/external/build/persistence2D/persistence2D"
  elif [[ "$what" == all ]]; then
    echo "WARNING: persistence2D was not built (GUDHI >= 3.10 headers and Boost headers are required)." >&2
    echo "         Only stage T2 needs it. Set GUDHI_DIR or GUDHI_INCLUDE_DIRS and rerun:" >&2
    echo "         scripts/setup_external.sh persistence2D" >&2
  else
    exit 1
  fi
fi
