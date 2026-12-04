#!/bin/bash
# ---------------------------------------------------------------------------
# COMPILING & LINKING FRODOCK-2.0 TOOLS (v1.06) - CMake build
#
# Same entry point as the old Eclipse-makefile script (which ran
# `make clean; make` in every src/*/Release_* dir). The variants the old
# configurations produced are now selected with options:
#
#   ./compile_frodock.sh                # GNU, sequential  (old Release_gcc)
#   ./compile_frodock.sh --mpi          # + MPI products   (old Release_MPI_*)
#   ./compile_frodock.sh --intel        # Intel icpx/MKL   (old Release_intel)
#   ./compile_frodock.sh --fftw DIR     # libfftw3f location (GNU builds)
#   ./compile_frodock.sh --env-flags    # honour CXXFLAGS/LDFLAGS exported in
#                                       # the environment (OFF by default: an
#                                       # active conda env leaks flags otherwise)
#   ./compile_frodock.sh --extra-cxxflags "-march=x86-64-v2 ..."
#                                       # explicit extra compile flags
#   ./compile_frodock.sh --clean        # remove the build tree first
#
# Programs are linked into ./bin with the same names as before
# (frodock_gcc, frodockgrid_gcc, ...; unsuffixed with --intel).
# Requires: cmake >= 3.16, a C++ compiler, and libfftw3f (GNU builds).
# ---------------------------------------------------------------------------
set -e
here="$(cd "$(dirname "$0")" && pwd)"
builddir="$here/build"
opts=()
fftw=""
clean_first=0

while [ $# -gt 0 ]; do
  case "$1" in
    --mpi)        opts+=(-DFRODOCK_MPI=ON); shift ;;
    --intel)      opts+=(-DFRODOCK_INTEL=ON); shift ;;
    --fftw)       fftw="$2"; shift 2 ;;
    --env-flags)  opts+=(-DFRODOCK_USE_ENV_FLAGS=ON); shift ;;
    --extra-cxxflags) CXXFLAGS="$CXXFLAGS $2"; opts+=(-DFRODOCK_USE_ENV_FLAGS=ON); shift 2 ;;
    --build-dir)  builddir="$2"; shift 2 ;;
    --clean)      clean_first=1; shift ;;
    *) echo "unknown option: $1 (try --help text above)"; exit 1 ;;
  esac
done

echo "COMPILING & LINKING FRODOCK-2.0 TOOLS (v1.06)"
# NOTE: exported CXXFLAGS/LDFLAGS are deliberately IGNORED unless --env-flags
# or --extra-cxxflags is given: conda environments export them unintentionally
# (see FRODOCK_USE_ENV_FLAGS in CMakeLists.txt).
if [ $clean_first -eq 1 ]; then rm -rf "$builddir"; fi
cmake -S "$here" -B "$builddir" "${opts[@]}" ${fftw:+-DFFTW3F_ROOT=$fftw}
cmake --build "$builddir" -j"$(nproc)"
echo "Programs are in $here/bin"
