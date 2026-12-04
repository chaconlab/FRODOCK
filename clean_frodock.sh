#!/bin/bash
# ---------------------------------------------------------------------------
# CLEANING FRODOCK-2.0 TOOLS (v1.06) - CMake build
#
# Same entry point as the old Eclipse-makefile script (which ran `make clean`
# in every src/*/Release_* dir). Now it removes the CMake build tree and the
# program binaries that compile_frodock.sh links into ./bin. Data files
# (soap.bin, opt/) are kept.
# ---------------------------------------------------------------------------
here="$(cd "$(dirname "$0")" && pwd)"
builddir="${1:-$here/build}"

rm -rf "$builddir"
rm -f "$here"/bin/frodock_gcc "$here"/bin/frodock_mpi_gcc \
      "$here"/bin/frodockgrid_gcc "$here"/bin/frodockgrid_mpi_gcc \
      "$here"/bin/frodockonstraints_gcc "$here"/bin/frodockcluster_gcc \
      "$here"/bin/frodockview_gcc "$here"/bin/frodockcheck_gcc \
      "$here"/bin/pdb2vol_gcc "$here"/bin/pdbtool_gcc "$here"/bin/rmsd_gcc \
      "$here"/bin/frodock "$here"/bin/frodock_mpi "$here"/bin/frodockgrid \
      "$here"/bin/frodockgrid_mpi "$here"/bin/frodockonstraints \
      "$here"/bin/frodockcluster "$here"/bin/frodockview \
      "$here"/bin/frodockcheck "$here"/bin/pdb2vol "$here"/bin/pdbtool \
      "$here"/bin/rmsd "$here"/bin/frodrugview
echo "cleaned: $builddir and program binaries in $here/bin"
