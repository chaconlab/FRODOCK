cmake_minimum_required(VERSION 3.16)
# Ignore compiler/linker flags inherited from the shell (e.g. an active conda
# environment exports CXXFLAGS/LDFLAGS with -march=nocona, -rpath ..., etc.).
# The old Eclipse makefiles never saw them; set -DFRODOCK_USE_ENV_FLAGS=ON to
# keep them.
option(FRODOCK_USE_ENV_FLAGS "Honour CXXFLAGS/CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT FRODOCK_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Flavors (same variants the old Eclipse Release_* configurations produced)
#   FRODOCK_MPI    : OFF (default), ON also builds the MPI products
#                    (frodock_mpi_gcc, frodockgrid_mpi_gcc, libfrodock_mpi_gcc.a,
#                     libprotprot_mpi_gcc.a; defines MPI_RELEASE as the old
#                     Release_MPI_* configurations did)
#   FRODOCK_INTEL  : OFF (default) = g++ (the old Release_*_gcc configurations),
#                    ON = Intel oneAPI icpx, producing the old unsuffixed names
#                    (bin/frodock, lib/libtools.a). MKL is requested with the
#                    modern -qmkl where the old dirs used legacy icpc/-mkl.
#
# Examples:
#   cmake -B build-gcc                          && cmake --build build-gcc -j
#   cmake -B build-mpi   -DFRODOCK_MPI=ON       && cmake --build build-mpi -j
#   cmake -B build-intel -DFRODOCK_INTEL=ON     && cmake --build build-intel -j
# ---------------------------------------------------------------------------
option(FRODOCK_MPI   "Also build the MPI versions of frodock/frodockgrid" OFF)
option(FRODOCK_INTEL "Build with the Intel compiler (icpx)"               OFF)

# glibc >= 2.35 / _FORTIFY_SOURCE note.
# -U_FORTIFY_SOURCE is never added by this build. Each module carries exactly
# the flags its old Eclipse subdir.mk used, which means libpdb is the one pdb
# library compiled WITH glibc's fortified string checks - as it always was, and
# as it is safe to be now. Two independent one-byte overflows used to make that
# abort on modern glibc, and both are fixed in the source:
#  * The Element constructor (src/libpdb/include/Atomo.h, run from the static
#    table in Atomo.cpp) copied 2-character symbols such as "CA" plus their NUL
#    into the 2-byte Element::sym, aborting every binary linking libpdb_gcc
#    (frodock, frodockgrid, pdb2vol) during static init, before main.
#    Element::sym is now char[3], which also removes the latent strcmp
#    read-overrun in the getElement(char sym[3]) overload. The member sat in
#    4-byte-aligned padding: sizeof(Element) stays 60 and no offset moves.
#  * aa_iupac2pqr() copied 5-character literals into the 5-byte atom_name of
#    include/ResIni.h (ResIni.cpp lines 16516, 16522, 16531, 21772, 21773),
#    reached from Macromolecule::createELE, i.e. from `frodockgrid -m 1` - stage
#    2 of run_test_1MLC.sh and run_frodock.sh. atom_name is now char[6];
#    sizeof(t_aa_atom_p) stays 80 and offsetof(charge) stays 8.
# To re-check either without a full build, take the file's line from
# compile_commands.json and swap -U_FORTIFY_SOURCE for -D_FORTIFY_SOURCE=3.
# Note that gcc folds a constant-source strcpy into __memcpy_chk, so the
# diagnostic is `-Wstringop-overflow: __builtin___memcpy_chk writing 6 bytes
# into a region of size 5` and the runtime symbol is __memcpy_chk -> __chk_fail,
# NOT __strcpy_chk.

# Pick icpx before project() so it is really the compiler used (the old
# Release_intel configurations were Intel builds end to end).
if(FRODOCK_INTEL AND NOT CMAKE_CXX_COMPILER)
  find_program(_ICPX icpx)
  if(NOT _ICPX)
    message(FATAL_ERROR "FRODOCK_INTEL=ON: icpx (Intel oneAPI C++ compiler) not "
                        "found on PATH. Source setvars.sh first, or pass "
                        "-DCMAKE_CXX_COMPILER=<path-to-icpx>.")
  endif()
  set(CMAKE_CXX_COMPILER ${_ICPX} CACHE FILEPATH "C++ compiler" FORCE)
endif()

project(FRODOCK VERSION 3.0 LANGUAGES CXX)

# FRODOCK_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(FRODOCK_WERROR "Treat compiler warnings as errors" OFF)
if(FRODOCK_WERROR)
  add_compile_options(-Werror)
endif()

# Check the compiler actually in use, not just the selection above:
# FRODOCK_INTEL=ON with a pre-set -DCMAKE_CXX_COMPILER=<other> skips it.
if(FRODOCK_INTEL AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(FATAL_ERROR "FRODOCK_INTEL=ON requires the Intel oneAPI compiler icpx, but the "
                      "C++ compiler is ${CMAKE_CXX_COMPILER} (${CMAKE_CXX_COMPILER_ID}). "
                      "Pass -DCMAKE_CXX_COMPILER=<path-to-icpx> or drop -DFRODOCK_INTEL=ON.")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# Static libraries stay in the build tree; executables land where the old
# Eclipse makefiles linked them: <repo>/bin (run_frodock.sh expects them there).
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)

if(FRODOCK_INTEL)
  set(_tst "")        # old Intel outputs carried no suffix: bin/frodock
else()
  set(_tst "_gcc")    # old GCC outputs: bin/frodock_gcc, lib/libtools_gcc.a
endif()

set(SRC ${CMAKE_SOURCE_DIR}/src)

# The libraries (libtools, libpdb, libvolume, libfrm, libbessel, libfrodock,
# libfrodockcluster, libprotprot, libsas) and the command-line parser
# (chacon::cli) live in chaconlib, the one copy every chaconlab program builds from. It is fetched
# at configure time and compiled here by frodock_lib() with FRODOCK's own flags,
# so the objects are the same as when the sources sat in src/.
#   local checkout instead of the download:
#   cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
set(FRODOCK_CHACONLIB_TAG "6ab147a7ac5ec0e094f56f67d1713d628927c6dd" CACHE STRING "chaconlib commit or tag to build against")
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        ${FRODOCK_CHACONLIB_TAG})
FetchContent_MakeAvailable(chaconlib)
set(LIBSRC ${CHACONLIB_SRC})

# The build itself lives in src/CMakeLists.txt (same layout as the
# Korp/korpm migrations: thin root, real targets where src/ is).

# --- per-module flag sets ----------------------------------------------------
# Every flag below is copied from the corresponding Eclipse subdir.mk of the
# old Release_* configuration of that module. The old builds used different
# flag sets per module (-O2 vs -O3, -U_FORTIFY_SOURCE on some libraries only,
# -fpermissive on some, ...), so flags are applied per target, never globally.
# The old builds never defined -DNDEBUG; CMAKE_BUILD_TYPE adds no flags here.
set(CMAKE_CXX_FLAGS_RELEASE "")

if(FRODOCK_INTEL)
  # Old Intel configurations were uniformly -O3 -inline-level=2 (MKL replaces
  # the FFTW/LAPACK calls in libvolume/pdb2vol/frodock).
  set(FD_ALL     -O3 -inline-level=2)
  set(FD_MKL     -qmkl=sequential)   # old libvolume/pdb2vol: -mkl=sequential
  set(FD_MKL_PAR -qmkl=parallel)     # old frodock: -qmkl=parallel
else()
  set(FD_WARN    -Wall -Wextra -fmessage-length=0)
  set(FD_MKL     "")
  set(FD_MKL_PAR "")
endif()

# --- FFTW3 single precision (libvolume/libfrm/frodock/pdb2vol include it) ----
if(FRODOCK_INTEL)
  # The FFTW calls link against MKL (-qmkl); only the header is needed, normally
  # the one in MKL's FFTW3 wrapper directory.
  find_path(FFTW3F_INCLUDE_DIR fftw3.h
            HINTS ${FFTW3F_ROOT} ENV FFTW3F_ROOT
                  $ENV{MKLROOT}/include/fftw $ENV{MKLROOT}/include
            PATH_SUFFIXES include)
  if(NOT FFTW3F_INCLUDE_DIR)
    message(FATAL_ERROR
      "fftw3.h not found. MKL ships it in $MKLROOT/include/fftw: load the oneAPI "
      "environment (setvars.sh), or point CMake to any FFTW3 installation with "
      "-DFFTW3F_ROOT=<dir> (only its header is used).")
  endif()
  message(STATUS "FRODOCK: using MKL for FFTW3F (header ${FFTW3F_INCLUDE_DIR})")
else()
  find_path(FFTW3F_INCLUDE_DIR fftw3.h
            HINTS ${FFTW3F_ROOT} ENV FFTW3F_ROOT
            PATH_SUFFIXES include)
  find_library(FFTW3F_LIBRARY NAMES fftw3f
               HINTS ${FFTW3F_ROOT} ENV FFTW3F_ROOT
               PATH_SUFFIXES lib lib64 lib/x86_64-linux-gnu)
  if(NOT FFTW3F_INCLUDE_DIR OR NOT FFTW3F_LIBRARY)
    message(FATAL_ERROR
      "FFTW3 single-precision library (libfftw3f + fftw3.h) not found. "
      "Install it, e.g. 'sudo apt install libfftw3-dev' (an Intel build with "
      "MKL, -DFRODOCK_INTEL=ON, does not need it), or point CMake to it with "
      "-DFFTW3F_ROOT=<dir>.")
  endif()
  message(STATUS "FRODOCK: using FFTW3F ${FFTW3F_LIBRARY}")
endif()

# --- static link of frodockgrid and frodockonstraints ------------------------
# The old Release_gcc makefile linked these two programs (and only these, in the
# GCC flavor) with -static, and this build keeps it. -static needs the static C
# library (libc.a: glibc-static on RHEL-family, part of libc6-dev on
# Debian/Ubuntu). Where it is absent, link the two dynamically instead of
# failing the whole build: nothing in their output depends on the link mode.
find_library(FRODOCK_LIBC_A NAMES libc.a DOC
  "Static C library; when absent frodockgrid and frodockonstraints link dynamically")
if(FRODOCK_LIBC_A)
  set(FRODOCK_STATIC_LDFLAG -static)
  message(STATUS "FRODOCK: ${FRODOCK_LIBC_A} found; frodockgrid and frodockonstraints keep the old -static link")
else()
  set(FRODOCK_STATIC_LDFLAG "")
  message(STATUS "FRODOCK: libc.a not found; frodockgrid and frodockonstraints will link "
                 "dynamically. Install glibc-static (RHEL-family) to keep the old -static link.")
endif()

# --- helpers -----------------------------------------------------------------
# frodock_lib(<target> <output_basename> <srcdir> <flags...>
#             [DEFINES d...] [INCLUDES i...])
# One static library == one Eclipse Release_* configuration. Sources are the
# flat *.cpp set of the module dir, which is exactly what the old subdir.mk
# listed for every module (verified against HEAD: 93/93 TU sets match the old
# build; see migration report). INVARIANT: a new .cpp dropped into a module dir
# joins that module's library automatically, the same way the old flat
# Eclipse dirs behaved; add it to the old-config check if that is not wanted.
function(frodock_lib target outname srcdir)
  cmake_parse_arguments(L "" "" "DEFINES;INCLUDES" ${ARGN})
  file(GLOB _srcs CONFIGURE_DEPENDS ${LIBSRC}/${srcdir}/*.cpp)
  add_library(${target} STATIC ${_srcs})
  target_include_directories(${target} PUBLIC ${LIBSRC}/${srcdir}/include)
  target_include_directories(${target} PRIVATE ${LIBSRC} ${L_INCLUDES} ${FFTW3F_INCLUDE_DIR})
  target_compile_options(${target} PRIVATE ${L_UNPARSED_ARGUMENTS})
  if(L_DEFINES)
    target_compile_definitions(${target} PRIVATE ${L_DEFINES})
  endif()
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${outname})
endfunction()

# frodock_exe(<target> <output_name> <source> <flags...>
#             [DEFINES d...] [LINK l...] [LDFLAGS f...] [MPI])
function(frodock_exe target outname src)
  cmake_parse_arguments(E "MPI" "" "DEFINES;LINK;LDFLAGS" ${ARGN})
  add_executable(${target} ${src})
  target_include_directories(${target} PRIVATE ${SRC} ${LIBSRC} ${FFTW3F_INCLUDE_DIR})
  target_compile_options(${target} PRIVATE ${E_UNPARSED_ARGUMENTS})
  if(E_DEFINES)
    target_compile_definitions(${target} PRIVATE ${E_DEFINES})
  endif()
  target_link_libraries(${target} PRIVATE ${E_LINK} chacon::cli)
  if(E_LDFLAGS)
    target_link_options(${target} PRIVATE ${E_LDFLAGS})
  endif()
  if(E_MPI)
    # MPI was already located (with a friendly error) by the FRODOCK_MPI block
    # in src/CMakeLists.txt before any MPI target is declared.
    target_compile_definitions(${target} PRIVATE MPI_RELEASE)
    target_link_libraries(${target} PRIVATE MPI::MPI_CXX)
  endif()
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${outname})
endfunction()

add_subdirectory(src)
