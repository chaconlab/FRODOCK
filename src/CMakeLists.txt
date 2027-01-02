# FRODOCK build targets: one library/executable per old Eclipse Release_*
# configuration. Flags, defines and link lines are copied from the old
# subdir.mk/makefile of each configuration (see root CMakeLists.txt for the
# flavor options and helpers).
# ===========================================================================
# Libraries
# ===========================================================================

# libtools/Release_gcc: -O2 -U_FORTIFY_SOURCE -Wall -fmessage-length=0
#                       -fno-omit-frame-pointer   (no -g; the old config also
#                       lacked -I../../../src, added here harmlessly like in
#                       every other module)
if(FRODOCK_INTEL)
  set(_f_tools ${FD_ALL})
else()
  set(_f_tools ${FD_WARN} -O2 -U_FORTIFY_SOURCE -fno-omit-frame-pointer)
endif()
frodock_lib(tools tools${_tst} libtools ${_f_tools})

# libpdb/Release_gcc: -DVOLUME_INCLUDED -O2 -g -Wall -fmessage-length=0
# This is the one module whose old Eclipse configuration did NOT pass
# -U_FORTIFY_SOURCE, so it is compiled with glibc's fortified string checks
# enabled - exactly as before, and now safely: the two one-byte overflows that
# used to make a fortified libpdb abort (Element::sym and t_aa_atom_p::atom_name)
# are both fixed in the source. See the _FORTIFY_SOURCE note in the root
# CMakeLists.txt.
if(FRODOCK_INTEL)
  set(_f_pdb ${FD_ALL})
else()
  set(_f_pdb ${FD_WARN} -O2 -g)
endif()
frodock_lib(pdb pdb${_tst} libpdb ${_f_pdb} DEFINES VOLUME_INCLUDED)

# libpdb/Release2_gcc: same sources, no defines; adds -U_FORTIFY_SOURCE
#                      -fpermissive -Wno-maybe-uninitialized -Wno-unused-but-set-variable
if(FRODOCK_INTEL)
  set(_f_pdb2 ${FD_ALL})
else()
  set(_f_pdb2 ${FD_WARN} -O2 -U_FORTIFY_SOURCE -g -fpermissive
          -Wno-maybe-uninitialized -Wno-unused-but-set-variable)
endif()
frodock_lib(pdb2 pdb2${_tst} libpdb ${_f_pdb2})

# libvolume/Release_gcc: -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0
#                        -fpermissive -fPIC
# (the old flags also had -I/opt/local/include, a MacPorts path that exists on
# no Linux build host and was always a no-op; deliberately not replicated so
# this file stays free of hard-coded absolute paths)
if(FRODOCK_INTEL)
  set(_f_volume ${FD_ALL} ${FD_MKL})
else()
  set(_f_volume ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g -fpermissive -fPIC)
endif()
frodock_lib(volume volume${_tst} libvolume ${_f_volume})
# volume/include/floatops.h and frm/include/Correlation.h include fftw3.h, and
# consumers include those headers: propagate the FFTW include dir.
target_include_directories(volume PUBLIC ${FFTW3F_INCLUDE_DIR})

# libfrm/Release_gcc: -DVOLUME_INCLUDED -DPDB_INCLUDED -O2 -U_FORTIFY_SOURCE
#                     -g -Wall -fpermissive -fno-omit-frame-pointer (no -fmessage-length)
if(FRODOCK_INTEL)
  set(_f_frm ${FD_ALL})
else()
  set(_f_frm -Wall -O2 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
endif()
frodock_lib(frm frm${_tst} libfrm ${_f_frm}
            DEFINES VOLUME_INCLUDED PDB_INCLUDED)
target_include_directories(frm PUBLIC ${FFTW3F_INCLUDE_DIR})

# libbessel/Release_gcc: -O2 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0
#                        -fpermissive -fno-omit-frame-pointer
# Intel: -fp-model=precise is required. With its default fast model, icpx
# 2026.2.1 miscompiles the recurrence of Pmncos() at -O2 and -O3 (it returns
# 1.2247 instead of 1.8708 for order 0, index 3, phi 0) and frodock then ranks
# wrong poses. The same source is right with g++, also with -ffast-math.
if(FRODOCK_INTEL)
  set(_f_bessel ${FD_ALL} -fp-model=precise)
else()
  set(_f_bessel ${FD_WARN} -O2 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
endif()
frodock_lib(bessel bessel${_tst} libbessel ${_f_bessel})

# libfrodock/Release_gcc: -DVOLUME_INCLUDED -O3 -U_FORTIFY_SOURCE -g -Wall
#                         -fmessage-length=0 -fpermissive
if(FRODOCK_INTEL)
  set(_f_frodocklib ${FD_ALL})
else()
  set(_f_frodocklib ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g -fpermissive)
endif()
frodock_lib(frodocklib frodock${_tst} libfrodock ${_f_frodocklib} DEFINES VOLUME_INCLUDED)

# libfrodockcluster/Relase_gcc (old dir name had a typo): -O3 -U_FORTIFY_SOURCE
#                         -g -Wall -fmessage-length=0
if(FRODOCK_INTEL)
  set(_f_fcl ${FD_ALL})
else()
  set(_f_fcl ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g)
endif()
frodock_lib(frodockclusterlib frodockcluster${_tst} libfrodockcluster ${_f_fcl})

# libprotprot/Release_gcc: -DVOLUME_INCLUDED -O2 -U_FORTIFY_SOURCE -g -Wall
#                          -fmessage-length=0 -fpermissive -fno-omit-frame-pointer
if(FRODOCK_INTEL)
  set(_f_pp ${FD_ALL})
else()
  set(_f_pp ${FD_WARN} -O2 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
endif()
frodock_lib(protprot protprot${_tst} libprotprot ${_f_pp} DEFINES VOLUME_INCLUDED)

# libsas/Release_gcc: -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0
#                     -fno-omit-frame-pointer
if(FRODOCK_INTEL)
  set(_f_sas ${FD_ALL})
else()
  set(_f_sas ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g -fno-omit-frame-pointer)
endif()
frodock_lib(sas sas${_tst} libsas ${_f_sas})

# ===========================================================================
# Executables
# ===========================================================================

# frodock/Release_gcc: -DVOLUME_INCLUDED -O2 -g -Wall -fmessage-length=0 -fPIC
# Release_intel: -O3 -inline-level=2 -qmkl=parallel -DVOLUME_INCLUDED
# links: frodock protprot frm bessel pdb volume tools + fftw3f (gcc) / MKL (intel)
# Note: the old gcc config linked the binary inside its build dir; it is placed
# in bin/ with the name run_frodock.sh expects, like every other program.
if(FRODOCK_INTEL)
  set(_f_frodock ${FD_ALL} ${FD_MKL_PAR})
else()
  set(_f_frodock ${FD_WARN} -O2 -g -fPIC)
endif()
frodock_exe(frodock frodock${_tst} ${SRC}/frodock/frodock.cpp ${_f_frodock}
  DEFINES VOLUME_INCLUDED
  LINK frodocklib protprot frm bessel pdb volume tools ${FFTW3F_LIBRARY}
  LDFLAGS ${FD_MKL_PAR})

# frodockgrid/Release_gcc: -DVOLUME_INCLUDED -O3 -U_FORTIFY_SOURCE -g -Wall
#                          -fmessage-length=0 ; link -static (also in Release_intel)
if(FRODOCK_INTEL)
  set(_f_grid ${FD_ALL})
else()
  set(_f_grid ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g)
endif()
frodock_exe(frodockgrid frodockgrid${_tst} ${SRC}/frodockgrid/frodockgrid.cpp ${_f_grid}
  DEFINES VOLUME_INCLUDED
  LINK sas volume pdb tools
  LDFLAGS ${FRODOCK_STATIC_LDFLAG})

# frodockonstraint/Release_gcc: -O3 -g -Wall -fmessage-length=0 -std=c++11 ;
#                               link -static ; old output name frodockonstraints_gcc
if(FRODOCK_INTEL)
  set(_f_onstr ${FD_ALL})
else()
  set(_f_onstr ${FD_WARN} -O3 -g -std=c++11)
endif()
frodock_exe(frodockonstraints frodockonstraints${_tst} ${SRC}/frodockonstraint/frodockonstraint.cpp ${_f_onstr}
  LINK pdb2 tools
  LDFLAGS ${FRODOCK_STATIC_LDFLAG})

# frodockcluster/Release_gcc: -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0
if(FRODOCK_INTEL)
  set(_f_fcl_exe ${FD_ALL})
else()
  set(_f_fcl_exe ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g)
endif()
frodock_exe(frodockcluster frodockcluster${_tst} ${SRC}/frodockcluster/frodockcluster.cpp ${_f_fcl_exe}
  LINK frodockclusterlib pdb2 tools)

# frodockview/Release_gcc: -O3 -g -Wall -fmessage-length=0
if(FRODOCK_INTEL)
  set(_f_view ${FD_ALL})
else()
  set(_f_view ${FD_WARN} -O3 -g)
endif()
frodock_exe(frodockview frodockview${_tst} ${SRC}/frodockview/frodockview.cpp ${_f_view}
  LINK pdb2 tools)

# frodockcheck/Release_gcc: -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
if(FRODOCK_INTEL)
  set(_f_chk ${FD_ALL})
else()
  set(_f_chk ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g -fpermissive)
endif()
frodock_exe(frodockcheck frodockcheck${_tst} ${SRC}/frodockcheck/frodockcheck.cpp ${_f_chk}
  LINK pdb2 tools)

# pdb2vol/Release_gcc: -DVOLUME_INCLUDED -O3 -U_FORTIFY_SOURCE -g -Wall
#                      -fmessage-length=0 ; old link line kept in order:
#                      -lvolume -lfftw3f -lpdb -ltools
# (Release_intel used icpc -mkl=sequential -> icpx -qmkl=sequential)
if(FRODOCK_INTEL)
  set(_f_p2v ${FD_ALL} ${FD_MKL})
else()
  set(_f_p2v ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g)
endif()
frodock_exe(pdb2vol pdb2vol${_tst} ${CHACONLIB_APPS}/pdb2vol/pdb2vol.cpp ${_f_p2v}
  DEFINES VOLUME_INCLUDED
  LINK volume ${FFTW3F_LIBRARY} pdb tools
  LDFLAGS ${FD_MKL})

# rmsd/Release_gcc: -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
if(FRODOCK_INTEL)
  set(_f_rmsd ${FD_ALL})
else()
  set(_f_rmsd ${FD_WARN} -O3 -U_FORTIFY_SOURCE -g -fpermissive)
endif()
frodock_exe(rmsd rmsd${_tst} ${SRC}/rmsd/rmsd.cpp ${_f_rmsd}
  LINK pdb2 tools)

# pdb/Release_gcc: the old "gcc" configuration wrongly invoked icpc; built here
# with the active compiler, same source/libs (old output name pdbtool_gcc).
if(FRODOCK_INTEL)
  set(_f_pdbt ${FD_ALL})
else()
  set(_f_pdbt ${FD_WARN})
endif()
frodock_exe(pdbtool pdbtool${_tst} ${SRC}/pdb/pdb.cpp ${_f_pdbt}
  LINK pdb2 tools)

# frodrugview: the old tree only shipped a Release_intel configuration.
if(FRODOCK_INTEL)
  frodock_exe(frodrugview frodrugview ${SRC}/frodrugview/frodrugview.cpp ${FD_ALL}
    LINK pdb2 tools)
endif()

# ===========================================================================
# MPI products (old Release_MPI_* configurations)
# ===========================================================================
if(FRODOCK_MPI)
  find_package(MPI COMPONENTS CXX QUIET)
  if(NOT MPI_FOUND)
    message(FATAL_ERROR "FRODOCK_MPI=ON: no working MPI C++ toolchain found "
                        "(mpicxx/mpiCC missing?). Install an MPI dev package "
                        "(e.g. 'sudo apt install libopenmpi-dev') or configure "
                        "with -DMPI_CXX_COMPILER=<path-to-mpicxx>.")
  endif()

  # libfrodock/Release_MPI_gcc: serial flags + -DMPI_RELEASE
  # -fno-omit-frame-pointer; note the old MPI configs did NOT pass
  # -fmessage-length=0 here, so use bare -Wall (flag parity is the only
  # evidence for this unbuildable-here variant).
  if(FRODOCK_INTEL)
    set(_f_fmdl ${FD_ALL})
  else()
    set(_f_fmdl -Wall -O3 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
  endif()
  frodock_lib(frodockmpilib frodock_mpi${_tst} libfrodock ${_f_fmdl}
              DEFINES VOLUME_INCLUDED MPI_RELEASE)
  target_link_libraries(frodockmpilib PUBLIC MPI::MPI_CXX)

  # libprotprot/Release_MPI_gcc: -O3 (vs -O2 for the serial lib) + -DMPI_RELEASE
  # (bare -Wall: no -fmessage-length=0 in the old MPI config, see above)
  if(FRODOCK_INTEL)
    set(_f_ppm ${FD_ALL})
  else()
    set(_f_ppm -Wall -O3 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
  endif()
  frodock_lib(protprotmpilib protprot_mpi${_tst} libprotprot ${_f_ppm}
              DEFINES VOLUME_INCLUDED MPI_RELEASE)
  target_link_libraries(protprotmpilib PUBLIC MPI::MPI_CXX)

  # frodock/Release_MPI_gcc: -DVOLUME_INCLUDED -DMPI_RELEASE -O3 -U_FORTIFY_SOURCE
  #   -g -Wall -fpermissive -fno-omit-frame-pointer ; link -no-pie; links _mpi libs
  if(FRODOCK_INTEL)
    set(_f_fdm ${FD_ALL} ${FD_MKL_PAR})
  else()
    # bare -Wall: the old frodock MPI compile had no -fmessage-length=0
    set(_f_fdm -Wall -O3 -U_FORTIFY_SOURCE -g -fpermissive -fno-omit-frame-pointer)
  endif()
  frodock_exe(frodock_mpi frodock_mpi${_tst} ${SRC}/frodock/frodock.cpp ${_f_fdm}
    DEFINES VOLUME_INCLUDED
    LINK frodockmpilib protprotmpilib frm bessel pdb volume tools ${FFTW3F_LIBRARY}
    LDFLAGS ${FD_MKL_PAR} $<$<NOT:$<BOOL:${FRODOCK_INTEL}>>:-no-pie>   # only the gcc MPI link used -no-pie
    MPI)

  # frodockgrid/Release_MPI_GCC: like the serial one but linked without -static
  frodock_exe(frodockgrid_mpi frodockgrid_mpi${_tst} ${SRC}/frodockgrid/frodockgrid.cpp ${_f_grid}
    DEFINES VOLUME_INCLUDED
    LINK sas volume pdb tools
    MPI)
endif()

# libpdb reads mmCIF and gzip files through chaconlib's libstructio (gemmi);
# every libpdb target this build defines links it (chaconlib REFACTOR.md).
foreach(_t pdb pdb2)
  if(TARGET ${_t})
    target_link_libraries(${_t} PUBLIC chacon::structio)
  endif()
endforeach()
