# Refactor record: FRODOCK

FRODOCK started this period as a self-contained Eclipse CDT project: every one of
its ten libraries (`libtools`, `libpdb`, `libvolume`, `libfrm`, `libbessel`,
`libfrodock`, `libfrodockcluster`, `libprotprot`, `libsas`, `libgausscorr`) had a
private copy of the source under `src/`, the command-line parser existed twice
(`src/cmdl` and `src/tclap`), and each module was built by its own generated
`Release_*` makefile tree, 211 files of `makefile`/`objects.mk`/`sources.mk`/
`subdir.mk` plus one `.cproject`/`.project` pair per module. It now builds from
one CMake project, takes every shared library and the command-line parser from
[chaconlib](https://github.com/chaconlib/chaconlib) at a pinned commit, and keeps
in `src/` only the programs that are its own. Its development tools moved out to
the private FRODOCK_tools repository. Nothing in the period was allowed to change
a result: each step had to reproduce the golden output of `tests/golden/check.sh`.

## Baseline

| | |
|---|---|
| Original state | the "Version 0.0" commit of 2026-11-20: the FRODOCK 2.0 source with its Eclipse makefile trees. It is the merge base with the old `main`, whose tip (a second "Version 0.0" commit, 2026-12-23) was one further commit on the same tree until `main` was force-pushed to this branch on 2026-12-31 |
| Build before | one generated Eclipse CDT makefile tree per module and configuration (`src/*/Release_gcc`, `Release_intel`, `Release_MPI_*`), driven by a `compile_frodock.sh` that ran `make clean; make` in each of them |
| Version now | `main` (force-pushed onto the `cleanup/phase6` line on 2026-12-31). On 2027-01-01 the history was squashed into a single commit, so the commits this record describes are no longer in git; they are identified below by date and content. |
| chaconlib pin | `d5fb9f9` (`FRODOCK_CHACONLIB_TAG`, full hash in `CMakeLists.txt`) |

On 2026-12-31 the public GitHub `main` was force-pushed to the refactored
tree; the `cleanup` branch was deleted with the squash of 2027-01-01.

## What moved out

| What | Where | Why |
|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libfrm`, `src/libbessel`, `src/libfrodock`, `src/libfrodockcluster`, `src/libprotprot`, `src/libsas` | chaconlib | one copy of each library for every chaconlab program that links it. For `libfrm`, `libfrodock`, `libfrodockcluster`, `libprotprot`, `libsas` and `libbessel`, FRODOCK was the only consumer at the time, so its copy became the canonical one (`chaconlib/DIVERGENCES.md`) |
| `src/libgausscorr` | chaconlib, then deleted there on 2026-12-30 | FRODOCK's CMake build never linked it; IMODFIT was its real consumer |
| `src/pdb2vol` | chaconlib `apps/pdb2vol` | byte-identical to IMODFIT's copy; FRODOCK still builds the program, now from `CHACONLIB_APPS` |
| `src/frodock_opt`, `src/frodrug` | FRODOCK_tools | development tools, not part of the docking program; that repository is private |
| `src/cmdl`, `src/tclap`, `includes/cmdl`, `includes/tclap` | deleted | one parser for the family: `chacon::cli` in chaconlib, over upstream TCLAP 1.2.5 downloaded at a pinned hash. FRODOCK's `src/tclap` was an older TCLAP 1.2 that no FRODOCK source included |
| `includes/` (header mirrors of every library, `includes/opt/nlopt.h`, `nlopt.hpp`) | deleted | the mirrors follow the libraries into chaconlib; the NLopt copies leave with `frodock_opt`, which now uses the headers of the NLopt installation |
| `src/*/Release_*`, `src/*/.cproject`, `src/*/.project` | deleted | replaced by CMake |
| `src/pdb`, `src/rmsd` | stayed | FRODOCK's `pdb.cpp` and `rmsd.cpp` differ from the `apps/pdb` and `apps/rmsd` that chaconlib provides for the other families, so they were not merged |
| `frodrugview` | stayed | the chaconlib design rules keep a program with the family that owns its input format |

`compile_frodock.sh` and `clean_frodock.sh` stayed at first, rewritten to drive CMake
instead of the makefiles; on 2027-01-02 they were deleted, and CMake is the only build.

## Build system

One CMake project: a thin root `CMakeLists.txt` (flavors, dependencies, the two
helper functions) and `src/CMakeLists.txt` with the targets. `frodock_lib()`
builds one static library per old Eclipse configuration from the flat `.cpp` set
of a chaconlib component; `frodock_exe()` builds one program. The library sources
are chaconlib's, compiled with FRODOCK's own flags, so the objects are the same
as when those sources sat in `src/`.

Every flag in the tree is copied from the `subdir.mk` of the corresponding Eclipse
`Release_*` configuration and applied per target, never globally, because the old
builds used a different flag set per module (`-O2` against `-O3`, `-fpermissive`
on some, `-U_FORTIFY_SOURCE` on some). `CMAKE_CXX_FLAGS_RELEASE` is emptied so
CMake adds nothing the old build did not have.

Executables go to the tracked `bin/` (`CMAKE_RUNTIME_OUTPUT_DIRECTORY` is
`${CMAKE_SOURCE_DIR}/bin`); there is no `FRODOCK_BIN_DIR` to redirect them, so a
verification build that must not touch the shipped binaries needs its own copy of
the source tree. Static libraries stay in `<build>/lib`.

`frodockgrid` and `frodockonstraints` keep the `-static` link flag of their
`Release_gcc` makefile, which the migration preserved because changing a link
mode can change the binary. That made the portability of the build depend on the
distribution: on a RHEL-family machine without `glibc-static` those two targets
failed at the link with `/usr/bin/ld: cannot find -lc` while every other program
linked (observed on AlmaLinux 9.9 on 2026-12-30). The build now detects `libc.a`
(`FRODOCK_LIBC_A` in the root `CMakeLists.txt`): when it is found the two
programs keep the `-static` link exactly as before, and when it is absent they
link `glibc` dynamically, with a notice at configure time. The second case is a
new build mode for machines where the default build did not finish before; it
changes no reference. The `Release_MPI_GCC` variant of `frodockgrid` never had
the flag.

Options, and the rules that protect the numbers:

| Option | Default | Protects |
|---|---|---|
| `FRODOCK_USE_ENV_FLAGS` | `OFF` | With `OFF` the root `CMakeLists.txt` unsets `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` before `project()`, which is the only point where it has an effect: `project()` reads them during compiler detection. An active conda environment exports `-march=nocona` and `-rpath` without the user asking, and a flag like `-march=native` changes numerical output. Nothing turns it on from the environment: it has to be passed on the command line |
| `FRODOCK_INTEL` | `OFF` | Selects `icpx` with `find_program` **before** `project()`, then asserts after `project()` that `CMAKE_CXX_COMPILER_ID` is `IntelLLVM`. Without the second check, `-DFRODOCK_INTEL=ON` together with a pre-set `-DCMAKE_CXX_COMPILER=/usr/bin/c++` would configure cleanly, print the Intel toolchain and apply Intel-only flags to a g++ compile. The Intel flavor compiles `libbessel` with `-fp-model=precise`: without it icpx gets the Legendre functions wrong and `frodock` returns wrong poses |
| `FRODOCK_MPI` | `OFF` | Adds the `MPI_RELEASE` definition and the MPI products, as the old `Release_MPI_*` configurations did |
| `FRODOCK_CHACONLIB_TAG` | `d5fb9f9` | The chaconlib commit the build fetches. `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>` uses a local checkout instead |

`FFTW3F_ROOT` is a lookup hint, not an option: the GNU build needs `fftw3.h` and
`libfftw3f`, the Intel build takes the header from `$MKLROOT/include/fftw` and
links MKL instead.

Until 2027-01-02 two wrappers kept the old entry points: `compile_frodock.sh` mapped
`--mpi`/`--intel`/`--fftw`/`--env-flags`/`--extra-cxxflags`/`--build-dir`/`--clean`
onto the CMake options, and `clean_frodock.sh` removed the build tree and the programs in
`bin/`. Both were deleted: the options are set on the `cmake` command line, and
`FRODOCK_USE_ENV_FLAGS` still has to be turned on explicitly, so an exported `CXXFLAGS`
can never reach the compiler by accident.

## Code changes

Only what this repository's own history shows.

| Kind | Date and detail |
|---|---|
| Long functions split into named helpers, block moves only | 2026-12-09: `frodock_function` into stage helpers. 2026-12-16: `calcule_cluster` into phases, its settings passed as `ClusterOptions`, both cluster files through one writer; `particion`/`particion2` collapsed into one partition; pose writer and record seek named; residue walk out of `check_constrain`; the five interval tests of `Condition` into one `in_interval()`, proven equivalent on 10600 triples. 2026-12-29: `frodock` `parseOptions`, `frodockgrid` `main`. 2026-12-30: `frodockcheck` `main`, `write_solvation_map` into ASA stage helpers, `rmsd` `main`, `pdbtool` `main`, `frodockview` `main` listing and search branches |
| Commented-out code removed | 2026-12-29 |
| Unused variables removed | 2026-12-29 |
| Obscene and rude wording renamed, debug file names neutralised | 2026-12-28 |
| Duplicated helpers replaced by the shared code | 2026-12-23: `split()`, four identical copies, and `pdb2vol` from chaconlib. 2026-12-29: every program moved to `chacon::cli` |
| Shared sources replaced by the chaconlib build | 2026-12-21 (libraries), 2026-12-16 (issue record), and the chaconlib pin updates |
| Shipped binaries rebuilt from the current sources | twice on 2026-12-23, three times on 2026-12-30 |

## Behaviour changes

These are the fixes of crashes, hangs and uninitialised memory that the owner
accepted. Everything else in the period is output-neutral by construction.

| Date | Change | Effect on output |
|---|---|---|
| 2026-12-04 | `Element::sym` widened to `char[3]`, `t_aa_atom_p::atom_name` to `char[6]` | Two one-byte overflows that made every program aborting under glibc's fortified string checks actually run. `sizeof` and every field offset are unchanged. Now in chaconlib |
| 2026-12-09 | `show_error` fills its message; a run without a receptor PDB stops with an error; short `soap.bin` reads fail; `new`/`free` mismatch in the MPI point collection; every string option length-checked instead of `strcpy` into a fixed buffer | Uninitialised text and `*** buffer overflow detected ***` become a message and exit 1 |
| 2026-12-09 | `SCollection` row counts restored to the 7 and 10 the caller writes, off-by-one in `insert_all`/`insert_all2`, `out_string[20]` overflow, `--nt` help text | `frodock --nt N` segfaulted at the first search point. The `--nt` default is `-1` (unlimited), not the 1000 the help claimed |
| 2026-12-09 | `-P` point files get a zero shift instead of one derived from an uninitialised mask | Points were searched at arbitrary places |
| 2026-12-09 | Restores the half-voxel term the previous fix had dropped | Reverts a change of where `-P` points are searched. Checked on 1WEJ against the pre-2018 `best_solutions` build |
| 2026-12-09 | `frodockgrid` returns 0 on success in the vdw/electrostatic, charge and hydrophobic branches; a TCLAP parse error exits 1 | The written map is byte-identical. Scripts under `set -e` no longer stop after the first map |
| 2026-12-09 | `frodockcluster` checks open, read and output errors | A missing or truncated solutions file stopped with an error instead of clustering uninitialised memory. The 1WEJ cluster file is byte-identical |
| 2026-12-23 | `frodockcheck` initialises `initPeak` | g++ output unchanged; the icpx build had been writing 0 solutions |
| 2026-12-23 | `frodockcheck` zeroes the two selective-Fnat columns it does not compute without `-f` | Golden output unchanged (the case passes `-f`). Paired with the chaconlib fix for the `pdbtool --dihedral` chi columns |
| 2026-12-30 | `--fp 3` (Sybil) rejected with an error in `frodock` and `frodockgrid` | Both crashed with SIGSEGV: the Sybil residue table assigns atom types up to 66 against a 45-entry `atom_types_Sybil`. Options 0, 1 and 2 unchanged |
| 2026-12-30 | `frodockgrid` broadcasts the ASA count and list as `MPI_INT`, not `MPI_FLOAT` | Same bytes on the wire; the datatype did not match the buffer |
| 2026-12-30 | `frodockview` closes its `-s` output only when it opened it | `p_file` was uninitialised on the `-l` search branch |
| 2026-12-30 | `rmsd --dist` sizes its profile loop by the selection it profiled | Read past the profile with `--bb`, `--calpha` or a multi-chain reference (ASan heap-buffer-overflow) |
| 2026-12-30 | `frodockonstraints` exits 1 when its input cannot be opened | Was a SIGSEGV (rc 139) |

The golden reference was rewritten three times, each time for a stated reason:
on 2026-12-15 it was re-recorded from a build of `src/` rather than from the stale
`bin/frodockgrid_gcc` (which exited 1 after writing a map), on 2026-12-16 the
gate was widened from five cases to ten, and on 2026-12-30 it was re-recorded after
chaconlib's review fixes. No other commit touched `tests/golden/reference/hashes.txt`.

## Bugs left in place

`ISSUES.md` holds the findings that were recorded instead of patched, because each
of them either changes a valid result or needs the authors' intent. The notable
ones: `rmsd` puts the chain into the segment slots of its `Condition` and leaves
the chain unbounded, which the author's own 2018 comment already calls a bug but
which 8 years of `rmsd -C` output may have been produced with on purpose; the
`volumetric_sampling_fast` and `volumetric_sampling_fastL` twins in `libfrm`
disagree on two decisions and neither has a caller; `frodrugview --evaluated`
reconstructs poses from the wrong offsets in the record and the gate records them
as they are, so a "fix" must fail the gate; `SCollection::show_solutions` and
`src/frodockonstraint/frodockonstraint.cpp.old` are dead. An unfixed bug is not a
design choice, and none of these is presented as one.

Two undocumented behaviours are recorded in the README rather than in `ISSUES.md`:
`frodockgrid --nc 2` selects Sybil hydrogen naming and is not in the help text,
and `--fp 3` is now rejected rather than silently wrong.

## How the refactor was verified

Two independent gates, described in full in `VERIFICATION.md` and
`tests/golden/README.md`.

The golden harness (`tests/golden/check.sh`) runs ten cases through the real
chain and hashes every file each program writes plus every transcript it prints:
301 recorded lines, of which a gcc build compares 246 because `frodrugview` is
only declared under `FRODOCK_INTEL`. It normalises two things and nothing else:
elapsed time in the transcripts, and absolute path tokens. The harness was shown
to fail on five deliberate controls, and four full runs of the original five cases
produced identical lines.

The comparison against the original (`VERIFICATION.md`) built the pre-refactor
program from the old `main` tip (2026-12-23) with the old makefiles and ran 1JTG, 1FSK, 1GPW and
the 1MLC test script against the refactored build: grids, `*_ASA.pdb` and view
output byte-identical in all four; `dock.dat` and `clust_dock.dat` byte-identical
for 1JTG and 1MLC, and differing only in MPI write order for 1FSK and 1GPW, where
the cluster listing matches except one equal-score tie swap. Against the public
server examples, the top-100 agreement was 97/100, 100/100 and 98/100. Not
covered: the PDB2PQR step, distance constraints on the server, and the MPI build
in the golden gate.

## Records elsewhere

- `chaconlib/REPO_DESIGN.md`: the repository layout, the placement rules and the pin table.
- `chaconlib/DIVERGENCES.md`: the verdict for every shared file whose copies had diverged.
- `ISSUES.md` (this repository): findings left unfixed.
- `VERIFICATION.md` (this repository): the comparison against the original programs.
- `tests/golden/README.md`: the cases, what is normalised, and the limits of the gate.
- `README.md`, section "Undocumented `frodockgrid --nc` value".

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote on branch `cleanup`, after the last binary rebuild of 2026-12-30,
then the quick start as this README writes it, and then the quick-start example with the binary
that build produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no
development packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge,
and running the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: **the
default build did not finish on this distribution.** Seven of the nine programs compiled and
linked (`frodock`, `frodockcluster`, `frodockview`, `frodockcheck`, `pdb2vol`, `pdbtool`, `rmsd`),
and `frodock_gcc --help` and `frodockcheck_gcc --help` ran. `frodockgrid` and
`frodockonstraints` stopped at the link with `/usr/bin/ld: cannot find -lc`, because they kept
the `-static` flag of their old makefiles and the node has no `libc.a` (the `glibc-static`
package). That also removed the quick-start example, which is a `frodockgrid` run, so the
example was not executed. Nothing else about the quick start needed changing.

Rechecked on 2026-12-31 after the `libc.a` detection above was added. Fresh clone,
same prefix: configure prints the dynamic-link notice, the build exits 0 and all
nine programs link, `frodockgrid` and `frodockonstraints` as dynamic executables, and the
quick-start example runs: `bin/frodockgrid_gcc test_1MLC/1MLC_l_u.pdb -o .../1MLC_l_u_W.mrc`
exits 0 and writes the map (1618404 bytes, md5 `12aed4ca96a7cfd5555e57f09fe9c8dd`).
