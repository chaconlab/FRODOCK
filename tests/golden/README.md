# Golden output check

Byte-level equivalence gate for refactoring. It runs the shipped example complexes through the real
FRODOCK chain, hashes every file each program writes plus every transcript it prints, and compares
against `reference/hashes.txt`. A refactor that silently changes a map, a score, a solution ranking or
a message shows up as a hash difference instead of a quiet drift in published docking results.

Everything runs from the tracked `bin/*_gcc` binaries. Nothing here compiles anything, and nothing here
writes inside the repository: each case runs in its own directory under `$TMPDIR`.

```bash
tests/golden/check.sh                        # bin/*_gcc, all cases, compare
```

Exit status is 0 only when every recorded line matches.

## Options

| flag | meaning |
|---|---|
| `-b, --bin DIR` | directory holding the build to check (default `bin`). Takes a directory, not one binary: the gate runs nine programs and a refactor rebuilds all of them. `frodock`, `frodockgrid`, `frodockcluster`, `frodockview`, `frodockonstraints`, `frodockcheck`, `rmsd`, `pdbtool` and `pdb2vol` must all be there, with or without the `_gcc` suffix the gcc build adds. `frodrugview` is optional: `src/CMakeLists.txt` only declares it under `FRODOCK_INTEL`, so a gcc build has no such binary and the `drugview_1wej` case reports `SKIPPED` instead of failing the run |
| `--case NAME` | run only this case, repeatable (names from `--list`). Compares only the cases that ran |
| `--list` | print the case table and exit |
| `--update` | rewrite `reference/hashes.txt` from the current binaries. Refuses `--case`, which would write a partial reference |
| `-o, --out DIR` | scratch directory (default under `$TMPDIR`) |
| `--keep` | keep the run directories and print the path, for diffing failures by hand |

A failing run prints the line diff, then `--keep` plus the case name is enough to diff the real files:

```bash
tests/golden/check.sh --case dock_1mlc --keep
diff -u <kept-dir>/dock_1mlc/dock.dat <expected>/dock.dat
```

## Cases

`cases.sh` holds the table and the case functions. Ten cases, 301 recorded lines: 80 program exit
statuses, 80 program transcripts and 141 produced files. Full set takes about 81 s single core, of which
the five original cases are 62 s.

| case | time | what it reaches |
|---|---|---|
| `grid_modes` | 4 s | `frodockgrid` map types `-m 0` van der Waals, `-m 1` electrostatic with `-t A`, `-m 2` charge projection, `-m 4` hydrophobic projection, at the default 1.0 A voxel |
| `grid_desolv` | 23 s | `frodockgrid -m 3`: the desolvation map *and* the `<pdb>_ASA.pdb` it writes next to the PDB it read. The only case that reaches the SAS code in `src/libsas` |
| `dock_1mlc` | 11 s | the whole chain of `test_1MLC/run_test_1MLC.sh`, stages 1 to 10: four grids, `frodock`, `frodockcluster`, `frodockview` listing, pose coordinate generation, `frodockonstraints`, and the filtered poses |
| `dock_1wej` | 13 s | the same chain on 1WEJ. That directory ships no `1WEJ_r_u_ASA.pdb`, so the receptor accessibility the dock step reads is the one stage 3 generates |
| `dock_mask` | 12 s | the search-space path `-P` bypasses: `Mask` construction and `find_points` at `--st 10`, then the same search narrowed through `Mask::around` (`--around`) |
| `check_1wej` | 10.6 s | `frodockcheck` CAPRI-style evaluation of a real dock run on 1WEJ: `--old --solutions` with selective Fnat (`-f`), then the missing-`--solutions`, missing-`.kpairs` and unknown-option paths. Feeds it `data/1WEJ_{r,l}_ub.kpairs` |
| `rmsd_1mlc` | 0.3 s | `rmsd` superposition of the 1MLC ligand bound versus unbound: plain, `--bb` with `-o` output, `--calpha`, `--noH -g -C` with `--dist` profiles, `--res_offset`, then the missing-file, unknown-option and missing-alignment paths (the last one exits 2) |
| `pdbtool_1mlc` | 0.3 s | the `pdb/` tool: `--ca`, `--bck --hyd --rnumb -n`, a rigid-body Euler rotation, `-r --Ec` relative coordinates, `--selchain` hit and miss, `-s` residue range (which also writes `cadena.pdb`), then the missing-file and unknown-argument paths |
| `pdb2vol_1mlc` | 0.8 s | `pdb2vol` all three `--f` filter methods (kernel convolution, Gaussian expansion, Fourier filter), `--noBFW` form factors, `--sf` sigma, an under-sampled grid (`15 2.5` gives 6 voxels against the 8 the code needs), then missing file, unknown option, `--sf -1` and zero resolution |
| `drugview_1wej` | 10.5 s | `frodrugview` on an *evaluated* solution file, which only `frodockcheck` produces: `-d -r` listing, `-p -f` pose writing with reference RMSD, `--size`, then the range-out-of-bounds, `-f` without `-p` and unknown-option paths. Skipped when the build has no `frodrugview` |

Cases are chosen to reach different code, not different amounts of the same work. `dock_1mlc` and
`dock_1wej` share a function, so a change that affects one complex and not the other is visible.

`check_1wej` and `drugview_1wej` both start from the same four-grid-plus-`frodock` prefix, which
`run_dock_for_eval` builds; it ends by stripping the 12-byte ligand-origin block `frodock` writes after
the solution count, because `frodockcheck --old` and `frodrugview` read the record stream without it.
Two files under `data/` are generated rather than hand-written, and the scripts that build them are
shipped next to them so the inputs stay reproducible (only regeneration needs python3, the gate itself
does not):

* `data/make_kpairs.py` writes `1WEJ_r_ub.kpairs` and `1WEJ_l_ub.kpairs` from the shipped structures.
  The header geometry is not free-form: `frodockcheck.cpp` scans it with 14 `fgets(line, 70, f)` calls
  and then `sscanf`s `#Nquery:`, `#Ntarget:` and `#Ncolumns:` from fixed positions, so a header line of
  69 characters or more splits under `fgets` and shifts every later line by one, and `#Ncolumns` must
  not land on the line the record count is read from. The script asserts both.
* `data/make_points.py` writes `points_1wej_wide.txt`, a 5x5x5 lattice at 8 A around the ligand. The
  shipped `points_1wej.txt` (2 A steps) yields **zero** solutions on 1WEJ, so the `dock_1wej` case's
  `dock.dat` is a 16-byte header and nothing else; a second case on that file would hash an empty
  solution list and call it coverage.

## The clock does not have to be pinned

`rcd` and `DALAI-GA` ship an `LD_PRELOAD` `time()` stub because they seed their sampling from
`time(0) + pid` and have no seed option. FRODOCK does read the clock in the seeded path, and the
question had to be settled rather than assumed:

* `src/libsas/sas.cpp:564,690,809` build a `CRandomMersenne` from `(int32) time(0)`, and `localSAS`
  feeds `rg.Random()` into `spheres_rotation` at line 633. That is `frodockgrid -m 3`, stage 3 and 4 of
  the shipped test scripts.
* The rotation only picks a coordinate frame in which the analytic SAS of the sphere set is computed;
  the area itself is rotation invariant, so the seed moves the arithmetic, not the result.

Verified rather than argued. `bin/frodockgrid_gcc 1MLC_r_u.pdb -m 3` was run with the stub pinned to
`1`, `7`, `1700000000` and `2147483647`, and with no stub at all across a real clock advance. The
desolvation map and the `_ASA.pdb` came out byte-identical in all five runs. `frodock` itself never
reaches SAS: it reads accessibility from the PDB occupancy column and everything else from precomputed
maps.

So there is no `faketime.c` here. The clock still matters for one thing, the transcripts, and that is
normalised below.

## What is normalised

Only the program transcripts, and only two things in them. `normalize.awk` masks them and passes every
other byte through. No produced file (`.mrc` map, `dock.dat`, `clust_dock.dat`, pose PDB,
`<pdb>_ASA.pdb`) is normalised at all: those are hashed verbatim.

| file | field | mask | why it cannot be hashed |
|---|---|---|---|
| `_log/*.log` | `Time: 00h. 00' 03''` and `Total time: ...` | `<elapsed>` | `src/libtools/include/timer.h` renders wall-clock elapsed time |
| `_log/*.log` | any absolute path token | `<path>` | `frodock` echoes the `soap.bin` it was handed, which is where the checkout happens to live |

Both masks are load-bearing and both are narrow, and that was checked rather than assumed:

* Elapsed time. Two runs of the same case differ in `_log/s5_dock_mask.log` at exactly two lines,
  `Time: 00h. 00' 01''` vs `00h. 00' 00''` and `Total time: 00h. 00' 04''` vs `00h. 00' 03''`. Without
  the mask those runs hash differently while nothing about the docking changed.
* Absolute path. The same case run from the repository and from a copy in `/tmp` prints
  `Reading SOAP-potential file: /home/.../bin/soap.bin` and `Reading SOAP-potential file: /tmp/.../bin/soap.bin`.
  Raw hashes `71cc56ea...` and `bfe37694...`; normalised both are `5d80064a...`, which is the recorded
  value. Without the mask every `-b` run and every clone in another directory would fail.

Relative paths are *not* masked (`frodockonstraints` prints its constraint file as given, and that is a
test input), and no numeric field is masked anywhere: scores, radii, correlation values, point counts and
solution counts all pass through to the hash.

One path leak the `<path>` mask cannot fix, found the hard way. When TCLAP rejects an option it prints a
usage block that repeats `argv[0]` and *re-wraps the option list around the length of that string*, so
two checkouts of the same tree print a different number of lines, not merely a different token. Masking
the path leaves the indentation and the line breaks behind, and the transcript hashes differently in
`/tmp/frodock-w/src/bin` than in `/tmp/frodock-neg/bin`. Nothing is normalised for it: the five
unknown-option steps go through `run_bad_flag` in `cases.sh`, which invokes the program as
`env PATH="$FRODOCK_BIN:$PATH" <name>` so that `argv[0]` is the bare program name in every checkout.
Verified by running the whole gate from a copy at a path of a different length: 301 lines match.

## Determinism evidence

Four full runs of the five cases against the tracked binaries: plain, plain five seconds later, pinned
to another core under six busy loops, and again. All four produced the same 125 lines, and the produced
artifacts in the run directories are byte-identical, not merely hash-identical.

The reference was later re-recorded from a build of `src/` (see the divergence section), and the same
evidence was taken again for that build: two consecutive full runs produced identical 125 lines, and a
fresh `check.sh` after `--update` passes, so the new hashes are reproducible rather than merely
self-consistent.

The five cases added later (`check_1wej`, `rmsd_1mlc`, `pdbtool_1mlc`, `pdb2vol_1mlc`, `drugview_1wej`)
were recorded the same way and with the same discipline: one
`--update`, then two further full runs, both `PASS` with 301 lines, and the two run bodies `cmp`-equal.
Two rows that did *not* survive that test and what was done about them:

* `frodockcheck` without `-f` writes the two selective-Fnat columns of `tcheck.dat` from a buffer the
  Fnat block never fills unless `-f` is given, so those columns carried pointer-shaped garbage
  (`-4.7e+20`) and five runs gave five hashes. The case passes `-f`; with it four consecutive runs are
  byte-identical. The source bug was fixed on 2026-12-23: the columns are 0 without `-f`.
* `pdbtool --dihedral` writes `<input>.ss` whose four chi columns are likewise uninitialised: two runs of
  identical input differed on 111 of 130 lines (`4454280.000` against `-9.44e+36`). Normalising those
  columns away would hide real changes to the file, so `--dihedral` is left out of the case and listed
  under Limits instead.

The gate was also shown to fail. Five controls, all outside the repository:

1. `--th 10` changed to `--th 25` in the case table of a scratch copy: exit 1, six transcript lines
   differ. Note what did *not* change, `dock.dat`: with these inputs the electrostatic map threshold
   moves only the value `frodock` echoes, so this parameter alone is a weak probe of the numeric output.
2. Fifty ligand residues deleted from `test_1MLC/1MLC_l_u.pdb` in a scratch copy: exit 1, 96 lines
   differ, spanning the desolvation map, `dock.dat`, `clust_dock.dat`, all ten pose PDBs and the
   constraint-filtered output.
3. `-b` pointed at a copy of `bin` whose `frodockcluster_gcc` was replaced by a wrapper that runs the
   real tool and then appends a line to its `-o` file: exit 1, and exactly the three `clust_*.dat`
   lines differ. The same check with `-b` on an untouched copy of `bin` passes, so the failure is the
   tampering and not the flag.
4. One hex character flipped in the recorded hash of `rmsd_1mlc / raw / moved_bb.pdb` in a scratch copy:
   `check.sh --case rmsd_1mlc` exit 1, and the diff is that single row.
5. `pdbtool_gcc` in a scratch `bin/` replaced by a wrapper that runs the real tool and appends **one
   byte** to `ca.pdb`: `check.sh --case pdbtool_1mlc` exit 1, with `raw ca.pdb` among the differing rows.
   The wrapper also moves `argv[0]`, so the `p9_badarg` transcript differs in the same run; that is the
   sensitivity described above, not a second fault. Removing the wrapper and rerunning: exit 0, 27 lines
   match.

## `bin/` and `src/`

All the `bin/*_gcc` were rebuilt from the sources on 2026-12-23 and match the reference. Until then
`bin/frodockgrid_gcc` was older than the exit-status fix of 2026-12-09 and exited 1 after writing a map with `-m 0`,
`-m 1`, `-m 2` or `-m 4`; the reference was already recorded from a build of `src/`, which exits 0.

The hashes depend on the FFTW version. The reference matches FFTW 3.3.11 (conda, `libfftw3f.so.3.7.11`);
with Ubuntu's 3.3.10 (`libfftw3f.so.3.6.10`) `check_1wej`, `dock_1mlc`, `dock_mask` and `pdb2vol_1mlc`
fail, with old and new binaries alike. Put the matching library in `LD_LIBRARY_PATH` to run the check.

* All nine `bin/*_gcc` and `bin/soap.bin` are tracked, so a fresh clone can run `check.sh` with no
  arguments against the shipped binaries. A build replaces them (`bin/` is
  `CMAKE_RUNTIME_OUTPUT_DIRECTORY` and there is no `FRODOCK_BIN_DIR`), so to check what you just
  built, build out of tree in a copy of the source or pass the directory explicitly.
* A refactor verdict means "same as a build of the source before my change". It says nothing about
  whether the shipped `bin/` is up to date, which is a separate question for whoever maintains the
  release artifacts.

## Regenerating the reference

Only after a change that is *supposed* to alter output, and with the diff read first:

```bash
tests/golden/check.sh --update
tests/golden/check.sh            # confirm it is reproducible, not just self-consistent
```

The second run matters: `--update` is self-consistent by construction, so only a fresh `check.sh` proves
the new hashes are reproducible.

## Limits

* **`frodrugview` has no gcc build, so its case is conditional.** `src/CMakeLists.txt` declares the
  target inside `if(FRODOCK_INTEL)` and gives it no suffix, so a plain gcc build produces no
  `frodrugview` at all and `check.sh` prints `running drugview_1wej SKIPPED` and compares the other 246
  lines. The recorded rows for that case came from the same source built by hand against the gcc
  libraries:
  ```bash
  g++ -std=gnu++98 -DVOLUME_INCLUDED -w -O3 -g -U_FORTIFY_SOURCE -I<src> \
      src/frodrugview/frodrugview.cpp -o <bindir>/frodrugview \
      -L<build>/lib -lpdb2_gcc -ltools_gcc
  ```
  Put the result in the `-b` directory under the name `frodrugview` and the case runs. Because the
  reference holds those rows either way, a gcc build with that binary is compared on all 301 lines.
* **An Intel build does not match these hashes.** Tested with icpx 2026.2.1: all cases run (`check.sh`
  links the unsuffixed programs to the `_gcc` names that `cases.sh` calls), but 85 lines differ from
  g++. All exit statuses match, and the differences are rounding and its effect on energies read
  from distance bins (see "BUILDING" in the main README). Two runs, and runs with 1 and 4 threads,
  give identical lines, so compare an Intel build with another Intel build.
* **`frodrugview` without `--evaluated` is not covered.** That branch reads `int` plus nine floats per
  solution, and nothing in the tree writes that layout: `frodock` writes seven plus an origin block,
  `frodockcluster` writes seven or eleven, `frodockcheck` writes eleven. The case therefore drives the
  `--evaluated` reader, whose producer (`frodockcheck --old --solutions`) is the real chain.
* **`pdbtool --dihedral` is not covered.** Until 2026-12-23 it printed uninitialised memory in the chi
  columns, so its file could not be hashed. It is reproducible now and a case can be added.
* **`frodockcheck` is covered only with `-f`.** Without it, two columns of `tcheck.dat` were
  uninitialised memory until 2026-12-23. They are 0 now and a case can be added.
* **`dock_1wej` hashes an empty solution list.** With the shipped `data/points_1wej.txt` (2 A steps)
  `frodock` reports `Number of solutions: 0` on 1WEJ at any `--th`, so that case's `dock.dat` is a
  16-byte header. The pre-existing rows are kept as they are; the two new 1WEJ cases use
  `data/points_1wej_wide.txt`, which yields 34 solutions.
* **The docking cases are deliberately small.** The shipped scripts run the full mask-derived search:
  31070 translational points, about 15 minutes single core, and every point costs the same spherical
  harmonic correlation. `dock_1mlc`/`dock_1wej` pass `-P data/points_*.txt`, a 125-point list built once
  from the geometric centre of the bound ligand (2 s), and `dock_mask` uses `--st 10` on the default
  mask path (240 points, 3.5 s). The scoring, correlation, clustering, pose-writing and constraint
  filtering code is the full code; only the number of translations explored is reduced. The poses these
  cases produce are therefore *not* the near-native predictions the tutorial advertises (best raw RMSD
  to the bound ligand is about 15 A), and nothing should read these hashes as a statement about docking
  quality.
* **The docking maps use `--gs 2`, not the default 1.0.** `-m 3` on the 3292-atom receptor costs 71 s at
  a 1.0 A voxel and 5.5 s at 2.0 A, which is the whole runtime budget. The default voxel is still covered
  by `grid_modes` and `grid_desolv`, which run at 1.0 A.
* **`--nt` is not used anywhere.** It is the limited-solution-list option that had to be fixed for
  a crash on 2026-12-09; a golden case must not lean on a knob whose own behaviour is in question.
* **The MPI build is not covered.** `bin/` ships no `_mpi` binaries and `MPI_RELEASE` is compiled out of
  everything here. Note that the shipped `run_test_*.sh` scripts default to `mpi="_mpi"` and would not
  run against this `bin/` as written.
* Hashes are tied to the build flags in `CMakeLists.txt`. A rebuild with the same flags reproduces them
  apart from the `frodockgrid` exit codes above; changing optimisation levels has not been checked.

## Re-recorded rows

- 2027-01-02: `s9_check_badarg`, `r7_badflag`, `p9_badarg` and `v8_badopt` (the four parse-error
  transcripts). With TCLAP 1.6 every program prints a fixed name (`frodockcheck`, `rmsd`,
  `pdbtool`, `pdb2vol`) in its usage instead of `argv[0]` (`frodockcheck_gcc`), so the brief usage
  in those logs changed its first word and its line wrapping. Exit statuses and every other row
  are unchanged.
