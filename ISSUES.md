# FRODOCK issues found during the refactor

Findings only. Nothing here is fixed, except items 1 and 6 and two points of
item 5: each of the others either changes program output or needs the
authors' intent, so it is recorded instead of patched. Verify the current tree with
`tests/golden/check.sh` (see `tests/golden/README.md`); every "reproduced" item below was run
against a gcc build made outside the repo, as the project rules require.

---

## 1. `pdbtool --dihedral` wrote uninitialised chi columns (FIXED 2026-12-23)

`<input>.ss` gets four side-chain columns (`chi1`..`chi4`). For residues that do not have a
given chi, the column is written from a double that was never assigned.

Reproduced with two runs of the same input on the same machine:

```
$ pdbtool_gcc 1MLC_l_u.pdb out1.pdb 0 0 0 0 0 0 --dihedral; mv 1MLC_l_u.ss run1.ss
$ pdbtool_gcc 1MLC_l_u.pdb out2.pdb 0 0 0 0 0 0 --dihedral; mv 1MLC_l_u.ss run2.ss
$ diff run1.ss run2.ss | grep -c '^<'
111                                  # of 130 lines
```

The differing values are heap garbage, not rounding:

```
< VAL  2 A -115.144 112.238 -179.639  9 BC 3 BS -179.194  0.000 -74829700346062831616.000  0.000
> VAL  2 A -115.144 112.238 -179.639  9 BC 3 BS -179.194  0.000     0.000                   0.000
```

`PHI`, `PSI`, `OMEGA`, `DISICL` and the secondary-structure columns are stable between runs;
only the chi columns move.

**Fix.** `Macromolecule::all_dihedrals()` of chaconlib (fixed 2026-12-23) starts its table at zero, so the
chi angles that a residue does not have print 0.000. The defined angles do not change. Two runs now
give the same file. The option is not in the golden cases yet.

---

## 2. `rmsd` selects residues by segment where it means chain (`src/rmsd/rmsd.cpp:180`)

The constructor is `Condition(lP,hP,lS,hS,lCh,hCh,lR,hR,lA,hA)`: slots 3-4 are the segment range,
slots 5-6 the chain. The live line puts the chain into the segment slots and leaves the chain
unbounded:

```cpp
Condition *calpha= new Condition(-1,-1,ichain,ichain,-1,-1,ri,rf,-1,-1); // Mon (9/4/2018): Bug, we must select by chain, not segment.
```

The line above it, commented out, has the order `frodockcheck` uses (`frodockcheck.cpp:317`:
`(-1,-1,-1,-1,sel_Ch,sel_Ch,pOsB,pOsB,-1,-1)`). The author's own comment already names this a
bug, so the intent is on record; what is not on record is whether 8 years of `rmsd -C` output
were produced with the current behaviour on purpose.

**Why it is not fixed.** With one chain per file the two forms usually select the same atoms, so
results agree; on a multi-chain input they do not, and correcting the order changes which atoms
`rmsd` superposes and therefore its RMSD. The gate covers `-C 10` as shipped. A residue-range
form of `-C` on a multi-chain input is not covered by any case.

---

## 3. `volumetric_sampling_fast` and `volumetric_sampling_fastL` are not the same function

`src/libfrm/obj_fsphh.cpp:231` and `:295`. The bodies differ in two decisions, not just in the
`L` suffix:

| | `..._fast` | `..._fastL` |
|---|---|---|
| off-volume test | `x<1.0 \|\| x>g_extx1 \|\| ...` | `x<0.0 \|\| x>=g_extx1 \|\| ...` |
| radius update | `if(aux>0.0 && r>*rmax)` | `if(aux!=0.0 && r>*rmax)` |

`fastL` therefore treats a negative voxel as occupied when it measures the radius, and admits
coordinate 0 that `fast` rejects. One of the two is wrong for any volume containing negative
values, and which one depends on what the caller's density means.

**Not a live bug in this repository.** Neither function has a caller: the paths that project a
volume use `FOPS::volumetric_sampling_slow` (`libprotprot/Mask.cpp:43,248`) and
`volumetric_samplingN2` (`libprotprot/Auxiliar.cpp`). They are dead twins, so the divergence is
recorded here rather than resolved, and merging them would be a behaviour change waiting for a
caller that does not exist.

---

## 4. Dead code found while refactoring

Documented, not deleted, in line with the policy for this tree.

| Where | What | Evidence |
|---|---|---|
| `libprotprot/SCollection.cpp:207` | `SCollection::show_solutions` has a declaration (`SCollection.h:78`) and a definition, and no call site anywhere in `src/`. | `grep -rn show_solutions src` returns the two. |
| `libprotprot/SCollection.cpp:210-211` | `min_distance5000` and `solution5000` are locals of the dead `show_solutions`, alongside the 10/5/100/1000/2000 variants that the same function does use. | dead with their function |
| `frodockview/frodockview.cpp:75` | `char ext2[6];` is declared and never read. | one occurrence in the file |
| `frodockonstraint/frodockonstraint.cpp.old` | The whole file is stale: CMake builds `frodockonstraint/frodockonstraint.cpp` (`src/CMakeLists.txt:161`), so `check_distance_res` and its callers exist only in the `.old` sibling. | `grep -rn check_distance_res src` hits only `.cpp.old` |

---

## 5. Recorded by the golden gate, not re-verified here

`tests/golden/README.md` (Limits) lists these from the work that widened the gate to
`frodockcheck`, `rmsd`, `pdbtool`, `pdb2vol` and `frodrugview`. I re-ran the gate itself and it
passes (`PASS 246 lines` on a gcc build; the 55 `frodrugview` rows drop because gcc does not build
that target), but I did not independently reproduce each item below, so treat them as recorded
observations with the reproduction written down:

- FIXED 2026-12-23: `frodockcheck` without `-f` filled the two selective-Fnat columns of its output
  file from a buffer the Fnat block never writes. They are now 0; the other columns do not change.
- `frodrugview --evaluated` reconstructs poses from `buffer[1..3]`/`buffer[4..6]` while printing
  from `buffer[0..2]`, so the poses and the reference RMSDs it reports are wrong but stable. The
  gate records them as-is on purpose: a "fix" must fail the gate.
- FIXED 2026-12-23: `frodockcheck`'s `CR5UC` character arrays were uninitialised. It had no visible
  effect: the residue numbers of unmarked contacts are -1 and are compared first. The golden kpairs mark every 5 A interface
  residue to keep the case deterministic.
- TCLAP parse-error transcripts re-wrap their usage block around the length of `argv[0]`, so an
  absolute invocation path changes line breaks. The cases invoke the tools through `PATH` to keep
  `argv[0]` bare; no normalisation rule was added for it.

---

## 6. `frodockcheck` started its solution loop at an uninitialised index (FIXED 2026-12-23)

`frodockcheck.cpp` declared `int npeaksTotal,initPeak;` and never assigned `initPeak`, the first
index of the loop over the solutions. The g++ builds happened to start at 0. Built with icpx
2026.2.1 at `-O3` the loop was skipped: exit status 0, the usual messages and an output file with 0
solutions, on which `frodrugview` stopped with "Ranges out of bounds".

Fixed at the owner's request with `initPeak=0`. The g++ output does not change (301 golden lines
match) and the icpx build now writes the same solutions as g++, within rounding.

## 7. `frodockview` on a data file with no solution (`src/frodockview/frodockview.cpp`)

It reads the first solution to take the maximum score and did not check the read. With no
solution (`dock_1wej` in the golden suite) `max_value` comes from a buffer that was never filled,
and the program goes on. The read is still unchecked there (2027-01-02), so the golden output stays
as it was; every other read of the file stops the program if the file is short.
