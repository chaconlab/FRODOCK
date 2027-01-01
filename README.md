# FRODOCK

FRODOCK (Fast Rotational DOCKing) generates very efficiently many potential predictions of how two proteins could interact from their 3D coordinates. This approximation effectively addressed the complexity and sampling requirements of the initial 6D docking exhaustive search by combining the projection of the interaction terms into 3D grid-based potentials with the efficiency of spherical harmonics approximations. This initial stage exhaustive docking approach obtained excellent accuracy results with standard benchmarks in just a few minutes. Please also check our protein-protein server <a href="https://frodock.chaconlab.org/"> FRODOCK </a></p>

- J.I. Garzón, J.R. Lopéz-Blanco, C. Pons, J. Kovacs, R. Abagyan, J. Fernández-Recio, P. Chacón (2009) FRODOCK: a new approach for fast rotational protein-protein docking Bioinformatics, 25, 2544-2551 <a href="http://www.ncbi.nlm.nih.gov/pubmed/19620099?itool=EntrezSystem2.PEntrez.Pubmed.Pubmed_ResultsPanel.Pubmed_RVDocSum&amp;ordinalpos=1"><img src="images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="httpd://chaconlab.org/PDF/bioinf2009.pdf"> <img src="images/publications/acrobaticon4.gif" alt="" border="0" /></a>
- E. Ramírez-Aportela, J.R. López-Blanco, P. Chacon (2016). FRODOCK 2.0: Fast Protein-Protein docking server. Bioinformatics 2016 32 (15), 2386-8 <a href="https://doi.org/10.1093/bioinformatics/btw141"><img src="http://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="http://chaconlab.org/PDF/bioinf2016.pdf"> <img src="http://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

The old Eclipse CDT `Release_*` makefile directories and `.cproject`/`.project`
files are gone, and so are the private copies of the libraries: the build is one
plain CMake project that takes the shared code from chaconlib. The record of that
change is in `docs/REFACTOR.md`.

## Quick start

The CMake build is on `main`:

```bash
git clone https://github.com/chaconlab/FRODOCK.git
cd FRODOCK
cmake -S . -B build
cmake --build build -j
```

Nine programs land in `bin/`, with the `_gcc` suffix in the GNU build:
`frodock_gcc`, `frodockgrid_gcc`, `frodockcluster_gcc`, `frodockview_gcc`,
`frodockonstraints_gcc`, `frodockcheck_gcc`, `pdb2vol_gcc`, `pdbtool_gcc` and
`rmsd_gcc`. `bin/` is tracked and already ships those names, so a build replaces
the shipped binaries; copy them elsewhere first if you need them. There is no
option to redirect the output, so a build meant to verify something needs its own
copy of the source tree if the shipped `bin/` must stay as it is.

```bash
bin/frodockgrid_gcc test_1MLC/1MLC_l_u.pdb -o /tmp/1MLC_l_u_W.mrc   # about 2 s
```

It prints the grid parameters and writes the van der Waals map of the 1MLC ligand.

On a machine without the static C library (`glibc-static` on RHEL-family), the build still
finishes: `frodockgrid` and `frodockonstraints` then link `glibc` dynamically instead of their
old `-static` link, and configure prints a notice. Nothing in their output depends on the link
mode. See Requirements.

chaconlib, the source of every library and of the command-line parser, is fetched
at configure time at the pinned commit, which needs network access the first time.
An existing checkout is used with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

The old entry point still works and drives the same CMake build:

```bash
./compile_frodock.sh                # GNU, sequential (what run_frodock.sh uses)
./compile_frodock.sh --mpi          # also builds the MPI products
./compile_frodock.sh --intel        # Intel icpx + MKL variant
./compile_frodock.sh --fftw DIR     # point at a custom libfftw3f install
./compile_frodock.sh --env-flags    # honour CXXFLAGS/LDFLAGS from the environment
./compile_frodock.sh --extra-cxxflags "FLAGS"   # explicit extra compile flags
./clean_frodock.sh                  # remove build tree and built programs
```

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake >= 3.16 | the build | |
| g++ | every program, the default flavor | the output names carry the `_gcc` suffix |
| FFTW3 single precision (`libfftw3-dev` on Ubuntu/Debian: `fftw3.h` and `libfftw3f`) | `libvolume`, `libfrm`, `frodock` and `pdb2vol` in the GNU build | found with `find_path`/`find_library`; `-DFFTW3F_ROOT=<dir>` points at a custom install. The Intel flavor needs only the header, looks for it in `$MKLROOT/include/fftw`, and links MKL instead, so a package of MKL without that header is the one case that needs `-DFFTW3F_ROOT` |
| Intel oneAPI `icpx` | the `FRODOCK_INTEL` flavor | on `PATH`, or given as `-DCMAKE_CXX_COMPILER=<path-to-icpx>`; `MKLROOT` must be set, which `setvars.sh` does |
| MPI | `frodock_mpi_gcc`, `frodockgrid_mpi_gcc` | only with `-DFRODOCK_MPI=ON` |
| static libc (`libc.a`) | `frodockgrid` and `frodockonstraints` (optional) | the old `Release_gcc` makefiles link these two with `-static` and this build keeps it when `libc.a` is found (configure prints which it chose). On a RHEL-family machine (RHEL, AlmaLinux, Rocky) `libc.a` comes from the `glibc-static` package, which is not installed by default; without it the two programs link `glibc` dynamically and the build still finishes. On Debian/Ubuntu `libc.a` is in `libc6-dev`, already needed to link at all |
| chaconlib | every library and `chacon::cli` | fetched by `FetchContent` at `FRODOCK_CHACONLIB_TAG`, not installed by hand |

## Build options

| Option | Default | Effect |
|---|---|---|
| `FRODOCK_MPI` | `OFF` | Also builds `frodock_mpi_gcc` and `frodockgrid_mpi_gcc`, and the MPI variants of `libfrodock` and `libprotprot`, defining `MPI_RELEASE` as the old `Release_MPI_*` configurations did |
| `FRODOCK_INTEL` | `OFF` | Builds with `icpx` and MKL and drops the `_gcc` suffix (`bin/frodock`, not `bin/frodock_gcc`). `libbessel` is compiled with `-fp-model=precise`; without it icpx gets the Legendre functions wrong and `frodock` returns wrong poses. The compiler picked before `project()` is checked again after it, so `FRODOCK_INTEL=ON` alongside a non-Intel `-DCMAKE_CXX_COMPILER` stops at configure time instead of applying Intel flags to a g++ compile |
| `FRODOCK_USE_ENV_FLAGS` | `OFF` | With `OFF` the build unsets `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` before `project()`, which is the only point where that still has an effect. **Conda hazard:** an active conda environment exports `-march=nocona` and `-rpath ...` without the user intending to change the build, and a flag like `-march=native` changes numerical output. Environment flags are used only when asked for, here or through the wrapper's `--env-flags` / `--extra-cxxflags` |
| `FRODOCK_CHACONLIB_TAG` | `f0ca4f4` | The chaconlib commit the build fetches |

Static libraries are written to `<build>/lib`; the programs go to `bin/`, with the
names they have always had.

## Other flavors

Intel oneAPI:

```bash
cmake -S . -B build-intel -DFRODOCK_INTEL=ON
cmake --build build-intel -j
```

Tested on 2026-12-23 with icpx 2026.2.1 and MKL 2026.2 (sequential build; the MPI
products were not tried). Against g++ on the golden cases, maps agree to about
4e-5, poses keep their rank and written coordinates to 0.002 A. A few scores can
move by up to 4 percent with the pose unchanged (3 of 34 by more than 0.3 on
1WEJ): SOAP and Tobi energies are read from distance bins, so a pair sitting on a
bin edge changes bin with rounding, and `g++ -ffast-math` gives the same jump. The
hashes in `tests/golden` are for g++ and do not match an Intel build.

MPI:

```bash
cmake -S . -B build-mpi -DFRODOCK_MPI=ON
cmake --build build-mpi -j
```

## Tests

There is no `ctest` wiring; the gate is the golden harness:

```bash
tests/golden/check.sh
```

It runs ten cases through the real chain with the binaries in `bin/` and hashes
every file each program writes plus every transcript it prints: 301 recorded lines
in `tests/golden/reference/hashes.txt`, of which a gcc build compares 246 because
`frodrugview` is only built by the Intel flavor. The full set takes about 81 s
single core. The hashes depend on FFTW: the reference matches 3.3.11, so with
another `libfftw3f` on the system put the matching one in `LD_LIBRARY_PATH`.
`tests/golden/README.md` lists the cases and their limits.

The full shipped pipeline, sequential (the scripts default to MPI; this overrides
that without editing them):

```bash
sed 's/^mpi="_mpi"/mpi=""/' test_1MLC/run_test_1MLC.sh | bash   # ~30-40 min
sed 's/^mpi="_mpi"/mpi=""/' test_1WEJ/run_test_1WEJ.sh | bash
```

`run_frodock.sh <receptor.pdb> <ligand.pdb> [nproc]` runs the same pipeline for
your own inputs.

## Build notes

### glibc note (`_FORTIFY_SOURCE`)

This build never adds `-U_FORTIFY_SOURCE`.
Every module is compiled with exactly the flags its old Eclipse `subdir.mk`
used, which means `libpdb` is the one pdb library built *with* glibc's
fortified string checks - as it always was, and as it is safe to be now. Two
independent one-byte overflows used to make that abort on glibc >= 2.35, and
both are fixed in the source, which since the split lives in chaconlib:

* The `Element` constructor (chaconlib `src/libpdb/include/Atomo.h`, run from
  the static table in `Atomo.cpp`) copied 2-character element symbols such as
  `"CA"` plus their NUL into the 2-byte `Element::sym`, aborting `frodock`,
  `frodockgrid` and `pdb2vol` during static init, before `main`. `Element::sym`
  is now `char[3]`, which also removes the latent `strcmp` read-overrun in the
  `getElement(char sym[3])` overload. `sizeof(Element)` stays 60 and no field
  offset moves.
* `aa_iupac2pqr()` copied 5-character literals into the 5-byte `atom_name` of
  chaconlib's `src/libpdb/include/ResIni.h`, at five places in `ResIni.cpp`
  inside `aa_iupac2pqr()` and `change_H_names()`. It is reached from
  `Macromolecule::createELE`, i.e. from `frodockgrid -m 1`, which is stage 2 of
  `test_1MLC/run_test_1MLC.sh` and of `run_frodock.sh`. `atom_name` is now
  `char[6]`; `sizeof(t_aa_atom_p)` stays 80 and `offsetof(charge)` stays 8.

To re-check either without a full build, take that file's line from
`compile_commands.json` and swap `-U_FORTIFY_SOURCE` for
`-D_FORTIFY_SOURCE=3`. Note that gcc folds a constant-source `strcpy` into
`__memcpy_chk`, so the diagnostic reads `-Wstringop-overflow:
__builtin___memcpy_chk writing 6 bytes into a region of size 5` and the runtime
symbol is `__memcpy_chk` -> `__chk_fail`, **not** `__strcpy_chk`.

### Output equivalence

The `test_1MLC` pipeline under this build is byte-identical
to the old Eclipse makefile build **with `-U_FORTIFY_SOURCE` applied to
`libpdb`** (`dock.dat` md5 `f6541388977d10c4096cd2f99220a397`, all 20 run
outputs matching). The qualifier matters: a *pristine* old Eclipse build
cannot produce that reference at all on a modern system, because its own
`libpdb/Release_gcc` is fortified and dies at startup - the `test_1MLC/grid1.log`
left behind by such a build is just `*** buffer overflow detected ***`. So this
is equivalence to the old build's arithmetic, not to the old build's ability to
run.

### Undocumented `frodockgrid --nc` value

`frodockgrid --nc` selects the hydrogen-naming convention. Its help text lists
only `0: iupac (default)` and `1: pdb`, but the parser also accepts **`--nc 2`**,
which sets `conv=sybil` (`select_name_convention()` in
`src/frodockgrid/frodockgrid.cpp`); that value flows through
`init_aminoacids()` into `change_H_names(sybil)` (chaconlib
`src/libpdb/ResIni.cpp`), i.e. it selects Sybil atom naming rather than the iupac
or pdb convention. Any value other than 0/1/2 falls back to `pdb` with a warning.
The behaviour is unchanged and `--nc 2` is not rejected - it is simply not
advertised by `--help`.

### `--fp 3` (Sybil) is rejected

The sibling option `--fp` selects the force-field parameters, and its help text
lists `3 Sybil`. Both `frodock` and `frodockgrid` now stop with an error on that
value instead of crashing: the Sybil residue definitions in chaconlib assign atom
types up to 66 while `atom_types_Sybil` has 45 entries, so the lookup ran out of
bounds and dereferenced a null `Element`. Values 0, 1 and 2 are unchanged, and so
is `--nc 2` above, which is a naming convention and does not read that table.

## USAGE
The docking process will be carried out in four consecutive steps:

1. Check PDB input files
2. Potential maps generation
3. Perform the exhaustive docking search
4. Clustering and visualization of predictions.

### STEP 1. Check PDB input files

The input coordinates of both ligand and receptor proteins should conform to PDB format. Be aware of missing atoms, alternative conformations, bad place atoms and a long etc. that can eventually jeopardize your results. Please, use your favorite PDB checker to anticipate and fix any PDB error!

### STEP 2. Potential maps generation

All necessary potential maps must be pre-computed using FRODOCKGRID. Although vdw and electrostatics maps could be computed on the fly during the docking search, it is recommendable to create the maps beforehand in order to visualize them and check that they are consistent with the original structure. Here are the commands to generate the vdw, electrostatic, desolvation maps (receptor and ligand) in the illustrative example HyHel-5/lysozyme docking case.
```
> ../bin/frodockgrid 3hfl_fv.pdb -o 3hfl_fv_W.ccp4
> ../bin/frodockgrid 3hfl_fv.pdb -o 3hfl_fv_E.ccp4 -m 1
> ../bin/frodockgrid 3hfl_fv.pdb -o 3hfl_fv_DS.ccp4 -m 3
> ../bin/frodockgrid 3hfl_ly2.pdb -o 3hfl_ly2_DS.ccp4 -m 3
```
The receptor (3hfl_fv.pdb) and the ligand (3hfl_ly_ref.pdb) coordinates were extracted from 3hfl pdb entry of the Protein Data Bank. The ligand molecule was rotated randomly (3hfl_ly2.pdb, red on the left)to avoid pre-aligment situations.

<table border="0" cellspacing="2" cellpadding="0" align="center">
<tbody>
<tr>
<td><img title="Initial Structures" src="assets/initial_low_web.jpg" width="243" height="144" border="0" /></td>
<td align="center"> &rarr; FRODOCK &rarr;</td>
<td><img title="Experimental Solution" src="assets/dock_low_web.jpg" width="239" height="142" border="0" /></td>
</tr>
</tbody>
</table>

You can check the appearance of the generated receptor potential maps with a viewer that supports ccp4 or situs. As an example, next it is shown from left to right and from top to bottom: the receptor structure, van der Waals, electrostatic, and desolvation maps. All of them were represented in the same pose using blue color for negative and red for positive potentials. For better display arbitrary visualization thresholds were used.</p>
<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
<td><img title="Receptor" src="assets/rec_low_web.jpg" border="0" /></td>
<td><img title="Receptor vdW map" src="assets/rec_vdw_low_web.jpg" border="0" /></td>
<td><img title="Receptor Electrostatic map" src="assets/rec_elecr_low_web.jpg" border="0" /></td>
<td><img title="Receptor Desolvation map" src="assets/rec_desol_low_web.jpg" border="0" /></td>
</tr>
<tr>
<td><img title="Ligand" src="assets/lig_low_web.jpg" border="0" /></td>
<td></td>
<td></td>
<td><img title="Ligand Desolvation map" src="assets/lig_desol_low_web.jpg" border="0" /></td>
</tr>  
</tbody>
</table>

### STEP 3. Perform the exhaustive docking search

Once the potential maps are generated, you are ready to perform the docking. To this end, use the following command including all the potentials (van der Waals, Electrostatic and desolvation):
```
> ../bin/frodock 3hfl_fv_ASA.pdb 3hfl_ly2_ASA.pdb -w 3hfl_fv_W.ccp4 -e 3hfl_fv_E.ccp4 --th 10 -d 3hfl_fv_DS.ccp4,3hfl_ly2_DS.ccp4 -o dock.dat
Reading receptor PDB
        * Receptor accessibility read from receptor PDB. 
                  Checking ASA in Occupancy column...
                - Ok. Occupancy column seems to show ASA values
        * Creating Accessibility map from receptor PDB...
        * Accessibility map created from receptor PDB
        * OK

Receptor VDW map information:
        * Receptor VDW map read from file
        * Map origin: -33.141129 -39.668289 -12.076756
        * Map size: 89 81 75

Receptor electrostatic map information:
        * Receptor electrostatic map read from file
        * Map modification. Threshold applied: 10.000000
        * Map origin: -33.141129 -39.668289 -12.076756
        * Map size: 89 81 75

Receptor desolvation map information:
        * Receptor electrostatic map read from file
        * Map origin: -24.141129 -30.668287 -3.076756
        * Map size: 71 63 57
        * Extra potential receptor maps
        *Number of read potentials: 0

Reading ligand pdb
        * Ligand center: 229.958908 23.243317 49.012619
        * Ligand accesilibility read from Ligand PDB. 
                  Checking ASA in Occupancy column...
                - Ok. Occupancy column seems to show ASA values
        * Ligand desolvation map read from file

Spherical radius
        * Receptor vdw radius in amstrongs: 71.000000 (71 spherical layers)
        * Ligand radius in amstrongs: 28.025059 (29 spherical layers)
        * Ligand electrostatic radius in amstrongs: 28.025059 (29 spherical layers)
        * Ligand accesibility radius in amstrongs: 28.025059 (29 spherical layers)
        * Ligand desolvation radius in amstrongs: 33.025059 (34 spherical layers)
        * Maximum ligand desolvation radius in amstrongs: 33.025059 (34 spherical layers)

Precomputation of spherical representation of ligand

Precomputation Fixed time: 43.110000 s
Determination of translational points to explore
        * Mask created
        * Number of points to explore: 18996 

Translational search init...
        * Translational search finished
        * Number of solutions: 69464    
```       
        
dock.dat is a binary file that stores all the docking solutions (ligand orientations and positions). 
Note for advanced users: The van der Waals potential term cannot be disabled; if it is not given as input it will be automatically computed. To avoid the electrostatic potential −−E option must be set to 0.0.

[!NOTE] MPI version works in the same way as the sequential version but it is possible to split the translational search in as many parallel processes as you have, speeding the docking considerably. The MPI programs are built with `-DFRODOCK_MPI=ON` and go to the same `bin/` as the sequential ones, as `frodock_mpi_gcc` (unsuffixed with `-DFRODOCK_INTEL=ON`). The command for 6 processes is:
```
> mpirun -np 6 ../bin/frodock_mpi_gcc 3hfl_fv_ASA.pdb 1lza_ly2_ASA.pdb -w 3hfl_fv_W.ccp4 -e 3hfl_fv_E.ccp4 --th 10 -d 3hfl_fv_DS.ccp4,1lza_ly2_DS.ccp4 -o dock2_mpi.dat
```
[!CAUTION] The frodock_mpi requires dynamic links to a set MPI and system libraries. If the frodock_mpi you built does not work correctly with your MPI installation, check what libraries are needed (linux:>ldd ../bin/frodock_mpi_gcc) and what are included LD_LIBRARY_PATH (sometimes case a symbolic link can solve this problem). Build the code against your own MPI rather than reusing binaries from another machine.

### STEP 4. Clustering and visualization of predictions 

Once the docking process has been performed it is possible to sort and cluster the solutions by:
```
../bin/frodockcluster dock.dat 3hfl_ly2.pdb --nc 100 -o clust_dock.dat
Sort process...
Maximum correlation: 1299.208740
Clustering process...      
```
This way a new solution file containing only 100 solutions is created. Each of these solutions represents the best element of the first 100 clusters created. The RMSD default value used in the clusterization is 5Å.

To visualize the 10 first solutions:
```
> ../bin/frodockview clust_dock.dat -r 1-10</div>
1  86.00  158.32  201.22    19.36    6.83   55.42    1359.015259
2 244.84   55.47  123.03    13.36    2.83   51.42    1340.471680
3 194.98   99.53  265.77    -6.64   14.83    9.42    1331.359131
4 314.93   81.77  144.80     5.36    2.83   51.42    1314.301514
5 307.26  142.28   57.47     7.36    6.83   51.42    1297.874390
6 350.57   90.12  270.98    -0.64   20.83   15.42    1283.359741
7 243.61   82.73   26.85    11.36    2.83   57.42    1268.607544
8 312.64  125.93   92.45     5.36   10.83   49.42    1267.174683
9 273.09  101.75   35.90     3.36    4.83   55.42    1237.752808
10 149.5  105.01  199.2     -0.64   18.83   11.42    1225.663574
```
Each line has the format: rank Euler1 Euler2 Euler3 posX posY PosZ correlation, where rank indicates the position of the solution, {Euler1,Euler2,Euler3} are the Euler angle rotation (in ZYZ convention) and {posX ,posY ,PosZ} is the X,Y,Z localization respect the center of mass of the ligand pdb (only C-alpha are used to center). Finally, the correlation is the absolute energy score obtained.

To generate the 3D coordinates of the predicted solutions:
```
../bin/frodockview clust_dock.dat -r 1-5 -p 3hfl_ly2.pdb
1  86.00  158.32  201.22    19.36    6.83   55.42   1359.01 => 3hfl_ly2_1.pdb
2 244.84   55.47  123.03    13.36    2.83   51.42   1340.47 => 3hfl_ly2_2.pdb
3 194.98   99.53  265.77    -6.64   14.83    9.42    1331.35 => 3hfl_ly2_3.pdb
4 314.93   81.77  144.80     5.36    2.83   51.42    1314.30 => 3hfl_ly2_4.pdb
5 307.26  142.28   57.47     7.36    6.83   51.42    1297.87 => 3hfl_ly2_5.pdb 
```
In this case, the first prediction (3hfl_ly2_3.pdb) is shown to be very similar to the real solution (3hfl_ly2_ref.pdb).
<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
<td align="center"><img title="Final docked structures" src="assets/rec_lig_pred_web.jpg" width="291" height="197" /></td>
</tr>
</tbody>
</table>
You could employ an unbound ligand structure (PDB entry 1lza), despite presenting some challenging conformational changes frodock still gets the correct solution within top solutions.  

### HOW TO ADD CONSTRAINTS TO THE DOCKING?

The docking search can be constrained in two different ways.

#### Known amino acids involved in the interaction:

After the docking is done, frodockonstraits tool can discriminate/filter FRODOCK solutions that fulfill known distance conditions between ligand and receptor amino acids in the interface.  The distance constraints are stored in an input text file like this:         
```
RECEPT______LIGAND_____DIST 
-----------------------------------------
101          67        5.0
```
Using this file (constrainst.txt)  the command will be:
```
../bin/frodockonstraints clust_dock2.dat 3hfl_fv.pdb 1lza_ly2.pdb constraints.txt -o clust_dock2_C.dat
```
This will create a file (clust_dock2_C.dat) with solutions that show at least a pair of atoms (no hydrogens) from receptor amino acid 101 and ligand amino acid 67 with a distance shorter than 5.0 Å.

The constraint file can contain many conditions, one per line. To keep a solution, all conditions must be fulfilled.  For example, this file:
```
RECEPT______LIGAND_____DIST
-----------------------------------------
101          67        5.0
102         -1        10.0
-1           68       10.0
```
contains three conditions. The first implies that at least one atom pair from receptor amino acid 101 and ligand amino acid 67 must be closer than 5.0 Å. The second condition states that at least one atom from receptor amino acid 101 must be less than 10 Å of any atom from the ligand. The third states that at least one atom from ligand amino acid 68 must be less than 10 Å of any atom from the receptor. The three conditions must be fulfilled to keep a solution.

#### Known receptor binding site:

FRODOCK can also limit the translational exploration of the ligand location to a small region around a given position. This will be useful when the approximate position of the ligand can be predicted. The option “−−around X,Y,Z” determines the 3D position central point of the desired translational exploration, and option -th specifies the extension in amstrons.  Here is an example:
```
../bin/frodock 3hfl_fv_ASA.pdb 1lza_ly2_ASA.pdb -w 3hfl_fv_W.ccp4 -e 3hfl_fv_E.ccp4 --th 10 -d 3hfl_fv_DS.ccp4,1lza_ly2_DS.ccp4 -o dock_C.dat --around 20.0,6.0,54.0
../bin/frodockcluster dock_C.dat 1lza_ly2.pdb --nc 100 -d 5.0 -o clust_dock_C.dat
../bin/frodockview clust_dock_C.dat -r 11 -p 1lza_ly2.pdb
```
This restriction accelerates the docking search avoiding false predictions where the ligand is far from the receptor binding site.
