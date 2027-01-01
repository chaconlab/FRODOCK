# Case table for check.sh.  Sourced, not executed.
#
# Each entry of GOLDEN_CASES is  "name|inputs|summary"  or
#                                "name|inputs|summary|tool".
#   name    : also the function name suffix and the run-directory basename
#   inputs  : space separated files copied into the run directory before the
#             case runs.  A leading '/' means an absolute path (used for the
#             points files under tests/golden/data), anything else is relative
#             to the repository root.
#   summary : one line for --list and for README.md
#   tool    : optional.  A program only some builds produce; the case is skipped
#             when the build directory does not hold it (frodrugview).
#
# The case itself is the function case_<name>.  check.sh runs it with $PWD set
# to the run directory, and every file that directory holds afterwards is
# hashed, staged inputs included, so a tool that rewrites one of its own inputs
# (frodockgrid -m 3 writes <pdb>_ASA.pdb next to the PDB it read) is covered.
#
# Inside a case, `step TAG argv...` runs one program, keeps its combined
# stdout+stderr in _log/TAG.log and appends its exit status to _log/_steps.tsv.
# Both files are hashed, so a changed message or a changed exit status fails the
# gate the same way a changed map does.
#
# $FRODOCK_BIN is the directory holding the binaries under test and
# $FRODOCK_SOAP the SOAP potential passed to `frodock -s`.
#
# Why the docking cases are small
# -------------------------------
# The shipped test scripts run the full mask-derived translational search: 31070
# points, ~15 minutes single core.  Every point costs the same spherical-harmonic
# correlation, so shrinking the search costs runtime and nothing else, as long as
# the *scoring* pipeline stays intact.  Two knobs do that without touching the
# code paths under test:
#
#   -P pointsNNN.txt   explicit translational point list (125 points, ~2 s)
#   --st N             coarser translational step on the default mask path
#
# `--nt` is deliberately not used: it is the limited-solution-list option that
# commit d26e01b had to fix for a crash, and a golden case must not lean on a
# knob whose own behaviour is in question.

GOLDEN_CASES=(
  "grid_modes|test_1MLC/1MLC_l_u.pdb|frodockgrid map types -m 0 vdw, -m 1 electrostatic, -m 2 charge projection, -m 4 hydrophobic projection, at the default 1.0 A voxel"

  "grid_desolv|test_1MLC/1MLC_l_u.pdb|frodockgrid -m 3 desolvation map plus the <pdb>_ASA.pdb side output, default 1.0 A voxel; the only case that reaches the SAS/Mersenne code"

  "dock_1mlc|test_1MLC/1MLC_r_u.pdb test_1MLC/1MLC_l_u.pdb test_1MLC/1MLC_l_b.pdb test_1MLC/consts.txt $GOLDEN/data/points_1mlc.txt|whole chain on 1MLC: 4 grids, frodock -P, frodockcluster, frodockview listing, pose coordinates, frodockonstraints, filtered poses"

  "dock_1wej|test_1WEJ/1WEJ_r_u.pdb test_1WEJ/1WEJ_l_u.pdb test_1WEJ/1WEJ_l_u_fitted.pdb test_1WEJ/consts.txt $GOLDEN/data/points_1wej.txt|same chain on the 1WEJ antigen-antibody pair, which has no receptor _ASA.pdb shipped and therefore exercises the one frodockgrid -m 3 generates"

  "dock_mask|test_1MLC/1MLC_r_u.pdb test_1MLC/1MLC_l_u.pdb|default search-space path: Mask construction and find_points with --st 10, then the same search narrowed by --around, both of which -P bypasses entirely"

  "check_1wej|test_1WEJ/1WEJ_r_b.pdb test_1WEJ/1WEJ_r_u.pdb test_1WEJ/1WEJ_l_b.pdb test_1WEJ/1WEJ_l_u.pdb test_1WEJ/1WEJ_l_u_fitted.pdb $GOLDEN/data/1WEJ_r_ub.kpairs $GOLDEN/data/1WEJ_l_ub.kpairs $GOLDEN/data/points_1wej_wide.txt|frodockcheck bound-versus-unbound CAPRI evaluation on 1WEJ, fed by a real dock run, plus the missing-kpairs, missing-solutions and bad-argument paths"

  "rmsd_1mlc|test_1MLC/1MLC_l_b.pdb test_1MLC/1MLC_l_u.pdb|rmsd superposition of the 1MLC ligand bound versus unbound: plain, backbone with output, CA, Gaussian-weighted with distance profiles, and the missing-file and bad-flag paths"

  "pdbtool_1mlc|test_1MLC/1MLC_l_u.pdb|the pdb/ tool: CA and backbone filters, rigid-body transform with Euler conventions, chain and residue-range selection, renumbering, and the missing-file and bad-argument paths"

  "pdb2vol_1mlc|test_1MLC/1MLC_l_u.pdb|pdb2vol all three filter methods (Gaussian expansion, Fourier filter, kernel convolution) plus form-factor weights, and the missing-file, bad-option and under-sampled-grid paths"

  "drugview_1wej|test_1WEJ/1WEJ_r_b.pdb test_1WEJ/1WEJ_r_u.pdb test_1WEJ/1WEJ_l_b.pdb test_1WEJ/1WEJ_l_u.pdb test_1WEJ/1WEJ_l_u_fitted.pdb $GOLDEN/data/1WEJ_r_ub.kpairs $GOLDEN/data/1WEJ_l_ub.kpairs $GOLDEN/data/points_1wej_wide.txt|frodrugview on an evaluated solution file built by frodockcheck: listing, pose writing with reference RMSD, --size, and the range and option error paths|frodrugview"
)

# A step that makes a program fail through its command line parser has to invoke
# it through PATH rather than by "$FRODOCK_BIN/name": TCLAP echoes argv[0] in the
# usage block it prints and re-wraps that block around the length of the string,
# so an absolute path there ties the transcript to where the build happens to
# live.  mask_paths in normalize.awk removes the path token but cannot undo the
# re-wrapping of the lines after it.  `env PATH=...` leaves argv[0] as the bare
# program name, which is the same in every checkout.
run_bad_flag() { # $1 = tag, $2 = program, rest = arguments
  local tag=$1 prog=$2
  shift 2
  step "$tag" env PATH="$FRODOCK_BIN:$PATH" "$prog" "$@"
}

# frodockgrid exits 0 for -m {0,1,2,4} in these hashes, because the reference
# was re-recorded from a build of src/.  The tracked bin/frodockgrid_gcc still
# exits 1 there: commit 271be42 "Return 0 from frodockgrid on success" fixed the
# source and the shipped binary predates it.  Exit statuses are hashed, so
# `check.sh -b bin` fails on these ten rows by design.  See README.md.
GRID_GS=2   # voxel size for the maps the docking cases generate, see README.md

case_grid_modes() {
  step m0_vdw        "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_W.mrc
  step m1_elec       "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_E.mrc -m 1 -t A
  step m2_chargeproj "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_CH.mrc -m 2
  step m4_hydrophob  "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_HP.mrc -m 4
}

case_grid_desolv() {
  step m3_desolv "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_DS.mrc -m 3
}

# One case holds the whole chain so the maps are produced by the same run that
# consumes them, exactly as run_test_1MLC.sh does: stages 1-4 are frodockgrid,
# stage 5 frodock, 6 frodockcluster, 7-8 frodockview, 9 frodockonstraints,
# 10 frodockview again.  Stage 3 also writes 1MLC_r_u_ASA.pdb, which is what
# stage 5 reads as the receptor input.
run_dock_chain() { # $1 = base name, $2 = points file, $3 = bound/reference ligand
  local b=$1 pts=$2 ref=$3
  step s1_grid_vdw   "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_W.mrc --gs $GRID_GS
  step s2_grid_elec  "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_E.mrc -m 1 -t A --gs $GRID_GS
  step s3_grid_desolv "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_DS.mrc -m 3 --gs $GRID_GS
  step s4_grid_ligand "$FRODOCK_BIN/frodockgrid_gcc" "$b"_l_u.pdb -o "$b"_l_u_DS.mrc -m 3 --gs $GRID_GS
  step s5_dock       "$FRODOCK_BIN/frodock_gcc" "$b"_r_u_ASA.pdb "$b"_l_u_ASA.pdb \
                       -w "$b"_r_u_W.mrc -e "$b"_r_u_E.mrc --th 10 \
                       -d "$b"_r_u_DS.mrc,"$b"_l_u_DS.mrc -t A -o dock.dat \
                       -s "$FRODOCK_SOAP" -P "$pts"
  step s6_cluster    "$FRODOCK_BIN/frodockcluster_gcc" dock.dat "$b"_l_u.pdb --nc 100 -o clust_dock.dat
  step s7_view_list  "$FRODOCK_BIN/frodockview_gcc" clust_dock.dat -r 1-20
  step s8_view_poses "$FRODOCK_BIN/frodockview_gcc" clust_dock.dat -r 1-10 -p "$b"_l_u.pdb -f "$ref"
  step s9_onstraints "$FRODOCK_BIN/frodockonstraints_gcc" clust_dock.dat "$b"_r_u.pdb "$b"_l_u.pdb consts.txt -o clust_dock_filt.dat
  # stage 10 of the shipped scripts filters against a copy of the ligand
  cp "$b"_l_u.pdb filt.pdb
  step s10_view_filt "$FRODOCK_BIN/frodockview_gcc" clust_dock_filt.dat -p filt.pdb -f "$ref"
}

case_dock_1mlc() {
  run_dock_chain 1MLC points_1mlc.txt 1MLC_l_b.pdb
}

case_dock_1wej() {
  run_dock_chain 1WEJ points_1wej.txt 1WEJ_l_u_fitted.pdb
}

# Grids plus one short dock run for the three programs that consume a solution
# file.  Kept separate from run_dock_chain because the 125-point 2 A lattice of
# points_1wej.txt yields *zero* solutions on this complex, and these programs
# need real poses: points_1wej_wide.txt is the same 125 points at 8 A spacing,
# which gives 34 (see tests/golden/data/make_points.py).
#
# It leaves $3 in the run directory, the dock output with the 12-byte ligand
# origin block removed:  int + 7 floats per solution, no origin.  frodock always
# writes the origin, and frodockcheck's --old flavour (and frodrugview, which has
# no other flavour) read the file without it, so the block has to go.  No program
# in the tree emits that flavour, hence the byte surgery here.
run_dock_for_eval() { # $1 = base name, $2 = points file, $3 = stripped solutions
  local b=$1 pts=$2 out=$3
  step s1_grid_vdw    "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_W.mrc --gs $GRID_GS
  step s2_grid_elec   "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_E.mrc -m 1 -t A --gs $GRID_GS
  step s3_grid_desolv "$FRODOCK_BIN/frodockgrid_gcc" "$b"_r_u.pdb -o "$b"_r_u_DS.mrc -m 3 --gs $GRID_GS
  step s4_grid_ligand "$FRODOCK_BIN/frodockgrid_gcc" "$b"_l_u.pdb -o "$b"_l_u_DS.mrc -m 3 --gs $GRID_GS
  step s5_dock        "$FRODOCK_BIN/frodock_gcc" "$b"_r_u_ASA.pdb "$b"_l_u_ASA.pdb \
                        -w "$b"_r_u_W.mrc -e "$b"_r_u_E.mrc --th 10 \
                        -d "$b"_r_u_DS.mrc,"$b"_l_u_DS.mrc -t A -o dock_eval.dat \
                        -s "$FRODOCK_SOAP" -P "$pts"
  { head -c 4 dock_eval.dat; tail -c +17 dock_eval.dat; } >"$out"
}

# frodockcheck: CAPRI-style evaluation of the bound against the unbound form of
# both partners.  1WEJ and not 1MLC because it needs a bound receptor, which
# test_1MLC does not ship, and two .kpairs files, which the repository does not
# ship at all: tests/golden/data/make_kpairs.py derives them from these same
# structures.
#
# -f is load-bearing, not a preference.  Without it the Fnat columns of the
# output are only written for the solutions that pass the selective test, and
# frodockcheck.cpp:777 never writes them otherwise, so those floats keep
# whatever malloc handed back.  Five runs without -f gave five different files,
# the same columns holding values like 4.7e+22 (a pointer read as a float); with
# -f every solution gets the column and four runs are byte-identical.
case_check_1wej() {
  run_dock_for_eval 1WEJ points_1wej_wide.txt solutions7.bin
  # the real evaluation: 5 of the dock solutions, full Fnat, 11 floats per row
  step s6_check_eval "$FRODOCK_BIN/frodockcheck_gcc" \
       1WEJ_r_b.pdb 1WEJ_r_u.pdb 1WEJ_l_b.pdb 1WEJ_l_u_fitted.pdb 1WEJ \
       --old --solutions solutions7.bin --output tcheck.dat -f -n 5
  # no --solutions: the interface part runs, then the program stops at "Pending '"
  step s7_check_nosol "$FRODOCK_BIN/frodockcheck_gcc" \
       1WEJ_r_b.pdb 1WEJ_r_u.pdb 1WEJ_l_b.pdb 1WEJ_l_u_fitted.pdb 1WEJ
  # missing kpairs prefix, and an unknown option (both before any PDB is read)
  step s8_check_nokpairs "$FRODOCK_BIN/frodockcheck_gcc" \
       1WEJ_r_b.pdb 1WEJ_r_u.pdb 1WEJ_l_b.pdb 1WEJ_l_u_fitted.pdb NOSUCH
  run_bad_flag s9_check_badarg frodockcheck_gcc \
       1WEJ_r_b.pdb 1WEJ_r_u.pdb 1WEJ_l_b.pdb 1WEJ_l_u_fitted.pdb 1WEJ --bogus
}

# rmsd: superposition of two models of the same molecule, here the 1MLC ligand in
# its bound and unbound forms (1.26 A apart over all atoms).
case_rmsd_1mlc() {
  step r1_plain   "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb
  step r2_bb      "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb --bb -o moved_bb.pdb
  step r3_calpha  "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb --calpha
  # -g needs the output file to superpose onto, and --dist then writes the
  # before/after profile against it
  step r4_gauss   "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb \
                    --noH -g -C 10 -o moved_g.pdb --dist
  step r5_offset  "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb --res_offset 2 --bb
  step r6_missing "$FRODOCK_BIN/rmsd_gcc" nosuch.pdb 1MLC_l_u.pdb
  run_bad_flag r7_badflag rmsd_gcc 1MLC_l_b.pdb 1MLC_l_u.pdb --bogus
  step r8_noaln   "$FRODOCK_BIN/rmsd_gcc" 1MLC_l_b.pdb 1MLC_l_u.pdb -a nosuch.aln
}

# pdbtool (src/pdb/pdb.cpp, the old pdbtool_gcc).  All eight positional
# arguments are required, so every call spells out the three Euler angles and the
# three offsets even when they stay at zero.
#
# --dihedral is deliberately absent.  It writes <input>.ss with four side-chain
# chi columns taken past the end of what all_dihedrals filled in
# (src/pdb/pdb.cpp:410 reads di[dangi+3..6] for every residue), and those floats
# come out as heap addresses: two runs of the same input differed on 111 of the
# 130 lines.  Nothing that hashes that file can tell a refactor from a different
# malloc, so the option is left uncovered rather than normalised into a lie.
case_pdbtool_1mlc() {
  local Z="0 0 0 0 0 0"
  step p1_ca     "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb ca.pdb $Z --ca
  step p2_bck    "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb bck.pdb $Z --bck --hyd --rnumb -n
  step p3_rot    "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb rot.pdb 30 40 50 10 20 30
  # -r keeps the molecule where it is instead of returning it to its own centre,
  # and --Ec 2 picks the y-convention for the same angles
  step p4_rotrel "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb rotrel.pdb 30 40 50 0 0 0 -r --Ec 2
  step p5_chain  "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb chain_A.pdb $Z --selchain A
  step p6_nochain "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb chain_Z.pdb $Z --selchain Z
  # -s also writes the fixed-name cadena.pdb next to the requested output
  step p7_range  "$FRODOCK_BIN/pdbtool_gcc" 1MLC_l_u.pdb range.pdb $Z -s 10-20
  step p8_missing "$FRODOCK_BIN/pdbtool_gcc" nosuch.pdb no.pdb $Z
  run_bad_flag p9_badarg pdbtool_gcc 1MLC_l_u.pdb no.pdb $Z --bogus
}

# pdb2vol: PDB to density map.  The three filter methods are three different
# code paths (real-space Gaussian expansion, padded Fourier filter, kernel
# convolution), so all three run.  15 A resolution at a 2.5 A voxel keeps the
# maps small; the whole case is under two seconds.
case_pdb2vol_1mlc() {
  step v1_kernel  "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb kernel.mrc 15 2.5
  step v2_gauss   "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb gauss.mrc 15 2.5 -f 0
  step v3_fourier "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb fourier.mrc 15 2.5 -f 1
  # form factor weights are on by default; --noBFW takes the other branch of the
  # fillVolume call inside the Fourier path
  step v4_nobfw   "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb nobfw.mrc 15 2.5 -f 1 --noBFW
  step v5_sigma   "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb sigma.mrc 15 2.5 --sf 2
  # under-sampled grid: the program prints the minimum sampling and exits 0
  step v6_undersample "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb thin.mrc 3 2.5
  step v7_missing "$FRODOCK_BIN/pdb2vol_gcc" nosuch.pdb no.mrc 15 2.5
  run_bad_flag v8_badopt pdb2vol_gcc 1MLC_l_u.pdb no.mrc 15 2.5 --bogus
  step v9_badsf   "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb no.mrc 15 2.5 --sf -1
  step v10_badres "$FRODOCK_BIN/pdb2vol_gcc" 1MLC_l_u.pdb no.mrc 0 2.5
}

# frodrugview reads the FRODRUG solution format: int + 11 floats per solution
# with no ligand-origin block, which is what frodockcheck --old writes.  The
# build only declares this program under FRODOCK_INTEL (src/CMakeLists.txt), so
# the case is gated on the binary; see README.md for the gcc build line.
#
# Note what the pose reconstruction does: for an --evaluated file frodrugview
# takes buffer[1..3] as the Euler angles and buffer[4..6] as the offset
# (src/frodrugview/frodrugview.cpp:120-122) while the same record is printed with
# buffer[0..2] as the angles.  The written poses are therefore rotated about the
# wrong angles and the reference RMSDs are in the hundreds of angstrom.  That is
# current behaviour, recorded here as-is; it is not a golden artefact.
case_drugview_1wej() {
  run_dock_for_eval 1WEJ points_1wej_wide.txt solutions7.bin
  step s6_check_eval "$FRODOCK_BIN/frodockcheck_gcc" \
       1WEJ_r_b.pdb 1WEJ_r_u.pdb 1WEJ_l_b.pdb 1WEJ_l_u_fitted.pdb 1WEJ \
       --old --solutions solutions7.bin --output evaluated.bin -f -n 5
  # -d disables pose creation: the listing alone
  step s7_view_list "$FRODOCK_BIN/frodrugview" evaluated.bin --evaluated -d -r 1-3
  # -p plus -f is what actually writes poses; -p alone is overridden to no-creation
  step s8_view_poses "$FRODOCK_BIN/frodrugview" evaluated.bin --evaluated -r 1-2 \
                       -p 1WEJ_l_u.pdb -f 1WEJ_l_b.pdb
  step s9_size "$FRODOCK_BIN/frodrugview" evaluated.bin --size
  step s10_ref_without_pdb "$FRODOCK_BIN/frodrugview" evaluated.bin --evaluated -f 1WEJ_l_b.pdb
  step s11_range_out "$FRODOCK_BIN/frodrugview" evaluated.bin --evaluated -r 99
  run_bad_flag s12_badarg frodrugview evaluated.bin --bogus
}

case_dock_mask() {
  step s1_grid_vdw    "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_r_u.pdb -o 1MLC_r_u_W.mrc --gs $GRID_GS
  step s2_grid_elec   "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_r_u.pdb -o 1MLC_r_u_E.mrc -m 1 -t A --gs $GRID_GS
  step s3_grid_desolv "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_r_u.pdb -o 1MLC_r_u_DS.mrc -m 3 --gs $GRID_GS
  step s4_grid_ligand "$FRODOCK_BIN/frodockgrid_gcc" 1MLC_l_u.pdb -o 1MLC_l_u_DS.mrc -m 3 --gs $GRID_GS
  # default path: Mask built from the ligand, points found on a 10 A lattice
  step s5_dock_mask   "$FRODOCK_BIN/frodock_gcc" 1MLC_r_u_ASA.pdb 1MLC_l_u_ASA.pdb \
                        -w 1MLC_r_u_W.mrc -e 1MLC_r_u_E.mrc --th 10 \
                        -d 1MLC_r_u_DS.mrc,1MLC_l_u_DS.mrc -t A -o dock_mask.dat \
                        -s "$FRODOCK_SOAP" --st 10
  # same search narrowed to a sphere by Mask::around, the --around branch
  step s6_dock_around "$FRODOCK_BIN/frodock_gcc" 1MLC_r_u_ASA.pdb 1MLC_l_u_ASA.pdb \
                        -w 1MLC_r_u_W.mrc -e 1MLC_r_u_E.mrc --th 10 \
                        -d 1MLC_r_u_DS.mrc,1MLC_l_u_DS.mrc -t A -o dock_around.dat \
                        -s "$FRODOCK_SOAP" --st 10 --around 29.4,-1.1,70.9
  step s7_cluster     "$FRODOCK_BIN/frodockcluster_gcc" dock_mask.dat 1MLC_l_u.pdb --nc 100 -o clust_mask.dat
}
