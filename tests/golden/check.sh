#!/usr/bin/env bash
#
# Golden-output check for FRODOCK.
#
# Runs the fixed case set of tests/golden/cases.sh with the tracked binaries and
# prints one line per produced file.  Two builds that produce the same lines are
# output-identical on those cases; that is the gate every refactor step has to
# clear.  See tests/golden/README.md.
#
#   tests/golden/check.sh                      # bin/*_gcc, all cases, compare
#   tests/golden/check.sh -b /path/to/bin      # check another build directory
#   tests/golden/check.sh --case dock_1mlc     # one case (repeatable)
#   tests/golden/check.sh --update             # rewrite reference/hashes.txt
#   tests/golden/check.sh --list               # case table
#   tests/golden/check.sh --keep               # leave the run directories behind
#
# `-b` takes a directory, not one binary: the gate drives nine programs and a
# refactor rebuilds all of them.  The directory must hold frodock_gcc,
# frodockgrid_gcc, frodockcluster_gcc, frodockview_gcc, frodockonstraints_gcc,
# frodockcheck_gcc, rmsd_gcc, pdbtool_gcc and pdb2vol_gcc (or the same names
# without _gcc, as --intel builds them).  frodrugview is the exception: the
# build only produces it for the Intel variant, so the case that drives it is
# skipped when the binary is absent and its reference rows are left out of the
# comparison.  See tests/golden/README.md.
#
set -uo pipefail

FRODOCK_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
GOLDEN="$FRODOCK_ROOT/tests/golden"
REF="$GOLDEN/reference/hashes.txt"

BINDIR="$FRODOCK_ROOT/bin"
WORK="${TMPDIR:-/tmp}/frodock_golden.$$"
UPDATE=0
LIST=0
KEEP=0
SELECTED=()

usage() { sed -n '3,24p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    -b|--bin)   BINDIR=$2; shift 2 ;;
    -o|--out)   WORK=$2; shift 2 ;;
    --case)     SELECTED+=("$2"); shift 2 ;;
    --update)   UPDATE=1; shift ;;
    --list)     LIST=1; shift ;;
    --keep)     KEEP=1; shift ;;
    -h|--help)  usage; exit 0 ;;
    *) printf 'unknown argument: %s\n\n' "$1" >&2; usage >&2; exit 2 ;;
  esac
done

source "$GOLDEN/cases.sh"

# Every program the gate drives.  The five docking-pipeline tools plus the four
# built by every configuration; frodrugview is listed separately because
# src/CMakeLists.txt only declares it under FRODOCK_INTEL, and its target output
# name carries no flavour suffix.
FRODOCK_TOOLS="frodock frodockgrid frodockcluster frodockview frodockonstraints frodockcheck rmsd pdbtool pdb2vol"
FRODOCK_OPTIONAL_TOOLS="frodrugview"

if [ "$LIST" = 1 ]; then
  for c in "${GOLDEN_CASES[@]}"; do
    IFS='|' read -r name _ summary _ <<< "$c"
    printf '%-14s %s\n' "$name" "$summary"
  done
  exit 0
fi

if [ ${#SELECTED[@]} -gt 0 ]; then
  for s in "${SELECTED[@]}"; do
    hit=0
    for c in "${GOLDEN_CASES[@]}"; do [ "${c%%|*}" = "$s" ] && hit=1; done
    [ "$hit" = 1 ] || { printf 'no such case: %s (--list shows the names)\n' "$s" >&2; exit 2; }
  done
  if [ "$UPDATE" = 1 ]; then
    printf '%s\n' '--update needs every case, otherwise it writes a partial reference' >&2
    exit 2
  fi
fi

# ---- binaries under test ---------------------------------------------------
# The Intel build drops the _gcc suffix, so accept whichever name is present.
if   [ -x "$BINDIR/frodock_gcc" ];     then SUFFIX=_gcc
elif [ -x "$BINDIR/frodock" ];         then SUFFIX=
else printf 'no frodock binary in %s (expected %s/frodock_gcc)\n' "$BINDIR" "$BINDIR" >&2; exit 2; fi

for tool in $FRODOCK_TOOLS; do
  [ -x "$BINDIR/$tool$SUFFIX" ] || { printf 'missing %s/%s%s\n' "$BINDIR" "$tool" "$SUFFIX" >&2; exit 2; }
done

# Optional programs: built by only one variant of the tree, so their cases run
# only when the build directory happens to hold them.  A case that names the
# tool in its fourth field is skipped when the tool is missing, and the
# reference rows recorded for it are dropped from the comparison instead of
# failing it.  Skipping is always printed, so a silent loss of coverage is not
# possible from a normal run.
MISSING_OPTIONAL=()
for tool in $FRODOCK_OPTIONAL_TOOLS; do
  if [ ! -x "$BINDIR/$tool" ] && [ ! -x "$BINDIR/$tool$SUFFIX" ]; then
    MISSING_OPTIONAL+=("$tool")
  fi
done

FRODOCK_BIN=$BINDIR
FRODOCK_SOAP="$BINDIR/soap.bin"
[ -f "$FRODOCK_SOAP" ] || FRODOCK_SOAP="$FRODOCK_ROOT/bin/soap.bin"
[ -f "$FRODOCK_SOAP" ] || { printf 'no soap.bin in %s or %s/bin\n' "$BINDIR" "$FRODOCK_ROOT" >&2; exit 2; }
export FRODOCK_BIN FRODOCK_SOAP

mkdir -p "$WORK" || exit 2

# cases.sh calls every program by its _gcc name.  A build without the suffix is
# run through links that carry it, which also keeps argv[0], and so the usage
# text the programs print, the same for both variants.
if [ -z "$SUFFIX" ]; then
  FRODOCK_BIN="$WORK/.bin"
  mkdir -p "$FRODOCK_BIN" || exit 2
  bin_abs=$(cd "$BINDIR" && pwd)
  for tool in $FRODOCK_TOOLS; do ln -sf "$bin_abs/$tool" "$FRODOCK_BIN/${tool}_gcc"; done
  for tool in $FRODOCK_OPTIONAL_TOOLS; do
    [ -x "$BINDIR/$tool" ] && ln -sf "$bin_abs/$tool" "$FRODOCK_BIN/$tool"
  done
fi

# ---- helpers available to the case functions in cases.sh -------------------

# step TAG argv... : run one program in the run directory, keep its combined
# stdout+stderr and record its exit status.  Never aborts the case: a tool that
# starts failing has to show up as a hash difference, not as a missing run.
step() {
  local tag=$1 rc
  shift
  mkdir -p _log
  "$@" >"_log/$tag.log" 2>&1
  rc=$?
  printf '%s\t%s\n' "$tag" "$rc" >>_log/_steps.tsv
  return 0
}

hash_stream() { sha256sum | cut -d' ' -f1; }

# normalised hash of one produced file; $2 selects the normalize.awk branch
hash_file() { # $1 = kind, $2 = path
  awk -v kind="$1" -f "$GOLDEN/normalize.awk" "$2" | hash_stream
}

selected() { # $1 = case name
  local s
  [ ${#SELECTED[@]} -eq 0 ] && return 0
  for s in "${SELECTED[@]}"; do [ "$s" = "$1" ] && return 0; done
  return 1
}

# The fourth field of a case tuple, empty when the case needs no optional tool.
case_requires() { # $1 = "name|inputs|summary|tool"
  local tool
  IFS='|' read -r _ _ _ tool <<< "$1"
  printf '%s' "${tool:-}"
}

run_case() { # $1 = "name|inputs|summary|tool"
  IFS='|' read -r name inputs _ <<< "$1"
  local dir="$WORK/$name" src f rel

  rm -rf "$dir"; mkdir -p "$dir" || return 1
  for src in $inputs; do
    case "$src" in
      /*) : ;;
      *)  src="$FRODOCK_ROOT/$src" ;;
    esac
    [ -f "$src" ] || { printf '%s: missing input %s\n' "$name" "$src" >&2; return 1; }
    cp "$src" "$dir/"
  done

  ( cd "$dir" && "case_$name" )
  local crc=$?

  # one line per step exit status: a changed status must name the step it
  # belongs to, which a hash of _steps.tsv alone would not say
  if [ -f "$dir/_log/_steps.tsv" ]; then
    while IFS=$'\t' read -r tag rc; do
      printf '%s\trc\tstep:%s\t%s\n' "$name" "$tag" "$rc"
    done <"$dir/_log/_steps.tsv"
  else
    printf '%s\trc\tstep:_case_function\tcase_function_died_%s\n' "$name" "$crc"
  fi

  # one line per tool transcript
  for f in "$dir"/_log/*.log; do
    [ -e "$f" ] || continue
    rel=${f#"$dir"/}
    printf '%s\tlog\t%s\t%s\n' "$name" "$rel" "$(hash_file log "$f")"
  done

  # one line per produced or rewritten file, everything outside _log
  while IFS= read -r f; do
    rel=${f#"$dir"/}
    printf '%s\traw\t%s\t%s\n' "$name" "$rel" "$(hash_file raw "$dir/$rel")"
  done < <(cd "$dir" && find . -type f -not -path './_log/*' | sed 's|^\./||' | LC_ALL=C sort)
  return 0
}

CURRENT="$WORK/hashes.txt"
{
  printf '# FRODOCK golden output hashes\n'
  printf '# bindir=%s suffix=%s\n' "$BINDIR" "$SUFFIX"
  for tool in $FRODOCK_TOOLS; do
    printf '# bin_sha256_%s=%s\n' "$tool" "$(hash_stream <"$BINDIR/$tool$SUFFIX")"
  done
  for tool in $FRODOCK_OPTIONAL_TOOLS; do
    path=""
    [ -x "$BINDIR/$tool" ] && path="$BINDIR/$tool"
    [ -x "$BINDIR/$tool$SUFFIX" ] && path="$BINDIR/$tool$SUFFIX"
    [ -n "$path" ] && printf '# bin_sha256_%s=%s\n' "$tool" "$(hash_stream <"$path")"
  done
  printf '# soap_sha256=%s\n' "$(hash_stream <"$FRODOCK_SOAP")"
  printf '# grid_voxel=%s\n' "$GRID_GS"
  printf '# generated=%s (informational, not compared)\n' "$(date -u +%FT%TZ)"
} >"$CURRENT"

failed=0
SKIPPED=()
for c in "${GOLDEN_CASES[@]}"; do
  name=${c%%|*}
  selected "$name" || continue
  req=$(case_requires "$c")
  if [ -n "$req" ]; then
    skip=0
    for m in ${MISSING_OPTIONAL[@]+"${MISSING_OPTIONAL[@]}"}; do [ "$m" = "$req" ] && skip=1; done
    if [ "$skip" = 1 ]; then
      printf 'running %-14s SKIPPED (no %s in %s)\n' "$name" "$req" "$BINDIR" >&2
      SKIPPED+=("$name")
      continue
    fi
  fi
  printf 'running %-14s ' "$name" >&2
  run_case "$c" >>"$CURRENT" || { printf 'STAGED_FAILED\n' >&2; failed=1; continue; }
  printf 'done\n' >&2
done

status=0
if [ "$UPDATE" = 1 ]; then
  mkdir -p "$(dirname "$REF")"
  { grep '^#' "$CURRENT"; grep '^[^#]' "$CURRENT" | LC_ALL=C sort; } >"$REF"
  if [ ${#SKIPPED[@]} -gt 0 ]; then
    printf 'WARNING %s holds no rows for the skipped cases: %s\n' "$REF" "${SKIPPED[*]}" >&2
  fi
  printf 'reference updated: %s\n' "$REF" >&2
elif [ ! -f "$REF" ]; then
  printf 'no reference at %s; run with --update\n' "$REF" >&2; status=1
else
  ref_body="$WORK/ref.body"; cur_body="$WORK/cur.body"
  grep '^[^#]' "$REF" | LC_ALL=C sort >"$ref_body"
  grep '^[^#]' "$CURRENT" | LC_ALL=C sort >"$cur_body"
  if [ ${#SELECTED[@]} -gt 0 ]; then          # compare only the cases that ran
    awk -F'\t' -v names="${SELECTED[*]}" 'BEGIN{split(names,a," "); for(i in a) keep[a[i]]=1} keep[$1]' \
      "$ref_body" >"$ref_body.tmp" && mv "$ref_body.tmp" "$ref_body"
  fi
  if [ ${#SKIPPED[@]} -gt 0 ]; then   # a case whose optional binary is absent
    awk -F'\t' -v names="${SKIPPED[*]}" 'BEGIN{split(names,a," "); for(i in a) drop[a[i]]=1} !drop[$1]' \
      "$ref_body" >"$ref_body.tmp" && mv "$ref_body.tmp" "$ref_body"
  fi
  # sorted on both sides: the reference is kept alphabetical, the run emits
  # case-table order, and a hash line is independent of the others
  if diff -u "$ref_body" "$cur_body" >"$WORK/diff.txt"; then
    printf 'PASS  %s lines match %s\n' "$(wc -l <"$cur_body")" "$REF"
  else
    printf 'FAIL  output differs from %s\n\n' "$REF" >&2
    sed -n '1,200p' "$WORK/diff.txt" >&2
    status=1
  fi
fi

printf '\n-- %s hash lines --\n' "$(grep -c '^[^#]' "$CURRENT")"
grep '^[^#]' "$CURRENT"

[ "$failed" = 1 ] && status=1
[ "$KEEP" = 1 ] && printf '\nrun directories kept in %s\n' "$WORK"
[ "$KEEP" = 1 ] || rm -rf "$WORK"
exit $status
