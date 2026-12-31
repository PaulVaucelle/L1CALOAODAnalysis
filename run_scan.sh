#!/bin/bash
# run_scan.sh : build (if needed) and run the rate-matched scan, log to a file.
#
# All the settings come from a text file, not from environment variables.
#
#   ./run_scan.sh                      uses ./scan_config.txt
#   ./run_scan.sh my_config.txt        uses another file
#   ./run_scan.sh my_config.txt --dry-run   prints the command that would run and stops
#
# Format of the file: one "KEY = value" per line, '#' starts a comment, blank lines are ignored.
# The file is read as plain text (it is never executed). See scan_config.txt for all the keys.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${1:-scan_config.txt}"
DRY_RUN=0
if [ "${2:-}" = "--dry-run" ]; then DRY_RUN=1; fi

[ -f "$CONFIG" ] || { echo "config file '$CONFIG' not found" >&2; exit 1; }

declare -A C
KNOWN=" ZB_FILES Z_FILES ZB_TREE Z_TREE WEIGHTS PREFIX DIMUON_BRANCH ZB_PASS_BRANCH REF REF_THRESHOLDS \
COOLINIT_IN MAX_EVENTS OUTDIR ETA_MODE ARITH START MAX_ITER STEP MAX_COUNT PT_LO PT_HI \
ZB_MU_LO ZB_MU_HI Z_MU_LO Z_MU_HI FIXED EVAL_ONLY SCAN_ALPHA ALPHA FOLDS MU_REWEIGHT MU_BIN MU_DIAG PSEUDO_ZB_PT EXTRA "

lineno=0
while IFS= read -r line || [ -n "$line" ]; do
  lineno=$((lineno + 1))
  line="${line%%#*}"                       # drop comments
  line="${line#"${line%%[![:space:]]*}"}"  # trim left
  line="${line%"${line##*[![:space:]]}"}"  # trim right
  [ -z "$line" ] && continue
  case "$line" in
    *=*) ;;
    *) echo "$CONFIG line $lineno: expected KEY = value" >&2; exit 1 ;;
  esac
  key="${line%%=*}"
  val="${line#*=}"
  key="${key%"${key##*[![:space:]]}"}"
  val="${val#"${val%%[![:space:]]*}"}"
  val="${val%"${val##*[![:space:]]}"}"
  case "$KNOWN" in
    *" $key "*) ;;
    *) echo "$CONFIG line $lineno: unknown key '$key'" >&2; exit 1 ;;
  esac
  C["$key"]="$val"
done < "$CONFIG"

get() { local k="$1" d="${2:-}"; if [ -n "${C[$k]+x}" ] && [ -n "${C[$k]}" ]; then echo "${C[$k]}"; else echo "$d"; fi; }

ZB_FILES="$(get ZB_FILES)"
Z_FILES="$(get Z_FILES)"
WEIGHTS="$(get WEIGHTS simID_weights.txt)"
PREFIX="$(get PREFIX jTower)"
REF="$(get REF db)"
REF_THRESHOLDS="$(get REF_THRESHOLDS 40,50,60)"
COOLINIT_IN="$(get COOLINIT_IN)"
MAX_EVENTS="$(get MAX_EVENTS 0)"
OUTDIR="$(get OUTDIR scan_out)"

[ -n "$ZB_FILES" ] || [ -n "$(get PSEUDO_ZB_PT)" ] || { echo "ZB_FILES is required in $CONFIG (or PSEUDO_ZB_PT)" >&2; exit 1; }
[ -n "$Z_FILES" ] || { echo "Z_FILES is required in $CONFIG" >&2; exit 1; }

# optional keys -> options of scan_jfex, only when set
OPTS=()
add() { local key="$1" opt="$2" v; v="$(get "$key")"; if [ -n "$v" ]; then OPTS+=("$opt" "$v"); fi; }
add ZB_TREE --zb-tree
add Z_TREE --z-tree
add DIMUON_BRANCH --dimuon-branch
add ZB_PASS_BRANCH --zb-pass-branch
add ETA_MODE --eta-mode
add ARITH --arith
add START --start
add MAX_ITER --max-iter
add STEP --step
add MAX_COUNT --max-count
add PT_LO --pt-lo
add PT_HI --pt-hi
add ZB_MU_LO --zb-mu-lo
add ZB_MU_HI --zb-mu-hi
add Z_MU_LO --z-mu-lo
add Z_MU_HI --z-mu-hi
add FIXED --fix
add EVAL_ONLY --eval-only
add SCAN_ALPHA --scan-alpha
add ALPHA --alpha
add FOLDS --folds
add MU_REWEIGHT --mu-reweight
add MU_BIN --mu-bin
add MU_DIAG --mu-diag
add PSEUDO_ZB_PT --pseudo-zb-pt

ZB_OPT=()
[ -n "$ZB_FILES" ] && ZB_OPT=(--zb-file "$ZB_FILES")

COOL_OPT=()
if [ -n "$COOLINIT_IN" ]; then
  if [ -f "$COOLINIT_IN" ]; then
    COOL_OPT=(--coolinit-in "$COOLINIT_IN" --coolinit-out "$OUTDIR/JfexSystemSettings_scan.coolinit")
  else
    echo "coolinit '$COOLINIT_IN' not found: no coolinit will be written" >&2
  fi
fi

# EXTRA: free text added at the end of the command line, split into words
read -r -a EXTRA_WORDS <<< "$(get EXTRA)"

CMD=("$HERE/scan_jfex"
  --z-file "$Z_FILES"
  --weights "$WEIGHTS" --prefix "$PREFIX"
  --ref "$REF" --ref-threshold "$REF_THRESHOLDS"
  --max-events "$MAX_EVENTS"
  --out-csv "$OUTDIR/turnon"
  "${ZB_OPT[@]}" "${OPTS[@]}" "${COOL_OPT[@]}" "${EXTRA_WORDS[@]}")

if [ "$DRY_RUN" = 1 ]; then
  printf '%q ' "${CMD[@]}"; echo
  exit 0
fi

command -v root-config >/dev/null || { echo "root-config not found: setup ROOT first" >&2; exit 1; }

mkdir -p "$OUTDIR"
cp "$CONFIG" "$OUTDIR/scan_config_used.txt"   # keep the settings next to the results

# Build scan_jfex directly with g++ (no Makefile needed, so it works whatever the layout of your directory).
# The sources scan_jfex.cxx and JFexScan.h must be next to this script; JFexPuReplica.h is looked for next to
# them, then in ../include.
SRC="$HERE/scan_jfex.cxx"
BIN="$HERE/scan_jfex"
INC=""
for d in "$HERE" "$HERE/../include"; do
  if [ -f "$d/JFexPuReplica.h" ]; then INC="$d"; break; fi
done
[ -f "$SRC" ] || { echo "scan_jfex.cxx not found in $HERE" >&2; exit 1; }
[ -f "$HERE/JFexScan.h" ] || { echo "JFexScan.h not found in $HERE" >&2; exit 1; }
[ -n "$INC" ] || { echo "JFexPuReplica.h not found in $HERE nor in $HERE/../include" >&2; exit 1; }
if [ ! -x "$BIN" ] || [ "$SRC" -nt "$BIN" ] || [ "$HERE/JFexScan.h" -nt "$BIN" ] || [ "$INC/JFexPuReplica.h" -nt "$BIN" ]; then
  echo "building scan_jfex (include dir: $INC)"
  # -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
  g++ -O2 -std=c++17 -ffp-contract=off -Wall -Wextra -I"$INC" -I"$HERE" "$SRC" -o "$BIN" $(root-config --cflags --libs)
fi

"${CMD[@]}" 2>&1 | tee "$OUTDIR/scan.log"