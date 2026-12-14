#!/bin/bash
# run_scan.sh : build (if needed) and run the rate-matched scan, log to a file.
#
# Edit the variables below or override them from the environment, e.g.
#   ZB_FILES='/data/zb/*.root' Z_FILES='/data/zmumu/*.root' ./run_scan.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ZB_FILES="${ZB_FILES:-zb/*.root}"            # ZeroBias / minbias, same mu as the Z sample
Z_FILES="${Z_FILES:-zmumu/*.root}"           # Z->mumu
WEIGHTS="${WEIGHTS:-simID_weights.txt}"
PREFIX="${PREFIX:-jTower}"                   # jTower (emulated, MC) or jTower_data (data)
REF="${REF:-db}"                             # none | defaults | db
REF_THRESHOLDS="${REF_THRESHOLDS:-40,50,60}" # GeV, one scan per value
COOLINIT_IN="${COOLINIT_IN:-JfexSystemSettings_test.coolinit}"
MAX_EVENTS="${MAX_EVENTS:-0}"                # per sample, 0 = all
OUTDIR="${OUTDIR:-scan_out}"
EXTRA="${EXTRA:-}"                           # extra options, e.g. "--pt-lo 40 --pt-hi 120"

command -v root-config >/dev/null || { echo "root-config not found: setup ROOT first" >&2; exit 1; }

mkdir -p "$OUTDIR"
if [ ! -x "$HERE/scan_jfex" ] || [ "$HERE/scan_jfex.cxx" -nt "$HERE/scan_jfex" ] \
   || [ "$HERE/JFexScan.h" -nt "$HERE/scan_jfex" ] || [ "$HERE/JFexPuReplica.h" -nt "$HERE/scan_jfex" ]; then
  make -C "$HERE" scan_jfex
fi

COOL_OPT=()
if [ -f "$COOLINIT_IN" ]; then
  COOL_OPT=(--coolinit-in "$COOLINIT_IN" --coolinit-out "$OUTDIR/JfexSystemSettings_scan.coolinit")
else
  echo "coolinit '$COOLINIT_IN' not found: no coolinit will be written" >&2
fi

# $EXTRA is deliberately unquoted so that it splits into words
# shellcheck disable=SC2086
"$HERE/scan_jfex" \
  --zb-file "$ZB_FILES" --z-file "$Z_FILES" \
  --weights "$WEIGHTS" --prefix "$PREFIX" \
  --ref "$REF" --ref-threshold "$REF_THRESHOLDS" \
  --max-events "$MAX_EVENTS" \
  --out-csv "$OUTDIR/turnon" \
  "${COOL_OPT[@]}" $EXTRA 2>&1 | tee "$OUTDIR/scan.log"
