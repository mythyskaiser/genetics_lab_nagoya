#!/usr/bin/env bash
# run_all.sh - one command for the whole job, made to be left unattended:
#
#   1. inspect the inputs                      (minutes)
#   2. FASTQ -> unaligned CRAM, every lane
#   3. BAM   -> CRAM
#   4. FASTQ -> zstd, every lane               (the slowest step, so it runs last)
#
# Every step verifies its own result and never modifies or deletes the source
# files. A failed step does not stop the following ones. The script is safe to
# interrupt and to run again with the same command: finished work is skipped.
#
# Install the tools first, once per computer:  bash scripts/setup_tools.sh
#
# Usage:
#   bash scripts/run_all.sh --fastq-dir DIR --bam FILE --out DIR [options]
#
# Options:
#   --ref FASTA         reference the BAM was aligned to. Without it the script
#                       looks for the file named in the BAM header; if that file
#                       is not on this computer the BAM step is skipped.
#   --threads N         CPU threads                        (default: all)
#   --zstd-level N      zstd level 1-22                    (default: 19)
#   --skip-cram         do not make the unaligned CRAM archive
#   --skip-zstd         do not make the zstd archive
#   --skip-bam          do not convert the BAM
#   --no-keep-awake     do not ask Windows to stay awake while the script runs
#
# While it works, the last line of the terminal shows the progress: what is
# being done, percent, time elapsed and an estimate of the time left.
#
# Results in --out:
#   SUMMARY.txt   the result: sizes, space saved, compression and read-back
#                 times, per lane and in total
#   SUMMARY.tsv   the same numbers as a table for a spreadsheet
#   run_all.log   everything that was printed
#   inspect/  fastq_cram/  fastq_zstd/  bam_cram/

set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
export LC_ALL=C

FASTQ_DIR="" BAM="" OUT="" REF="" THREADS=$(nproc 2>/dev/null || echo 2)
ZSTD_LEVEL=19 DO_CRAM=1 DO_ZSTD=1 DO_BAM=1 KEEP_AWAKE=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

while [[ $# -gt 0 ]]; do
  case "$1" in
    --fastq-dir)     FASTQ_DIR=$2; shift 2 ;;
    --bam)           BAM=$2; shift 2 ;;
    --out)           OUT=$2; shift 2 ;;
    --ref)           REF=$2; shift 2 ;;
    --threads)       THREADS=$2; shift 2 ;;
    --zstd-level)    ZSTD_LEVEL=$2; shift 2 ;;
    --skip-cram)     DO_CRAM=0; shift ;;
    --skip-zstd)     DO_ZSTD=0; shift ;;
    --skip-bam)      DO_BAM=0; shift ;;
    --no-keep-awake) KEEP_AWAKE=0; shift ;;
    -h|--help)       sed -n '2,38p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

[[ -n "$OUT" ]] || { echo "ERROR: --out is required (see --help)" >&2; exit 2; }
[[ -n "$FASTQ_DIR" || -n "$BAM" ]] || { echo "ERROR: give --fastq-dir and/or --bam (see --help)" >&2; exit 2; }
[[ -z "$FASTQ_DIR" || -d "$FASTQ_DIR" ]] || { echo "ERROR: directory not found: $FASTQ_DIR" >&2; exit 2; }
[[ -z "$BAM" || -f "$BAM" ]] || { echo "ERROR: BAM not found: $BAM" >&2; exit 2; }
[[ -z "$REF" || -f "$REF" ]] || { echo "ERROR: reference not found: $REF" >&2; exit 2; }
[[ -z "$FASTQ_DIR" ]] && { DO_CRAM=0; DO_ZSTD=0; }
[[ -z "$BAM" ]] && DO_BAM=0

mkdir -p "$OUT" || { echo "ERROR: cannot create $OUT" >&2; exit 1; }
OUT=$(cd "$OUT" && pwd)
LOG="$OUT/run_all.log"
SUMMARY="$OUT/SUMMARY.txt"
RUN_T0=$(date +%s)
command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 is not installed. Run this first:  bash $HERE/setup_tools.sh" >&2; exit 1; }

# Only one run per output directory at a time. The lock goes away by itself
# when the script ends, however it ends.
if command -v flock >/dev/null 2>&1; then
  LOCK="${TMPDIR:-/tmp}/run_all.$(printf '%s' "$OUT" | md5sum | cut -c1-16).lock"
  exec 8> "$LOCK" || { echo "ERROR: cannot create $LOCK" >&2; exit 1; }
  flock -n 8 || { echo "ERROR: another run_all.sh is already working in $OUT - its progress is in $LOG" >&2; exit 1; }
fi

# Everything printed from here on also goes to the log. The writer shows the
# progress reports of the steps as one live line at the bottom of the terminal
# and keeps one of them in the log every 10 minutes. It ignores Ctrl-C so that
# the last messages are not lost.
exec 3>&1 4>&2
exec > >(exec 8>&-; exec python3 "$HERE/lib/logmux.py" "$LOG") 2>&1
TEE_PID=$!
export PROGRESS_STYLE=marker

gib()   { awk -v b="$1" 'BEGIN{printf "%.1f GiB", b/1073741824}'; }
bytes() { local t=0 f; for f in "$@"; do [[ -f "$f" ]] && t=$((t + $(stat -c %s "$f"))); done; echo "$t"; }
stamp() { date '+%Y-%m-%d %H:%M:%S'; }

STEP_NAMES=() STEP_STATUS=() STEP_SECONDS=() STEP_NOTES=() FAILED_STEPS=0
STEP_NO=0 STEP_COUNT=0 CUR_STEP="" CUR_T0=0
note_step() { STEP_NAMES+=("$1"); STEP_STATUS+=("$2"); STEP_SECONDS+=("$3"); STEP_NOTES+=("$4"); }
run_step() {  # $1 = name, $2 = short name for the progress line, rest = command
  local name=$1 short=$2 rc secs; shift 2
  STEP_NO=$((STEP_NO + 1))
  echo
  echo "================ $(stamp)  START step $STEP_NO of $STEP_COUNT: $name"
  CUR_STEP=$name; CUR_T0=$(date +%s)
  PROGRESS_PREFIX="[$STEP_NO/$STEP_COUNT $short]" "$@"; rc=$?
  secs=$(( $(date +%s) - CUR_T0 )); CUR_STEP=""
  if [[ $rc -eq 0 ]]; then note_step "$name" OK "$secs" ""
  else FAILED_STEPS=$((FAILED_STEPS + 1)); note_step "$name" FAILED "$secs" "search run_all.log for ERROR"; fi
  echo "================ $(stamp)  END step $STEP_NO of $STEP_COUNT: $name (exit $rc, took $(hms "$secs"))"
  return 0
}
hms() { local s=$1; [[ $s -ge 86400 ]] && printf '%dd ' $((s / 86400)); printf '%d:%02d:%02d' $((s % 86400 / 3600)) $((s % 3600 / 60)) $((s % 60)); }

# SUMMARY.txt and SUMMARY.tsv, also printed. $1 = "interrupted" when the run was stopped.
SPACE_WARN="" SUMMARY_DONE=0
write_summary() {
  [[ $SUMMARY_DONE -eq 1 ]] && return 0
  SUMMARY_DONE=1
  local args=(--out "$OUT" --started "$RUN_T0" --threads "$THREADS") i
  [[ -n "$FASTQ_DIR" ]] && args+=(--fastq-dir "$FASTQ_DIR")
  [[ -n "$BAM" ]] && args+=(--bam "$BAM")
  for i in "${!STEP_NAMES[@]}"; do args+=(--step "${STEP_NAMES[$i]}"$'\t'"${STEP_STATUS[$i]}"$'\t'"${STEP_SECONDS[$i]}"$'\t'"${STEP_NOTES[$i]}"); done
  [[ -n "$SPACE_WARN" ]] && args+=(--note "$SPACE_WARN")
  [[ "${1:-}" == interrupted ]] && args+=(--interrupted)
  echo
  python3 "$HERE/lib/report.py" "${args[@]}" || echo "ERROR: could not write $SUMMARY"
}

# ---------------------------------------------------------------- keep Windows awake
# In WSL a small PowerShell helper asks Windows not to go to sleep. It changes
# no Windows setting and stops by itself as soon as its marker file is gone,
# which happens when this script ends. Outside WSL nothing is done.
KA_PID="" KA_FILE="" INTERRUPTED=0
KA_NOTE="Note: could not ask Windows to stay awake. Set sleep to Never in the Windows power settings while this runs."
ka_code() {  # $1 = marker file as a Windows path; prints the PowerShell program
  local f=${1//\'/\'\'}
  printf '%s\n' \
    "\$ErrorActionPreference = 'Stop'" \
    "\$f = '$f'" \
    "\$s = '[DllImport(\"kernel32.dll\")] public static extern uint SetThreadExecutionState(uint f);'" \
    "\$t = Add-Type -MemberDefinition \$s -Name Awake -Namespace RunAll -PassThru" \
    "if (\$t::SetThreadExecutionState([uint32]2147483649) -eq 0) { exit 1 }" \
    "Set-Content -LiteralPath (\$f + '.ok') -Value 'ok'" \
    "while (Test-Path -LiteralPath \$f) {" \
    "  [void]\$t::SetThreadExecutionState([uint32]2147483649)" \
    "  Start-Sleep -Seconds 20" \
    "}"
}
keep_awake() {
  [[ $KEEP_AWAKE -eq 1 ]] || return 0
  rm -f "$OUT"/.run_all.awake.* 2>/dev/null   # left by a run that was killed; this also stops its helper
  local ps=powershell.exe wf enc i
  command -v "$ps" >/dev/null 2>&1 || ps=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
  if ! command -v "$ps" >/dev/null 2>&1 || ! command -v wslpath >/dev/null 2>&1 || ! command -v iconv >/dev/null 2>&1; then
    echo "$KA_NOTE"; return 0
  fi
  KA_FILE="$OUT/.run_all.awake.$$"
  if ! : > "$KA_FILE" || ! wf=$(wslpath -w "$KA_FILE" 2>/dev/null) || [[ -z "$wf" ]] \
     || ! enc=$(ka_code "$wf" | iconv -f UTF-8 -t UTF-16LE | base64 -w0); then
    rm -f "$KA_FILE"; KA_FILE=""; echo "$KA_NOTE"; return 0
  fi
  "$ps" -NoProfile -NonInteractive -EncodedCommand "$enc" < /dev/null > /dev/null 2>&1 8>&- &
  KA_PID=$!
  for i in $(seq 1 25); do
    [[ -f "$KA_FILE.ok" ]] && break
    kill -0 "$KA_PID" 2>/dev/null || break
    sleep 1
  done
  if [[ -f "$KA_FILE.ok" ]]; then
    echo "Windows is asked not to go to sleep while this script runs (closing a laptop lid or the power button still do)."
  else
    kill "$KA_PID" 2>/dev/null; KA_PID=""; rm -f "$KA_FILE" "$KA_FILE.ok"; KA_FILE=""
    echo "$KA_NOTE"
  fi
}
finish() {
  local rc=$?
  [[ -n "$KA_FILE" ]] && rm -f "$KA_FILE" "$KA_FILE.ok"
  [[ -n "$KA_PID" ]] && kill "$KA_PID" 2>/dev/null
  # Let the log writer finish before the prompt comes back.
  exec 1>&3 2>&4
  [[ $INTERRUPTED -eq 0 ]] && wait "$TEE_PID" 2>/dev/null
  return $rc
}
trap finish EXIT
interrupted() {
  trap '' INT TERM HUP
  INTERRUPTED=1
  [[ -n "$CUR_STEP" ]] && note_step "$CUR_STEP" INTERRUPTED $(( $(date +%s) - CUR_T0 )) "not finished"
  write_summary interrupted
  echo
  echo "Interrupted $(stamp). Finished work is kept; run the same command again to continue."
  exit 130
}
trap interrupted INT TERM HUP

# ---------------------------------------------------------------- reference lookup
# Windows paths (D:\ref\x.fa) are turned into WSL paths (/mnt/d/ref/x.fa).
to_local_path() {
  local c=$1 drive rest
  if [[ "$c" =~ ^([A-Za-z]):[\\/](.*)$ ]]; then
    drive=$(printf '%s' "${BASH_REMATCH[1]}" | tr 'A-Z' 'a-z'); rest=${BASH_REMATCH[2]//\\//}
    c="/mnt/$drive/$rest"
  fi
  printf '%s\n' "$c"
}
# Prints the candidate reference FASTA paths named in a BAM header, one per line.
reference_candidates() {  # $1 = header file
  {
    grep '^@SQ' "$1" | tr '\t' '\n' | sed -n 's/^UR://p' | sed 's#^file://##; s#^file:##'
    grep '^@PG' "$1" | tr ' \t' '\n\n' | tr -d "\"'" | sed -E 's/^[A-Za-z_.-]+=//' | grep -E '\.(fa|fasta|fna)(\.gz)?$'
  } | awk '!seen[$0]++'
}
# Prints the first candidate that exists on this computer.
detect_reference() {  # $1 = header file
  local c p
  while IFS= read -r c; do
    p=$(to_local_path "$c")
    if [[ "$p" == /* && -f "$p" ]]; then printf '%s\n' "$p"; return 0; fi
  done < <(reference_candidates "$1")
  return 0
}
# ---------------------------------------------------------------- start
echo "################ run_all started $(stamp)"
echo "fastq_dir=${FASTQ_DIR:-none}"
echo "bam=${BAM:-none}"
echo "out=$OUT"
echo "threads=$THREADS  zstd_level=$ZSTD_LEVEL  steps: cram=$DO_CRAM bam=$DO_BAM zstd=$DO_ZSTD"

MISSING=""
for t in python3 md5sum gzip awk; do command -v "$t" >/dev/null 2>&1 || MISSING="$MISSING $t"; done
[[ $DO_CRAM -eq 1 || $DO_BAM -eq 1 ]] && { command -v samtools >/dev/null 2>&1 || MISSING="$MISSING samtools"; }
[[ $DO_ZSTD -eq 1 ]] && { command -v zstd >/dev/null 2>&1 || MISSING="$MISSING zstd"; }
if [[ -n "$MISSING" ]]; then
  echo "ERROR: not installed:$MISSING"
  echo "Run this first:  bash $HERE/setup_tools.sh"
  exit 1
fi
if [[ $DO_CRAM -eq 1 || $DO_BAM -eq 1 ]]; then
  ST_VERSION=$(samtools --version | awk 'NR==1{print $2}')
  echo "samtools=$ST_VERSION ($(command -v samtools))"
  if [[ "$(printf '1.18\n%s\n' "$ST_VERSION" | sort -V | head -1)" != "1.18" ]]; then
    echo "ERROR: samtools $ST_VERSION is too old; 1.18 or newer is needed."
    echo "Run this first:  bash $HERE/setup_tools.sh"
    exit 1
  fi
fi

# Rough space estimate, so a shortage is visible now rather than hours later.
FQ_BYTES=0; BAM_BYTES=0
[[ -n "$FASTQ_DIR" ]] && FQ_BYTES=$(bytes "$FASTQ_DIR"/*.fq.gz "$FASTQ_DIR"/*.fastq.gz)
[[ -n "$BAM" ]] && BAM_BYTES=$(stat -c %s "$BAM")
NEED=$(( DO_CRAM * FQ_BYTES * 75 / 100 + DO_ZSTD * FQ_BYTES * 90 / 100 + DO_BAM * BAM_BYTES * 70 / 100 ))
AVAIL=$(df -PB1 "$OUT" | awk 'NR==2{print $4}')
echo "free space in out: $(gib "$AVAIL"); estimated need if nothing is done yet: up to $(gib "$NEED")"
if [[ "$AVAIL" -lt "$NEED" ]]; then
  SPACE_WARN="free space ($(gib "$AVAIL")) was below the estimate ($(gib "$NEED")) at start; steps stop safely when space runs out"
  echo "WARNING: $SPACE_WARN"
fi
keep_awake
STEP_COUNT=$((1 + DO_CRAM + DO_BAM + DO_ZSTD))

# ---------------------------------------------------------------- 1. inspect
INSPECT_ARGS=(--out "$OUT/inspect" --threads "$THREADS")
[[ -n "$FASTQ_DIR" ]] && INSPECT_ARGS+=(--fastq-dir "$FASTQ_DIR")
[[ -n "$BAM" ]] && INSPECT_ARGS+=(--bam "$BAM")
run_step "inspect inputs" "inspect" bash "$HERE/00_inspect.sh" "${INSPECT_ARGS[@]}"

# ---------------------------------------------------------------- 2. FASTQ -> unaligned CRAM
FQ_NAME=""; [[ -n "$FASTQ_DIR" ]] && FQ_NAME=$(basename "$(cd "$FASTQ_DIR" && pwd)")
if [[ $DO_CRAM -eq 1 ]]; then
  run_step "FASTQ -> unaligned CRAM" "FASTQ->CRAM" bash "$HERE/02_fastq_archive.sh" --method cram --fastq-dir "$FASTQ_DIR" --out "$OUT/fastq_cram/$FQ_NAME" --threads "$THREADS"
fi

# ---------------------------------------------------------------- 3. BAM -> CRAM
if [[ $DO_BAM -eq 1 ]]; then
  BAM_NAME=$(basename "$BAM"); BAM_NAME=${BAM_NAME%.bam}
  if [[ -f "$OUT/bam_cram/$BAM_NAME.cram" && -f "$OUT/bam_cram/$BAM_NAME.cram.manifest.txt" ]]; then
    STEP_NO=$((STEP_NO + 1))
    echo; echo "BAM -> CRAM: already done, skipping"
    note_step "BAM -> CRAM" DONE "" "made in an earlier run"
  else
    HDR="$OUT/inspect/$(basename "$BAM").header.txt"
    if [[ -z "$REF" && -f "$HDR" ]]; then
      REF=$(detect_reference "$HDR")
      [[ -n "$REF" ]] && echo && echo "reference found from the BAM header: $REF"
    fi
    if [[ -z "$REF" ]]; then
      STEP_NO=$((STEP_NO + 1))
      echo; echo "BAM -> CRAM: SKIPPED - the reference FASTA the BAM was aligned to was not found on this computer."
      if [[ -f "$HDR" ]]; then
        echo "The BAM header names:"
        reference_candidates "$HDR" | sed 's/^/    /' | head -5
      fi
      echo "When the FASTA file is on this computer, run the same command again and add:  --ref /path/to/reference.fa"
      note_step "BAM -> CRAM" SKIPPED "" "reference FASTA not found; run the same command again with --ref"
    else
      run_step "BAM -> CRAM" "BAM->CRAM" bash "$HERE/01_bam_to_cram.sh" --bam "$BAM" --ref "$REF" --out "$OUT/bam_cram" --threads "$THREADS"
    fi
  fi
fi

# ---------------------------------------------------------------- 4. FASTQ -> zstd
if [[ $DO_ZSTD -eq 1 ]]; then
  run_step "FASTQ -> zstd -$ZSTD_LEVEL" "FASTQ->zstd" bash "$HERE/02_fastq_archive.sh" --method zstd --level "$ZSTD_LEVEL" --fastq-dir "$FASTQ_DIR" --out "$OUT/fastq_zstd/$FQ_NAME" --threads "$THREADS"
fi

# ---------------------------------------------------------------- summary
write_summary
echo
echo "################ run_all finished $(stamp), took $(hms $(( $(date +%s) - RUN_T0 )))"
echo "Summary: $SUMMARY   Table: $OUT/SUMMARY.tsv   Full log: $LOG"
[[ $FAILED_STEPS -eq 0 ]] || exit 1
