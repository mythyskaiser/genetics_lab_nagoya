#!/usr/bin/env bash
# 03_fastq_restore.sh - restore the original paired FASTQ files from an archive
# made by 02_fastq_archive.sh and check them against the archive's manifest.
#
# Usage:
#   bash scripts/03_fastq_restore.sh --archive FILE.unaligned.cram --out DIR [options]
#
# Options:
#   --threads N    CPU threads                              (default: all)
#   --mem-gb N     memory the script may use                (default: 60% of RAM)
#   --no-gzip      write plain .fq instead of .fq.gz
#
# The restored files carry the original names. Their decompressed content is
# byte-identical to the original files; the .gz bytes themselves differ, because
# gzip output depends on the program and settings that wrote it.

set -uo pipefail
export LC_ALL=C
export REF_PATH=/nonexistent
export REF_CACHE=

ARCHIVE="" OUT="" THREADS=$(nproc 2>/dev/null || echo 2) MEM_GB="" GZIP_OUT=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FQDIGEST="$HERE/lib/fastq_digest.py"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --archive)  ARCHIVE=$2; shift 2 ;;
    --out)      OUT=$2; shift 2 ;;
    --threads)  THREADS=$2; shift 2 ;;
    --mem-gb)   MEM_GB=$2; shift 2 ;;
    --no-gzip)  GZIP_OUT=0; shift ;;
    -h|--help)  sed -n '2,15p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[[ -n "$ARCHIVE" && -n "$OUT" ]] || die "--archive and --out are required (see --help)"
[[ -f "$ARCHIVE" ]] || die "archive not found: $ARCHIVE"
for t in samtools python3; do command -v "$t" >/dev/null 2>&1 || die "$t is not installed"; done
GZ=gzip; command -v pigz >/dev/null 2>&1 && GZ="pigz -p $THREADS"
if [[ -z "$MEM_GB" ]]; then
  MEM_GB=$(awk '/MemTotal/{printf "%d", $2/1048576*0.6}' /proc/meminfo); [[ "$MEM_GB" -lt 2 ]] && MEM_GB=2
fi
SORT_MEM_MB=$(( MEM_GB * 1024 * 6 / 10 / THREADS )); [[ $SORT_MEM_MB -lt 256 ]] && SORT_MEM_MB=256

MANIFEST="$ARCHIVE.manifest.txt"
mget() { awk -F= -v k="$1" '$1==k{sub(/^[^=]*=/, ""); print; exit}' "$MANIFEST"; }
base=$(basename "$ARCHIVE"); base=${base%.unaligned.cram}
if [[ -f "$MANIFEST" ]]; then
  N1=$(mget r1_file); N2=$(mget r2_file)
  REORDER=0; [[ "$(mget read_order)" == reordered* ]] && REORDER=1
else
  echo "WARNING: no manifest next to the archive - the result cannot be checked, and the archive is assumed to keep the original read order." >&2
  N1="${base}_1.fq.gz"; N2="${base}_2.fq.gz"; REORDER=0
fi
if [[ $GZIP_OUT -eq 0 ]]; then N1=${N1%.gz}; N2=${N2%.gz}; fi

mkdir -p "$OUT" || die "cannot create $OUT"
OUT=$(cd "$OUT" && pwd)
[[ -e "$OUT/$N1" || -e "$OUT/$N2" ]] && die "$OUT/$N1 or $OUT/$N2 already exists - refusing to overwrite"
TMP=$(mktemp -d "$OUT/tmp.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

write_out() {  # $1 = fifo with restored FASTQ, $2 = digest file, $3 = destination
  local d="$1.digest_in" pid
  mkfifo "$d"
  python3 "$FQDIGEST" < "$d" > "$2" &
  pid=$!
  if [[ $GZIP_OUT -eq 1 ]]; then tee "$d" < "$1" | $GZ -c > "$3.partial"
  else tee "$d" < "$1" > "$3.partial"; fi
  wait "$pid"
}

log "restoring $(basename "$ARCHIVE")$([[ $REORDER -eq 1 ]] && echo ' (sorting back to the original order)')"
mkfifo "$TMP/o1" "$TMP/o2"
write_out "$TMP/o1" "$TMP/r1.digest" "$OUT/$N1" & w1=$!
write_out "$TMP/o2" "$TMP/r2.digest" "$OUT/$N2" & w2=$!
if [[ $REORDER -eq 1 ]]; then
  samtools sort -@ "$THREADS" -m "${SORT_MEM_MB}M" -N -u -T "$TMP/rsort" "$ARCHIVE" 2>/dev/null \
    | samtools fastq -@ "$THREADS" -N -1 "$TMP/o1" -2 "$TMP/o2" -0 "$TMP/other" -s "$TMP/single" - 2> "$TMP/err"
  rc=$(( PIPESTATUS[0] + PIPESTATUS[1] ))
else
  samtools fastq -@ "$THREADS" -N -1 "$TMP/o1" -2 "$TMP/o2" -0 "$TMP/other" -s "$TMP/single" "$ARCHIVE" 2> "$TMP/err"
  rc=$?
fi
[[ $rc -ne 0 ]] && kill "$w1" "$w2" 2>/dev/null
wait "$w1" "$w2"
[[ $rc -eq 0 ]] || { rm -f "$OUT/$N1.partial" "$OUT/$N2.partial"; die "decoding failed: $(head -c 300 "$TMP/err")"; }
[[ -s "$TMP/other" || -s "$TMP/single" ]] && { rm -f "$OUT/$N1.partial" "$OUT/$N2.partial"; die "archive contains unpaired reads - not an archive made by 02_fastq_archive.sh"; }
read -r n1 m1 _ < "$TMP/r1.digest"; read -r n2 m2 _ < "$TMP/r2.digest"
if [[ -f "$MANIFEST" ]]; then
  e1=$(mget r1_md5_decompressed); e2=$(mget r2_md5_decompressed)
  echo "R1: reads=$n1 md5=$m1 expected=$e1"
  echo "R2: reads=$n2 md5=$m2 expected=$e2"
  if [[ "$m1" != "$e1" || "$m2" != "$e2" || "$n1" != "$(mget r1_reads)" || "$n2" != "$(mget r2_reads)" ]]; then
    die "RESTORED FILES DO NOT MATCH THE MANIFEST (left as *.partial in $OUT)"
  fi
  verdict="VERIFIED: content is byte-identical to the original FASTQ"
else
  echo "R1: reads=$n1 md5=$m1"; echo "R2: reads=$n2 md5=$m2"
  verdict="restored, not verified (no manifest)"
fi
mv "$OUT/$N1.partial" "$OUT/$N1"; mv "$OUT/$N2.partial" "$OUT/$N2"
echo "$verdict"
echo "$OUT/$N1"
echo "$OUT/$N2"
