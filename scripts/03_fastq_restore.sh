#!/usr/bin/env bash
# 03_fastq_restore.sh - restore the original paired FASTQ files from an archive
# made by 02_fastq_archive.sh (any method) and check them against the manifest.
#
# Usage:
#   bash scripts/03_fastq_restore.sh --manifest FILE.manifest.txt --out DIR [options]
#
# The archive files are expected next to the manifest.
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
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
export LC_ALL=C
export REF_PATH=/nonexistent
export REF_CACHE=

MANIFEST="" OUT="" THREADS=$(nproc 2>/dev/null || echo 2) MEM_GB="" GZIP_OUT=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FQDIGEST="$HERE/lib/fastq_digest.py"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --manifest) MANIFEST=$2; shift 2 ;;
    --archive)  MANIFEST="$2.manifest.txt"; shift 2 ;;   # a .unaligned.cram: its manifest sits next to it
    --out)      OUT=$2; shift 2 ;;
    --threads)  THREADS=$2; shift 2 ;;
    --mem-gb)   MEM_GB=$2; shift 2 ;;
    --no-gzip)  GZIP_OUT=0; shift ;;
    -h|--help)  sed -n '2,17p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

[[ -n "$MANIFEST" && -n "$OUT" ]] || die "--manifest and --out are required (see --help)"
[[ -f "$MANIFEST" ]] || die "manifest not found: $MANIFEST"
command -v python3 >/dev/null 2>&1 || die "python3 is not installed"
GZ=gzip; command -v pigz >/dev/null 2>&1 && GZ="pigz -p $THREADS"
if [[ -z "$MEM_GB" ]]; then
  MEM_GB=$(awk '/MemTotal/{printf "%d", $2/1048576*0.6}' /proc/meminfo); [[ "$MEM_GB" -lt 2 ]] && MEM_GB=2
fi
SORT_MEM_MB=$(( MEM_GB * 1024 * 6 / 10 / THREADS )); [[ $SORT_MEM_MB -lt 256 ]] && SORT_MEM_MB=256

mget() { awk -F= -v k="$1" '$1==k{sub(/^[^=]*=/, ""); print; exit}' "$MANIFEST"; }
DIR=$(cd "$(dirname "$MANIFEST")" && pwd)
METHOD=$(mget method); METHOD=${METHOD:-cram}
N1=$(mget r1_file); N2=$(mget r2_file)
[[ -n "$N1" && -n "$N2" ]] || die "manifest has no r1_file / r2_file"
if [[ $GZIP_OUT -eq 0 ]]; then N1=${N1%.gz}; N2=${N2%.gz}; fi

case "$METHOD" in
  cram)
    command -v samtools >/dev/null 2>&1 || die "samtools is not installed"
    A1="$DIR/$(mget archive)"; A2=""
    REORDER=0; [[ "$(mget read_order)" == reordered* ]] && REORDER=1 ;;
  zstd) command -v zstd >/dev/null 2>&1 || die "zstd is not installed"
        A1="$DIR/$(mget r1_archive)"; A2="$DIR/$(mget r2_archive)"; DECOMP="zstd -d -q -c" ;;
  xz)   command -v xz >/dev/null 2>&1 || die "xz is not installed"
        A1="$DIR/$(mget r1_archive)"; A2="$DIR/$(mget r2_archive)"; DECOMP="xz -d -c" ;;
  *) die "unknown method in manifest: $METHOD" ;;
esac
[[ -f "$A1" ]] || die "archive not found: $A1"
[[ -z "$A2" || -f "$A2" ]] || die "archive not found: $A2"

mkdir -p "$OUT" || die "cannot create $OUT"
OUT=$(cd "$OUT" && pwd)
[[ -e "$OUT/$N1" || -e "$OUT/$N2" ]] && die "$OUT/$N1 or $OUT/$N2 already exists - refusing to overwrite"
# Large temporary files go next to the output; named pipes cannot live on
# Windows drives mounted in WSL, so they go to the Linux side.
TMP=$(mktemp -d "$OUT/tmp.XXXXXX") || die "cannot write to $OUT"
P=$(mktemp -d "${TMPDIR:-/tmp}/fqrestore.XXXXXX") || die "cannot create a work directory in ${TMPDIR:-/tmp}"
trap 'rm -rf "$TMP" "$P"' EXIT
mkfifo "$P/o1" "$P/o2" "$P/d1" "$P/d2" 2>/dev/null || die "cannot create named pipes in ${TMPDIR:-/tmp}; set TMPDIR to a directory on a Linux filesystem"

# Read restored FASTQ from a pipe, digest it and write the destination file.
write_out() {  # $1 = tag (1|2), $2 = destination
  python3 "$FQDIGEST" < "$P/d$1" > "$P/r$1.digest" &
  local pid=$!
  if [[ $GZIP_OUT -eq 1 ]]; then tee "$P/d$1" < "$P/o$1" | $GZ -c > "$2.partial"
  else tee "$P/d$1" < "$P/o$1" > "$2.partial"; fi
  wait "$pid"
}

log "restoring ($METHOD) from $(basename "$A1")${A2:+ and $(basename "$A2")}"
write_out 1 "$OUT/$N1" & w1=$!
write_out 2 "$OUT/$N2" & w2=$!
if [[ "$METHOD" == cram ]]; then
  if [[ $REORDER -eq 1 ]]; then
    samtools sort -@ "$THREADS" -m "${SORT_MEM_MB}M" -N -u -T "$TMP/rsort" "$A1" 2>/dev/null \
      | samtools fastq -@ "$THREADS" -N -1 "$P/o1" -2 "$P/o2" -0 "$P/other" -s "$P/single" - 2> "$P/err"
    rc=$(( PIPESTATUS[0] + PIPESTATUS[1] ))
  else
    samtools fastq -@ "$THREADS" -N -1 "$P/o1" -2 "$P/o2" -0 "$P/other" -s "$P/single" "$A1" 2> "$P/err"
    rc=$?
  fi
else
  eval "$DECOMP" < "$A1" > "$P/o1" 2> "$P/err" & c1=$!
  eval "$DECOMP" < "$A2" > "$P/o2" 2>> "$P/err" & c2=$!
  wait "$c1"; rc=$?
  wait "$c2"; rc=$(( rc + $? ))
fi
[[ $rc -ne 0 ]] && kill "$w1" "$w2" 2>/dev/null
wait "$w1" "$w2"
[[ $rc -eq 0 ]] || { rm -f "$OUT/$N1.partial" "$OUT/$N2.partial"; die "decoding failed: $(head -c 300 "$P/err")"; }
[[ -s "$P/other" || -s "$P/single" ]] && { rm -f "$OUT/$N1.partial" "$OUT/$N2.partial"; die "archive contains unpaired reads - not an archive made by 02_fastq_archive.sh"; }

read -r n1 m1 _ < "$P/r1.digest"; read -r n2 m2 _ < "$P/r2.digest"
e1=$(mget r1_md5_decompressed); e2=$(mget r2_md5_decompressed)
echo "R1: reads=$n1 md5=$m1 expected=$e1"
echo "R2: reads=$n2 md5=$m2 expected=$e2"
if [[ "$m1" != "$e1" || "$m2" != "$e2" || "$n1" != "$(mget r1_reads)" || "$n2" != "$(mget r2_reads)" ]]; then
  die "RESTORED FILES DO NOT MATCH THE MANIFEST (left as *.partial in $OUT)"
fi
mv "$OUT/$N1.partial" "$OUT/$N1"; mv "$OUT/$N2.partial" "$OUT/$N2"
echo "VERIFIED: content is byte-identical to the original FASTQ"
echo "$OUT/$N1"
echo "$OUT/$N2"
