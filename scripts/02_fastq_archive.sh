#!/usr/bin/env bash
# 02_fastq_archive.sh - lossless archival of paired FASTQ files without any
# alignment or reference genome.
#
# Each lane (R1 + R2) becomes one unaligned CRAM 3.1 file: a compressed
# container holding the reads exactly as they are in the FASTQ - names, bases,
# qualities, pairing. Nothing is aligned and no reference is involved.
#
# The source files are only read. An archive gets its final name only after the
# FASTQ restored from it has been compared with the originals.
#
# Usage:
#   bash scripts/02_fastq_archive.sh --fastq-dir DIR --out DIR [options]
#
# Options:
#   --threads N       CPU threads                         (default: all)
#   --mem-gb N        memory the script may use           (default: 60% of RAM)
#   --lane TEXT       only lanes whose file name contains TEXT
#   --reorder         group similar reads before compressing (smaller file).
#                     Allowed only when the read ids of the source files are in
#                     ascending order, because the original order is then
#                     restored by sorting; the check is the same byte-for-byte
#                     comparison. Needs temporary disk space.
#   --bench           do not archive; compare several methods on one lane and
#                     print a size / time table (use with --lane)
#   --bench-pairs N   bench on the first N read pairs only (default: whole lane)
#   --with-xz         bench: also try xz -9 (slow)

set -uo pipefail
export LC_ALL=C
export REF_PATH=/nonexistent
export REF_CACHE=

FASTQ_DIR="" OUT="" THREADS=$(nproc 2>/dev/null || echo 2) MEM_GB=""
LANE="" REORDER=0 BENCH=0 BENCH_PAIRS=0 WITH_XZ=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FQDIGEST="$HERE/lib/fastq_digest.py"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --fastq-dir)   FASTQ_DIR=$2; shift 2 ;;
    --out)         OUT=$2; shift 2 ;;
    --threads)     THREADS=$2; shift 2 ;;
    --mem-gb)      MEM_GB=$2; shift 2 ;;
    --lane)        LANE=$2; shift 2 ;;
    --reorder)     REORDER=1; shift ;;
    --bench)       BENCH=1; shift ;;
    --bench-pairs) BENCH_PAIRS=$2; shift 2 ;;
    --with-xz)     WITH_XZ=1; shift ;;
    -h|--help)     sed -n '2,29p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
now() { date +%s; }
gib() { awk -v b="$1" 'BEGIN{printf "%.2f GiB", b/1073741824}'; }

[[ -n "$FASTQ_DIR" && -n "$OUT" ]] || die "--fastq-dir and --out are required (see --help)"
[[ -d "$FASTQ_DIR" ]] || die "directory not found: $FASTQ_DIR"
for t in samtools python3 md5sum; do command -v "$t" >/dev/null 2>&1 || die "$t is not installed"; done
[[ -f "$FQDIGEST" ]] || die "missing $FQDIGEST"
GZ=gzip; command -v pigz >/dev/null 2>&1 && GZ=pigz

ST_VERSION=$(samtools --version | awk 'NR==1{print $2}')
HTS_VERSION=$(samtools --version | awk 'NR==2{print $3}')
ST_MINOR=$(echo "$ST_VERSION" | awk -F. '{print $2+0}')
[[ "${ST_VERSION%%.*}" -gt 1 || "$ST_MINOR" -ge 18 ]] || die "samtools $ST_VERSION is too old; need 1.18 or newer"

if [[ -z "$MEM_GB" ]]; then
  MEM_GB=$(awk '/MemTotal/{printf "%d", $2/1048576*0.6}' /proc/meminfo); [[ "$MEM_GB" -lt 2 ]] && MEM_GB=2
fi
# Memory per sorting thread, leaving room for the compressor.
SORT_MEM_MB=$(( MEM_GB * 1024 * 6 / 10 / THREADS )); [[ $SORT_MEM_MB -lt 256 ]] && SORT_MEM_MB=256

mkdir -p "$OUT" || die "cannot create $OUT"
OUT=$(cd "$OUT" && pwd)
TMP=$(mktemp -d "$OUT/tmp.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

# ---------------------------------------------------------------- lanes
R1S=() R2S=() BASES=()
find_lanes() {
  local f r2 base
  while IFS= read -r f; do
    r2=$(echo "$f" | sed -E 's/_(R?)1((_001)?\.f(ast)?q\.gz)$/_\12\2/')
    [[ "$r2" == "$f" ]] && continue
    [[ -n "$LANE" && "$(basename "$f")" != *"$LANE"* ]] && continue
    [[ -f "$r2" ]] || die "mate file missing for $(basename "$f")"
    base=$(basename "$f" | sed -E 's/_(R?)1((_001)?\.f(ast)?q\.gz)$//')
    R1S+=("$f"); R2S+=("$r2"); BASES+=("$base")
  done < <(find "$FASTQ_DIR" -maxdepth 1 -type f \( -name '*.fq.gz' -o -name '*.fastq.gz' \) | sort)
  [[ ${#R1S[@]} -gt 0 ]] || die "no R1/R2 pairs found in $FASTQ_DIR${LANE:+ matching '$LANE'}"
}

# Decompress one source file once, feeding three consumers through FIFOs:
# the MD5 of the .gz itself, the digests of the decompressed FASTQ, and the
# reader that builds the archive. $1=file $2=tag(1|2) $3=fifo for the reader
feed_source() {
  local f=$1 k=$2 dst=$3
  mkfifo "$TMP/gz$k" "$TMP/raw$k"
  md5sum < "$TMP/gz$k" | cut -d' ' -f1 > "$TMP/src$k.gzmd5" &
  python3 "$FQDIGEST" < "$TMP/raw$k" > "$TMP/src$k.digest" &
  {
    if [[ "$BENCH_PAIRS" -gt 0 && "$BENCH" -eq 1 ]]; then
      $GZ -dc < "$f" 2>/dev/null | head -n $((BENCH_PAIRS * 4)) | tee "$TMP/raw$k" > "$dst"
      echo 0 > "$TMP/src$k.gzrc"; : > "$TMP/gz$k"
    else
      tee "$TMP/gz$k" < "$f" | $GZ -dc 2> "$TMP/src$k.gzerr" | tee "$TMP/raw$k" > "$dst"
      echo "${PIPESTATUS[1]}" > "$TMP/src$k.gzrc"
    fi
  } &
}
cleanup_feed() { rm -f "$TMP"/gz[12] "$TMP"/raw[12] "$TMP"/in[12]; }

# Restore FASTQ from an archive into two FIFOs and digest both streams.
# $1=archive $2=reordered(0/1) $3=prefix for the digest files
restore_digest() {
  local a=$1 re=$2 p=$3 rc
  mkfifo "$p.o1" "$p.o2"
  python3 "$FQDIGEST" < "$p.o1" > "$p.r1.digest" &
  local d1=$!
  python3 "$FQDIGEST" < "$p.o2" > "$p.r2.digest" &
  local d2=$!
  if [[ "$re" -eq 1 ]]; then
    samtools sort -@ "$THREADS" -m "${SORT_MEM_MB}M" -N -u -T "$TMP/rsort" "$a" 2>/dev/null \
      | samtools fastq -@ "$THREADS" -N -1 "$p.o1" -2 "$p.o2" -0 "$p.other" -s "$p.single" - 2> "$p.err"
    rc=$(( PIPESTATUS[0] + PIPESTATUS[1] ))
  else
    samtools fastq -@ "$THREADS" -N -1 "$p.o1" -2 "$p.o2" -0 "$p.other" -s "$p.single" "$a" 2> "$p.err"
    rc=$?
  fi
  wait "$d1" "$d2"
  rm -f "$p.o1" "$p.o2"
  [[ -s "$p.other" || -s "$p.single" ]] && rc=99
  return "$rc"
}

# Build one archive from a lane. $1=r1 $2=r2 $3=output $4=format options $5=reorder
build_archive() {
  local r1=$1 r2=$2 out=$3 opts=$4 re=$5 rc
  mkfifo "$TMP/in1" "$TMP/in2"
  feed_source "$r1" 1 "$TMP/in1"
  feed_source "$r2" 2 "$TMP/in2"
  if [[ "$re" -eq 1 ]]; then
    samtools import -@ 2 -u -1 "$TMP/in1" -2 "$TMP/in2" 2> "$TMP/import.err" \
      | samtools sort -@ "$THREADS" -m "${SORT_MEM_MB}M" -M -T "$TMP/msort" -O "$opts" -o "$out" - 2> "$TMP/sort.err"
    rc=$(( PIPESTATUS[0] + PIPESTATUS[1] ))
  else
    samtools import -@ "$THREADS" -1 "$TMP/in1" -2 "$TMP/in2" -O "$opts" -o "$out" 2> "$TMP/import.err"
    rc=$?
  fi
  # If the builder failed, its feeders may be blocked on a FIFO: stop them.
  [[ $rc -ne 0 ]] && kill $(jobs -p) 2>/dev/null
  wait
  cleanup_feed
  [[ $rc -ne 0 ]] && return "$rc"
  [[ "$(cat "$TMP/src1.gzrc")" == 0 && "$(cat "$TMP/src2.gzrc")" == 0 ]] || { echo "gzip reported a damaged source file: $(head -c 200 "$TMP"/src?.gzerr 2>/dev/null)" >&2; return 98; }
  return "$rc"
}

ids_ascending() {  # is every read id >= the previous one? reads the decompressed stream
  mawk_or_awk 'NR % 4 == 1 { if (NR > 1 && ($0 "") < (p "")) { bad = 1; exit } p = $0 } END { exit bad }'
}
mawk_or_awk() { if command -v mawk >/dev/null 2>&1; then mawk "$@"; else awk "$@"; fi; }

# The round trip is exact for read ids of the form "@NAME/1" and "@NAME/2" with
# no comment after the name (DNBSEQ style). Refuse anything else up front
# rather than after hours of compression.
check_id_format() {  # $1=r1 $2=r2
  local id1 id2
  id1=$($GZ -dc < "$1" 2>/dev/null | head -n 1); id2=$($GZ -dc < "$2" 2>/dev/null | head -n 1)
  if [[ "$id1" =~ [[:space:]] || "$id2" =~ [[:space:]] || "$id1" != */1 || "$id2" != */2 || "${id1%/1}" != "${id2%/2}" ]]; then
    echo "ERROR: unsupported read id format: R1 '$id1', R2 '$id2' (expected '@NAME/1' and '@NAME/2' without comments)" >&2
    return 1
  fi
}

# ---------------------------------------------------------------- archive
archive_lane() {
  local r1=$1 r2=$2 base=$3
  local final="$OUT/$base.unaligned.cram" work="$OUT/$base.unaligned.cram.unverified" manifest="$OUT/$base.unaligned.cram.manifest.txt"
  if [[ -e "$final" ]]; then log "$base: archive already exists, skipping"; return 0; fi
  local opts="cram,version=3.1,archive" t0 t1 t2
  local insize=$(( $(stat -c %s "$r1") + $(stat -c %s "$r2") ))
  local avail; avail=$(df -PB1 "$OUT" | awk 'NR==2{print $4}')
  local need=$insize; [[ $REORDER -eq 1 ]] && need=$((insize * 4))
  [[ "$avail" -ge "$need" ]] || { echo "ERROR: $base: not enough free space in $OUT ($(gib "$avail") available, about $(gib "$need") needed)" >&2; return 1; }

  check_id_format "$r1" "$r2" || return 1

  if [[ $REORDER -eq 1 ]]; then
    log "$base: checking that read ids are in ascending order"
    $GZ -dc < "$r1" 2>/dev/null | ids_ascending
    local st=("${PIPESTATUS[@]}")
    if [[ ${st[1]} -ne 0 ]]; then
      echo "ERROR: $base: read ids are not in ascending order, so --reorder could not give the original files back. Run without --reorder." >&2
      return 1
    fi
  fi

  log "$base: compressing $(gib "$insize") of FASTQ.gz$([[ $REORDER -eq 1 ]] && echo ' (reordered)')"
  t0=$(now)
  rm -f "$work"
  build_archive "$r1" "$r2" "$work" "$opts" "$REORDER" || { echo "ERROR: $base: compression failed: $(tail -q -n 2 "$TMP/import.err" "$TMP/sort.err" 2>/dev/null | tr "\n" " ")" >&2; rm -f "$work"; return 1; }
  t1=$(now)
  cp "$TMP/src1.digest" "$TMP/a1.digest"; cp "$TMP/src2.digest" "$TMP/a2.digest"

  log "$base: restoring FASTQ from the archive and comparing with the source"
  rm -f "$TMP"/v.*
  restore_digest "$work" "$REORDER" "$TMP/v" || { echo "ERROR: $base: restoring from the archive failed (left as $work): $(head -c 300 "$TMP/v.err")" >&2; return 1; }
  t2=$(now)
  local n1 m1 c1 n2 m2 c2 rn1 rm1 rc1 rn2 rm2 rc2
  read -r n1 m1 c1 < "$TMP/a1.digest"; read -r n2 m2 c2 < "$TMP/a2.digest"
  read -r rn1 rm1 rc1 < "$TMP/v.r1.digest"; read -r rn2 rm2 rc2 < "$TMP/v.r2.digest"
  echo "  R1: reads $n1 -> $rn1   md5 $m1 -> $rm1"
  echo "  R2: reads $n2 -> $rn2   md5 $m2 -> $rm2"
  if [[ "$n1" != "$rn1" || "$n2" != "$rn2" || "$m1" != "$rm1" || "$m2" != "$rm2" || "$n1" != "$n2" || "$n1" -eq 0 ]]; then
    echo "ERROR: $base: VERIFICATION FAILED - restored FASTQ differs from the source. Archive left as $work; keep the source files." >&2
    return 1
  fi

  mv "$work" "$final"
  local asize; asize=$(stat -c %s "$final")
  local restore="samtools fastq -N -1 R1.fq -2 R2.fq -0 /dev/null -s /dev/null $(basename "$final")"
  [[ $REORDER -eq 1 ]] && restore="samtools sort -N -u $(basename "$final") | samtools fastq -N -1 R1.fq -2 R2.fq -0 /dev/null -s /dev/null -"
  {
    echo "r1_file=$(basename "$r1")"
    echo "r1_gz_bytes=$(stat -c %s "$r1")"
    echo "r1_gz_md5=$(cat "$TMP/src1.gzmd5")"
    echo "r1_reads=$n1"
    echo "r1_md5_decompressed=$m1"
    echo "r2_file=$(basename "$r2")"
    echo "r2_gz_bytes=$(stat -c %s "$r2")"
    echo "r2_gz_md5=$(cat "$TMP/src2.gzmd5")"
    echo "r2_reads=$n2"
    echo "r2_md5_decompressed=$m2"
    echo "archive=$(basename "$final")"
    echo "archive_bytes=$asize"
    echo "archive_md5=$(md5sum < "$final" | cut -d' ' -f1)"
    echo "read_order=$([[ $REORDER -eq 1 ]] && echo "reordered inside the archive; original order = ascending read id, restored by sorting" || echo "as in the source files")"
    echo "verification=PASS (FASTQ restored from the archive is byte-identical to the decompressed source files)"
    echo "restore_command=$restore"
    echo "format_options=$opts"
    echo "samtools=$ST_VERSION htslib=$HTS_VERSION"
    echo "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "minutes_compress=$(( (t1 - t0) / 60 )) minutes_verify=$(( (t2 - t1) / 60 ))"
  } > "$manifest"
  log "$base: VERIFIED  $(gib "$insize") -> $(gib "$asize") ($(awk -v a="$asize" -v b="$insize" 'BEGIN{printf "%.1f", 100*a/b}')% of FASTQ.gz)"
  TOTAL_IN=$((TOTAL_IN + insize)); TOTAL_OUT=$((TOTAL_OUT + asize))
}

# ---------------------------------------------------------------- bench
bench_row() { printf '%-30s %14s %9s %8s %8s  %s\n' "$@"; }

bench_cram() {  # $1=label $2=opts $3=reorder
  local label=$1 opts=$2 re=$3 a="$TMP/b.cram" t0 t1 t2 size verdict
  t0=$(now)
  rm -f "$a"
  if ! build_archive "$B_R1" "$B_R2" "$a" "$opts" "$re"; then bench_row "$label" - - - - "FAILED: $(head -c 120 "$TMP/import.err" "$TMP/sort.err" 2>/dev/null | tr '\n' ' ')"; return; fi
  t1=$(now)
  rm -f "$TMP"/v.*
  restore_digest "$a" "$re" "$TMP/v"; local rc=$?
  t2=$(now)
  size=$(stat -c %s "$a")
  local n1 m1 c1 n2 m2 c2 rn1 rm1 rc1 rn2 rm2 rc2
  read -r n1 m1 c1 < "$TMP/src1.digest"; read -r n2 m2 c2 < "$TMP/src2.digest"
  read -r rn1 rm1 rc1 < "$TMP/v.r1.digest"; read -r rn2 rm2 rc2 < "$TMP/v.r2.digest"
  if [[ $rc -ne 0 ]]; then verdict="RESTORE FAILED"
  elif [[ "$m1" == "$rm1" && "$m2" == "$rm2" && "$n1" == "$rn1" ]]; then verdict="byte-identical"
  elif [[ "$c1" == "$rc1" && "$c2" == "$rc2" && "$n1" == "$rn1" && "$n2" == "$rn2" ]]; then verdict="same reads, other order"
  else verdict="DIFFERENT"; fi
  B_READS=$n1
  bench_row "$label" "$size" "$(awk -v a="$size" -v b="$B_GZ" 'BEGIN{printf "%.1f%%", 100*a/b}')" $((t1 - t0)) $((t2 - t1)) "$verdict"
  rm -f "$a"
}

# General-purpose compressors are slow at their strongest settings and gain
# nothing from seeing the whole lane, so they are measured on a sample: the
# first SAMPLE_PAIRS pairs, compared with gzip of the same sample.
bench_stream() {  # $1=label $2=compress command $3=decompress command
  local label=$1 comp=$2 dec=$3 t0 t1 t2 k size=0 verdict="byte-identical"
  t0=$(now)
  for k in 1 2; do
    eval "$comp" < "$TMP/sample$k.fq" > "$TMP/b$k.bin"
    size=$((size + $(stat -c %s "$TMP/b$k.bin")))
  done
  t1=$(now)
  for k in 1 2; do
    [[ "$(eval "$dec" < "$TMP/b$k.bin" | md5sum | cut -d' ' -f1)" == "$(md5sum < "$TMP/sample$k.fq" | cut -d' ' -f1)" ]] || verdict="DIFFERENT"
  done
  t2=$(now)
  bench_row "$label" "$size" "$(awk -v a="$size" -v b="$S_GZ" 'BEGIN{printf "%.1f%%", 100*a/b}')" $((t1 - t0)) $((t2 - t1)) "$verdict"
  rm -f "$TMP"/b[12].bin
}

make_sample() {
  local k src
  S_GZ=0
  for k in 1 2; do
    src=$B_R1; [[ $k -eq 2 ]] && src=$B_R2
    $GZ -dc < "$src" 2>/dev/null | head -n $((SAMPLE_PAIRS * 4)) > "$TMP/sample$k.fq"
    S_GZ=$((S_GZ + $(gzip -6 < "$TMP/sample$k.fq" | wc -c)))
  done
}

bench() {
  B_R1=${R1S[0]}; B_R2=${R2S[0]}
  check_id_format "$B_R1" "$B_R2" || exit 1
  log "bench lane: ${BASES[0]}  threads=$THREADS mem=${MEM_GB}G$([[ $BENCH_PAIRS -gt 0 ]] && echo "  first $BENCH_PAIRS pairs only")"
  # Baseline: what the same reads take as .gz today.
  if [[ "$BENCH_PAIRS" -gt 0 ]]; then
    B_GZ=0
    local k src
    for k in 1 2; do
      src=$B_R1; [[ $k -eq 2 ]] && src=$B_R2
      B_GZ=$((B_GZ + $($GZ -dc < "$src" 2>/dev/null | head -n $((BENCH_PAIRS * 4)) | gzip -6 | wc -c)))
    done
  else
    B_GZ=$(( $(stat -c %s "$B_R1") + $(stat -c %s "$B_R2") ))
  fi
  echo
  bench_row method bytes "vs gz" "enc s" "dec s" "restored FASTQ"
  bench_row "source .fq.gz" "$B_GZ" "100.0%" - - -
  bench_cram "CRAM 3.1 normal"              "cram,version=3.1"         0
  bench_cram "CRAM 3.1 archive"             "cram,version=3.1,archive" 0
  bench_cram "CRAM 3.1 archive + reorder"   "cram,version=3.1,archive" 1
  echo
  echo "reads per file: ${B_READS:-?}.  'reorder' depends on coverage: a part of a lane understates its gain."

  SAMPLE_PAIRS=1000000; [[ "$BENCH_PAIRS" -gt 0 && "$BENCH_PAIRS" -lt "$SAMPLE_PAIRS" ]] && SAMPLE_PAIRS=$BENCH_PAIRS
  make_sample
  echo
  echo "general-purpose compressors, on at most the first $SAMPLE_PAIRS pairs (vs gzip -6 of the same pairs):"
  bench_row method bytes "vs gz" "enc s" "dec s" "restored FASTQ"
  bench_row "gzip -6" "$S_GZ" "100.0%" - - -
  if command -v zstd >/dev/null 2>&1; then
    bench_stream "zstd -19 --long=31" "zstd -19 --long=31 -T$THREADS -q -c" "zstd -d --long=31 -q -c"
  else
    bench_row "zstd -19 --long=31" - - - - "zstd not installed"
  fi
  [[ $WITH_XZ -eq 1 ]] && bench_stream "xz -9" "xz -9 -T$THREADS -c" "xz -d -c"
  rm -f "$TMP"/sample[12].fq
}

# ---------------------------------------------------------------- run
log "samtools $ST_VERSION (htslib $HTS_VERSION), threads=$THREADS, mem=${MEM_GB}G"
find_lanes
if [[ $BENCH -eq 1 ]]; then
  bench
else
  TOTAL_IN=0 TOTAL_OUT=0 FAILED=0
  for i in "${!R1S[@]}"; do
    archive_lane "${R1S[$i]}" "${R2S[$i]}" "${BASES[$i]}" || FAILED=$((FAILED + 1))
  done
  echo
  [[ $TOTAL_OUT -gt 0 ]] && echo "archived this run: $(gib "$TOTAL_IN") of FASTQ.gz -> $(gib "$TOTAL_OUT") ($(awk -v a="$TOTAL_OUT" -v b="$TOTAL_IN" 'BEGIN{printf "%.1f", 100*a/b}')%)"
  echo "lanes: ${#R1S[@]}, failed: $FAILED. The source files were not touched."
  [[ $FAILED -eq 0 ]] || exit 1
fi
