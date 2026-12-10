#!/usr/bin/env bash
# 02_fastq_archive.sh - lossless archival of paired FASTQ files without any
# alignment or reference genome.
#
# Methods (--method):
#   cram  (default) each lane (R1 + R2) becomes one unaligned CRAM 3.1 file: a
#         compressed container holding the reads exactly as they are in the
#         FASTQ - names, bases, qualities, pairing. Nothing is aligned.
#   zstd  each FASTQ file is recompressed with zstd:  X.fq.gz -> X.fq.zst
#   xz    each FASTQ file is recompressed with xz:    X.fq.gz -> X.fq.xz
#
# The source files are only read. An archive gets its final name only after the
# FASTQ restored from it has been compared with the originals.
#
# Usage:
#   bash scripts/02_fastq_archive.sh --fastq-dir DIR --out DIR [options]
#
# Options:
#   --method M        cram | zstd | xz                    (default: cram)
#   --level N         zstd level 1-22 (default 19) or xz level 0-9 (default 9)
#   --threads N       CPU threads                         (default: all)
#   --mem-gb N        memory the script may use           (default: 60% of RAM)
#   --lane TEXT       only lanes whose file name contains TEXT
#   --reorder         cram only: group similar reads before compressing
#                     (smaller file). Allowed only when the read ids of the
#                     source files are in ascending order, because the original
#                     order is then restored by sorting; the check is the same
#                     byte-for-byte comparison. Needs temporary disk space.
#   --bench           do not archive; compare all methods on one lane and print
#                     a size / time table (use with --lane)
#   --bench-pairs N   bench on the first N read pairs only (default: whole lane)

set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
source "$(dirname "${BASH_SOURCE[0]}")/lib/progress.sh"
export LC_ALL=C
export REF_PATH=/nonexistent
export REF_CACHE=

FASTQ_DIR="" OUT="" THREADS=$(nproc 2>/dev/null || echo 2) MEM_GB=""
LANE="" REORDER=0 BENCH=0 BENCH_PAIRS=0 METHOD=cram LEVEL=""
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FQDIGEST="$HERE/lib/fastq_digest.py"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --fastq-dir)   FASTQ_DIR=$2; shift 2 ;;
    --out)         OUT=$2; shift 2 ;;
    --method)      METHOD=$2; shift 2 ;;
    --level)       LEVEL=$2; shift 2 ;;
    --threads)     THREADS=$2; shift 2 ;;
    --mem-gb)      MEM_GB=$2; shift 2 ;;
    --lane)        LANE=$2; shift 2 ;;
    --reorder)     REORDER=1; shift ;;
    --bench)       BENCH=1; shift ;;
    --bench-pairs) BENCH_PAIRS=$2; shift 2 ;;
    --with-xz)     shift ;;   # accepted for compatibility: xz is always benched now
    -h|--help)     sed -n '2,32p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

log() { echo "[$(date +%H:%M:%S)] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
now() { date +%s; }
gib() { awk -v b="$1" 'BEGIN{printf "%.2f GiB", b/1073741824}'; }

[[ -n "$FASTQ_DIR" && -n "$OUT" ]] || die "--fastq-dir and --out are required (see --help)"
[[ -d "$FASTQ_DIR" ]] || die "directory not found: $FASTQ_DIR"
case "$METHOD" in cram|zstd|xz) ;; *) die "--method must be cram, zstd or xz" ;; esac
[[ $REORDER -eq 1 && "$METHOD" != cram ]] && die "--reorder works only with --method cram"
[[ -n "$LEVEL" && "$METHOD" == cram && $BENCH -eq 0 ]] && die "--level applies to zstd and xz only"
for t in python3 md5sum; do command -v "$t" >/dev/null 2>&1 || die "$t is not installed"; done
[[ -f "$FQDIGEST" ]] || die "missing $FQDIGEST"
GZ=gzip; command -v pigz >/dev/null 2>&1 && GZ=pigz

ST_VERSION="" HTS_VERSION=""
need_samtools() {
  command -v samtools >/dev/null 2>&1 || die "samtools is not installed"
  ST_VERSION=$(samtools --version | awk 'NR==1{print $2}')
  HTS_VERSION=$(samtools --version | awk 'NR==2{print $3}')
  local minor; minor=$(echo "$ST_VERSION" | awk -F. '{print $2+0}')
  [[ "${ST_VERSION%%.*}" -gt 1 || "$minor" -ge 18 ]] || die "samtools $ST_VERSION is too old; need 1.18 or newer"
}

# Compress / decompress commands of a general-purpose method.
# Sets COMP, DECOMP, EXT, TOOLVER. $1=method $2=level ('' = default)
stream_cmds() {
  local m=$1 l=$2
  case "$m" in
    zstd)
      command -v zstd >/dev/null 2>&1 || return 1
      l=${l:-19}
      COMP="zstd -$l -T$THREADS -q -c"; [[ $l -gt 19 ]] && COMP="zstd --ultra -$l -T$THREADS -q -c"
      DECOMP="zstd -d -q -c"; EXT=zst; TOOLVER=$(zstd --version | head -1 | sed 's/^[* ]*//; s/[* ]*$//') ;;
    xz)
      command -v xz >/dev/null 2>&1 || return 1
      l=${l:-9}
      COMP="xz -$l -T$THREADS -c"
      DECOMP="xz -d -c"; EXT=xz; TOOLVER=$(xz --version | head -1) ;;
  esac
}

if [[ -z "$MEM_GB" ]]; then
  MEM_GB=$(awk '/MemTotal/{printf "%d", $2/1048576*0.6}' /proc/meminfo); [[ "$MEM_GB" -lt 2 ]] && MEM_GB=2
fi
# Memory per sorting thread, leaving room for the compressor.
SORT_MEM_MB=$(( MEM_GB * 1024 * 6 / 10 / THREADS )); [[ $SORT_MEM_MB -lt 256 ]] && SORT_MEM_MB=256

mkdir -p "$OUT" || die "cannot create $OUT"
OUT=$(cd "$OUT" && pwd)
# Two work areas: TMP for large temporary files, next to the output; P for
# named pipes and small state files. Pipes cannot be created on Windows drives
# mounted in WSL (/mnt/c, /mnt/d), so P lives on the Linux side.
TMP=$(mktemp -d "$OUT/tmp.XXXXXX") || die "cannot write to $OUT"
P=$(mktemp -d "${TMPDIR:-/tmp}/fqarch.XXXXXX") || die "cannot create a work directory in ${TMPDIR:-/tmp}"
trap 'progress_stop; rm -rf "$TMP" "$P"' EXIT
mkfifo "$P/probe" 2>/dev/null || die "cannot create named pipes in ${TMPDIR:-/tmp}; set TMPDIR to a directory on a Linux filesystem"
rm -f "$P/probe"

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

# Decompress one source file once, feeding three consumers through pipes:
# the MD5 of the .gz itself, the digests of the decompressed FASTQ, and the
# reader that builds the archive. $1=file $2=tag(1|2) $3=pipe for the reader
feed_source() {
  local f=$1 k=$2 dst=$3
  mkfifo "$P/gz$k" "$P/raw$k"
  md5sum < "$P/gz$k" | cut -d' ' -f1 > "$P/src$k.gzmd5" &
  python3 "$FQDIGEST" < "$P/raw$k" > "$P/src$k.digest" &
  {
    if [[ "$BENCH_PAIRS" -gt 0 && "$BENCH" -eq 1 ]]; then
      $GZ -dc < "$f" 2>/dev/null | head -n $((BENCH_PAIRS * 4)) | tee "$P/raw$k" > "$dst"
      echo 0 > "$P/src$k.gzrc"; : > "$P/gz$k"
    else
      tee "$P/gz$k" < "$f" | $GZ -dc 2> "$P/src$k.gzerr" | tee "$P/raw$k" > "$dst"
      echo "${PIPESTATUS[1]}" > "$P/src$k.gzrc"
    fi
  } &
}
cleanup_feed() { rm -f "$P"/gz[12] "$P"/raw[12] "$P"/in[12]; }
source_intact() {  # $1 = tag(s) to check
  local k
  for k in "$@"; do
    [[ "$(cat "$P/src$k.gzrc" 2>/dev/null)" == 0 ]] || { echo "gzip reported a damaged source file: $(head -c 200 "$P/src$k.gzerr" 2>/dev/null)" >&2; return 1; }
  done
}

# Restore FASTQ from a CRAM archive into two pipes and digest both streams.
# $1=archive $2=reordered(0/1); results in $P/v.r1.digest and $P/v.r2.digest
restore_digest() {
  local a=$1 re=$2 p="$P/v" rc
  rm -f "$p".*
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
  [[ $rc -ne 0 ]] && kill "$d1" "$d2" 2>/dev/null
  wait "$d1" "$d2"
  rm -f "$p.o1" "$p.o2"
  [[ -s "$p.other" || -s "$p.single" ]] && rc=99
  return "$rc"
}

# Build one CRAM archive from a lane. $1=r1 $2=r2 $3=output $4=format options $5=reorder
build_archive() {
  local r1=$1 r2=$2 out=$3 opts=$4 re=$5 rc
  mkfifo "$P/in1" "$P/in2"
  feed_source "$r1" 1 "$P/in1"
  feed_source "$r2" 2 "$P/in2"
  if [[ "$re" -eq 1 ]]; then
    samtools import -@ 2 -u -1 "$P/in1" -2 "$P/in2" 2> "$P/import.err" \
      | samtools sort -@ "$THREADS" -m "${SORT_MEM_MB}M" -M -T "$TMP/msort" -O "$opts" -o "$out" - 2> "$P/sort.err"
    rc=$(( PIPESTATUS[0] + PIPESTATUS[1] ))
  else
    samtools import -@ "$THREADS" -1 "$P/in1" -2 "$P/in2" -O "$opts" -o "$out" 2> "$P/import.err"
    rc=$?
  fi
  # If the builder failed, its feeders may be blocked on a pipe: stop them.
  [[ $rc -ne 0 ]] && kill $(jobs -p) 2>/dev/null
  wait
  cleanup_feed
  [[ $rc -ne 0 ]] && return "$rc"
  source_intact 1 2 || return 98
}

# Compress one FASTQ file with a general-purpose method. $1=source $2=tag $3=output
build_stream() {
  local src=$1 k=$2 out=$3 rc
  mkfifo "$P/in$k"
  feed_source "$src" "$k" "$P/in$k"
  eval "$COMP" < "$P/in$k" > "$out" 2> "$P/comp.err"
  rc=$?
  [[ $rc -ne 0 ]] && kill $(jobs -p) 2>/dev/null
  wait
  cleanup_feed
  [[ $rc -ne 0 ]] && return "$rc"
  source_intact "$k" || return 98
}

mawk_or_awk() { if command -v mawk >/dev/null 2>&1; then mawk "$@"; else awk "$@"; fi; }
ids_ascending() {  # is every read id >= the previous one? reads the decompressed stream
  mawk_or_awk 'NR % 4 == 1 { if (NR > 1 && ($0 "") < (p "")) { bad = 1; exit } p = $0 } END { exit bad }'
}

# The CRAM round trip is exact for read ids of the form "@NAME/1" and "@NAME/2"
# with no comment after the name (DNBSEQ style). Refuse anything else up front
# rather than after hours of compression.
check_id_format() {  # $1=r1 $2=r2
  local id1 id2
  id1=$($GZ -dc < "$1" 2>/dev/null | head -n 1); id2=$($GZ -dc < "$2" 2>/dev/null | head -n 1)
  if [[ "$id1" =~ [[:space:]] || "$id2" =~ [[:space:]] || "$id1" != */1 || "$id2" != */2 || "${id1%/1}" != "${id2%/2}" ]]; then
    echo "ERROR: read id format not supported by --method cram: R1 '$id1', R2 '$id2' (expected '@NAME/1' and '@NAME/2' without comments). zstd and xz accept any FASTQ." >&2
    return 1
  fi
}

have_space() {  # $1=base $2=bytes needed
  local avail; avail=$(df -PB1 "$OUT" | awk 'NR==2{print $4}')
  [[ "$avail" -ge "$2" ]] || { echo "ERROR: $1: not enough free space in $OUT ($(gib "$avail") available, about $(gib "$2") needed)" >&2; return 1; }
}

source_lines() {  # manifest lines describing the two source files; needs n1 m1 fb1 nb1 and n2 m2 fb2 nb2
  echo "r1_file=$(basename "$1")"
  echo "r1_gz_bytes=$(stat -c %s "$1")"
  echo "r1_gz_md5=$(cat "$P/keep1.gzmd5")"
  echo "r1_reads=$n1"
  echo "r1_md5_decompressed=$m1"
  echo "r1_fastq_bytes=$fb1"
  echo "r1_bases=$nb1"
  echo "r2_file=$(basename "$2")"
  echo "r2_gz_bytes=$(stat -c %s "$2")"
  echo "r2_gz_md5=$(cat "$P/keep2.gzmd5")"
  echo "r2_reads=$n2"
  echo "r2_md5_decompressed=$m2"
  echo "r2_fastq_bytes=$fb2"
  echo "r2_bases=$nb2"
}

report_lane() {  # $1=base $2=input bytes $3=output bytes $4=seconds compressing $5=seconds verifying
  log "$1: VERIFIED  $(gib "$2") -> $(gib "$3") ($(awk -v a="$3" -v b="$2" 'BEGIN{s = (b-a)/1073741824; if (s > -0.005 && s < 0.005) s = 0; printf "%.1f%% of FASTQ.gz, saved %.2f GiB", 100*a/b, s}')) in $(hms $(($4 + $5))) (compress $(hms "$4"), read back and compare $(hms "$5"))"
  TOTAL_IN=$((TOTAL_IN + $2)); TOTAL_OUT=$((TOTAL_OUT + $3))
  LAST_TC=$4; LAST_TV=$5
}

# Live progress of one phase of the current lane; the step context (how many
# bytes of lanes this run has to do and has done) comes from the main loop.
# $1=stage(compress|verify) $2=bytes this phase reads in total $3=bytes of them already read; then the files
progress_phase() {
  local stage=$1 total=$2 before=$3; shift 3
  progress_start --label "lane ${LANE_NO:-1}/${LANES_TODO:-1} $stage" --stage "$stage" --phase-total "$total" --phase-before "$before" \
    --item-bytes "${CUR_BYTES:-0}" --step-total "${STEP_BYTES:-0}" --step-done "${DONE_BYTES:-0}" --ratio "${RATIO:-0.3}" --step-start "${STEP_T0:-0}" -- "$@"
}

# ---------------------------------------------------------------- archive: cram
archive_lane_cram() {
  local r1=$1 r2=$2 base=$3
  local final="$OUT/$base.unaligned.cram" work="$OUT/$base.unaligned.cram.unverified" manifest="$OUT/$base.unaligned.cram.manifest.txt"
  if [[ -e "$final" ]]; then log "$base: archive already exists, skipping"; return 0; fi
  local opts="cram,version=3.1,archive" t0 t1 t2
  local insize=$(( $(stat -c %s "$r1") + $(stat -c %s "$r2") ))
  local need=$insize; [[ $REORDER -eq 1 ]] && need=$((insize * 4))
  have_space "$base" "$need" || return 1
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
  progress_phase compress "$insize" 0 "$r1" "$r2"
  build_archive "$r1" "$r2" "$work" "$opts" "$REORDER" || { progress_stop; echo "ERROR: $base: compression failed: $(tail -q -n 2 "$P/import.err" "$P/sort.err" 2>/dev/null | tr "\n" " ")" >&2; rm -f "$work"; return 1; }
  progress_stop
  t1=$(now)
  local k; for k in 1 2; do cp "$P/src$k.digest" "$P/keep$k.digest"; cp "$P/src$k.gzmd5" "$P/keep$k.gzmd5"; done

  log "$base: restoring FASTQ from the archive and comparing with the source"
  progress_phase verify "$(stat -c %s "$work")" 0 "$work"
  restore_digest "$work" "$REORDER" || { progress_stop; echo "ERROR: $base: restoring from the archive failed (left as $work): $(head -c 300 "$P/v.err")" >&2; return 1; }
  progress_stop
  t2=$(now)
  local n1 m1 c1 fb1 nb1 n2 m2 c2 fb2 nb2 rn1 rm1 rc1 rn2 rm2 rc2 _
  read -r n1 m1 c1 fb1 nb1 < "$P/keep1.digest"; read -r n2 m2 c2 fb2 nb2 < "$P/keep2.digest"
  read -r rn1 rm1 rc1 _ < "$P/v.r1.digest"; read -r rn2 rm2 rc2 _ < "$P/v.r2.digest"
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
    echo "method=cram"
    source_lines "$r1" "$r2"
    echo "archive=$(basename "$final")"
    echo "archive_bytes=$asize"
    echo "archive_md5=$(md5sum < "$final" | cut -d' ' -f1)"
    echo "read_order=$([[ $REORDER -eq 1 ]] && echo "reordered inside the archive; original order = ascending read id, restored by sorting" || echo "as in the source files")"
    echo "verification=PASS (FASTQ restored from the archive is byte-identical to the decompressed source files)"
    echo "restore_command=$restore"
    echo "format_options=$opts"
    echo "tool=samtools $ST_VERSION htslib $HTS_VERSION"
    echo "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "threads=$THREADS"
    echo "seconds_compress=$((t1 - t0))"
    echo "seconds_verify=$((t2 - t1))"
  } > "$manifest"
  report_lane "$base" "$insize" "$asize" $((t1 - t0)) $((t2 - t1))
}

# ---------------------------------------------------------------- archive: zstd / xz
archive_lane_stream() {
  local r1=$1 r2=$2 base=$3 why
  local n1f n2f; n1f=$(basename "${r1%.gz}").$EXT; n2f=$(basename "${r2%.gz}").$EXT
  local manifest="$OUT/$base.$EXT.manifest.txt"
  if [[ -e "$manifest" ]]; then log "$base: archive already exists, skipping"; return 0; fi
  [[ -e "$OUT/$n1f" || -e "$OUT/$n2f" ]] && { echo "ERROR: $base: $n1f or $n2f already exists in $OUT without a manifest - refusing to overwrite" >&2; return 1; }
  local insize=$(( $(stat -c %s "$r1") + $(stat -c %s "$r2") )) t0 t1 t2 k src out before zsize
  have_space "$base" "$insize" || return 1

  log "$base: compressing $(gib "$insize") of FASTQ.gz with: $COMP"
  t0=$(now)
  for k in 1 2; do
    src=$r1; out="$OUT/$n1f"; [[ $k -eq 2 ]] && { src=$r2; out="$OUT/$n2f"; }
    rm -f "$out.unverified"
    before=0; [[ $k -eq 2 ]] && before=$(stat -c %s "$r1")
    progress_phase compress "$insize" "$before" "$src"
    build_stream "$src" "$k" "$out.unverified" || { progress_stop; why=$(tail -q -n 2 "$P/comp.err" 2>/dev/null | tr "\n" " "); echo "ERROR: $base: compression failed: ${why:-the reason is on the line above}" >&2; rm -f "$OUT/$n1f.unverified" "$OUT/$n2f.unverified"; return 1; }
    progress_stop
    cp "$P/src$k.digest" "$P/keep$k.digest"; cp "$P/src$k.gzmd5" "$P/keep$k.gzmd5"
  done
  t1=$(now)

  log "$base: decompressing the archive and comparing with the source"
  zsize=$(( $(stat -c %s "$OUT/$n1f.unverified") + $(stat -c %s "$OUT/$n2f.unverified") ))
  for k in 1 2; do
    out="$OUT/$n1f"; before=0; [[ $k -eq 2 ]] && { out="$OUT/$n2f"; before=$(stat -c %s "$OUT/$n1f.unverified"); }
    progress_phase verify "$zsize" "$before" "$out.unverified"
    eval "$DECOMP" < "$out.unverified" 2> "$P/v.err" | python3 "$FQDIGEST" > "$P/v.r$k.digest"
    [[ ${PIPESTATUS[0]} -eq 0 ]] || { progress_stop; echo "ERROR: $base: decompression failed (left as $out.unverified): $(head -c 300 "$P/v.err")" >&2; return 1; }
    progress_stop
  done
  t2=$(now)
  local n1 m1 c1 fb1 nb1 n2 m2 c2 fb2 nb2 rn1 rm1 rc1 rn2 rm2 rc2 _
  read -r n1 m1 c1 fb1 nb1 < "$P/keep1.digest"; read -r n2 m2 c2 fb2 nb2 < "$P/keep2.digest"
  read -r rn1 rm1 rc1 _ < "$P/v.r1.digest"; read -r rn2 rm2 rc2 _ < "$P/v.r2.digest"
  echo "  R1: reads $n1 -> $rn1   md5 $m1 -> $rm1"
  echo "  R2: reads $n2 -> $rn2   md5 $m2 -> $rm2"
  if [[ "$n1" != "$n2" ]]; then
    echo "ERROR: $base: the source files hold different numbers of reads (R1 $n1, R2 $n2) - they are not a matching pair. Nothing archived." >&2
    rm -f "$OUT/$n1f.unverified" "$OUT/$n2f.unverified"
    return 1
  fi
  if [[ "$n1" != "$rn1" || "$n2" != "$rn2" || "$m1" != "$rm1" || "$m2" != "$rm2" || "$n1" -eq 0 ]]; then
    echo "ERROR: $base: VERIFICATION FAILED - decompressed FASTQ differs from the source. Archives left as *.unverified; keep the source files." >&2
    return 1
  fi

  mv "$OUT/$n1f.unverified" "$OUT/$n1f"; mv "$OUT/$n2f.unverified" "$OUT/$n2f"
  local s1 s2; s1=$(stat -c %s "$OUT/$n1f"); s2=$(stat -c %s "$OUT/$n2f")
  {
    echo "method=$METHOD"
    source_lines "$r1" "$r2"
    echo "r1_archive=$n1f"
    echo "r1_archive_bytes=$s1"
    echo "r1_archive_md5=$(md5sum < "$OUT/$n1f" | cut -d' ' -f1)"
    echo "r2_archive=$n2f"
    echo "r2_archive_bytes=$s2"
    echo "r2_archive_md5=$(md5sum < "$OUT/$n2f" | cut -d' ' -f1)"
    echo "read_order=as in the source files"
    echo "verification=PASS (decompressed archives are byte-identical to the decompressed source files)"
    echo "restore_command=$DECOMP < FILE.$EXT > FILE"
    echo "compress_command=$COMP"
    echo "tool=$TOOLVER"
    echo "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "threads=$THREADS"
    echo "seconds_compress=$((t1 - t0))"
    echo "seconds_verify=$((t2 - t1))"
  } > "$manifest"
  report_lane "$base" "$insize" "$((s1 + s2))" $((t1 - t0)) $((t2 - t1))
}

# ---------------------------------------------------------------- bench
bench_row() { printf '%-30s %14s %9s %8s %8s  %s\n' "$@"; }

bench_cram() {  # $1=label $2=opts $3=reorder
  local label=$1 opts=$2 re=$3 a="$TMP/b.cram" t0 t1 t2 size verdict
  t0=$(now)
  rm -f "$a"
  if ! build_archive "$B_R1" "$B_R2" "$a" "$opts" "$re"; then bench_row "$label" - - - - "FAILED: $(tail -q -n 1 "$P/import.err" "$P/sort.err" 2>/dev/null | tr '\n' ' ')"; rm -f "$a"; return; fi
  t1=$(now)
  restore_digest "$a" "$re"; local rc=$?
  t2=$(now)
  size=$(stat -c %s "$a")
  local n1 m1 c1 n2 m2 c2 rn1 rm1 rc1 rn2 rm2 rc2
  local _
  read -r n1 m1 c1 _ < "$P/src1.digest"; read -r n2 m2 c2 _ < "$P/src2.digest"
  read -r rn1 rm1 rc1 _ < "$P/v.r1.digest"; read -r rn2 rm2 rc2 _ < "$P/v.r2.digest"
  if [[ $rc -ne 0 ]]; then verdict="RESTORE FAILED"
  elif [[ "$m1" == "$rm1" && "$m2" == "$rm2" && "$n1" == "$rn1" ]]; then verdict="byte-identical"
  elif [[ "$c1" == "$rc1" && "$c2" == "$rc2" && "$n1" == "$rn1" && "$n2" == "$rn2" ]]; then verdict="same reads, other order"
  else verdict="DIFFERENT"; fi
  B_READS=$n1
  bench_row "$label" "$size" "$(awk -v a="$size" -v b="$B_GZ" 'BEGIN{printf "%.1f%%", 100*a/b}')" $((t1 - t0)) $((t2 - t1)) "$verdict"
  rm -f "$a"
}

# General-purpose compressors are slow at their strongest settings and their
# ratio does not depend on how much of the lane they see, so they are measured
# on a sample: the first SAMPLE_PAIRS pairs, compared with gzip of that sample.
bench_stream() {  # $1=method; uses its default level
  local m=$1 t0 t1 t2 k size=0 verdict="byte-identical" label
  if ! stream_cmds "$m" ""; then bench_row "$m" - - - - "not installed"; return; fi
  label=${COMP%% -T*}; label=${label% }
  t0=$(now)
  for k in 1 2; do
    eval "$COMP" < "$TMP/sample$k.fq" > "$TMP/b$k.bin"
    size=$((size + $(stat -c %s "$TMP/b$k.bin")))
  done
  t1=$(now)
  for k in 1 2; do
    [[ "$(eval "$DECOMP" < "$TMP/b$k.bin" | md5sum | cut -d' ' -f1)" == "$(md5sum < "$TMP/sample$k.fq" | cut -d' ' -f1)" ]] || verdict="DIFFERENT"
  done
  t2=$(now)
  bench_row "$label" "$size" "$(awk -v a="$size" -v b="$S_GZ" 'BEGIN{printf "%.1f%%", 100*a/b}')" $((t1 - t0)) $((t2 - t1)) "$verdict"
  STREAM_NOTE="$STREAM_NOTE  $label ~$(awk -v s=$((t1 - t0)) -v r="${B_READS:-0}" -v n="$S_PAIRS" 'BEGIN{if (n > 0) printf "%.1f h", s * r / n / 3600; else printf "?"}')"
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
  S_PAIRS=$(( $(wc -l < "$TMP/sample1.fq") / 4 ))
}

bench() {
  need_samtools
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
  STREAM_NOTE=""
  echo
  echo "general-purpose compressors, on the first $S_PAIRS pairs (vs gzip -6 of the same pairs):"
  bench_row method bytes "vs gz" "enc s" "dec s" "restored FASTQ"
  bench_row "gzip -6" "$S_GZ" "100.0%" - - -
  bench_stream zstd
  bench_stream xz
  echo
  echo "estimated time to compress all ${B_READS:-?} read pairs benched above:$STREAM_NOTE"
  rm -f "$TMP"/sample[12].fq
}

# ---------------------------------------------------------------- run
find_lanes
if [[ $BENCH -eq 1 ]]; then
  bench
else
  if [[ "$METHOD" == cram ]]; then
    need_samtools
    log "method=cram (samtools $ST_VERSION, htslib $HTS_VERSION), threads=$THREADS, mem=${MEM_GB}G"
  else
    stream_cmds "$METHOD" "$LEVEL" || die "$METHOD is not installed"
    log "method=$METHOD ($TOOLVER), threads=$THREADS"
  fi
  TOTAL_IN=0 TOTAL_OUT=0 FAILED=0
  # What this run has to do, for the progress display: lanes without an archive.
  lane_done() {
    if [[ "$METHOD" == cram ]]; then [[ -e "$OUT/$1.unaligned.cram" ]]; else [[ -e "$OUT/$1.$EXT.manifest.txt" ]]; fi
  }
  lane_bytes() { echo $(( $(stat -c %s "${R1S[$1]}") + $(stat -c %s "${R2S[$1]}") )); }
  STEP_BYTES=0 LANES_TODO=0 DONE_BYTES=0 LANE_NO=0 CUR_BYTES=0 SUM_TC=0 SUM_TV=0 LAST_TC=0 LAST_TV=0
  for i in "${!R1S[@]}"; do
    lane_done "${BASES[$i]}" && continue
    LANES_TODO=$((LANES_TODO + 1)); STEP_BYTES=$((STEP_BYTES + $(lane_bytes "$i")))
  done
  # How long reading back takes relative to compressing: measured on the lanes
  # already archived here if there are any, otherwise a starting guess that is
  # replaced as soon as the first lane of this run is finished.
  case "$METHOD" in cram) RATIO=0.35; MGLOB="*.unaligned.cram.manifest.txt" ;; zstd) RATIO=0.05; MGLOB="*.zst.manifest.txt" ;; *) RATIO=0.15; MGLOB="*.xz.manifest.txt" ;; esac
  measured=$(cat "$OUT"/$MGLOB 2>/dev/null | awk -F= '$1=="seconds_compress"{c+=$2} $1=="seconds_verify"{v+=$2} END{if (c > 0) printf "%.4f", v/c}')
  [[ -n "$measured" ]] && RATIO=$measured
  [[ $LANES_TODO -gt 0 ]] && log "lanes to archive in this run: $LANES_TODO of ${#R1S[@]} ($(gib "$STEP_BYTES") of FASTQ.gz)"
  STEP_T0=$(now)
  for i in "${!R1S[@]}"; do
    todo=1; lane_done "${BASES[$i]}" && todo=0
    if [[ $todo -eq 1 ]]; then LANE_NO=$((LANE_NO + 1)); CUR_BYTES=$(lane_bytes "$i"); fi
    if [[ "$METHOD" == cram ]]; then
      archive_lane_cram "${R1S[$i]}" "${R2S[$i]}" "${BASES[$i]}"; rc=$?
    else
      archive_lane_stream "${R1S[$i]}" "${R2S[$i]}" "${BASES[$i]}"; rc=$?
    fi
    [[ $rc -ne 0 ]] && FAILED=$((FAILED + 1))
    [[ $todo -eq 1 ]] || continue
    if [[ $rc -eq 0 ]]; then
      DONE_BYTES=$((DONE_BYTES + CUR_BYTES)); SUM_TC=$((SUM_TC + LAST_TC)); SUM_TV=$((SUM_TV + LAST_TV))
      [[ $SUM_TC -gt 0 ]] && RATIO=$(awk -v c="$SUM_TC" -v v="$SUM_TV" 'BEGIN{printf "%.4f", v/c}')
    else
      STEP_BYTES=$((STEP_BYTES - CUR_BYTES))   # a failed lane is not part of the remaining work
    fi
  done
  echo
  [[ $TOTAL_OUT -gt 0 ]] && echo "archived this run: $(gib "$TOTAL_IN") of FASTQ.gz -> $(gib "$TOTAL_OUT") ($(awk -v a="$TOTAL_OUT" -v b="$TOTAL_IN" 'BEGIN{printf "%.1f", 100*a/b}')%)"
  echo "lanes: ${#R1S[@]}, failed: $FAILED. The source files were not touched."
  [[ $FAILED -eq 0 ]] || exit 1
fi
