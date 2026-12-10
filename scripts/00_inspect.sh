#!/usr/bin/env bash
# 00_inspect.sh - read-only inspection of FASTQ and BAM inputs before archival
# compression. Nothing is modified: the script only reads the inputs and writes
# a text report (plus checksums in --full mode) into the output directory.
#
# Usage:
#   bash scripts/00_inspect.sh --fastq-dir DIR [--bam FILE] [options]
#
# Options:
#   --fastq-dir DIR   directory with *.fq.gz / *.fastq.gz files
#   --bam FILE        BAM file to inspect (needs samtools)
#   --out DIR         where to write the report        (default: ./inspect_out)
#   --sample-mb N     quick mode: read only the first N MB of each FASTQ (default: 256)
#   --full            read every FASTQ completely: gzip integrity, exact read
#                     counts, MD5 of compressed and decompressed data, R1/R2
#                     pairing over the whole file
#   --threads N       CPU threads to use                (default: all)
#   --bam-reads N     BAM records to sample             (default: 1000000)

set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
export LC_ALL=C

FASTQ_DIR=""
BAM=""
OUT="./inspect_out"
SAMPLE_MB=256
FULL=0
THREADS=$(nproc 2>/dev/null || echo 2)
BAM_READS=1000000

while [[ $# -gt 0 ]]; do
  case "$1" in
    --fastq-dir) FASTQ_DIR=$2; shift 2 ;;
    --bam)       BAM=$2; shift 2 ;;
    --out)       OUT=$2; shift 2 ;;
    --sample-mb) SAMPLE_MB=$2; shift 2 ;;
    --full)      FULL=1; shift ;;
    --threads)   THREADS=$2; shift 2 ;;
    --bam-reads) BAM_READS=$2; shift 2 ;;
    -h|--help)   sed -n '2,20p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

if [[ -z "$FASTQ_DIR" && -z "$BAM" ]]; then
  echo "Give --fastq-dir DIR and/or --bam FILE (see --help)." >&2
  exit 2
fi

mkdir -p "$OUT" || { echo "Cannot create $OUT" >&2; exit 1; }
OUT=$(cd "$OUT" && pwd)
# Work files are small, and named pipes cannot be created on Windows drives
# mounted in WSL (/mnt/c, /mnt/d), so they live on the Linux side.
TMP=$(mktemp -d "${TMPDIR:-/tmp}/inspect.XXXXXX") || { echo "Cannot create a work directory in ${TMPDIR:-/tmp}" >&2; exit 1; }
trap 'rm -rf "$TMP"' EXIT
REPORT="$OUT/report.txt"
: > "$REPORT"

SAMPLE_BYTES=$((SAMPLE_MB * 1024 * 1024))
GZ=gzip
command -v pigz >/dev/null 2>&1 && GZ=pigz
AWK=awk
command -v mawk >/dev/null 2>&1 && AWK=mawk

say()  { echo "$@" | tee -a "$REPORT"; }
note() { echo "[$(date +%H:%M:%S)] $*" >&2; }
have() { command -v "$1" >/dev/null 2>&1; }
gib()  { awk -v b="$1" 'BEGIN{printf "%.2f GiB", b/1073741824}'; }

# ---------------------------------------------------------------- environment
section_env() {
  say "===== ENVIRONMENT ====="
  say "date=$(date -u +%Y-%m-%dT%H:%M:%SZ)  mode=$([[ $FULL -eq 1 ]] && echo full || echo "sample(${SAMPLE_MB}MB)")"
  say "kernel=$(uname -r)"
  [[ -r /etc/os-release ]] && say "os=$(. /etc/os-release; echo "$PRETTY_NAME")"
  say "cpu=$(grep -m1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2- | sed 's/^ //')"
  local flags
  flags=$(grep -m1 '^flags' /proc/cpuinfo 2>/dev/null | tr ' ' '\n' | grep -E '^(sse4_1|avx2|avx512bw)$' | tr '\n' ' ')
  say "threads_visible=$(nproc 2>/dev/null)  threads_used=$THREADS  simd=${flags:-none}"
  say "mem_total_gb=$(awk '/MemTotal/{printf "%.1f",$2/1048576}' /proc/meminfo)  mem_available_gb=$(awk '/MemAvailable/{printf "%.1f",$2/1048576}' /proc/meminfo)  swap_gb=$(awk '/SwapTotal/{printf "%.1f",$2/1048576}' /proc/meminfo)"
  say "--- free space (path fstype size avail) ---"
  local p
  for p in "$OUT" "${FASTQ_DIR:-}" "${BAM:+$(dirname "$BAM")}" "$HOME"; do
    [[ -n "$p" && -e "$p" ]] && say "$p  $(df -PTh "$p" 2>/dev/null | awk 'NR==2{print $2, $3, $5}')"
  done
  say "--- tools ---"
  local t v
  for t in samtools bgzip gzip pigz zstd xz bzip2 python3 bwa bwa-mem2 minimap2 spring fqzcomp5 docker conda mamba micromamba; do
    if have "$t"; then
      case "$t" in
        samtools) v=$(samtools --version 2>/dev/null | head -2 | tr '\n' ' ') ;;
        bgzip|gzip|pigz|zstd|xz|python3|minimap2|docker|conda|mamba|micromamba)
                  v=$("$t" --version 2>&1 | head -1) ;;
        *)        v="present" ;;
      esac
      say "$t: $v"
    else
      say "$t: -"
    fi
  done
  say "awk: $AWK ($($AWK -W version 2>&1 | head -1))  gunzip: $GZ"
  say ""
}

# ---------------------------------------------------------------- FASTQ
write_fastq_awk() {
cat > "$TMP/fastq.awk" <<'AWK'
# Per-file FASTQ statistics. Portable awk (mawk / gawk).
# Variables: FULL (1 = whole file was read), QSTEP (per-base stats on every
# QSTEP-th read), NAMEN (write the first NAMEN read ids to NAMEFILE),
# NAMECMD (full mode: pipe every read id into this command).
function commit(   i, L, nm, k, t) {
  n++
  nm = h_name
  if (substr(nm, 1, 1) != "@") bad_at++
  k = index(nm, " "); if (k == 0) k = index(nm, "\t")
  if (k > 0) { with_comment++; if (comment_ex == "") comment_ex = nm; nm = substr(nm, 1, k - 1) }
  if (nm ~ /\/1$/) suf1++; else if (nm ~ /\/2$/) suf2++
  sub(/\/[12]$/, "", nm)
  if (n == 1) first = h_name
  last = h_name
  if (n > 1 && (nm "") < (prev "")) {
    descents++
    if (descents <= 3) desc_ex[descents] = prev " -> " nm
  }
  prev = nm
  if (n <= NAMEN) print nm > NAMEFILE
  if (NAMECMD != "") print nm | NAMECMD
  L = length(h_seq)
  len[L]++
  bases += L
  if (L != length(h_qual)) len_mismatch++
  if (h_plus != "+") plus_nonbare++
  if (h_seq ~ /[^ACGTN]/) { non_acgtn++; if (nonacgtn_ex == "") nonacgtn_ex = substr(h_seq, 1, 60) }
  if (n % QSTEP == 0) {
    qreads++
    qbases += L
    t = h_seq; nN += gsub(/N/, "", t)
    t = h_seq; nGC += gsub(/[GC]/, "", t)
    for (i = 1; i <= L; i++) q[substr(h_qual, i, 1)]++
  }
}
BEGIN { for (i = 33; i < 127; i++) ord[sprintf("%c", i)] = i }
{
  r = NR % 4
  if (r == 1) c_name = $0
  else if (r == 2) c_seq = $0
  else if (r == 3) c_plus = $0
  else {
    if (held) commit()
    h_name = c_name; h_seq = c_seq; h_plus = c_plus; h_qual = $0; held = 1
  }
}
END {
  # In sample mode the stream is cut mid-record, so the last record is dropped.
  if (FULL && held) commit()
  if (NAMECMD != "") close(NAMECMD)
  printf "reads\t%d\n", n
  printf "bases\t%.0f\n", bases
  printf "trailing_lines\t%d\n", (FULL ? NR % 4 : 0)
  printf "first\t%s\n", first
  printf "last\t%s\n", last
  printf "bad_at\t%d\n", bad_at
  printf "with_comment\t%d\n", with_comment
  printf "comment_ex\t%s\n", comment_ex
  printf "suf1\t%d\n", suf1
  printf "suf2\t%d\n", suf2
  printf "descents\t%d\n", descents
  for (i = 1; i <= 3; i++) if (i in desc_ex) printf "descent_ex\t%s\n", desc_ex[i]
  printf "len_mismatch\t%d\n", len_mismatch
  printf "plus_nonbare\t%d\n", plus_nonbare
  printf "non_acgtn\t%d\n", non_acgtn
  printf "non_acgtn_ex\t%s\n", nonacgtn_ex
  printf "qreads\t%d\n", qreads
  printf "qbases\t%.0f\n", qbases
  printf "nN\t%.0f\n", nN
  printf "nGC\t%.0f\n", nGC
  for (L in len) printf "len\t%d\t%d\n", L, len[L]
  for (c in q) printf "q\t%d\t%.0f\n", ord[c] - 33, q[c]
}
AWK
}

fastq_worker() {  # $1 = file, $2 = output prefix
  local f=$1 p=$2 size st pid1 pid2
  size=$(stat -c %s "$f")
  if [[ $FULL -eq 1 || $size -le $SAMPLE_BYTES ]]; then
    mkfifo "$p.fifo_gz" "$p.fifo_raw"
    md5sum < "$p.fifo_gz"  | cut -d' ' -f1 > "$p.gz_md5" &  pid1=$!
    md5sum < "$p.fifo_raw" | cut -d' ' -f1 > "$p.raw_md5" & pid2=$!
    tee "$p.fifo_gz" < "$f" | $GZ -dc 2> "$p.gzerr" | tee "$p.fifo_raw" \
      | $AWK -v FULL=1 -v QSTEP="$QSTEP_FULL" -v NAMEN=0 -v NAMEFILE=/dev/null \
            -v NAMECMD="md5sum | cut -d' ' -f1 > '$p.names_md5'" -f "$TMP/fastq.awk" > "$p.stats"
    st=("${PIPESTATUS[@]}")
    wait "$pid1" "$pid2"
    rm -f "$p.fifo_gz" "$p.fifo_raw"
    printf 'scan\tfull\ngzip_rc\t%s\n' "${st[1]}" >> "$p.stats"
  else
    head -c "$SAMPLE_BYTES" "$f" | $GZ -dc 2>/dev/null \
      | $AWK -v FULL=0 -v QSTEP=1 -v NAMEN=200000 -v NAMEFILE="$p.names" \
            -v NAMECMD="" -f "$TMP/fastq.awk" > "$p.stats"
    printf 'scan\tsample\n' >> "$p.stats"
  fi
  printf 'size\t%s\n' "$size" >> "$p.stats"
}

stat_get() { awk -F'\t' -v k="$2" '$1==k{print $2; exit}' "$1"; }

fastq_report_one() {  # $1 = file, $2 = prefix
  local f=$1 p=$2 s="$2.stats"
  local size reads bases scan est_factor
  size=$(stat_get "$s" size); reads=$(stat_get "$s" reads); bases=$(stat_get "$s" bases)
  scan=$(stat_get "$s" scan)
  say "--- $(basename "$f")"
  say "size=$size ($(gib "$size"))  mtime=$(date -r "$f" +%Y-%m-%d)  scan=$scan"
  if [[ "$scan" == full ]]; then
    say "reads=$reads  bases=$bases  gzip_integrity=$([[ $(stat_get "$s" gzip_rc) == 0 ]] && echo OK || echo "FAILED: $(head -c 200 "$p.gzerr")")  trailing_lines=$(stat_get "$s" trailing_lines)"
    say "md5_gz=$(cat "$p.gz_md5")  md5_decompressed=$(cat "$p.raw_md5")  md5_read_ids=$(cat "$p.names_md5")"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(basename "$f")" "$size" "$reads" "$bases" \
      "$(cat "$p.gz_md5")" "$(cat "$p.raw_md5")" "$(cat "$p.names_md5")" >> "$OUT/fastq_checksums.tsv"
  else
    est_factor=$(awk -v s="$size" -v b="$SAMPLE_BYTES" 'BEGIN{printf "%.4f", s/b}')
    say "reads_sampled=$reads  est_total_reads=$(awk -v r="$reads" -v k="$est_factor" 'BEGIN{printf "%.0f", r*k}')  est_total_bases=$(awk -v r="$bases" -v k="$est_factor" 'BEGIN{printf "%.0f", r*k}')"
  fi
  say "first_id=$(stat_get "$s" first)"
  say "last_id=$(stat_get "$s" last)"
  say "ids: mate_suffix_/1=$(stat_get "$s" suf1) /2=$(stat_get "$s" suf2) with_comment=$(stat_get "$s" with_comment) not_starting_with_@=$(stat_get "$s" bad_at) order_descents=$(stat_get "$s" descents)"
  local cx; cx=$(stat_get "$s" comment_ex); [[ -n "$cx" ]] && say "comment_example=$cx"
  awk -F'\t' '$1=="descent_ex"{print "descent_example=" $2}' "$s" | tee -a "$REPORT"
  say "format: plus_line_not_bare=$(stat_get "$s" plus_nonbare) seq_qual_len_mismatch=$(stat_get "$s" len_mismatch) reads_with_non_ACGTN=$(stat_get "$s" non_acgtn)"
  local nx; nx=$(stat_get "$s" non_acgtn_ex); [[ -n "$nx" ]] && say "non_ACGTN_example=$nx"
  awk -F'\t' '
    $1=="len" { n += $3; L[$2] = $3; if (min=="" || $2+0 < min) min = $2+0; if ($2+0 > max) max = $2+0
                if ($3 > modec) { modec = $3; mode = $2 } k++ }
    END { if (n) printf "read_length: min=%d max=%d mode=%d (%.2f%% of reads) distinct_lengths=%d\n", min, max, mode, 100*modec/n, k }' "$s" | tee -a "$REPORT"
  awk -F'\t' '
    $1=="qbases" { qb = $2 } $1=="nN" { nn = $2 } $1=="nGC" { gc = $2 } $1=="qreads" { qr = $2 }
    $1=="q" { c[$2+0] = $3; tot += $3; if (min=="" || $2+0 < min) min = $2+0; if ($2+0 > max) max = $2+0; k++ }
    END {
      if (!tot) exit
      for (v = min; v <= max; v++) if (v in c) { p = c[v]/tot; H -= p*log(p)/log(2); if (p >= 0.001) s = s sprintf(" %d:%.1f", v, 100*p) }
      printf "bases (on %d reads): N=%.4f%% GC=%.2f%%\n", qr, 100*nn/qb, 100*gc/qb
      printf "quality: distinct_values=%d phred_min=%d phred_max=%d entropy0=%.3f bits/base\n", k, min, max, H
      printf "quality_hist(phred:%%, values >=0.1%%):%s\n", s
    }' "$s" | tee -a "$REPORT"
}

section_fastq() {
  say "===== FASTQ: $FASTQ_DIR ====="
  if [[ ! -d "$FASTQ_DIR" ]]; then say "ERROR: directory not found"; say ""; return; fi
  local files=() f
  while IFS= read -r f; do files+=("$f"); done < <(find "$FASTQ_DIR" -maxdepth 1 -type f \( -name '*.fq.gz' -o -name '*.fastq.gz' \) | sort)
  if [[ ${#files[@]} -eq 0 ]]; then say "ERROR: no *.fq.gz / *.fastq.gz files found"; say ""; return; fi
  say "files=${#files[@]}"

  write_fastq_awk
  QSTEP_FULL=100
  local jobs=$(( THREADS / 2 )); [[ $jobs -lt 1 ]] && jobs=1
  [[ $FULL -eq 1 ]] && printf 'file\tgz_bytes\treads\tbases\tmd5_gz\tmd5_decompressed\tmd5_read_ids\n' > "$OUT/fastq_checksums.tsv"
  local i=0
  for f in "${files[@]}"; do
    i=$((i + 1))
    note "FASTQ $i/${#files[@]}: $(basename "$f")"
    fastq_worker "$f" "$TMP/fq$i" &
    while (( $(jobs -rp | wc -l) >= jobs )); do wait -n; done
  done
  wait

  i=0
  local tot_size=0 tot_reads=0 tot_bases=0
  for f in "${files[@]}"; do
    i=$((i + 1))
    fastq_report_one "$f" "$TMP/fq$i"
    local s="$TMP/fq$i.stats" size reads bases k=1
    size=$(stat_get "$s" size); reads=$(stat_get "$s" reads); bases=$(stat_get "$s" bases)
    [[ $(stat_get "$s" scan) == sample ]] && k=$(awk -v s="$size" -v b="$SAMPLE_BYTES" 'BEGIN{printf "%.4f", s/b}')
    tot_size=$((tot_size + size))
    tot_reads=$(awk -v a="$tot_reads" -v r="$reads" -v k="$k" 'BEGIN{printf "%.0f", a + r*k}')
    tot_bases=$(awk -v a="$tot_bases" -v r="$bases" -v k="$k" 'BEGIN{printf "%.0f", a + r*k}')
  done

  say "--- pairing (R1 vs R2) ---"
  local n=${#files[@]} a b ia ib r2 found
  for ((ia = 0; ia < n; ia++)); do
    a=${files[$ia]}
    # R1 files end in _1 / _R1 (optionally _001) before the extension.
    r2=$(echo "$a" | sed -E 's/_(R?)1((_001)?\.f(ast)?q\.gz)$/_\12\2/')
    [[ "$r2" == "$a" ]] && continue
    found=-1
    for ((ib = 0; ib < n; ib++)); do [[ "${files[$ib]}" == "$r2" ]] && found=$ib; done
    if [[ $found -lt 0 ]]; then say "$(basename "$a"): NO MATE FILE ($(basename "$r2") missing)"; continue; fi
    b=${files[$found]}
    local pa="$TMP/fq$((ia + 1))" pb="$TMP/fq$((found + 1))" verdict
    if [[ -s "$pa.names_md5" && -s "$pb.names_md5" ]]; then
      if [[ "$(cat "$pa.names_md5")" == "$(cat "$pb.names_md5")" && "$(stat_get "$pa.stats" reads)" == "$(stat_get "$pb.stats" reads)" ]]; then
        verdict="OK (all $(stat_get "$pa.stats" reads) read ids identical and in the same order)"
      else
        verdict="MISMATCH (reads $(stat_get "$pa.stats" reads) vs $(stat_get "$pb.stats" reads))"
      fi
    else
      local cmpn
      cmpn=$(paste "$pa.names" "$pb.names" 2>/dev/null | awk -F'\t' '$1!="" && $2!=""{n++; if ($1!=$2) bad++} END{printf "%d %d", n, bad}')
      verdict="first ${cmpn% *} ids compared, ${cmpn#* } differ"
    fi
    say "$(basename "$a") + $(basename "$b"): $verdict"
  done

  say "--- total ---"
  say "gz_bytes=$tot_size ($(gib "$tot_size"))  reads~$tot_reads  bases~$tot_bases  coverage_at_3.1Gb~$(awk -v b="$tot_bases" 'BEGIN{printf "%.1fx", b/3.1e9}')"
  [[ $FULL -eq 1 ]] && say "checksums written to $OUT/fastq_checksums.tsv"
  say ""
}

# ---------------------------------------------------------------- BAM
section_bam() {
  say "===== BAM: $BAM ====="
  if [[ ! -f "$BAM" ]]; then say "ERROR: file not found"; say ""; return; fi
  if ! have samtools; then say "ERROR: samtools not installed (sudo apt-get install -y samtools)"; say ""; return; fi
  local size; size=$(stat -c %s "$BAM")
  say "size=$size ($(gib "$size"))  mtime=$(date -r "$BAM" +%Y-%m-%d)"
  local idx=""
  [[ -f "$BAM.bai" ]] && idx="$BAM.bai"
  [[ -z "$idx" && -f "${BAM%.bam}.bai" ]] && idx="${BAM%.bam}.bai"
  [[ -z "$idx" && -f "$BAM.csi" ]] && idx="$BAM.csi"
  say "index=${idx:-none}"
  if samtools quickcheck "$BAM" 2> "$TMP/qc.err"; then say "quickcheck=OK (header and EOF block present)"; else say "quickcheck=FAILED $(head -c 300 "$TMP/qc.err")"; fi

  local hdr="$OUT/$(basename "$BAM").header.txt"
  samtools view -H --no-PG "$BAM" > "$hdr" 2> "$TMP/hdr.err" || { say "ERROR reading header: $(head -c 300 "$TMP/hdr.err")"; say ""; return; }
  say "full header saved to $hdr"
  say "--- header ---"
  grep '^@HD' "$hdr" | tee -a "$REPORT"
  awk -F'\t' '
    $1=="@SQ" {
      n++; sn=""; ln=0; m5=""
      for (i = 2; i <= NF; i++) {
        k = substr($i, 1, 3); v = substr($i, 4)
        if (k=="SN:") sn = v; else if (k=="LN:") ln = v + 0; else if (k=="M5:") { m5 = v; hasM5++ }
        else if (k=="UR:") { hasUR++; if (!(v in ur)) { ur[v] = 1; urn++; if (urn <= 5) url[urn] = v } }
        else if (k=="AS:") { hasAS++; if (!(v in as)) { as[v] = 1; asn++; if (asn <= 5) asl[asn] = v } }
        else if (k=="AH:") hasAH++
      }
      tot += ln
      if (n <= 25) keep[n] = sprintf("  %s\t%d\t%s", sn, ln, m5)
      if (sn=="chr1" || sn=="1") { c1 = ln; c1name = sn }
      if (sn=="chrM" || sn=="MT" || sn=="chrMT" || sn=="M") { mt = ln; mtname = sn; mtm5 = m5 }
      if (sn ~ /_alt$/) alt++
      if (sn ~ /_decoy$/ || sn=="hs37d5" || sn=="hs38d1") decoy++
      if (sn ~ /^HLA-/) hla++
      if (sn ~ /^chrUn_|_random$|^GL0|^KI2|^JH5/) unplaced++
      if (sn ~ /EBV|NC_007605/) ebv++
      if (sn ~ /phix|PhiX|lambda|Lambda/) spike++
    }
    END {
      printf "contigs=%d total_length=%.0f  with_M5=%d with_UR=%d with_AS=%d with_AH=%d\n", n, tot, hasM5, hasUR, hasAS, hasAH
      printf "categories: alt=%d decoy=%d HLA=%d unplaced/random=%d EBV=%d spike-in=%d\n", alt, decoy, hla, unplaced, ebv, spike
      g = "unknown"
      if (c1 == 248956422) g = "GRCh38/hg38"
      else if (c1 == 249250621) g = "GRCh37/hg19/b37"
      else if (c1 == 248387328) g = "T2T-CHM13v2.0"
      else if (c1 == 247249719) g = "NCBI36/hg18"
      printf "chr1: name=%s length=%d -> looks like %s;  mito: name=%s length=%d M5=%s\n", c1name, c1, g, mtname, mt, mtm5
      for (i = 1; i <= urn && i <= 5; i++) printf "UR=%s\n", url[i]
      for (i = 1; i <= asn && i <= 5; i++) printf "AS=%s\n", asl[i]
      print "first contigs (name, length, M5):"
      for (i = 1; i <= 25 && i <= n; i++) print keep[i]
    }' "$hdr" | tee -a "$REPORT"
  say "dictionary_fingerprint(md5 of name:length list)=$(awk -F'\t' '$1=="@SQ"{sn="";ln="";for(i=2;i<=NF;i++){k=substr($i,1,3);if(k=="SN:")sn=substr($i,4);if(k=="LN:")ln=substr($i,4)} print sn":"ln}' "$hdr" | md5sum | cut -d' ' -f1)"
  say "--- @RG ($(grep -c '^@RG' "$hdr")) ---"
  grep '^@RG' "$hdr" | head -30 | tee -a "$REPORT"
  say "--- @PG ($(grep -c '^@PG' "$hdr")) ---"
  grep '^@PG' "$hdr" | head -30 | cut -c1-1500 | tee -a "$REPORT"
  say "--- reference files named in the header ---"
  { grep '^@SQ' "$hdr" | tr '\t' '\n' | grep '^UR:' | sed 's/^UR://; s#^file:##' | sort -u | head -5
    grep '^@PG' "$hdr" | tr ' \t' '\n\n' | grep -E '\.(fa|fasta|fna)(\.gz)?$' | sort -u | head -10
  } | sort -u > "$TMP/refs.txt"
  if [[ -s "$TMP/refs.txt" ]]; then
    local r
    while IFS= read -r r; do say "$r  exists_here=$([[ -e "$r" ]] && echo yes || echo no)"; done < "$TMP/refs.txt"
  else
    say "(none found)"
  fi

  if [[ -n "$idx" ]]; then
    say "--- idxstats ---"
    samtools idxstats "$BAM" 2>/dev/null | awk -F'\t' '
      { m += $3; u += $4; if ($1 == "*") star = $4 }
      END { printf "records_mapped=%.0f records_unmapped=%.0f (of them unplaced=%.0f) records_total=%.0f\n", m, u, star, m + u }' | tee -a "$REPORT"
  fi

  say "--- first $BAM_READS records ---"
  note "BAM: sampling $BAM_READS records"
  samtools view -@ 2 "$BAM" 2>/dev/null | head -n "$BAM_READS" | $AWK -F'\t' '
    function bit(f, b) { return int(f / b) % 2 }
    BEGIN { for (i = 33; i < 127; i++) ord[sprintf("%c", i)] = i }
    {
      n++; f = $2 + 0
      if (n == 1) first = $1
      if ($1 ~ /\/[12]$/) suf++
      if (bit(f, 1)) paired++
      if (bit(f, 4)) unmapped++
      if (bit(f, 256)) secondary++
      if (bit(f, 512)) qcfail++
      if (bit(f, 1024)) dup++
      if (bit(f, 2048)) supp++
      if ($6 ~ /H/) hard++
      if ($6 ~ /[=X]/) eqx++
      if ($6 ~ /S/) soft++
      L = length($10); len[L]++
      if ($11 == "*") noqual++
      for (i = 12; i <= NF; i++) {
        t = substr($i, 1, 4); tag[t]++
        if (t == "RG:Z") rg[substr($i, 6)]++
      }
      if (n % 10 == 0 && $11 != "*") { for (i = 1; i <= L; i++) q[substr($11, i, 1)]++ }
    }
    END {
      if (!n) { print "no records read"; exit }
      printf "records=%d first_id=%s ids_with_/1_/2_suffix=%d\n", n, first, suf
      printf "flags: paired=%d unmapped=%d secondary=%d supplementary=%d duplicate=%d qcfail=%d\n", paired, unmapped, secondary, supp, dup, qcfail
      printf "cigar: with_hard_clip=%d with_soft_clip=%d with_=/X=%d  records_without_quality=%d\n", hard, soft, eqx, noqual
      for (L in len) { if (min == "" || L + 0 < min) min = L + 0; if (L + 0 > max) max = L + 0; if (len[L] > mc) { mc = len[L]; mode = L } }
      printf "read_length: min=%d max=%d mode=%d (%.2f%%)\n", min, max, mode, 100 * mc / n
      s = ""; for (t in tag) s = s sprintf(" %s=%d", t, tag[t]); print "tags:" s
      s = ""; k = 0; for (r in rg) { k++; if (k <= 12) s = s sprintf(" %s=%d", r, rg[r]) } printf "read_groups_seen=%d:%s\n", k, s
      tot = 0; k = 0; qmin = ""; qmax = 0
      for (c in q) { v = ord[c] - 33; cnt[v] = q[c]; tot += q[c]; k++; if (qmin == "" || v < qmin) qmin = v; if (v > qmax) qmax = v }
      if (tot) {
        s = ""; H = 0
        for (v = qmin; v <= qmax; v++) if (v in cnt) { p = cnt[v] / tot; H -= p * log(p) / log(2); if (p >= 0.001) s = s sprintf(" %d:%.1f", v, 100 * p) }
        printf "quality: distinct_values=%d phred_min=%d phred_max=%d entropy0=%.3f bits/base\n", k, qmin, qmax, H
        printf "quality_hist(phred:%%, values >=0.1%%):%s\n", s
      }
    }' | tee -a "$REPORT"

  local m
  for m in "${BAM%.bam}.metrics.txt" "${BAM%.bam}.metrics" "${BAM%.bam}_metrics.txt"; do
    if [[ -f "$m" ]]; then
      say "--- $(basename "$m") (first lines) ---"
      grep -v '^[[:space:]]*$' "$m" | head -10 | cut -c1-600 | tee -a "$REPORT"
    fi
  done
  say ""
}

section_env
[[ -n "$FASTQ_DIR" ]] && section_fastq
[[ -n "$BAM" ]] && section_bam
say "===== DONE ====="
note "Report: $REPORT"
