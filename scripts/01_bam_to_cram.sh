#!/usr/bin/env bash
# 01_bam_to_cram.sh - lossless BAM -> CRAM conversion with built-in verification.
#
# The source BAM is only read, never modified or deleted. The CRAM gets its
# final name only after every record has been decoded back and compared with
# the BAM (names, flags, positions, CIGARs, bases, qualities, all tag values).
#
# Usage:
#   bash scripts/01_bam_to_cram.sh --bam FILE --ref FASTA --out DIR [options]
#
# Options:
#   --threads N         CPU threads                      (default: all)
#   --embed-ref         store the reference inside the CRAM: the file can then
#                       be decoded without any external FASTA
#   --profile P         archive (default) | small | normal | fast
#   --level N           compression level 1-9            (default: profile's own)
#   --cram-version V    3.1 (default) | 3.0
#   --test-region REG   do not convert the whole file; convert only REG
#                       (e.g. chr21) with several settings and print a
#                       size / time table. Needs the BAM index.

set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
source "$(dirname "${BASH_SOURCE[0]}")/lib/progress.sh"
export LC_ALL=C
# Never let htslib look for a reference on the network; only --ref is used.
export REF_PATH=/nonexistent
export REF_CACHE=

BAM="" REF="" OUT="" THREADS=$(nproc 2>/dev/null || echo 2)
EMBED=0 PROFILE=archive LEVEL="" CRAMV=3.1 TEST_REGION=""
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DIGEST="$HERE/lib/sam_digest.py"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bam)          BAM=$2; shift 2 ;;
    --ref)          REF=$2; shift 2 ;;
    --out)          OUT=$2; shift 2 ;;
    --threads)      THREADS=$2; shift 2 ;;
    --embed-ref)    EMBED=1; shift ;;
    --profile)      PROFILE=$2; shift 2 ;;
    --level)        LEVEL=$2; shift 2 ;;
    --cram-version) CRAMV=$2; shift 2 ;;
    --test-region)  TEST_REGION=$2; shift 2 ;;
    -h|--help)      sed -n '2,21p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

log()  { echo "[$(date +%H:%M:%S)] $*"; }
die()  { echo "ERROR: $*" >&2; exit 1; }
now()  { date +%s; }
gib()  { awk -v b="$1" 'BEGIN{printf "%.2f GiB", b/1073741824}'; }

[[ -n "$BAM" && -n "$REF" && -n "$OUT" ]] || die "--bam, --ref and --out are required (see --help)"
[[ -f "$BAM" ]] || die "BAM not found: $BAM"
[[ -f "$REF" ]] || die "reference FASTA not found: $REF"
for t in samtools python3 md5sum; do command -v "$t" >/dev/null 2>&1 || die "$t is not installed"; done
[[ -f "$DIGEST" ]] || die "missing $DIGEST"
case "$PROFILE" in archive|small|normal|fast) ;; *) die "--profile must be archive, small, normal or fast" ;; esac
case "$CRAMV" in 3.0|3.1) ;; *) die "--cram-version must be 3.0 or 3.1" ;; esac

ST_VERSION=$(samtools --version | awk 'NR==1{print $2}')
HTS_VERSION=$(samtools --version | awk 'NR==2{print $3}')
ST_MINOR=$(echo "$ST_VERSION" | awk -F. '{print $2+0}')
if [[ "${ST_VERSION%%.*}" -lt 1 || ( "${ST_VERSION%%.*}" -eq 1 && "$ST_MINOR" -lt 16 ) ]]; then
  die "samtools $ST_VERSION is too old for CRAM 3.1 archives; need 1.16 or newer"
fi

mkdir -p "$OUT" || die "cannot create $OUT"
OUT=$(cd "$OUT" && pwd)
TMP=$(mktemp -d "$OUT/tmp.XXXXXX")
trap 'progress_stop; rm -rf "$TMP"' EXIT
NAME=$(basename "$BAM"); NAME=${NAME%.bam}

# ---------------------------------------------------------------- reference
check_reference() {
  if [[ ! -f "$REF.fai" ]]; then
    log "indexing reference (samtools faidx)"
    samtools faidx "$REF" || die "cannot index $REF (is its directory writable?)"
  fi
  samtools view -H --no-PG "$BAM" > "$TMP/bam.header" || die "cannot read BAM header"
  awk -F'\t' '
    FNR == NR { len[$1] = $2; next }
    $1 == "@SQ" {
      sn = ""; ln = ""
      for (i = 2; i <= NF; i++) { k = substr($i, 1, 3); if (k == "SN:") sn = substr($i, 4); if (k == "LN:") ln = substr($i, 4) }
      n++
      if (!(sn in len)) { miss++; if (miss <= 5) print "  contig missing in reference: " sn }
      else if (len[sn] != ln) { bad++; if (bad <= 5) print "  length differs for " sn ": BAM " ln ", reference " len[sn] }
    }
    END { printf "contigs_in_bam=%d missing=%d length_mismatch=%d\n", n, miss, bad; exit (miss + bad > 0) }
  ' "$REF.fai" "$TMP/bam.header" > "$TMP/refcheck.txt"
  local rc=$?
  cat "$TMP/refcheck.txt"
  [[ $rc -eq 0 ]] || die "this FASTA is not the reference the BAM was aligned to"

  # If the BAM header carries contig checksums, they must match the FASTA.
  if grep -q $'^@SQ.*\tM5:' "$TMP/bam.header"; then
    log "BAM header has M5 checksums - comparing with the FASTA"
    samtools dict "$REF" 2>/dev/null | awk -F'\t' '$1=="@SQ"{sn="";m="";for(i=2;i<=NF;i++){k=substr($i,1,3);if(k=="SN:")sn=substr($i,4);if(k=="M5:")m=substr($i,4)} print sn "\t" m}' > "$TMP/ref.m5"
    awk -F'\t' '
      FNR == NR { m5[$1] = $2; next }
      $1 == "@SQ" { sn = ""; m = ""; for (i = 2; i <= NF; i++) { k = substr($i, 1, 3); if (k == "SN:") sn = substr($i, 4); if (k == "M5:") m = substr($i, 4) }
                    if (m != "" && m5[sn] != m) { bad++; if (bad <= 5) print "  M5 differs for " sn } }
      END { printf "m5_mismatch=%d\n", bad; exit (bad > 0) }
    ' "$TMP/ref.m5" "$TMP/bam.header" || die "contig checksums differ: this FASTA is not the reference the BAM was aligned to"
  fi
}

fmt_opts() {  # $1=version $2=profile $3=level $4=embed
  local o="cram,version=$1"
  [[ "$2" != normal ]] && o="$o,$2"
  [[ -n "$3" ]] && o="$o,level=$3"
  [[ "$4" -eq 1 ]] && o="$o,embed_ref=1"
  echo "$o"
}

# Digest of every record: "<records>\t<md5>".
digest_bam()  { samtools view -@ "$2" "$1" ${3:+"$3"} | python3 "$DIGEST"; }
digest_cram() {  # $1=file $2=threads $3=embedded(0/1) [$4=region]
  if [[ "$3" -eq 1 ]]; then
    # Decode from a directory where no reference file is reachable.
    ( cd "$TMP" && samtools view -@ "$2" "$1" ${4:+"$4"} ) | python3 "$DIGEST"
  else
    samtools view -@ "$2" -T "$REF" "$1" ${4:+"$4"} | python3 "$DIGEST"
  fi
}

# ---------------------------------------------------------------- test mode
test_region() {
  local reg=$TEST_REGION
  [[ -f "$BAM.bai" || -f "${BAM%.bam}.bai" || -f "$BAM.csi" ]] || die "--test-region needs the BAM index"
  log "extracting $reg"
  samtools view -@ "$THREADS" --no-PG -b -o "$TMP/region.bam" "$BAM" "$reg" || die "cannot extract region $reg"
  local rsize rrec total bsize
  rsize=$(stat -c %s "$TMP/region.bam")
  bsize=$(stat -c %s "$BAM")
  read -r rrec rmd5 < <(digest_bam "$TMP/region.bam" "$THREADS")
  [[ "$rrec" -gt 0 ]] || die "no records in region $reg"
  total=$(samtools idxstats "$BAM" | awk -F'\t' '{s += $3 + $4} END {printf "%.0f", s}')
  echo
  echo "region=$reg records=$rrec (of $total in the whole BAM)  region_bam=$rsize bytes"
  printf '%-34s %14s %9s %8s %8s %16s %s\n' setting bytes "vs BAM" "enc s" "dec s" "est. whole file" lossless
  local spec v p l e opts t0 t1 t2 csize crec cmd5 ok est
  for spec in "3.0 normal '' 0" "3.1 normal '' 0" "3.1 small '' 0" "3.1 archive '' 0" "3.1 archive 9 0" "3.1 archive '' 1"; do
    eval "set -- $spec"; v=$1 p=$2 l=$3 e=$4
    opts=$(fmt_opts "$v" "$p" "$l" "$e")
    t0=$(now)
    samtools view -@ "$THREADS" --no-PG -T "$REF" -O "$opts" -o "$TMP/t.cram" "$TMP/region.bam" 2> "$TMP/t.err" || { echo "$opts: conversion failed: $(head -c 200 "$TMP/t.err")"; continue; }
    t1=$(now)
    read -r crec cmd5 < <(digest_cram "$TMP/t.cram" "$THREADS" "$e")
    t2=$(now)
    csize=$(stat -c %s "$TMP/t.cram")
    ok=NO; [[ "$crec" == "$rrec" && "$cmd5" == "$rmd5" ]] && ok=yes
    est=$(awk -v c="$csize" -v r="$rrec" -v t="$total" 'BEGIN{printf "%.1f GiB", c / r * t / 1073741824}')
    printf '%-34s %14d %8.1f%% %8d %8d %16s %s\n' "${opts#cram,}" "$csize" "$(awk -v c="$csize" -v r="$rsize" 'BEGIN{print 100*c/r}')" $((t1 - t0)) $((t2 - t1)) "$est" "$ok"
  done
  echo
  echo "whole BAM now: $(gib "$bsize"). The estimate scales the region by record count; embed_ref costs more on the whole genome than on one region suggests."
}

# ---------------------------------------------------------------- main mode
convert() {
  local final="$OUT/$NAME.cram" work="$OUT/$NAME.cram.unverified" manifest="$OUT/$NAME.cram.manifest.txt"
  # Written when a conversion has run to its end; lets a later run that finds
  # the unverified CRAM go straight to the verification.
  local mark="$work.converted"
  [[ -e "$final" ]] && die "$final already exists - refusing to overwrite"
  local bsize avail
  bsize=$(stat -c %s "$BAM")
  local opts; opts=$(fmt_opts "$CRAMV" "$PROFILE" "$LEVEL" "$EMBED")
  local t0 t1 t2 tconv="" reused=0
  # Reading every record back for the comparison takes about as long as the
  # conversion (measured on a 60 GiB BAM); only used for the "time left" estimate.
  local ratio=1.0

  if [[ -s "$work" && -f "$mark" ]] && grep -qxF "format_options=$opts" "$mark" && samtools quickcheck "$work" 2>/dev/null; then
    reused=1
    tconv=$(sed -n 's/^seconds_convert=//p' "$mark" | head -1); [[ "$tconv" =~ ^[0-9]+$ ]] || tconv=""
    log "found the finished conversion of an interrupted run ($(gib "$(stat -c %s "$work")")) - not converting again, going on with the verification"
    t0=$(now); t1=$t0
  else
    rm -f "$work" "$mark"
    avail=$(df -PB1 "$OUT" | awk 'NR==2{print $4}')
    if [[ "$avail" -lt $((bsize * 7 / 10)) ]]; then
      die "not enough free space in $OUT: $(gib "$avail") available, about $(gib $((bsize * 7 / 10))) may be needed"
    fi
    log "converting $(gib "$bsize") with -O $opts on $THREADS threads"
    t0=$(now)
    progress_start --label "convert" --stage compress --item-bytes "$bsize" --step-total "$bsize" --ratio "$ratio" --step-start "$t0" -- "$BAM"
    samtools view -@ "$THREADS" --no-PG -T "$REF" -O "$opts" -o "$work" "$BAM" || { progress_stop; rm -f "$work"; die "conversion failed"; }
    progress_stop
    t1=$(now); tconv=$((t1 - t0))
    { echo "format_options=$opts"; echo "seconds_convert=$tconv"; echo "threads=$THREADS"; } > "$mark"
    log "conversion finished in $(hms "$tconv"); reading every record back from both files and comparing"
  fi

  samtools quickcheck "$work" || die "quickcheck failed on the new CRAM (left as $work)"
  local half=$(( THREADS / 2 )); [[ $half -lt 1 ]] && half=1
  digest_bam "$BAM" "$half" > "$TMP/bam.digest" &
  local p1=$!
  digest_cram "$work" "$half" "$EMBED" > "$TMP/cram.digest" &
  local p2=$!
  md5sum < "$BAM" | cut -d' ' -f1 > "$TMP/bam.md5" &
  local p3=$!
  if [[ $reused -eq 1 ]]; then
    progress_start --label "verify" --stage verify --combine min -- "$BAM" "$work"
  else
    progress_start --label "verify" --stage verify --combine min --item-bytes "$bsize" --step-total "$bsize" --ratio "$ratio" --step-start "$t0" -- "$BAM" "$work"
  fi
  wait "$p1"; local r1=$?
  wait "$p2"; local r2=$?
  wait "$p3"
  progress_stop
  t2=$(now)
  if [[ $r2 -ne 0 && $r2 -lt 128 ]]; then
    # samtools itself reported an error while decoding: the file is damaged,
    # verifying it once more cannot help.
    rm -f "$mark"
    die "the new CRAM could not be read back (the reason is on the lines above); it is left as $work. Run the same command again: the conversion will be made from scratch."
  fi
  if [[ $r1 -ne 0 && $r1 -lt 128 ]]; then
    die "the source BAM could not be read to its end (the reason is on the lines above). The converted CRAM is kept as $work; when the BAM is readable, run the same command again: only the verification is repeated."
  fi
  [[ $r1 -eq 0 && $r2 -eq 0 ]] || die "the verification was cut short (CRAM left as $work). Run the same command again: only the verification is repeated."

  local brec bmd5 crec cmd5
  read -r brec bmd5 < "$TMP/bam.digest"
  read -r crec cmd5 < "$TMP/cram.digest"
  # Headers must be identical apart from the M5/UR fields CRAM adds to @SQ.
  strip_sq() { sed -E '/^@SQ/ s/\t(M5|UR):[^\t]*//g'; }
  local hdr_ok=yes
  if ! cmp -s <(strip_sq < "$TMP/bam.header") <(samtools view -H --no-PG "$work" | strip_sq); then hdr_ok=NO; fi

  echo "records: BAM=$brec CRAM=$crec"
  echo "digest:  BAM=$bmd5 CRAM=$cmd5"
  echo "header identical (ignoring added M5/UR): $hdr_ok"
  if [[ "$brec" != "$crec" || "$bmd5" != "$cmd5" || "$hdr_ok" != yes || "$brec" -eq 0 ]]; then
    rm -f "$mark"   # a later run must convert again, not verify this file once more
    die "VERIFICATION FAILED - the CRAM is not equivalent to the BAM. It is left as $work; keep the BAM."
  fi

  mv "$work" "$final"
  rm -f "$mark"
  log "records are identical; indexing the CRAM and computing checksums"
  samtools index -@ "$THREADS" "$final" || die "indexing failed"
  local csize; csize=$(stat -c %s "$final")
  {
    echo "source_bam=$(basename "$BAM")"
    echo "source_bam_bytes=$bsize"
    echo "source_bam_md5=$(cat "$TMP/bam.md5")"
    echo "cram=$(basename "$final")"
    echo "cram_bytes=$csize"
    echo "cram_md5=$(md5sum < "$final" | cut -d' ' -f1)"
    echo "crai_md5=$(md5sum < "$final.crai" | cut -d' ' -f1)"
    echo "records=$crec"
    echo "records_digest_md5=$cmd5"
    echo "verification=PASS (every record decoded from the CRAM equals the BAM; tag order within a record ignored)"
    echo "format_options=$opts"
    echo "reference_embedded=$([[ $EMBED -eq 1 ]] && echo yes || echo "no - the FASTA below is required to decode")"
    echo "reference_file=$(basename "$REF")"
    echo "reference_bytes=$(stat -c %s "$REF")"
    echo "reference_md5=$(md5sum < "$REF" | cut -d' ' -f1)"
    echo "samtools=$ST_VERSION htslib=$HTS_VERSION"
    echo "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "threads=$THREADS"
    [[ -n "$tconv" ]] && echo "seconds_convert=$tconv"
    echo "seconds_verify=$((t2 - t1))"
    [[ $reused -eq 1 ]] && echo "note=the conversion was made by an earlier run that was interrupted; this run verified it"
  } > "$manifest"

  echo
  echo "VERIFIED: $final"
  echo "BAM  $(gib "$bsize")"
  echo "CRAM $(gib "$csize")  ($(awk -v c="$csize" -v b="$bsize" 'BEGIN{printf "%.1f%% of the BAM, saved %.2f GiB", 100*c/b, (b-c)/1073741824}'))"
  echo "time: convert $([[ -n "$tconv" ]] && hms "$tconv" || echo "not recorded")$([[ $reused -eq 1 ]] && echo " (in an earlier run)"), read back and compare $(hms $((t2 - t1)))"
  echo "manifest: $manifest"
  echo "The source BAM was not touched."
}

log "samtools $ST_VERSION (htslib $HTS_VERSION), threads=$THREADS"
check_reference
if [[ -n "$TEST_REGION" ]]; then test_region; else convert; fi
