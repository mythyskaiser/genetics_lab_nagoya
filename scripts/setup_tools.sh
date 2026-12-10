#!/usr/bin/env bash
# setup_tools.sh - install the programs the archiving scripts need.
# Run it once per computer; running it again is harmless.
#
#   1. Installs samtools, zstd, xz, pigz, mawk and python3 with apt
#      (asks for the sudo password).
#   2. If the samtools that apt provides is older than 1.18 (Ubuntu 22.04 and
#      older), builds samtools from the official source release into
#      ~/.local/opt/samtools. The archiving scripts look there first; the
#      system samtools is left as it is.
#   3. Self-test: a small FASTQ pair -> CRAM 3.1 -> FASTQ must come back
#      byte-identical.
#
# Usage:
#   bash scripts/setup_tools.sh [options]
#
# Options:
#   --no-apt          do not call apt (everything is installed already)
#   --force-build     build samtools from source even if apt's is new enough
#   --tarball FILE    use this samtools source release (samtools-X.Y.tar.bz2)
#                     instead of downloading it
#   --version X.Y     samtools version to build            (default: 1.21)

set -uo pipefail
export LC_ALL=C

NEED_VERSION=1.18
BUILD_VERSION=1.21
USE_APT=1 FORCE_BUILD=0 TARBALL=""
PREFIX_ROOT="${HOME:?HOME is not set}/.local/opt"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-apt)      USE_APT=0; shift ;;
    --force-build) FORCE_BUILD=1; shift ;;
    --tarball)     TARBALL=$2; shift 2 ;;
    --version)     BUILD_VERSION=$2; shift 2 ;;
    -h|--help)     sed -n '2,22p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[setup] $*"; }
ver_ge() { [[ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -1)" == "$2" ]]; }  # is $1 >= $2 ?
st_version() { "$1" --version 2>/dev/null | awk 'NR==1{print $2}'; }

SUDO=""
if [[ $(id -u) -ne 0 ]]; then SUDO=sudo; fi
apt_install() {
  command -v apt-get >/dev/null 2>&1 || die "apt-get not found - this script is written for Ubuntu/Debian. Install by hand: $*"
  $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y "$@" || die "apt-get install failed: $*"
}

# ---------------------------------------------------------------- 1. apt
if [[ $USE_APT -eq 1 ]]; then
  log "installing packages with apt (the sudo password may be asked)"
  command -v apt-get >/dev/null 2>&1 || die "apt-get not found - this script is written for Ubuntu/Debian"
  $SUDO apt-get update || log "apt-get update reported a problem; trying to install anyway"
  apt_install samtools zstd xz-utils pigz mawk python3
fi

# ---------------------------------------------------------------- 2. samtools new enough?
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
build_samtools() {
  local v=$BUILD_VERSION prefix="$PREFIX_ROOT/samtools-$BUILD_VERSION" work tb
  ver_ge "$v" "$NEED_VERSION" || die "--version $v is older than the required $NEED_VERSION"
  log "building samtools $v from source into $prefix (about 5 minutes)"
  [[ $USE_APT -eq 1 ]] && apt_install build-essential curl bzip2 zlib1g-dev libbz2-dev liblzma-dev libdeflate-dev
  for t in gcc make tar bzip2; do command -v "$t" >/dev/null 2>&1 || die "$t is not installed (needed to build samtools)"; done
  work=$(mktemp -d "${TMPDIR:-/tmp}/samtools-build.XXXXXX") || die "cannot create a build directory"
  if [[ -n "$TARBALL" ]]; then
    [[ -f "$TARBALL" ]] || die "tarball not found: $TARBALL"
    tb=$TARBALL
  else
    tb="$work/samtools-$v.tar.bz2"
    local url="https://github.com/samtools/samtools/releases/download/$v/samtools-$v.tar.bz2"
    log "downloading $url"
    curl -fL --retry 3 -o "$tb" "$url" || die "download failed: $url
Download that file by hand (for example with a browser) and run:  bash $0 --tarball /path/to/samtools-$v.tar.bz2"
  fi
  tar -xf "$tb" -C "$work" || { rm -rf "$work"; die "cannot unpack $tb"; }
  local src
  src=$(find "$work" -mindepth 1 -maxdepth 1 -type d | head -1)
  [[ -n "$src" && -f "$src/configure" ]] || { rm -rf "$work"; die "$tb does not look like a samtools source release (no configure script inside)"; }
  (
    cd "$src" || exit 1
    ./configure --prefix="$prefix" --without-curses > "$work/configure.log" 2>&1 || { tail -20 "$work/configure.log"; exit 1; }
    make -j "$(nproc 2>/dev/null || echo 2)" > "$work/make.log" 2>&1 || { tail -30 "$work/make.log"; exit 1; }
    make install > "$work/install.log" 2>&1 || { tail -20 "$work/install.log"; exit 1; }
  ) || die "building samtools failed; the build directory is kept for inspection: $work"
  [[ -x "$prefix/bin/samtools" ]] || die "build finished but $prefix/bin/samtools is missing"
  ln -sfn "samtools-$v" "$PREFIX_ROOT/samtools" || die "cannot create $PREFIX_ROOT/samtools"
  rm -rf "$work"
  log "built: $("$prefix/bin/samtools" --version | head -1)"
}

HAVE=""
command -v samtools >/dev/null 2>&1 && HAVE=$(st_version "$(command -v samtools)")
if [[ $FORCE_BUILD -eq 1 ]]; then
  build_samtools
elif [[ -n "$HAVE" ]] && ver_ge "$HAVE" "$NEED_VERSION"; then
  log "samtools $HAVE is new enough (need $NEED_VERSION or newer)"
else
  log "samtools ${HAVE:-is not installed or} is older than $NEED_VERSION"
  build_samtools
fi
source "$(dirname "${BASH_SOURCE[0]}")/lib/path.sh"
hash -r

# ---------------------------------------------------------------- 3. checks
MISSING=""
for t in samtools zstd xz python3 gzip md5sum awk flock; do command -v "$t" >/dev/null 2>&1 || MISSING="$MISSING $t"; done
[[ -z "$MISSING" ]] || die "still not installed:$MISSING"
HAVE=$(st_version "$(command -v samtools)")
ver_ge "$HAVE" "$NEED_VERSION" || die "samtools $HAVE at $(command -v samtools) is older than $NEED_VERSION"

T=$(mktemp -d "${TMPDIR:-/tmp}/setup-selftest.XXXXXX") || die "cannot create a temporary directory"
trap 'rm -rf "$T"' EXIT
python3 - "$T" <<'EOF' || die "python3 self-test failed"
import random, sys
random.seed(7)
d = sys.argv[1]
with open(d + "/t_1.fq", "w") as a, open(d + "/t_2.fq", "w") as b:
    for i in range(2000):
        for f, k in ((a, 1), (b, 2)):
            seq = "".join(random.choice("ACGTN") for _ in range(100))
            qual = "".join(random.choice("#+5?FI") for _ in range(100))
            f.write("@E150099999L1C001R001%08d/%d\n%s\n+\n%s\n" % (i, k, seq, qual))
EOF
export REF_PATH=/nonexistent REF_CACHE=
samtools import -1 "$T/t_1.fq" -2 "$T/t_2.fq" -O cram,version=3.1,archive -o "$T/t.cram" 2> "$T/err" \
  || die "self-test: samtools could not write CRAM 3.1: $(head -c 300 "$T/err")"
samtools fastq -N -1 "$T/r_1.fq" -2 "$T/r_2.fq" -0 /dev/null -s /dev/null "$T/t.cram" 2> "$T/err" \
  || die "self-test: samtools could not read the CRAM back: $(head -c 300 "$T/err")"
cmp -s "$T/t_1.fq" "$T/r_1.fq" && cmp -s "$T/t_2.fq" "$T/r_2.fq" \
  || die "self-test: FASTQ restored from CRAM 3.1 differs from the original (samtools $HAVE)"
zstd -q -c "$T/t_1.fq" | zstd -d -q -c | cmp -s - "$T/t_1.fq" || die "self-test: zstd round trip failed"

echo
log "tools ready:"
echo "  samtools  $HAVE  ($(command -v samtools))"
echo "  zstd      $(zstd --version | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)"
echo "  xz        $(xz --version | head -1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+')"
echo "  python3   $(python3 --version 2>&1 | awk '{print $2}')"
echo "  self-test FASTQ -> CRAM 3.1 -> FASTQ: byte-identical"
