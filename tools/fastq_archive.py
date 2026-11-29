#!/usr/bin/env python3
"""Archive paired FASTQ (.fq.gz) as unaligned CRAM 3.1 and prove the round trip is lossless.

A CRAM is kept only if decoding it reproduces both FASTQ files byte for byte
(SHA-256 of the decompressed text). Source files are never modified or deleted.
Requires Linux or WSL2, Python 3.8+ and samtools 1.13+.
"""

import argparse
import hashlib
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import threading
import zlib
from datetime import datetime, timezone

VERSION = "1"
CHUNK = 1 << 20
CRAM_FORMAT = "cram,version=3.1,archive"
PAIR_RE = re.compile(r"^(?P<prefix>.+)_(?P<mate>[12])\.(?P<ext>fq|fastq)\.gz$")
SAMPLE_READS = 200_000


class Failure(Exception):
    """An expected, user-facing error."""


def gunzip_chunks(path, hashers=()):
    """Yield the decompressed content of a (possibly multi-member) gzip file.

    The compressed bytes are fed to `hashers`. Corruption, a CRC mismatch or a
    truncated stream raises Failure, so a full pass is equivalent to `gzip -t`.
    """
    with open(path, "rb") as f:
        inflater = zlib.decompressobj(31)
        mid_member = False
        while True:
            buf = f.read(CHUNK)
            if not buf:
                break
            for h in hashers:
                h.update(buf)
            while buf:
                try:
                    out = inflater.decompress(buf)
                except zlib.error as e:
                    raise Failure(f"{path}: gzip data is corrupt ({e})") from None
                mid_member = True
                if out:
                    yield out
                if inflater.eof:
                    buf = inflater.unused_data
                    inflater = zlib.decompressobj(31)
                    mid_member = False
                else:
                    buf = b""
        if mid_member:
            raise Failure(f"{path}: gzip stream is truncated")


class TextDigest:
    """SHA-256, byte count and line count of a byte stream."""

    def __init__(self):
        self.sha = hashlib.sha256()
        self.nbytes = 0
        self.nlines = 0
        self.last = b"\n"

    def update(self, data):
        self.sha.update(data)
        self.nbytes += len(data)
        self.nlines += data.count(b"\n")
        self.last = data[-1:]

    def result(self):
        return {"sha256": self.sha.hexdigest(), "bytes": self.nbytes, "lines": self.nlines}


def digest_gz(path):
    """Hash a .fq.gz file and its decompressed FASTQ text in one pass."""
    md5, sha = hashlib.md5(), hashlib.sha256()
    text = TextDigest()
    for chunk in gunzip_chunks(path, (md5, sha)):
        text.update(chunk)
    if text.nlines % 4 or text.last != b"\n":
        raise Failure(f"{path}: {text.nlines} lines, not a whole number of 4-line FASTQ records")
    st = os.stat(path)
    return {
        "file": os.path.basename(path),
        "bytes": st.st_size,
        "mtime": datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"),
        "md5": md5.hexdigest(),
        "sha256": sha.hexdigest(),
        "records": text.nlines // 4,
        "fastq": text.result(),
    }


def sha256_file(path):
    sha = hashlib.sha256()
    with open(path, "rb") as f:
        for buf in iter(lambda: f.read(CHUNK), b""):
            sha.update(buf)
    return sha.hexdigest()


def run_parallel(funcs):
    """Run callables in threads; return their results in order or re-raise the first error."""
    results = [None] * len(funcs)
    errors = []

    def work(i, func):
        try:
            results[i] = func()
        except BaseException as e:  # re-raised in the caller
            errors.append(e)

    threads = [threading.Thread(target=work, args=(i, f)) for i, f in enumerate(funcs)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    if errors:
        raise errors[0]
    return results


def sample_stats(path, mate, limit=SAMPLE_READS):
    """Inspect the first `limit` reads; return (stats, problems that would break the round trip)."""
    lines, tail = [], b""
    chunks = gunzip_chunks(path)
    for chunk in chunks:
        parts = (tail + chunk).split(b"\n")
        tail = parts.pop()
        lines.extend(parts)
        if len(lines) >= 4 * limit:
            break
    chunks.close()
    lines = lines[: 4 * min(limit, len(lines) // 4)]

    suffix = b"/" + mate.encode()
    quals, bases, lengths, names = set(), set(), set(), []
    flags = {"comment": 0, "suffix": 0, "plus": 0, "length": 0, "header": 0, "crlf": 0}
    for i in range(0, len(lines), 4):
        head, seq, plus, qual = lines[i : i + 4]
        flags["crlf"] += head.endswith(b"\r")
        flags["header"] += not head.startswith(b"@")
        flags["comment"] += b" " in head or b"\t" in head
        flags["suffix"] += not head.endswith(suffix)
        flags["plus"] += plus != b"+"
        flags["length"] += len(seq) != len(qual)
        quals.update(qual)
        bases.update(seq)
        lengths.add(len(seq))
        names.append(head[:-2])

    messages = {
        "crlf": "Windows (CRLF) line endings",
        "header": "header lines that do not start with '@'",
        "comment": "read names containing a space or tab (comment field)",
        "suffix": f"read names that do not end with '{suffix.decode()}'",
        "plus": "'+' lines carrying extra text",
        "length": "sequence and quality lines of different length",
    }
    problems = [f"{messages[k]} ({n} of {len(names)} sampled reads)" for k, n in flags.items() if n]
    odd_bases = bytes(sorted(bases - set(b"ACGTN"))).decode("latin-1")
    if odd_bases:
        problems.append(f"base symbols other than ACGTN: {odd_bases!r}")
    stats = {
        "reads": len(names),
        "read_length": (min(lengths), max(lengths)) if lengths else (0, 0),
        "quality_symbols": len(quals),
        "phred": (min(quals) - 33, max(quals) - 33) if quals else (0, 0),
        "bases": bytes(sorted(bases)).decode("latin-1"),
        "names": names,
    }
    return stats, problems


def samtools_version():
    try:
        out = subprocess.run(["samtools", "--version"], capture_output=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        raise Failure("samtools not found. Install it with: sudo apt install samtools") from None
    lines = out.decode(errors="replace").splitlines()
    m = re.match(r"samtools (\d+)\.(\d+)", lines[0])
    if not m or (int(m.group(1)), int(m.group(2))) < (1, 13):
        raise Failure(f"samtools 1.13 or newer is required, found: {lines[0]}")
    return f"{lines[0]} / {lines[1]}"


def decode_cram(cram, threads):
    """Decode a CRAM with `samtools fastq -N` and digest its four output streams.

    Keys: '1' and '2' are the mate files, '0' and 's' are reads samtools could
    not assign to a mate; a faithful archive leaves those two empty.
    """
    pipes = {key: os.pipe() for key in ("1", "2", "0", "s")}
    cmd = ["samtools", "fastq", "-@", str(threads), "-N"]
    for key, (_, wfd) in pipes.items():
        cmd += ["-" + key, f"/dev/fd/{wfd}"]
    cmd.append(cram)
    proc = subprocess.Popen(
        cmd, pass_fds=[w for _, w in pipes.values()], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
    )
    for _, wfd in pipes.values():
        os.close(wfd)

    def reader(rfd):
        digest = TextDigest()
        with os.fdopen(rfd, "rb", buffering=0) as f:
            for buf in iter(lambda: f.read(CHUNK), b""):
                digest.update(buf)
        return digest.result()

    readers = [lambda rfd=rfd: reader(rfd) for rfd, _ in pipes.values()]
    results = run_parallel(readers + [proc.communicate])
    if proc.returncode:
        raise Failure(f"samtools fastq failed (exit {proc.returncode}):\n{results[-1][1].decode(errors='replace')}")
    return dict(zip(pipes, results[:4]))


def roundtrip_errors(decoded, expected):
    """Compare decoded streams with the expected FASTQ digests of mates 1 and 2."""
    errors = []
    for key in ("1", "2"):
        if decoded[key] != expected[key]:
            errors.append(
                f"mate {key}: decoded sha256 {decoded[key]['sha256'][:16]}… ({decoded[key]['bytes']} bytes), "
                f"expected {expected[key]['sha256'][:16]}… ({expected[key]['bytes']} bytes)"
            )
    for key, label in (("0", "unflagged"), ("s", "singleton")):
        if decoded[key]["bytes"]:
            errors.append(f"{decoded[key]['lines'] // 4} {label} reads were written outside the mate files")
    return errors


def split_pair_name(path):
    m = PAIR_RE.match(os.path.basename(path))
    if not m:
        raise Failure(f"{path}: expected a name like <prefix>_1.fq.gz or <prefix>_2.fq.gz")
    return m.group("prefix"), m.group("mate"), m.group("ext")


def mate_path(r1):
    prefix, mate, ext = split_pair_name(r1)
    if mate != "1":
        raise Failure(f"{r1}: give the _1 file (the _2 file is found automatically)")
    return os.path.join(os.path.dirname(r1), f"{prefix}_2.{ext}.gz")


def gib(nbytes):
    if nbytes < 2**30:
        return f"{nbytes / 2**20:.1f} MiB"
    return f"{nbytes / 2**30:.2f} GiB"


def write_json(path, data):
    tmp = path + ".partial"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write("\n")
    os.replace(tmp, path)


def cmd_pack(args):
    r1 = args.r1
    r2 = args.r2 or mate_path(r1)
    for path in (r1, r2):
        if not os.path.isfile(path):
            raise Failure(f"{path}: file not found")
    prefix = split_pair_name(r1)[0]
    os.makedirs(args.outdir, exist_ok=True)
    cram = os.path.join(args.outdir, prefix + ".unaligned.cram")
    manifest = cram + ".json"
    if os.path.exists(cram) and os.path.exists(manifest) and not args.overwrite:
        print(f"SKIP  {cram} already exists with a manifest")
        return 0
    samtools = samtools_version()

    print(f"[1/4] checking a sample of reads in {prefix}")
    (stats1, problems1), (stats2, problems2) = run_parallel(
        [lambda: sample_stats(r1, "1"), lambda: sample_stats(r2, "2")]
    )
    problems = [f"{os.path.basename(p)}: {msg}" for p, msgs in ((r1, problems1), (r2, problems2)) for msg in msgs]
    if stats1["names"] != stats2["names"]:
        problems.append("read names of the two files do not match in the sampled reads")
    if problems and not args.force:
        raise Failure(
            "the files contain features that CRAM does not store, so the round trip would not be exact:\n  "
            + "\n  ".join(problems)
            + "\nNothing was written. Use --force to try anyway; the round-trip check still decides."
        )

    print("[2/4] hashing the original files and their decompressed content")
    src1, src2 = run_parallel([lambda: digest_gz(r1), lambda: digest_gz(r2)])
    if src1["records"] != src2["records"]:
        raise Failure(f"the mates have different numbers of reads: {src1['records']} vs {src2['records']}")

    print(f"[3/4] writing CRAM 3.1 ({src1['records']} read pairs)")
    partial = cram + ".partial"
    encode = ["samtools", "import", "-@", str(args.threads), "-1", r1, "-2", r2, "-O", CRAM_FORMAT, "-o", partial]
    try:
        done = subprocess.run(encode, stderr=subprocess.PIPE)
        if done.returncode:
            raise Failure(f"samtools import failed (exit {done.returncode}):\n{done.stderr.decode(errors='replace')}")

        print("[4/4] decoding the CRAM and comparing with the originals")
        expected = {"1": src1["fastq"], "2": src2["fastq"]}
        errors = roundtrip_errors(decode_cram(partial, args.threads), expected)
        if errors:
            raise Failure("ROUND TRIP FAILED, the CRAM was discarded:\n  " + "\n  ".join(errors))
        cram_info = {"file": os.path.basename(cram), "bytes": os.path.getsize(partial), "sha256": sha256_file(partial)}
        os.replace(partial, cram)
    finally:
        if os.path.exists(partial):
            os.remove(partial)

    write_json(
        manifest,
        {
            "tool": f"fastq_archive.py {VERSION}",
            "status": "VERIFIED",
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "samtools": samtools,
            "encode_options": CRAM_FORMAT,
            "restore_command": "samtools fastq -N -1 <out_1.fq.gz> -2 <out_2.fq.gz> <cram>",
            "cram": cram_info,
            "source": {"1": src1, "2": src2},
        },
    )
    before = src1["bytes"] + src2["bytes"]
    print(
        f"VERIFIED  {cram}\n"
        f"  originals {gib(before)} -> CRAM {gib(cram_info['bytes'])} "
        f"({100 * cram_info['bytes'] / before:.1f}% of the .fq.gz size)\n"
        f"  manifest  {manifest}\n"
        "  The original files were not touched."
    )
    return 0


def load_manifest(cram):
    path = cram + ".json"
    if not os.path.exists(path):
        raise Failure(f"{path}: manifest not found")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def cmd_verify(args):
    samtools_version()
    manifest = load_manifest(args.cram)
    errors = []
    if sha256_file(args.cram) != manifest["cram"]["sha256"]:
        errors.append("the CRAM file itself has changed since it was written (SHA-256 differs)")
    expected = {key: manifest["source"][key]["fastq"] for key in ("1", "2")}
    try:
        errors += roundtrip_errors(decode_cram(args.cram, args.threads), expected)
    except Failure as e:
        errors.append(str(e))
    if errors:
        raise Failure(f"VERIFICATION FAILED  {args.cram}\n  " + "\n  ".join(errors))
    print(f"OK  {args.cram} decodes to the original FASTQ content ({manifest['source']['1']['records']} read pairs)")
    return 0


def cmd_unpack(args):
    samtools_version()
    manifest = load_manifest(args.cram)
    os.makedirs(args.outdir, exist_ok=True)
    outputs = {}
    for key in ("1", "2"):
        prefix, _, ext = split_pair_name(manifest["source"][key]["file"])
        final = os.path.join(args.outdir, f"{prefix}_{key}.{ext}.gz")
        if os.path.exists(final):
            raise Failure(f"{final} already exists; refusing to overwrite")
        outputs[key] = (os.path.join(args.outdir, f"{prefix}_{key}.partial.{ext}.gz"), final)
    cmd = ["samtools", "fastq", "-@", str(args.threads), "-N", "-0", "/dev/null", "-s", "/dev/null"]
    cmd += ["-1", outputs["1"][0], "-2", outputs["2"][0], args.cram]
    try:
        done = subprocess.run(cmd, stderr=subprocess.PIPE)
        if done.returncode:
            raise Failure(f"samtools fastq failed (exit {done.returncode}):\n{done.stderr.decode(errors='replace')}")
        restored = run_parallel([lambda: digest_gz(outputs["1"][0]), lambda: digest_gz(outputs["2"][0])])
        for key, info in zip(("1", "2"), restored):
            if info["fastq"] != manifest["source"][key]["fastq"]:
                raise Failure(f"RESTORE FAILED: mate {key} does not match the manifest; nothing was kept")
        for partial, final in outputs.values():
            os.replace(partial, final)
    finally:
        for partial, _ in outputs.values():
            if os.path.exists(partial):
                os.remove(partial)
    print("RESTORED  content identical to the originals (the .gz bytes differ, the FASTQ text does not):")
    for _, final in outputs.values():
        print(f"  {final}")
    return 0


def cmd_inspect(args):
    files = {}
    for name in sorted(os.listdir(args.directory)):
        m = PAIR_RE.match(name)
        if m:
            files.setdefault(m.group("prefix"), {})[m.group("mate")] = os.path.join(args.directory, name)
    if not files:
        raise Failure(f"{args.directory}: no *_1.fq.gz / *_2.fq.gz files found")
    warnings = 0
    for prefix, mates in files.items():
        print(f"\n{prefix}")
        full = {}
        for mate in ("1", "2"):
            path = mates.get(mate)
            if not path:
                print(f"  _{mate}  MISSING: this flow cell has no _{mate} file")
                warnings += 1
                continue
            st = os.stat(path)
            modified = datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M")
            print(f"  _{mate}  {gib(st.st_size)}  modified {modified}")
            try:
                stats, problems = sample_stats(path, mate)
                low, high = stats["read_length"]
                length = str(low) if low == high else f"{low}-{high}"
                print(
                    f"      first {stats['reads']} reads: length {length}, bases {stats['bases']}, "
                    f"{stats['quality_symbols']} distinct quality symbols (Phred {stats['phred'][0]}-{stats['phred'][1]})"
                )
                for problem in problems:
                    print(f"      NOT STORABLE IN CRAM: {problem}")
                    warnings += 1
                if args.full:
                    full[mate] = digest_gz(path)
                    print(f"      gzip intact, {full[mate]['records']} reads, md5 {full[mate]['md5']}")
            except Failure as e:
                print(f"      ERROR: {e}")
                warnings += 1
        if len(mates) == 2:
            days = abs(os.stat(mates["1"]).st_mtime - os.stat(mates["2"]).st_mtime) / 86400
            if days > 1:
                print(f"  WARNING: the two files were written {days:.0f} days apart; check them against the provider's MD5 list")
                warnings += 1
        if len(full) == 2 and full["1"]["records"] != full["2"]["records"]:
            print("  ERROR: the two files contain different numbers of reads")
            warnings += 1
    print(f"\n{len(files)} flow cell(s), {warnings} warning(s)")
    return 1 if warnings else 0


def write_synthetic_pair(directory, prefix, pairs, lowercase_in_r2=False):
    """Write a small MGI-style FASTQ pair for the self-test."""
    rng = random.Random(1)
    quality = "".join(chr(33 + q) for q in range(2, 42))
    paths = [os.path.join(directory, f"{prefix}_{mate}.fq.gz") for mate in (1, 2)]
    texts = [[], []]
    for i in range(pairs):
        name = f"@E100000000L1C{1 + i // 1000:03d}R{1 + i % 1000:03d}{i:07d}"
        for mate in (0, 1):
            seq = "".join(rng.choice("ACGT") if rng.random() > 0.002 else "N" for _ in range(150))
            if lowercase_in_r2 and mate == 1 and i == pairs - 1:
                seq = seq.lower()
            qual = "".join(rng.choice(quality) for _ in range(150))
            texts[mate].append(f"{name}/{mate + 1}\n{seq}\n+\n{qual}\n")
    for path, text in zip(paths, texts):
        half = len(text) // 2
        with open(path, "wb") as f:  # two gzip members, as produced by block-compressing tools
            for part in (text[:half], text[half:]):
                compressor = zlib.compressobj(6, zlib.DEFLATED, 31)
                f.write(compressor.compress("".join(part).encode()) + compressor.flush())
    return paths


def cmd_selftest(args):
    with tempfile.TemporaryDirectory() as tmp:
        src, out, back = (os.path.join(tmp, d) for d in ("src", "out", "back"))
        os.mkdir(src)
        r1, r2 = write_synthetic_pair(src, "SELFTEST_E100000000_L01_1", 3000)
        pack = argparse.Namespace(r1=r1, r2=None, outdir=out, threads=args.threads, overwrite=False, force=False)
        cmd_pack(pack)
        cram = os.path.join(out, "SELFTEST_E100000000_L01_1.unaligned.cram")
        cmd_verify(argparse.Namespace(cram=cram, threads=args.threads))
        cmd_unpack(argparse.Namespace(cram=cram, outdir=back, threads=args.threads))
        for original in (r1, r2):
            restored = os.path.join(back, os.path.basename(original))
            if digest_gz(original)["fastq"] != digest_gz(restored)["fastq"]:
                raise Failure("SELFTEST FAILED: restored FASTQ differs from the original")

        bad1, _ = write_synthetic_pair(src, "SELFTEST_E100000000_L01_2", 3000, lowercase_in_r2=True)
        pack.r1, pack.force = bad1, True
        try:
            cmd_pack(pack)
        except Failure as e:
            if "ROUND TRIP FAILED" not in str(e):
                raise
        else:
            raise Failure("SELFTEST FAILED: a lossy round trip was not detected")
        if os.path.exists(os.path.join(out, "SELFTEST_E100000000_L01_2.unaligned.cram")):
            raise Failure("SELFTEST FAILED: a CRAM that failed verification was kept")
    print("\nSELFTEST PASSED: exact round trip confirmed, and a deliberately lossy case was rejected")
    return 0


def main():
    default_threads = min(8, os.cpu_count() or 1)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name, func, help_text):
        p = sub.add_parser(name, help=help_text)
        p.set_defaults(func=func)
        p.add_argument("-@", "--threads", type=int, default=default_threads, help="samtools threads")
        return p

    p = add("inspect", cmd_inspect, "report pairs, missing mates and file properties in a folder (read-only)")
    p.add_argument("directory")
    p.add_argument("--full", action="store_true", help="also read every file completely: gzip integrity, read counts, MD5")

    p = add("pack", cmd_pack, "convert one FASTQ pair to a verified unaligned CRAM 3.1")
    p.add_argument("r1", help="the _1.fq.gz file")
    p.add_argument("r2", nargs="?", help="the _2.fq.gz file (default: derived from r1)")
    p.add_argument("-o", "--outdir", required=True, help="folder for the CRAM and its manifest")
    p.add_argument("--overwrite", action="store_true", help="replace an existing CRAM")
    p.add_argument("--force", action="store_true", help="attempt the conversion even if the sample check finds problems")

    p = add("verify", cmd_verify, "re-decode a CRAM and compare it with its manifest")
    p.add_argument("cram")

    p = add("unpack", cmd_unpack, "restore the FASTQ pair from a CRAM and check it against the manifest")
    p.add_argument("cram")
    p.add_argument("-o", "--outdir", required=True)

    add("selftest", cmd_selftest, "check this installation on small synthetic data")

    args = parser.parse_args()
    try:
        return args.func(args)
    except Failure as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
