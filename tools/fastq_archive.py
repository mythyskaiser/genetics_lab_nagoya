#!/usr/bin/env python3
"""Archive paired FASTQ (.fq.gz) as unaligned CRAM 3.1 and prove the round trip is lossless.

Each <prefix>_1.fq.gz / <prefix>_2.fq.gz pair becomes one <prefix>.unaligned.cram.
The CRAM is kept only if converting it back gives exactly the original FASTQ text
of both files (SHA-256). Source files are only read, never modified or deleted.

Needs Linux or WSL2, samtools 1.13+ and fastq_recompress.py in the same folder
(shared helper code). `inspect` needs neither samtools nor Linux.
"""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
from datetime import datetime, timezone

try:
    from fastq_recompress import Failure, TextDigest, gib, gunzip_chunks, gzip_member, minutes, parallel_map
    from fastq_recompress import synthetic_fastq, write_json
except ImportError:
    sys.exit("fastq_archive.py needs fastq_recompress.py in the same folder")

VERSION = "2"
CHUNK = 1 << 20
GZ_BLOCK = 16 << 20
CRAM_FORMAT = "cram,version=3.1,archive"
PAIR_RE = re.compile(r"^(?P<prefix>.+)_(?P<mate>[12])\.(?P<ext>fq|fastq)\.gz$", re.IGNORECASE)
SAMPLE_READS = 200_000
STREAMS = ("1", "2", "0", "s")  # samtools fastq outputs: mate 1, mate 2, unflagged reads, singletons


class Ticker:
    """Print the percentage done of a long step at a fixed interval, from a background thread."""

    interval = 60

    def __init__(self, label, total):
        self.label, self.total, self.done = label, max(total, 1), 0
        self.lock = threading.Lock()
        self.stop = threading.Event()
        self.started = time.monotonic()
        self.thread = threading.Thread(target=self.run, daemon=True)

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.stop.set()
        self.thread.join()

    def add(self, nbytes):
        with self.lock:
            self.done += nbytes

    def tracker(self):
        """An object for gunzip_chunks(progress=...), which reports absolute file positions."""
        ticker, last = self, [0]

        class Tracker:
            def update(self, position):
                ticker.add(position - last[0])
                last[0] = position

        return Tracker()

    def run(self):
        while not self.stop.wait(self.interval):
            percent = min(99, 100 * self.done // self.total)
            print(f"      {self.label}: {percent}%  ({minutes(time.monotonic() - self.started)})", flush=True)


def run_parallel(funcs):
    """Run callables in threads; return their results in order or re-raise the first error."""
    results = [None] * len(funcs)
    errors = []

    def work(i, func):
        try:
            results[i] = func()
        except BaseException as e:  # re-raised in the caller
            errors.append(e)

    threads = [threading.Thread(target=work, args=(i, f), daemon=True) for i, f in enumerate(funcs)]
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
    flags = {"crlf": 0, "header": 0, "comment": 0, "suffix": 0, "plus": 0, "length": 0}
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
    if os.name == "nt":
        raise Failure("this command needs samtools, which does not run on Windows itself; run it inside WSL2 (Ubuntu)")
    try:
        out = subprocess.run(["samtools", "--version"], capture_output=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        raise Failure("samtools not found. Install it with: sudo apt install samtools") from None
    lines = out.decode(errors="replace").splitlines()
    m = re.match(r"samtools (\d+)\.(\d+)", lines[0])
    if not m or (int(m.group(1)), int(m.group(2))) < (1, 13):
        raise Failure(f"samtools 1.13 or newer is required, found: {lines[0]}")
    return f"{lines[0]} / {lines[1]}"


def source_info(path, md5, sha, text):
    stat = os.stat(path)
    return {
        "file": os.path.basename(path),
        "bytes": stat.st_size,
        "mtime": datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds"),
        "md5": md5.hexdigest(),
        "sha256": sha.hexdigest(),
        "records": text.nlines // 4,
        "fastq": text.result(),
    }


def digest_gz(path, ticker=None):
    """Hash a .fq.gz file and its decompressed FASTQ text in one pass (also proves the gzip is intact)."""
    md5, sha, text = hashlib.md5(), hashlib.sha256(), TextDigest()
    for chunk in gunzip_chunks(path, (md5, sha), ticker.tracker() if ticker else None):
        text.update(chunk)
    return source_info(path, md5, sha, text)


def encode_pair(r1, r2, cram, jobs, ticker):
    """Stream both FASTQ files into `samtools import`, hashing them on the way; return their digests."""
    pipes = [os.pipe(), os.pipe()]
    cmd = ["samtools", "import", "-@", str(jobs), "-1", f"/dev/fd/{pipes[0][0]}", "-2", f"/dev/fd/{pipes[1][0]}"]
    cmd += ["-O", CRAM_FORMAT, "-o", cram]
    proc = subprocess.Popen(cmd, pass_fds=[rfd for rfd, _ in pipes], stderr=subprocess.PIPE)
    for rfd, _ in pipes:
        os.close(rfd)
    results, errors = [None, None], []

    def feed(i, path, wfd):
        md5, sha, text = hashlib.md5(), hashlib.sha256(), TextDigest()
        try:
            with os.fdopen(wfd, "wb") as pipe:
                for chunk in gunzip_chunks(path, (md5, sha), ticker.tracker()):
                    text.update(chunk)
                    pipe.write(chunk)
            results[i] = source_info(path, md5, sha, text)
        except BrokenPipeError:
            pass  # samtools stopped reading; its own error message is reported below
        except BaseException as e:
            errors.append(e)
            proc.kill()

    feeders = [threading.Thread(target=feed, args=(i, path, wfd), daemon=True) for i, (path, (_, wfd)) in enumerate(zip((r1, r2), pipes))]
    for t in feeders:
        t.start()
    try:
        stderr = proc.communicate()[1].decode(errors="replace")
    finally:
        if proc.poll() is None:
            proc.kill()
    for t in feeders:
        t.join()
    if errors:
        raise errors[0]
    if proc.returncode or None in results:
        raise Failure(f"samtools import failed for {os.path.basename(r1)} (exit {proc.returncode}): {stderr.strip()}")
    return results


def decode_cram(cram, jobs, consumers):
    """Run `samtools fastq -N` on a CRAM and hand each output stream to consumers[key](chunks).

    Returns {key: consumer result} for the four streams in STREAMS.
    """
    pipes = {key: os.pipe() for key in STREAMS}
    cmd = ["samtools", "fastq", "-@", str(jobs), "-N"]
    for key, (_, wfd) in pipes.items():
        cmd += ["-" + key, f"/dev/fd/{wfd}"]
    cmd.append(cram)
    proc = subprocess.Popen(cmd, pass_fds=[wfd for _, wfd in pipes.values()], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    for _, wfd in pipes.values():
        os.close(wfd)

    def consume(key, rfd):
        with os.fdopen(rfd, "rb", buffering=0) as f:
            return consumers[key](iter(lambda: f.read(CHUNK), b""))

    try:
        results = run_parallel([lambda k=k, r=r: consume(k, r) for k, (r, _) in pipes.items()] + [proc.communicate])
    finally:
        if proc.poll() is None:
            proc.kill()
    if proc.returncode:
        raise Failure(f"samtools fastq failed (exit {proc.returncode}):\n{results[-1][1].decode(errors='replace')}")
    return dict(zip(pipes, results[:-1]))


def digest_stream(chunks, ticker):
    text = TextDigest()
    for buf in chunks:
        text.update(buf)
        ticker.add(len(buf))
    return text.result()


def digest_cram(cram, jobs, ticker):
    """Convert a CRAM back to FASTQ in memory and return the digest of each output stream."""
    return decode_cram(cram, jobs, {key: lambda chunks: digest_stream(chunks, ticker) for key in STREAMS})


def roundtrip_errors(decoded, expected):
    """Compare decoded streams with the expected FASTQ digests of mates 1 and 2."""
    errors = []
    for key in ("1", "2"):
        if decoded[key] != expected[key]:
            errors.append(
                f"file _{key}: restored text has sha256 {decoded[key]['sha256'][:16]}... ({decoded[key]['bytes']} bytes), "
                f"the original has {expected[key]['sha256'][:16]}... ({expected[key]['bytes']} bytes)"
            )
    for key, label in (("0", "unflagged"), ("s", "unpaired")):
        if decoded[key]["bytes"]:
            errors.append(f"{decoded[key]['lines'] // 4} {label} reads came out outside the two mate files")
    return errors


def sha256_file(path):
    sha = hashlib.sha256()
    with open(path, "rb") as f:
        for buf in iter(lambda: f.read(CHUNK), b""):
            sha.update(buf)
    return sha.hexdigest()


def find_pairs(source):
    """Map prefix -> {mate: path} for a folder, or for the pair that a single file belongs to."""
    if os.path.isdir(source):
        directory, names = source, sorted(os.listdir(source))
    elif os.path.isfile(source):
        directory, name = os.path.split(source)
        m = PAIR_RE.match(name)
        if not m:
            raise Failure(f"{source}: expected a name like <prefix>_1.fq.gz or <prefix>_2.fq.gz")
        ext = name[m.end("mate") :]
        names = [n for n in (f"{m.group('prefix')}_{mate}{ext}" for mate in "12") if os.path.exists(os.path.join(directory, n))]
    else:
        raise Failure(f"{source}: not found")
    pairs = {}
    for name in names:
        m = PAIR_RE.match(name)
        if m:
            pairs.setdefault(m.group("prefix"), {})[m.group("mate")] = os.path.join(directory, name)
    if not pairs:
        raise Failure(f"{source}: no *_1.fq.gz / *_2.fq.gz files found")
    return pairs


def list_crams(target):
    if os.path.isdir(target):
        crams = sorted(os.path.join(target, n) for n in os.listdir(target) if n.endswith(".cram"))
        if not crams:
            raise Failure(f"{target}: no .cram files found")
        return crams
    if not os.path.isfile(target):
        raise Failure(f"{target}: not found")
    return [target]


def run_all(items, action, noun):
    """Run action(item) for every item, reporting failures without stopping; return an exit code."""
    failed = 0
    for item in items:
        try:
            action(item)
        except Failure as e:
            failed += 1
            print(f"ERROR     {e}", file=sys.stderr, flush=True)
    if failed:
        print(f"{failed} of {len(items)} {noun}(s) FAILED", file=sys.stderr)
    return 1 if failed else 0


def load_manifest(cram):
    path = cram + ".json"
    if not os.path.exists(path):
        raise Failure(f"{path}: manifest not found (the CRAM can still be converted with: samtools fastq -N -1 out_1.fq.gz -2 out_2.fq.gz file.cram)")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def pack_pair(r1, r2, outdir, jobs, force=False, overwrite=False):
    """Convert one FASTQ pair to a verified CRAM; return its manifest, or None if already done."""
    prefix = PAIR_RE.match(os.path.basename(r1)).group("prefix")
    cram = os.path.join(outdir, prefix + ".unaligned.cram")
    if os.path.exists(cram) and not overwrite:
        if os.path.exists(cram + ".json"):
            print(f"SKIP      {cram} already exists with a manifest")
            return None
        raise Failure(f"{cram} exists but has no manifest; remove it or use --overwrite")
    samtools = samtools_version()
    started = time.monotonic()
    source_bytes = os.path.getsize(r1) + os.path.getsize(r2)
    print(f"PACKING   {prefix}: two files, {gib(source_bytes)}, {jobs} threads", flush=True)

    print("  [1/3] checking a sample of reads", flush=True)
    (stats1, problems1), (stats2, problems2) = run_parallel([lambda: sample_stats(r1, "1"), lambda: sample_stats(r2, "2")])
    problems = [f"{os.path.basename(p)}: {msg}" for p, msgs in ((r1, problems1), (r2, problems2)) for msg in msgs]
    if stats1["names"] != stats2["names"]:
        problems.append("read names of the two files do not match in the sampled reads")
    if problems and not force:
        raise Failure(
            f"{prefix}: the files contain things that CRAM does not store, so the FASTQ could not be restored exactly:\n    "
            + "\n    ".join(problems)
            + "\n    Nothing was written. Use fastq_recompress.py for these files (it keeps any text), "
            "or --force to try anyway; the round-trip check still decides."
        )

    partial = cram + ".partial"
    try:
        print("  [2/3] writing CRAM 3.1 with samtools", flush=True)
        with Ticker("writing CRAM", source_bytes) as ticker:
            src1, src2 = encode_pair(r1, r2, partial, jobs, ticker)
        if src1["records"] != src2["records"]:
            raise Failure(f"{prefix}: the two files have different numbers of reads: {src1['records']} and {src2['records']}")

        print("  [3/3] converting the CRAM back to FASTQ and comparing with the originals", flush=True)
        expected = {"1": src1["fastq"], "2": src2["fastq"]}
        with Ticker("comparing", src1["fastq"]["bytes"] + src2["fastq"]["bytes"]) as ticker:
            errors = roundtrip_errors(digest_cram(partial, jobs, ticker), expected)
        if errors:
            raise Failure(f"ROUND TRIP FAILED for {prefix}, the CRAM was discarded:\n    " + "\n    ".join(errors))
        cram_info = {"file": os.path.basename(cram), "bytes": os.path.getsize(partial), "sha256": sha256_file(partial)}
        os.replace(partial, cram)
    finally:
        if os.path.exists(partial):
            os.remove(partial)

    manifest = {
        "tool": f"fastq_archive.py {VERSION}",
        "status": "VERIFIED",
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "samtools": samtools,
        "encode_options": CRAM_FORMAT,
        "restore": "samtools fastq -N -1 <out_1.fq.gz> -2 <out_2.fq.gz> <cram>; the SHA-256 of each decompressed "
        "file must equal source.N.fastq.sha256",
        "cram": cram_info,
        "source": {"1": src1, "2": src2},
        "seconds": round(time.monotonic() - started),
    }
    write_json(cram + ".json", manifest)
    print(
        f"VERIFIED  {cram}\n"
        f"    {gib(source_bytes)} -> {gib(cram_info['bytes'])} ({100 * cram_info['bytes'] / source_bytes:.1f}% of the .fq.gz size), "
        f"{src1['records']} read pairs, {minutes(manifest['seconds'])}",
        flush=True,
    )
    return manifest


def verify_cram(cram, jobs):
    samtools_version()
    manifest = load_manifest(cram)
    print(f"VERIFYING {cram}", flush=True)
    expected = {key: manifest["source"][key]["fastq"] for key in ("1", "2")}
    with Ticker("comparing", expected["1"]["bytes"] + expected["2"]["bytes"]) as ticker:
        changed = sha256_file(cram) != manifest["cram"]["sha256"]
        try:
            errors = roundtrip_errors(digest_cram(cram, jobs, ticker), expected)
        except Failure as e:
            errors = [str(e)]
    if changed:
        errors.insert(0, "the CRAM file has changed since it was written (SHA-256 differs)")
    if errors:
        raise Failure(f"VERIFICATION FAILED  {cram}\n    " + "\n    ".join(errors))
    print(f"OK        {cram} converts back to the original FASTQ text ({manifest['source']['1']['records']} read pairs)", flush=True)


def unpack_cram(cram, outdir, jobs):
    samtools_version()
    manifest = load_manifest(cram)
    os.makedirs(outdir, exist_ok=True)
    finals = {key: os.path.join(outdir, manifest["source"][key]["file"]) for key in ("1", "2")}
    for final in finals.values():
        if os.path.exists(final):
            raise Failure(f"{final} already exists; refusing to overwrite")
    expected = {key: manifest["source"][key]["fastq"] for key in ("1", "2")}
    total = expected["1"]["bytes"] + expected["2"]["bytes"]
    print(f"RESTORING {cram}", flush=True)

    def write_gz(chunks, path, ticker):
        text = TextDigest()

        def blocks():
            buf = bytearray()
            for chunk in chunks:
                text.update(chunk)
                ticker.add(len(chunk))
                buf += chunk
                if len(buf) >= GZ_BLOCK:
                    yield bytes(buf)
                    buf.clear()
            if buf or not text.nbytes:
                yield bytes(buf)

        with open(path, "wb") as out:
            for member in parallel_map(gzip_member, blocks(), max(1, jobs // 2)):
                out.write(member)
        return text.result()

    partials = {key: final + ".partial" for key, final in finals.items()}
    try:
        with Ticker("restoring", total) as ticker:
            consumers = {key: lambda chunks, key=key: write_gz(chunks, partials[key], ticker) for key in ("1", "2")}
            consumers.update({key: lambda chunks: digest_stream(chunks, ticker) for key in ("0", "s")})
            errors = roundtrip_errors(decode_cram(cram, jobs, consumers), expected)
        if not errors:
            with Ticker("re-reading the restored files", sum(os.path.getsize(p) for p in partials.values())) as ticker:
                written = run_parallel([lambda p=p: digest_gz(p, ticker) for p in partials.values()])
            errors = [f"file _{key}: the written .gz does not read back correctly" for key, info in zip(partials, written) if info["fastq"] != expected[key]]
        if errors:
            raise Failure(f"RESTORE FAILED  {cram}; nothing was kept:\n    " + "\n    ".join(errors))
        for key in partials:
            os.replace(partials[key], finals[key])
    finally:
        for partial in partials.values():
            if os.path.exists(partial):
                os.remove(partial)
    print("RESTORED  the same FASTQ text as the originals (the .gz bytes themselves differ):", flush=True)
    for final in finals.values():
        print(f"    {final}", flush=True)


def cmd_pack(args):
    pairs = find_pairs(args.source)
    os.makedirs(args.outdir, exist_ok=True)
    done = []

    def action(prefix):
        mates = pairs[prefix]
        if len(mates) < 2:
            raise Failure(f"{prefix}: the _{'2' if '1' in mates else '1'} file is missing, so this pair cannot be archived")
        manifest = pack_pair(mates["1"], mates["2"], args.outdir, args.jobs, args.force, args.overwrite)
        if manifest:
            done.append(manifest)

    code = run_all(sorted(pairs), action, "pair")
    if len(done) > 1:
        before = sum(m["source"][key]["bytes"] for m in done for key in ("1", "2"))
        after = sum(m["cram"]["bytes"] for m in done)
        print(f"TOTAL     {len(done)} pairs, {gib(before)} -> {gib(after)} ({100 * after / before:.1f}% of the .fq.gz size)")
    if done:
        print("The original files were not touched.")
    return code


def cmd_verify(args):
    return run_all(list_crams(args.cram), lambda cram: verify_cram(cram, args.jobs), "file")


def cmd_unpack(args):
    return run_all(list_crams(args.cram), lambda cram: unpack_cram(cram, args.outdir, args.jobs), "file")


def cmd_inspect(args):
    pairs = find_pairs(args.directory)
    warnings = 0
    for prefix, mates in sorted(pairs.items()):
        print(f"\n{prefix}")
        full = {}
        for mate in ("1", "2"):
            path = mates.get(mate)
            if not path:
                print(f"  _{mate}  MISSING: there is no _{mate} file for this pair")
                warnings += 1
                continue
            stat = os.stat(path)
            print(f"  _{mate}  {gib(stat.st_size)}  modified {datetime.fromtimestamp(stat.st_mtime):%Y-%m-%d %H:%M}")
            try:
                stats, problems = sample_stats(path, mate)
                low, high = stats["read_length"]
                print(
                    f"      first {stats['reads']} reads: length {low if low == high else f'{low}-{high}'}, bases {stats['bases']}, "
                    f"{stats['quality_symbols']} distinct quality symbols (Phred {stats['phred'][0]}-{stats['phred'][1]})"
                )
                for problem in problems:
                    print(f"      NOT STORABLE IN CRAM: {problem}")
                    warnings += 1
                if args.full:
                    with Ticker(f"reading _{mate}", stat.st_size) as ticker:
                        full[mate] = digest_gz(path, ticker)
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
    print(f"\n{len(pairs)} pair(s), {warnings} warning(s)")
    return 1 if warnings else 0


def cmd_selftest(args):
    def write_pair(directory, prefix, texts):
        paths = [os.path.join(directory, f"{prefix}_{mate}.fq.gz") for mate in (1, 2)]
        for path, text in zip(paths, texts):
            half = len(text) // 2
            with open(path, "wb") as f:  # two gzip members, like block-compressed files
                f.write(gzip_member(text[:half]) + gzip_member(text[half:]))
        return paths

    def expect_failure(what, needle, func):
        try:
            func()
        except Failure as e:
            if needle not in str(e):
                raise
            print(f"  (expected) {what} was rejected")
        else:
            raise Failure(f"SELFTEST FAILED: {what} was not detected")

    good = [synthetic_fastq(4000, 1), synthetic_fastq(4000, 2)]
    with tempfile.TemporaryDirectory() as tmp:
        src, out, back = (os.path.join(tmp, d) for d in ("исходные файлы", "out", "back"))
        os.mkdir(src)
        os.mkdir(out)

        r1, r2 = write_pair(src, "SELFTEST_A", good)
        pack_pair(r1, r2, out, args.jobs)
        cram = os.path.join(out, "SELFTEST_A.unaligned.cram")
        verify_cram(cram, args.jobs)
        unpack_cram(cram, back, args.jobs)
        for original, text in zip((r1, r2), good):
            if b"".join(gunzip_chunks(os.path.join(back, os.path.basename(original)))) != text:
                raise Failure("SELFTEST FAILED: the restored FASTQ differs from the original")

        lines = good[1].split(b"\n")
        lines[-4] = lines[-4].lower()  # last read of file 2 in lower case: CRAM would turn it into upper case
        r1, r2 = write_pair(src, "SELFTEST_B", [good[0], b"\n".join(lines)])
        expect_failure("a file that CRAM cannot reproduce exactly", "ROUND TRIP FAILED", lambda: pack_pair(r1, r2, out, args.jobs, force=True))
        if os.path.exists(os.path.join(out, "SELFTEST_B.unaligned.cram")):
            raise Failure("SELFTEST FAILED: a CRAM that failed the check was kept")

        r1, r2 = write_pair(src, "SELFTEST_C", [good[0].replace(b"/1\n", b"/1 comment\n", 1), good[1]])
        expect_failure("a read name with a comment", "CRAM does not store", lambda: pack_pair(r1, r2, out, args.jobs))

        r1, r2 = write_pair(src, "SELFTEST_D", [good[0], good[1][: good[1].rindex(b"@E1")]])
        expect_failure("a pair with unequal numbers of reads", "", lambda: pack_pair(r1, r2, out, args.jobs))

        with open(cram, "r+b") as f:  # flip one bit in the middle of the CRAM
            f.seek(os.path.getsize(cram) // 2)
            byte = f.read(1)
            f.seek(-1, os.SEEK_CUR)
            f.write(bytes([byte[0] ^ 1]))
        expect_failure("a damaged CRAM", "VERIFICATION FAILED", lambda: verify_cram(cram, args.jobs))
    print("\nSELFTEST PASSED: exact round trip through CRAM, and every damaged or unsuitable case was rejected")
    return 0


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")
        sys.stderr.reconfigure(errors="replace")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name, func, help_text):
        p = sub.add_parser(name, help=help_text)
        p.set_defaults(func=func)
        p.add_argument("-j", "--jobs", type=int, default=min(8, os.cpu_count() or 1), help="threads (default: %(default)s)")
        p.add_argument("--progress-seconds", type=float, default=60, help="how often to print the percentage (default: %(default)s)")
        return p

    p = add("pack", cmd_pack, "convert a FASTQ pair, or every pair in a folder, to verified CRAM")
    p.add_argument("source", help="one file of a pair (*_1.fq.gz or *_2.fq.gz) or a folder")
    p.add_argument("-o", "--outdir", required=True, help="folder for the CRAM files and their manifests")
    p.add_argument("--overwrite", action="store_true", help="replace existing CRAM files")
    p.add_argument("--force", action="store_true", help="try the conversion even if the sample check finds problems")

    p = add("verify", cmd_verify, "convert CRAM files back to FASTQ again and compare with their manifests")
    p.add_argument("cram", help="a .cram file or a folder containing them")

    p = add("unpack", cmd_unpack, "restore the FASTQ pair from CRAM files and check it against the manifests")
    p.add_argument("cram", help="a .cram file or a folder containing them")
    p.add_argument("-o", "--outdir", required=True)

    p = add("inspect", cmd_inspect, "report pairs, missing files and file properties in a folder (read-only)")
    p.add_argument("directory")
    p.add_argument("--full", action="store_true", help="also read every file completely: gzip integrity, read counts, MD5")

    add("selftest", cmd_selftest, "check this installation on small synthetic data")

    args = parser.parse_args()
    if args.jobs < 1 or args.progress_seconds <= 0:
        parser.error("--jobs and --progress-seconds must be positive")
    Ticker.interval = args.progress_seconds
    try:
        return args.func(args)
    except Failure as e:
        print(f"ERROR     {e}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nInterrupted; unfinished output was removed.", file=sys.stderr)
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(130)  # do not wait for worker threads


if __name__ == "__main__":
    sys.exit(main())
