#!/usr/bin/env python3
"""Recompress FASTQ (.fq.gz) as xz or bzip2 and prove that the text is unchanged.

The FASTQ text inside the .gz is compressed again, block by block, into a
standard .xz or .bz2 file. The new file is kept only if decompressing it gives
back exactly the same text (SHA-256). Source files are only read, never
modified or deleted. Pure Python 3.8+, works on Windows, no other software needed.
"""

import argparse
import bz2
import collections
import concurrent.futures
import hashlib
import json
import lzma
import os
import random
import sys
import tempfile
import time
import zlib
from datetime import datetime, timezone

VERSION = "1"
CHUNK = 1 << 20
BLOCK_BYTES = 64 << 20
DECODE_ERRORS = (lzma.LZMAError, OSError, ValueError, EOFError)

Codec = collections.namedtuple("Codec", "ext compress decompress levels default_level")
CODECS = {
    "xz": Codec(
        ".xz",
        lambda data, level: lzma.compress(data, format=lzma.FORMAT_XZ, preset=level),
        lambda data: lzma.decompress(data, format=lzma.FORMAT_XZ),
        range(0, 10),
        6,
    ),
    "bz2": Codec(".bz2", bz2.compress, bz2.decompress, range(1, 10), 9),
}


class Failure(Exception):
    """An expected, user-facing error."""


class Progress:
    """Print how far a long step has got, at most once a minute."""

    def __init__(self, total, label):
        self.total, self.label = max(total, 1), label
        self.started = self.printed = time.monotonic()

    def update(self, done):
        now = time.monotonic()
        if now - self.printed >= 60:
            self.printed = now
            print(f"    {self.label}: {100 * done // self.total}% after {minutes(now - self.started)}", flush=True)


class TextDigest:
    """SHA-256, byte count and line count of a byte stream."""

    def __init__(self):
        self.sha = hashlib.sha256()
        self.nbytes = 0
        self.nlines = 0

    def update(self, data):
        self.sha.update(data)
        self.nbytes += len(data)
        self.nlines += data.count(b"\n")

    def result(self):
        return {"sha256": self.sha.hexdigest(), "bytes": self.nbytes, "lines": self.nlines}


def minutes(seconds):
    return f"{seconds / 60:.1f} min"


def gib(nbytes):
    if nbytes < 2**30:
        return f"{nbytes / 2**20:.1f} MiB"
    return f"{nbytes / 2**30:.2f} GiB"


def gunzip_chunks(path, hashers=(), progress=None):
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
            if progress:
                progress.update(f.tell())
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


def gzip_member(data):
    compressor = zlib.compressobj(6, zlib.DEFLATED, 31)
    return compressor.compress(data) + compressor.flush()


def parallel_map(func, items, jobs):
    """Yield func(item) for every item, in order, running up to `jobs` calls at once.

    Only jobs + 1 items are held in memory at a time, so huge inputs can be streamed.
    """
    def result_of(future):
        while not future.done():  # wake up regularly so that Ctrl+C is noticed on Windows too
            concurrent.futures.wait([future], timeout=0.5)
        return future.result()

    pool = concurrent.futures.ThreadPoolExecutor(max_workers=jobs)
    pending = collections.deque()
    try:
        for item in items:
            pending.append(pool.submit(func, item))
            if len(pending) > jobs:
                yield result_of(pending.popleft())
        while pending:
            yield result_of(pending.popleft())
    finally:
        for future in pending:
            future.cancel()
        pool.shutdown(wait=False)


def record_boundary(buf, lines_before):
    """Largest cut position in buf that ends a 4-line FASTQ record (len(buf) if there is none)."""
    idx = len(buf)
    for _ in range((lines_before + buf.count(b"\n")) % 4 + 1):
        idx = buf.rfind(b"\n", 0, idx)
        if idx < 0:
            return len(buf)
    return idx + 1


def text_blocks(chunks, block_bytes, digest):
    """Regroup a stream of chunks into blocks of about block_bytes that end on record boundaries."""
    buf = bytearray()
    lines = 0
    emitted = False
    for chunk in chunks:
        digest.update(chunk)
        buf += chunk
        while len(buf) >= block_bytes:
            cut = record_boundary(buf, lines)
            block = bytes(buf[:cut])
            del buf[:cut]
            lines += block.count(b"\n")
            emitted = True
            yield block
    if buf or not emitted:
        yield bytes(buf)


def archive_text(path, blocks, codec, jobs, archive_sha, progress=None):
    """Yield the decompressed blocks of an archive in order, hashing its compressed bytes."""

    def pieces():
        with open(path, "rb") as f:
            for _, size in blocks:
                data = f.read(size)
                if len(data) != size:
                    raise Failure(f"{path}: the file is shorter than its manifest says")
                archive_sha.update(data)
                if progress:
                    progress.update(f.tell())
                yield data
            if f.read(1):
                raise Failure(f"{path}: the file is longer than its manifest says")

    def decode(data):
        try:
            return codec.decompress(data)
        except DECODE_ERRORS as e:
            raise Failure(f"{path}: compressed data is corrupt ({e})") from None

    return parallel_map(decode, pieces(), jobs)


def digest_archive(path, blocks, codec, jobs, label):
    """Decompress a whole archive; return (digest of the text, SHA-256 of the archive file)."""
    text, archive_sha = TextDigest(), hashlib.sha256()
    progress = Progress(os.path.getsize(path), label)
    for block in archive_text(path, blocks, codec, jobs, archive_sha, progress):
        text.update(block)
    return text.result(), archive_sha.hexdigest()


def write_json(path, data):
    partial = path + ".partial"
    with open(partial, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, ensure_ascii=False)
        f.write("\n")
    os.replace(partial, path)


def load_manifest(archive):
    path = archive + ".json"
    if not os.path.exists(path):
        raise Failure(f"{path}: manifest not found (the archive itself can still be unpacked by xz, bzip2 or 7-Zip)")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def pack_file(src, outdir, fmt, level, jobs, block_bytes, overwrite):
    """Recompress one .gz file; return its manifest, or None if it was already done."""
    name = os.path.basename(src)
    if not name.lower().endswith(".gz"):
        raise Failure(f"{src}: expected a .gz file")
    codec = CODECS[fmt]
    final = os.path.join(outdir, name[:-3] + codec.ext)
    if os.path.exists(final) and not overwrite:
        if os.path.exists(final + ".json"):
            print(f"SKIP      {final} already exists with a manifest")
            return None
        raise Failure(f"{final} exists but has no manifest; remove it or use --overwrite")

    started = time.monotonic()
    print(f"PACKING   {name} -> {fmt} level {level}, {jobs} threads", flush=True)
    stat = os.stat(src)
    src_md5, src_sha, text, archive_sha = hashlib.md5(), hashlib.sha256(), TextDigest(), hashlib.sha256()
    blocks = []
    partial = final + ".partial"
    try:
        with open(partial, "wb") as out:
            chunks = gunzip_chunks(src, (src_md5, src_sha), Progress(stat.st_size, "compressing"))
            work = parallel_map(
                lambda block: (len(block), codec.compress(block, level)),
                text_blocks(chunks, block_bytes, text),
                jobs,
            )
            for text_len, data in work:
                out.write(data)
                archive_sha.update(data)
                blocks.append([text_len, len(data)])
            out.flush()
            os.fsync(out.fileno())
        decoded = digest_archive(partial, blocks, codec, jobs, "verifying")
        if decoded != (text.result(), archive_sha.hexdigest()):
            raise Failure(f"ROUND TRIP FAILED for {name}: the new file does not decode to the original text; it was discarded")
        os.replace(partial, final)
    finally:
        if os.path.exists(partial):
            os.remove(partial)

    archive_bytes = sum(size for _, size in blocks)
    manifest = {
        "tool": f"fastq_recompress.py {VERSION}",
        "status": "VERIFIED",
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "python": sys.version.split()[0],
        "format": fmt,
        "level": level,
        "restore": "any xz / bzip2 / 7-Zip decoder gives back the FASTQ text; its SHA-256 must equal fastq.sha256",
        "archive": {"file": os.path.basename(final), "bytes": archive_bytes, "sha256": archive_sha.hexdigest()},
        "source": {
            "file": name,
            "bytes": stat.st_size,
            "mtime": datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds"),
            "md5": src_md5.hexdigest(),
            "sha256": src_sha.hexdigest(),
        },
        "fastq": text.result(),
        "seconds": round(time.monotonic() - started),
        "blocks": blocks,
    }
    write_json(final + ".json", manifest)
    print(
        f"VERIFIED  {final}\n"
        f"    {gib(stat.st_size)} -> {gib(archive_bytes)} ({100 * archive_bytes / max(stat.st_size, 1):.1f}% of the .gz size), "
        f"{text.nlines // 4} reads, {minutes(manifest['seconds'])}",
        flush=True,
    )
    return manifest


def verify_file(archive, jobs):
    manifest = load_manifest(archive)
    codec = CODECS[manifest["format"]]
    text, archive_sha = digest_archive(archive, manifest["blocks"], codec, jobs, "verifying")
    if archive_sha != manifest["archive"]["sha256"]:
        raise Failure(f"VERIFICATION FAILED  {archive}: the file has changed since it was written (SHA-256 differs)")
    if text != manifest["fastq"]:
        raise Failure(f"VERIFICATION FAILED  {archive}: it does not decode to the original FASTQ text")
    print(f"OK        {archive} decodes to the original FASTQ text ({text['lines'] // 4} reads)", flush=True)


def unpack_file(archive, outdir, plain, jobs):
    manifest = load_manifest(archive)
    codec = CODECS[manifest["format"]]
    name = manifest["source"]["file"]
    final = os.path.join(outdir, name[:-3] if plain else name)
    if os.path.exists(final):
        raise Failure(f"{final} already exists; refusing to overwrite")
    os.makedirs(outdir, exist_ok=True)
    text, archive_sha = TextDigest(), hashlib.sha256()

    def tapped():
        progress = Progress(os.path.getsize(archive), "restoring")
        for block in archive_text(archive, manifest["blocks"], codec, jobs, archive_sha, progress):
            text.update(block)
            yield block

    partial = final + ".partial"
    try:
        with open(partial, "wb") as out:
            for data in tapped() if plain else parallel_map(gzip_member, tapped(), jobs):
                out.write(data)
        written = TextDigest()
        if plain:
            with open(partial, "rb") as f:
                for buf in iter(lambda: f.read(CHUNK), b""):
                    written.update(buf)
        else:
            for buf in gunzip_chunks(partial):
                written.update(buf)
        if not text.result() == written.result() == manifest["fastq"]:
            raise Failure(f"RESTORE FAILED  {archive}: the restored text does not match the manifest; nothing was kept")
        os.replace(partial, final)
    finally:
        if os.path.exists(partial):
            os.remove(partial)
    note = "" if plain else " (same FASTQ text as the original; the .gz bytes themselves differ)"
    print(f"RESTORED  {final}{note}", flush=True)


def list_files(target, suffixes):
    if os.path.isdir(target):
        names = sorted(n for n in os.listdir(target) if n.lower().endswith(suffixes))
        if not names:
            raise Failure(f"{target}: no {' / '.join('*' + s for s in suffixes)} files found")
        return [os.path.join(target, n) for n in names]
    if not os.path.isfile(target):
        raise Failure(f"{target}: not found")
    return [target]


def for_each(paths, action):
    """Run action(path) for every path, reporting failures without stopping; return an exit code."""
    failed = 0
    for path in paths:
        try:
            action(path)
        except Failure as e:
            failed += 1
            print(f"ERROR     {e}", file=sys.stderr, flush=True)
    if failed:
        print(f"{failed} of {len(paths)} file(s) FAILED", file=sys.stderr)
    return 1 if failed else 0


def cmd_pack(args):
    codec = CODECS[args.format]
    level = codec.default_level if args.level is None else args.level
    if level not in codec.levels:
        raise Failure(f"{args.format} level must be between {codec.levels[0]} and {codec.levels[-1]}")
    os.makedirs(args.outdir, exist_ok=True)
    done = []

    def action(src):
        manifest = pack_file(src, args.outdir, args.format, level, args.jobs, args.block_mib << 20, args.overwrite)
        if manifest:
            done.append(manifest)

    code = for_each(list_files(args.source, (".fq.gz", ".fastq.gz")), action)
    if len(done) > 1:
        before = sum(m["source"]["bytes"] for m in done)
        after = sum(m["archive"]["bytes"] for m in done)
        print(f"TOTAL     {len(done)} files, {gib(before)} -> {gib(after)} ({100 * after / before:.1f}% of the .gz size)")
    if done:
        print("The original files were not touched.")
    return code


def cmd_verify(args):
    suffixes = tuple(codec.ext for codec in CODECS.values())
    return for_each(list_files(args.archive, suffixes), lambda path: verify_file(path, args.jobs))


def cmd_unpack(args):
    suffixes = tuple(codec.ext for codec in CODECS.values())
    return for_each(list_files(args.archive, suffixes), lambda path: unpack_file(path, args.outdir, args.plain, args.jobs))


def synthetic_fastq(reads, mate):
    """MGI-style FASTQ text for the self-test."""
    rng = random.Random(mate)
    quality = [chr(33 + q) for q in range(2, 42)]
    out = []
    for i in range(reads):
        seq = "".join(rng.choices("ACGTN", weights=(250, 250, 250, 250, 1), k=150))
        qual = "".join(rng.choices(quality, k=150))
        out.append(f"@E100000000L1C{1 + i // 1000:03d}R{1 + i % 1000:03d}{i:07d}/{mate}\n{seq}\n+\n{qual}\n")
    return "".join(out).encode()


def cmd_selftest(args):
    texts = {
        "SELFTEST_1.fq.gz": synthetic_fastq(4000, 1),
        "SELFTEST_2.fq.gz": synthetic_fastq(4000, 2),
        # not a clean FASTQ on purpose: comment, lower case, text after '+', CRLF, no final newline
        "SELFTEST_odd.fq.gz": b"@read1 1:N:0:ACGT\nacgtNNry.\n+read1\nIIIIIIIII\r\n@read2\nAC\n+\nII",
        "SELFTEST_empty.fq.gz": b"",
    }
    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "исходные файлы")
        os.mkdir(src)
        for name, text in texts.items():
            half = len(text) // 2
            with open(os.path.join(src, name), "wb") as f:  # two gzip members, like block-compressed files
                f.write(gzip_member(text[:half]) + gzip_member(text[half:]))
        for fmt, opener in (("xz", lzma.open), ("bz2", bz2.open)):
            out, back = os.path.join(tmp, fmt), os.path.join(tmp, fmt + "_back")
            os.mkdir(out)
            for name, text in texts.items():
                pack_file(os.path.join(src, name), out, fmt, 6, args.jobs, 256 << 10, False)
                archive = os.path.join(out, name[:-3] + CODECS[fmt].ext)
                verify_file(archive, args.jobs)
                with opener(archive, "rb") as f:  # an ordinary sequential decoder must give the same text
                    if f.read() != text:
                        raise Failure("SELFTEST FAILED: a standard decoder does not reproduce the text")
                unpack_file(archive, back, False, args.jobs)
                unpack_file(archive, back, True, args.jobs)
                with open(os.path.join(back, name[:-3]), "rb") as f:
                    if f.read() != text or b"".join(gunzip_chunks(os.path.join(back, name))) != text:
                        raise Failure("SELFTEST FAILED: the restored text differs from the original")

            damaged = os.path.join(out, "SELFTEST_1.fq" + CODECS[fmt].ext)
            with open(damaged, "r+b") as f:  # flip one bit in the middle of the archive
                f.seek(os.path.getsize(damaged) // 2)
                byte = f.read(1)
                f.seek(-1, os.SEEK_CUR)
                f.write(bytes([byte[0] ^ 1]))
            try:
                verify_file(damaged, args.jobs)
            except Failure:
                pass
            else:
                raise Failure("SELFTEST FAILED: a damaged archive was not detected")
    print("\nSELFTEST PASSED: exact round trips for xz and bzip2, and a damaged archive was detected")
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
        p.add_argument("-j", "--jobs", type=int, default=min(8, os.cpu_count() or 1), help="worker threads (default: %(default)s)")
        return p

    p = add("pack", cmd_pack, "recompress one .fq.gz file, or every one in a folder, with verification")
    p.add_argument("source", help="a .fq.gz file or a folder containing them")
    p.add_argument("-o", "--outdir", required=True, help="folder for the new files and their manifests")
    p.add_argument("-f", "--format", choices=sorted(CODECS), default="xz")
    p.add_argument("-l", "--level", type=int, help="compression level (default: 6 for xz, 9 for bz2; xz 9 needs about 0.7 GB RAM per thread)")
    p.add_argument("--block-mib", type=int, default=BLOCK_BYTES >> 20, help="text per independent block, MiB (default: %(default)s)")
    p.add_argument("--overwrite", action="store_true", help="replace existing output files")

    p = add("verify", cmd_verify, "decompress archives again and compare them with their manifests")
    p.add_argument("archive", help="a .xz / .bz2 file or a folder containing them")

    p = add("unpack", cmd_unpack, "restore the original FASTQ from archives and check it against the manifests")
    p.add_argument("archive", help="a .xz / .bz2 file or a folder containing them")
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument("--plain", action="store_true", help="write uncompressed .fq instead of .fq.gz")

    add("selftest", cmd_selftest, "check this installation on small synthetic data")

    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be at least 1")
    try:
        return args.func(args)
    except Failure as e:
        print(f"ERROR     {e}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nInterrupted; unfinished output was removed.", file=sys.stderr)
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(130)  # do not wait for blocks that are still being compressed


if __name__ == "__main__":
    sys.exit(main())
