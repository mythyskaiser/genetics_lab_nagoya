#!/usr/bin/env python3
"""Write SUMMARY.txt and SUMMARY.tsv for an output folder of run_all.sh.

Everything about the archives (sizes, read counts, times) is taken from the
manifest files that the archiving scripts write next to each verified archive,
so the summary is complete also when the archives were made over several runs.
The text is printed to stdout as well.
"""
import argparse
import glob
import os
import re
import time

GIB = 1024.0 ** 3
HUMAN_GENOME = 3.1e9


def gib(n):
    text = "%.2f" % (n / GIB)
    return "0.00" if text == "-0.00" else text


def pct(a, b):
    return "%.1f%%" % (100.0 * a / b) if b else "-"


def hms(seconds):
    if seconds is None:
        return "-"
    seconds = int(max(0, seconds))
    days, seconds = divmod(seconds, 86400)
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    return ("%dd " % days if days else "") + "%d:%02d:%02d" % (hours, minutes, seconds)


def read_manifest(path):
    d = {}
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.rstrip("\n")
                if "=" not in line:
                    continue
                k, v = line.split("=", 1)
                d[k] = v
                # older manifests: "minutes_compress=41 minutes_verify=11" on one line
                for name, minutes in re.findall(r"minutes_(\w+)=(\d+)", line):
                    d.setdefault("seconds_" + name, str(int(minutes) * 60))
    except OSError:
        return None
    return d


def num(d, key):
    try:
        return int(d[key])
    except (KeyError, ValueError, TypeError):
        return None


def add(*values):
    return None if any(v is None for v in values) else sum(values)


def find_lanes(fastq_dir):
    """Lanes as 02_fastq_archive.sh finds them: (base name, R1 path, R2 path)."""
    lanes = []
    names = sorted(glob.glob(os.path.join(fastq_dir, "*.fq.gz")) + glob.glob(os.path.join(fastq_dir, "*.fastq.gz")))
    for r1 in names:
        name = os.path.basename(r1)
        m = re.search(r"_(R?)1((_001)?\.f(ast)?q\.gz)$", name)
        if not m:
            continue
        r2 = os.path.join(fastq_dir, name[: m.start()] + "_" + m.group(1) + "2" + m.group(2))
        if os.path.isfile(r2):
            lanes.append((name[: m.start()], r1, r2))
    return lanes


def size_of(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


class Kind:
    """One kind of FASTQ archive (one method, one folder)."""

    def __init__(self, key, folder, pattern):
        self.key, self.folder, self.pattern = key, folder, pattern
        self.label = {"cram": "unaligned CRAM 3.1", "zstd": "zstd", "xz": "xz"}.get(key, key)
        self.lanes = {}      # base -> dict of numbers
        self.tool = ""

    def load(self, base, src_bytes):
        m = read_manifest(os.path.join(self.folder, self.pattern % base))
        if not m:
            return
        if self.key == "cram":
            archive = num(m, "archive_bytes")
        else:
            archive = add(num(m, "r1_archive_bytes"), num(m, "r2_archive_bytes"))
            cmd = m.get("compress_command", "")
            level = re.search(r"(?:^|\s)-(\d+)\b", cmd)
            if level:
                self.label = "%s -%s" % (self.key, level.group(1))
        if archive is None:
            return
        self.tool = m.get("tool", self.tool)
        self.lanes[base] = {
            "src": add(num(m, "r1_gz_bytes"), num(m, "r2_gz_bytes")) or src_bytes,
            "archive": archive,
            "reads": add(num(m, "r1_reads"), num(m, "r2_reads")),
            "plain": add(num(m, "r1_fastq_bytes"), num(m, "r2_fastq_bytes")),
            "bases": add(num(m, "r1_bases"), num(m, "r2_bases")),
            "tc": num(m, "seconds_compress"),
            "tv": num(m, "seconds_verify"),
            "threads": m.get("threads", ""),
            "date": m.get("date_utc", ""),
            "manifest": os.path.join(self.folder, self.pattern % base),
        }

    def total(self, field):
        values = [lane[field] for lane in self.lanes.values()]
        return None if not values or any(v is None for v in values) else sum(values)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--fastq-dir", default="")
    ap.add_argument("--bam", default="")
    ap.add_argument("--started", type=float, default=0)
    ap.add_argument("--threads", default="")
    ap.add_argument("--step", action="append", default=[], help="name<TAB>status<TAB>seconds<TAB>note")
    ap.add_argument("--note", action="append", default=[])
    ap.add_argument("--interrupted", action="store_true")
    a = ap.parse_args()

    out = a.out
    L = []          # lines of the text summary
    rows = []       # rows of the table file
    say = L.append
    tools = []

    # ------------------------------------------------------------ header
    say("ARCHIVE RUN SUMMARY")
    say("=" * 19)
    say("written        %s" % time.strftime("%Y-%m-%d %H:%M:%S"))
    say("output folder  %s" % out)
    if a.started:
        took = time.time() - a.started
        state = "INTERRUPTED after" if a.interrupted else "took"
        say("this run       started %s, %s %s" % (time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(a.started)), state, hms(took)))
    cpu = mem = ""
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    cpu = line.split(":", 1)[1].strip()
                    break
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemTotal"):
                    mem = "%.1f GiB memory" % (int(line.split()[1]) / 1048576.0)
                    break
    except (OSError, ValueError, IndexError):
        pass
    say("computer       %s" % ", ".join(x for x in ("%s CPU threads used" % a.threads if a.threads else "", mem, cpu) if x))

    # ------------------------------------------------------------ steps
    if a.step:
        say("")
        say("STEPS OF THIS RUN")
        for item in a.step:
            name, status, seconds, note = (item.split("\t") + ["", "", ""])[:4]
            took = hms(int(seconds)) if seconds.isdigit() and status in ("OK", "FAILED", "INTERRUPTED") else ""
            say("  %-28s %-12s %12s  %s" % (name, status, took, note))
        say("  Times in the tables below were measured when each archive was made,")
        say("  also when that happened in an earlier run.")

    grand_src = grand_best = 0
    grand_parts_src, grand_parts_best = [], []
    stored_now = 0

    # ------------------------------------------------------------ FASTQ
    if a.fastq_dir:
        fq_dir = os.path.abspath(a.fastq_dir)
        name = os.path.basename(fq_dir)
        lanes = find_lanes(fq_dir)
        src = {base: size_of(r1) + size_of(r2) for base, r1, r2 in lanes}
        kinds = [
            Kind("cram", os.path.join(out, "fastq_cram", name), "%s.unaligned.cram.manifest.txt"),
            Kind("zstd", os.path.join(out, "fastq_zstd", name), "%s.zst.manifest.txt"),
            Kind("xz", os.path.join(out, "fastq_xz", name), "%s.xz.manifest.txt"),
        ]
        for kind in kinds:
            for base, _, _ in lanes:
                kind.load(base, src[base])
        kinds = [k for k in kinds if k.lanes or k.key != "xz"]
        total_src = sum(src.values())

        say("")
        say("FASTQ  %s" % fq_dir)
        say("  %d lanes (%d files), %s GiB as delivered (.fq.gz)" % (len(lanes), 2 * len(lanes), gib(total_src)))
        full = next((k for k in kinds if len(k.lanes) == len(lanes) and lanes), None)
        plain_all = None
        if full:
            reads, bases, plain_all = full.total("reads"), full.total("bases"), full.total("plain")
            if reads is not None:
                text = "  reads: {:,} in {:,} pairs".format(reads, reads // 2)
                if bases is not None:
                    amount = "%.1f Gb" % (bases / 1e9) if bases >= 1e9 else "%.1f Mb" % (bases / 1e6)
                    text += "; %s of sequence (about %.1fx of a 3.1 Gb human genome)" % (amount, bases / HUMAN_GENOME)
                say(text)
            if plain_all is not None:
                say("  the same data as plain FASTQ text: %s GiB (.fq.gz is %.1fx smaller)" % (gib(plain_all), plain_all / total_src if total_src else 0))

        say("")
        say("  %-20s %-6s %9s %10s %10s %14s %12s %12s" % ("archive kind", "lanes", "size GiB", "of .fq.gz", "saved GiB", "vs plain text", "compress", "read back"))
        for k in kinds:
            if not k.lanes:
                say("  %-20s %-6s %s" % (k.label, "0/%d" % len(lanes), "not made"))
                continue
            s, arc, plain = k.total("src"), k.total("archive"), k.total("plain")
            vs_plain = "%.1fx smaller" % (plain / arc) if plain and arc else "-"
            say("  %-20s %-6s %9s %10s %10s %14s %12s %12s" % (
                k.label, "%d/%d" % (len(k.lanes), len(lanes)), gib(arc), pct(arc, s), gib(s - arc), vs_plain, hms(k.total("tc")), hms(k.total("tv"))))
            stored_now += arc
        if any(0 < len(k.lanes) < len(lanes) for k in kinds):
            say("  (a kind with fewer lanes than %d is unfinished; its numbers cover the archived lanes only)" % len(lanes))

        speed_lines = []
        for k in kinds:
            plain, tc, tv = k.total("plain"), k.total("tc"), k.total("tv")
            if plain and tc and tv:
                speed_lines.append("  %-20s %14.1f %12.1f" % (k.label, plain / 1e6 / tc, plain / 1e6 / tv))
        if speed_lines:
            say("")
            say("  %-20s %14s %12s    (MB of plain FASTQ text per second)" % ("speed", "compress", "read back"))
            L.extend(speed_lines)
        say("")
        say("  read back = decoding the whole archive and comparing it with the source files;")
        say("  restoring the FASTQ files from the archive takes about that long.")

        done = sorted((k for k in kinds if len(k.lanes) == len(lanes) and lanes), key=lambda k: k.total("archive"))
        if len(done) >= 2:
            best, other = done[0], done[1]
            text = "  smallest: %s - %s GiB less than %s" % (best.label, gib(other.total("archive") - best.total("archive")), other.label)
            bt, ot = best.total("tc"), other.total("tc")
            if bt and ot:
                text += ", and %.1fx %s to make" % ((ot / bt, "faster") if ot >= bt else (bt / ot, "slower"))
            say("")
            say(text)
        if done:
            grand_src += total_src
            grand_best += done[0].total("archive")
            grand_parts_src.append("FASTQ .fq.gz %s" % gib(total_src))
            grand_parts_best.append("%s %s" % (done[0].label, gib(done[0].total("archive"))))

        shown = [k for k in kinds if k.lanes]
        if shown and lanes:
            width = max(len(base) for base, _, _ in lanes)
            say("")
            say("  per lane (sizes in GiB, times as h:mm:ss)")
            head1 = "  %-*s %8s" % (width, "", "")
            head2 = "  %-*s %8s" % (width, "lane", ".fq.gz")
            for k in shown:
                head1 += " | %-36s" % k.label[:36]
                head2 += " | %7s %6s %10s %10s" % ("size", "of gz", "compress", "read back")
            say(head1)
            say(head2)
            for base, _, _ in lanes:
                line = "  %-*s %8s" % (width, base, gib(src[base]))
                for k in shown:
                    lane = k.lanes.get(base)
                    if lane:
                        line += " | %7s %6s %10s %10s" % (gib(lane["archive"]), pct(lane["archive"], lane["src"]), hms(lane["tc"]), hms(lane["tv"]))
                    else:
                        line += " | %-36s" % "not archived"
                say(line)
        for k in shown:
            if k.tool:
                tools.append("%s: %s" % (k.label, k.tool))
            for base, _, _ in lanes:
                lane = k.lanes.get(base)
                if lane:
                    rows.append(["fastq", base, k.label, lane["src"], lane["plain"], lane["archive"], lane["reads"], lane["bases"],
                                 lane["tc"], lane["tv"], lane["threads"], k.tool, lane["date"], lane["manifest"]])

    # ------------------------------------------------------------ BAM
    if a.bam:
        bam = os.path.abspath(a.bam)
        bam_bytes = size_of(bam)
        stem = os.path.basename(bam)
        stem = stem[:-4] if stem.endswith(".bam") else stem
        mpath = os.path.join(out, "bam_cram", stem + ".cram.manifest.txt")
        m = read_manifest(mpath)
        say("")
        say("BAM  %s" % bam)
        if m and num(m, "cram_bytes") is not None and os.path.isfile(os.path.join(out, "bam_cram", stem + ".cram")):
            cram = num(m, "cram_bytes")
            records = num(m, "records")
            say("  %s GiB%s" % (gib(bam_bytes), ", {:,} records".format(records) if records is not None else ""))
            say("  CRAM (%s): %s GiB = %s of the BAM, saved %s GiB" % (m.get("format_options", "cram"), gib(cram), pct(cram, bam_bytes), gib(bam_bytes - cram)))
            say("  time: convert %s, read back and compare %s" % (hms(num(m, "seconds_convert")), hms(num(m, "seconds_verify"))))
            if m.get("reference_embedded", "").startswith("yes"):
                say("  the reference is stored inside the CRAM; nothing else is needed to decode it")
            else:
                ref_bytes = num(m, "reference_bytes")
                say("  to decode the CRAM this reference file is needed: %s (%s GiB, md5 %s)" % (
                    m.get("reference_file", "?"), gib(ref_bytes) if ref_bytes else "?", m.get("reference_md5", "?")))
            tools.append("BAM -> CRAM: samtools %s" % m.get("samtools", "?"))
            grand_src += bam_bytes
            grand_best += cram
            stored_now += cram
            grand_parts_src.append("BAM %s" % gib(bam_bytes))
            grand_parts_best.append("CRAM %s" % gib(cram))
            rows.append(["bam", stem, "CRAM", bam_bytes, None, cram, records, None, num(m, "seconds_convert"), num(m, "seconds_verify"),
                         m.get("threads", ""), "samtools " + m.get("samtools", ""), m.get("date_utc", ""), mpath])
        else:
            say("  %s GiB" % gib(bam_bytes))
            say("  CRAM: not made (see the steps above)")

    # ------------------------------------------------------------ totals
    say("")
    say("TOTAL, for what has a complete verified archive")
    if grand_src:
        say("  sources:                    %9s GiB  (%s)" % (gib(grand_src), " + ".join(grand_parts_src)))
        say("  smallest verified archives: %9s GiB  (%s)" % (gib(grand_best), " + ".join(grand_parts_best)))
        say("  saved:                      %9s GiB  = %s of the sources" % (gib(grand_src - grand_best), pct(grand_src - grand_best, grand_src)))
        say("  archives in the output folder now: %s GiB (every archive kind is kept)" % gib(stored_now))
    else:
        say("  nothing is completely archived yet")

    if tools:
        say("")
        say("TOOLS")
        for t in dict.fromkeys(tools):
            say("  " + t)
    for note in a.note:
        say("")
        say("Note: " + note)
    say("")
    say("An archive counts only when it is listed above. Files named *.unverified are unfinished.")
    say("The source files were not changed or deleted.")

    text = "\n".join(line.rstrip() for line in L) + "\n"
    with open(os.path.join(out, "SUMMARY.txt"), "w", encoding="utf-8") as f:
        f.write(text)
    header = ["type", "item", "archive_kind", "source_bytes", "plain_fastq_bytes", "archive_bytes", "percent_of_source", "saved_bytes",
              "reads_or_records", "bases", "seconds_compress", "seconds_read_back", "threads", "tool", "date_utc", "manifest"]
    with open(os.path.join(out, "SUMMARY.tsv"), "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            kind, item, label, s, plain, arc, reads, bases, tc, tv, threads, tool, date, manifest = r
            cells = [kind, item, label, s, plain, arc, "%.2f" % (100.0 * arc / s) if s else "", s - arc, reads, bases, tc, tv, threads, tool, date, manifest]
            f.write("\t".join("" if c is None else str(c) for c in cells) + "\n")
    print(text, end="")


if __name__ == "__main__":
    main()
