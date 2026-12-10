#!/usr/bin/env python3
"""Live progress of a phase that reads known files from start to end.

The compressors read their input files sequentially, so "how far is it" is
simply how far the input has been read. This helper finds the processes that
have the given files open for reading, takes the read positions from /proc and
prints the percentage, the elapsed time and an estimate of the time left. It
only looks: it never touches the files or the working processes, and it costs
them nothing.

The report is a list of segments, each with a priority (0 = most important).
On a narrow terminal the least important segments are left out, so that what
is being done, the percentage and the time left are always visible.

Where the output goes (environment variable PROGRESS_STYLE):
  marker  lines "@@PROGRESS@@<TAB><JSON list of [priority, text]>" on stdout;
          lib/logmux.py turns them into one live line (run_all.sh uses this)
  tty     one live line on the terminal (stderr)
  plain   an ordinary line every PROGRESS_PLAIN_EVERY seconds (default 600)
  off     nothing
  auto    (default) tty when stderr is a terminal, otherwise plain

Time left is estimated for the whole step when the caller describes it
(--step-total, --step-done, --item-bytes, --ratio, --step-start): a step is a
list of items (lanes), each one compressed and then read back for verification;
--ratio is how long the read-back takes relative to the compression.
"""
import argparse
import json
import os
import shutil
import signal
import sys
import time

MARK = "@@PROGRESS@@\t"


def hms(seconds):
    seconds = int(max(0, seconds))
    days, seconds = divmod(seconds, 86400)
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    return ("%dd " % days if days else "") + "%d:%02d:%02d" % (hours, minutes, seconds)


def until(seconds_left):
    then = time.time() + seconds_left
    same_day = time.localtime(then).tm_yday == time.localtime().tm_yday and seconds_left < 86400
    return time.strftime("%H:%M" if same_day else "%a %H:%M", time.localtime(then))


def fit(segments, width):
    """Join as many segments as fit into width, the most important first."""
    chosen = set()
    length = 0
    for index in sorted(range(len(segments)), key=lambda i: (segments[i][0], i)):
        extra = len(segments[index][1]) + (3 if chosen else 0)
        if not chosen or length + extra <= width:
            chosen.add(index)
            length += extra
    return " | ".join(segments[i][1] for i in sorted(chosen))[:width]


def join_all(segments):
    return " | ".join(text for _, text in segments)


def read_position(pid, fd):
    """Read offset of a descriptor, or None if it is not a read-only one."""
    pos = flags = None
    try:
        with open("/proc/%s/fdinfo/%s" % (pid, fd)) as info:
            for line in info:
                if line.startswith("pos:"):
                    pos = int(line.split()[1])
                elif line.startswith("flags:"):
                    flags = int(line.split()[1], 8)
    except (OSError, ValueError, IndexError):
        return None
    if pos is None or flags is None or (flags & 3) != 0:
        return None
    return pos


def positions(targets):
    """For every watched file: the smallest read position among its readers."""
    found = {}
    me = str(os.getpid())
    try:
        pids = [p for p in os.listdir("/proc") if p.isdigit() and p != me]
    except OSError:
        return found
    for pid in pids:
        fd_dir = "/proc/%s/fd" % pid
        try:
            fds = os.listdir(fd_dir)
        except OSError:
            continue
        for fd in fds:
            try:
                st = os.stat("%s/%s" % (fd_dir, fd))
            except OSError:
                continue
            index = targets.get((st.st_dev, st.st_ino))
            if index is None:
                continue
            pos = read_position(pid, fd)
            if pos is None:
                continue
            found[index] = pos if index not in found else min(found[index], pos)
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parent", type=int, default=0)
    ap.add_argument("--prefix", default=os.environ.get("PROGRESS_PREFIX", ""))
    ap.add_argument("--label", default="")
    ap.add_argument("--stage", choices=("compress", "verify"), default="compress")
    ap.add_argument("--combine", choices=("sum", "min"), default="sum")
    ap.add_argument("--phase-total", type=float, default=0)
    ap.add_argument("--phase-before", type=float, default=0)
    ap.add_argument("--item-bytes", type=float, default=0)
    ap.add_argument("--step-total", type=float, default=0)
    ap.add_argument("--step-done", type=float, default=0)
    ap.add_argument("--ratio", type=float, default=0)
    ap.add_argument("--step-start", type=float, default=0)
    ap.add_argument("--interval", type=float, default=float(os.environ.get("PROGRESS_INTERVAL", "2")))
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()

    style = os.environ.get("PROGRESS_STYLE", "auto")
    if style == "auto":
        style = "tty" if sys.stderr.isatty() else "plain"
    if style == "off":
        return
    plain_every = float(os.environ.get("PROGRESS_PLAIN_EVERY", "600"))

    def clear_and_exit(*_):
        try:
            if style == "marker":
                sys.stdout.write(MARK + "\n")
                sys.stdout.flush()
            elif style == "tty":
                sys.stderr.write("\r\033[K")
                sys.stderr.flush()
        except OSError:
            pass
        os._exit(0)

    signal.signal(signal.SIGTERM, clear_and_exit)
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

    targets, sizes = {}, []
    for i, path in enumerate(a.files):
        try:
            st = os.stat(path)
        except OSError:
            st = None
        sizes.append(st.st_size if st else 0)
        if st:
            targets[(st.st_dev, st.st_ino)] = i
    best = [0] * len(a.files)
    phase_total = a.phase_total or sum(sizes)
    started = time.time()
    step_start = a.step_start or started
    have_step = a.step_total > 0 and a.item_bytes > 0
    last_plain = started          # the first plain line comes after one full period

    while True:
        if a.parent and not os.path.exists("/proc/%d" % a.parent):
            clear_and_exit()
        for i, pos in positions(targets).items():
            best[i] = max(best[i], min(pos, sizes[i] or pos))
        if a.combine == "min":
            parts = [best[i] / sizes[i] for i in range(len(sizes)) if sizes[i] > 0]
            frac = min(parts) if parts else 0.0
        else:
            frac = (a.phase_before + sum(best)) / phase_total if phase_total > 0 else 0.0
        frac = max(0.0, min(1.0, frac))

        now = time.time()
        if have_step:
            unit = 1.0 + a.ratio
            item = a.item_bytes * (frac if a.stage == "compress" else 1.0 + a.ratio * frac)
            step_frac = (a.step_done * unit + item) / (a.step_total * unit)
            step_frac = max(0.0, min(1.0, step_frac))
            elapsed = now - step_start
        else:
            step_frac, elapsed = frac, now - started
        left = None
        if elapsed >= 30 and step_frac >= 0.003:
            left = elapsed * (1.0 - step_frac) / step_frac

        what = " ".join(x for x in (a.prefix, a.label) if x)
        head = "%s %.1f%%" % (what, 100 * frac) if frac < 0.9995 else "%s 100%%, finishing" % what
        filled = int(round(frac * 14))
        segments = [[0, head.strip()], [5, "[%s%s]" % ("#" * filled, "." * (14 - filled))]]
        if have_step:
            segments.append([1, "step %.1f%%" % (100 * step_frac)])
        if left is not None:
            segments.append([0, "left ~%s" % hms(left)])
            segments.append([2, "until ~%s" % until(left)])
        else:
            segments.append([0, "left: estimating"])
        segments.append([3, "elapsed %s" % hms(elapsed)])

        try:
            if style == "marker":
                sys.stdout.write(MARK + json.dumps(segments) + "\n")
                sys.stdout.flush()
            elif style == "tty":
                width = shutil.get_terminal_size((120, 20)).columns
                sys.stderr.write("\r\033[K" + fit(segments, max(20, width - 1)))
                sys.stderr.flush()
            elif now - last_plain >= plain_every:
                last_plain = now
                sys.stdout.write("[%s] progress: %s\n" % (time.strftime("%H:%M:%S"), join_all(segments)))
                sys.stdout.flush()
        except OSError:
            os._exit(0)
        time.sleep(a.interval)


if __name__ == "__main__":
    main()
