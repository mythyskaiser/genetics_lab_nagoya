#!/usr/bin/env python3
"""Copy stdin to the terminal and to a log file, with one live progress line.

Used by run_all.sh in place of "tee -a LOG". Ordinary lines go to both the
terminal and the log. Lines that start with "@@PROGRESS@@<TAB>" (written by
lib/progress.py) are not ordinary output: on a terminal they are shown as a
single line at the bottom that is rewritten in place; in the log (and when the
output is not a terminal) one of them is kept every PROGRESS_LOG_EVERY seconds
(default 600), so the log shows how far the work was without being flooded.

Usage: logmux.py LOGFILE
"""
import json
import os
import shutil
import signal
import sys
import time

sys.dont_write_bytecode = True   # leave no __pycache__ in the scripts folder
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from progress import fit, join_all  # noqa: E402

MARK = b"@@PROGRESS@@\t"


def hms(seconds):
    seconds = int(max(0, seconds))
    days, seconds = divmod(seconds, 86400)
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    return ("%dd " % days if days else "") + "%d:%02d:%02d" % (hours, minutes, seconds)


def main():
    signal.signal(signal.SIGINT, signal.SIG_IGN)   # outlive Ctrl-C to print the last messages
    log = open(sys.argv[1], "ab")
    out = os.fdopen(1, "wb", buffering=0)
    tty = os.isatty(1)
    every = float(os.environ.get("PROGRESS_LOG_EVERY", "600"))
    started = time.time()
    live = None           # progress segments currently on the screen
    last_kept = 0.0

    def show(segments):
        width = shutil.get_terminal_size((120, 20)).columns
        total = [[4, "total %s" % hms(time.time() - started)]]
        out.write(b"\r\033[K" + fit(segments + total, max(20, width - 1)).encode())

    try:
        for raw in iter(sys.stdin.buffer.readline, b""):
            if raw.startswith(MARK):
                text = raw[len(MARK):].strip()
                segments = None
                if text:
                    try:
                        segments = [[int(p), str(t)] for p, t in json.loads(text.decode())]
                    except (ValueError, TypeError):
                        segments = [[0, text.decode(errors="replace")]]
                if not segments:                   # the phase ended: erase the live line
                    if tty and live:
                        out.write(b"\r\033[K")
                    live = None
                    continue
                now = time.time()
                keep = now - last_kept >= every
                if keep:
                    last_kept = now
                    kept = ("[%s] progress: %s\n" % (time.strftime("%H:%M:%S"), join_all(segments))).encode()
                    log.write(kept)
                    log.flush()
                if tty:
                    live = segments
                    show(segments)
                elif keep:
                    out.write(kept)
                continue
            if not raw.endswith(b"\n"):
                raw += b"\n"
            log.write(raw)
            log.flush()
            if tty and live:
                out.write(b"\r\033[K" + raw)
                show(live)
            else:
                out.write(raw)
    except OSError:
        pass
    finally:
        try:
            if tty and live:
                out.write(b"\r\033[K")
        except OSError:
            pass
        log.close()


if __name__ == "__main__":
    main()
