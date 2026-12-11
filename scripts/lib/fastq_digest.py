#!/usr/bin/env python3
"""Digests of a FASTQ stream read from stdin.

Prints "<records>\t<md5>\t<content_digest>\t<bytes>\t<bases>".

  md5             MD5 of the stream exactly as read (what md5sum would print):
                  equal values mean byte-identical FASTQ.
  content_digest  sum of the MD5 of every record, modulo 2**128. It does not
                  depend on the order of the records: equal values (with equal
                  counts) mean the same set of reads - same names, bases and
                  qualities - in a possibly different order.
  bytes           size of the stream, i.e. of the uncompressed FASTQ text.
  bases           total length of the sequence lines.
"""
import hashlib
import signal
import sys

MASK = (1 << 128) - 1


def main():
    signal.signal(signal.SIGINT, signal.SIG_DFL)   # Ctrl-C: stop without a traceback
    stream = hashlib.md5()
    total = 0
    records = 0
    size = 0
    bases = 0
    md5 = hashlib.md5
    readline = sys.stdin.buffer.readline
    while True:
        name = readline()
        if not name:
            break
        seq = readline()
        record = name + seq + readline() + readline()
        stream.update(record)
        total += int.from_bytes(md5(record).digest(), "big")
        records += 1
        size += len(record)
        bases += len(seq) - 1
    print(f"{records}\t{stream.hexdigest()}\t{total & MASK:032x}\t{size}\t{bases}")


if __name__ == "__main__":
    main()
