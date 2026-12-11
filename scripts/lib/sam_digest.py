#!/usr/bin/env python3
"""Order-insensitive digest of SAM records read from stdin.

Prints "<records>\t<md5>". The eleven mandatory columns are hashed exactly as
they are; the optional tags of each record are sorted first, because CRAM
returns the same tags with the same values but not necessarily in the same
order within the line (the SAM specification gives that order no meaning).
Two files with equal counts and digests therefore hold the same records, in the
same order, with identical names, flags, positions, CIGARs, bases, qualities
and tag values.
"""
import hashlib
import signal
import sys


def main():
    signal.signal(signal.SIGINT, signal.SIG_DFL)   # Ctrl-C: stop without a traceback
    digest = hashlib.md5()
    update = digest.update
    records = 0
    for line in sys.stdin.buffer:
        fields = line.rstrip(b"\n").split(b"\t")
        if len(fields) > 12:
            tags = fields[11:]
            tags.sort()
            fields[11:] = tags
        update(b"\t".join(fields))
        update(b"\n")
        records += 1
    print(f"{records}\t{digest.hexdigest()}")


if __name__ == "__main__":
    main()
