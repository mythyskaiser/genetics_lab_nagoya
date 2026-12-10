#!/usr/bin/env python3
"""Generate a small synthetic data set that mimics DNBSEQ paired-end FASTQ files.

Writes a random reference FASTA and one or more lanes of paired reads named
like MGI reads (@<flowcell>L1C001R0010000005/1). Contains no real data; it is
only for testing the scripts in this repository.

Usage: make_synthetic.py OUT_DIR [--pairs N] [--lanes N] [--seed N]
"""
import argparse
import gzip
import os
import random

COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def mutate(rng, seq, rate):
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice("ACGT")
    if rng.random() < 0.01:
        out[rng.randrange(len(out))] = "N"
    return "".join(out)


def qualities(rng, n):
    # Wide alphabet with a decay towards the 3' end, like unbinned instrument output.
    q = []
    level = rng.choice((36, 37, 38, 39))
    for i in range(n):
        if rng.random() < 0.02:
            level = max(5, level - rng.randrange(1, 6))
        v = max(2, min(41, level + rng.randrange(-3, 3)))
        q.append(chr(v + 33))
    return "".join(q)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--pairs", type=int, default=20000, help="read pairs per lane")
    ap.add_argument("--lanes", type=int, default=2)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    os.makedirs(args.out_dir, exist_ok=True)

    contigs = {"chr1": 400_000, "chr2": 250_000, "chrM": 16_569}
    ref = {name: "".join(rng.choices("ACGT", k=length)) for name, length in contigs.items()}
    with open(os.path.join(args.out_dir, "ref.fa"), "w") as fa:
        for name, seq in ref.items():
            fa.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fa.write(seq[i:i + 60] + "\n")

    names = list(ref)
    weights = [len(ref[n]) for n in names]
    for lane in range(args.lanes):
        flowcell = f"E1500{32156 + lane * 5}"
        base = os.path.join(args.out_dir, f"TEST0001_{flowcell}_L01_34")
        with gzip.open(base + "_1.fq.gz", "wt", compresslevel=6) as f1, \
             gzip.open(base + "_2.fq.gz", "wt", compresslevel=6) as f2:
            dnb = 0
            for i in range(args.pairs):
                dnb += rng.randrange(1, 9)
                col, row = 1 + (i * 8) // args.pairs, 1 + ((i * 64) // args.pairs) % 8
                rid = f"{flowcell}L1C{col:03d}R{row:03d}{dnb:08d}"
                if rng.random() < 0.02:  # unalignable pair
                    r1 = "".join(rng.choices("ACGT", k=args.read_len))
                    r2 = "".join(rng.choices("ACGT", k=args.read_len))
                else:
                    chrom = rng.choices(names, weights)[0]
                    insert = rng.randrange(args.read_len + 20, 600)
                    start = rng.randrange(0, len(ref[chrom]) - insert)
                    frag = ref[chrom][start:start + insert]
                    if rng.random() < 0.5:
                        frag = revcomp(frag)
                    r1 = mutate(rng, frag[:args.read_len], 0.004)
                    r2 = mutate(rng, revcomp(frag)[:args.read_len], 0.006)
                f1.write(f"@{rid}/1\n{r1}\n+\n{qualities(rng, len(r1))}\n")
                f2.write(f"@{rid}/2\n{r2}\n+\n{qualities(rng, len(r2))}\n")


if __name__ == "__main__":
    main()
