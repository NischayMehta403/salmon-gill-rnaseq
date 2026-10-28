"""Where along transcripts do reads start? Distinguishes full-length RNA-seq from 3'-end
(tag) protocols, which need different gene-level counting (DECISIONS.md D-015).

Reads a SAM file written by ``salmon quant --writeMappings`` for a subset of one run. For
each read, the first reported alignment is kept, and only transcripts of at least 2 kb are
used, so that a 3'-end pile-up is visible. Full-length libraries give a median relative
start near 0.5. 3'-end protocols put most read starts in the last 500 nt.

Usage: python -m sgr.position_bias --sam map.sam --dataset PRJNA816922 --run SRR18353834
         --out results/qc/position_bias/SRR18353834.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def read_starts(sam: Path, min_length: int = 2000) -> tuple[np.ndarray, np.ndarray, int, float]:
    """Relative start positions and distances to the 3' end on transcripts >= min_length.
    Also returns the number of mapped reads and their share on the reverse strand."""
    lengths, seen, rel, d3, n, rev = {}, set(), [], [], 0, 0
    with open(sam) as f:
        for line in f:
            if line.startswith("@"):
                if line.startswith("@SQ"):
                    p = line.rstrip("\n").split("\t")
                    lengths[p[1][3:]] = int(p[2][3:])
                continue
            q, flag, t, pos = line.split("\t", 4)[:4]
            flag, pos = int(flag), int(pos)
            # Keep read 1 only for paired-end data, and the first alignment of each read.
            if flag & 4 or (flag & 1 and flag & 128) or q in seen:
                continue
            seen.add(q)
            n += 1
            rev += bool(flag & 16)
            if lengths[t] >= min_length:
                rel.append(pos / lengths[t])
                d3.append(lengths[t] - pos)
    return np.array(rel), np.array(d3), n, rev / n if n else float("nan")


def summarise(rel: np.ndarray, d3: np.ndarray, n: int, rev_share: float) -> dict:
    deciles, _ = np.histogram(rel, bins=10, range=(0, 1))
    out = {"reads_mapped": n, "reverse_strand_share": round(rev_share, 3), "reads_on_ge2kb": len(rel),
           "median_relative_start": round(float(np.median(rel)), 3),
           "share_start_last_500nt": round(float((d3 <= 500).mean()), 3),
           "share_start_last_decile": round(float(deciles[-1] / deciles.sum()), 3)}
    out["profile"] = "3prime" if out["share_start_last_500nt"] > 0.5 else "full_length"
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sam", type=Path, required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    row = {"dataset": args.dataset, "run": args.run, **summarise(*read_starts(args.sam))}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row]).to_csv(args.out, sep="\t", index=False)
    print(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
