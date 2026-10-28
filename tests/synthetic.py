"""Synthetic data for the end-to-end pipeline test.

Generates a small random transcriptome (genes with one or two isoforms), RefSeq-style
manifest titles, and paired-end FASTQ files for two groups of samples in which a known
subset of genes is up- or down-regulated four-fold. Read counts are Poisson around the
expected abundances, so DESeq2 must recover the planted genes.
"""
from __future__ import annotations

import gzip
import random
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def make_reference(outdir: Path, n_genes: int = 60, seed: int = 7) -> dict:
    rng = random.Random(seed)
    outdir.mkdir(parents=True, exist_ok=True)
    tx, rows = {}, []
    oid = 0
    for g in range(n_genes):
        gene = f"LOC9{g:05d}"
        base = "".join(rng.choice("ACGT") for _ in range(rng.randint(800, 2500)))
        for v in range(1 + (g % 3 == 0)):
            seq = base if v == 0 else base[: len(base) // 2] + base[len(base) // 2 + 120:]
            acc = f"XM_9{oid:08d}.1"
            title = f"PREDICTED: Salmo salar synthetic protein {g} ({gene}), transcript variant X{v + 1}, mRNA"
            tx[acc] = (gene, seq)
            rows.append((oid, acc, 8030, len(seq), "na", title))
            oid += 1
    with open(outdir / "tx.fa", "w") as fa:
        for acc, (_, seq) in tx.items():
            fa.write(f">{acc} synthetic\n{seq}\n")
    with open(outdir / "tx.manifest.tsv", "w") as mf:
        mf.write("oid\taccession\ttaxid\tlength\tseq_md5\ttitle\n")
        for r in rows:
            mf.write("\t".join(map(str, r)) + "\n")
    return tx


def make_reads(tx: dict, outdir: Path, samples: dict, n_pairs: int = 60000, read_len: int = 75,
               frag_mean: int = 250, seed: int = 11) -> dict:
    """samples: {sample_id: group}. Returns the truth table {gene: log2 fold change B vs A}."""
    rng = random.Random(seed)
    genes = sorted({g for g, _ in tx.values()})
    truth = {g: 0.0 for g in genes}
    for g in genes[:8]:
        truth[g] = 2.0
    for g in genes[8:16]:
        truth[g] = -2.0
    base_w = {acc: rng.uniform(0.5, 3.0) * len(seq) for acc, (_, seq) in tx.items()}
    for sid, group in samples.items():
        w = {acc: base_w[acc] * (2 ** truth[g] if group == "B" else 1.0) for acc, (g, _) in tx.items()}
        total = sum(w.values())
        accs = list(w)
        cum, acc_sum = [], 0.0
        for a in accs:
            acc_sum += w[a] / total
            cum.append(acc_sum)
        with gzip.open(outdir / f"{sid}_1.fq.gz", "wt") as f1, gzip.open(outdir / f"{sid}_2.fq.gz", "wt") as f2:
            for i in range(n_pairs):
                r = rng.random()
                lo, hi = 0, len(cum) - 1
                while lo < hi:
                    mid = (lo + hi) // 2
                    if cum[mid] < r:
                        lo = mid + 1
                    else:
                        hi = mid
                seq = tx[accs[lo]][1]
                flen = max(read_len + 10, min(len(seq), int(rng.gauss(frag_mean, 30))))
                start = rng.randint(0, len(seq) - flen)
                frag = seq[start:start + flen]
                q = "I" * read_len
                f1.write(f"@{sid}.{i}/1\n{frag[:read_len]}\n+\n{q}\n")
                f2.write(f"@{sid}.{i}/2\n{revcomp(frag)[:read_len]}\n+\n{q}\n")
    return truth
