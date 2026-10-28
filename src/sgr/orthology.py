"""Map Atlantic salmon genes to human gene symbols for pathway analysis.

Method: DIAMOND blastp (``--sensitive``) of the longest-ORF protein of each salmon gene
against human RefSeq Select proteins (one per protein-coding gene; HGNC symbols from the
RefSeq titles), and the reverse search. The best forward hit (e-value <= 1e-10, query
coverage >= 50%) becomes the salmon gene's human symbol. ``rbh`` marks reciprocal best
hits. Because of the salmonid whole-genome duplication, two salmon paralogues
(ohnologues) often map to one human gene. Pathway scripts collapse such sets to a single
human gene, so this many-to-one mapping is expected and is reported in the summary.
"""
from __future__ import annotations

import argparse
import json
import logging
import subprocess
import sys
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)
COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore", "qcovhsp", "scovhsp"]


def run_diamond(diamond: str, query: Path, target: Path, out: Path, threads: int) -> None:
    db = out.with_suffix(".dmnd")
    subprocess.run([diamond, "makedb", "--in", str(target), "-d", str(db), "--quiet"], check=True)
    subprocess.run([diamond, "blastp", "-q", str(query), "-d", str(db), "-o", str(out),
                    "--sensitive", "--evalue", "1e-5", "--max-target-seqs", "1", "--threads",
                    str(threads), "--quiet", "--outfmt", "6", *COLS], check=True)


def best_hits(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", names=COLS)
    return d.sort_values(["qseqid", "bitscore"], ascending=[True, False]).drop_duplicates("qseqid")


def build_map(fwd: Path, rev: Path, max_evalue: float = 1e-10, min_qcov: float = 50.0) -> pd.DataFrame:
    f = best_hits(fwd)
    r = best_hits(rev)[["qseqid", "sseqid"]].rename(columns={"qseqid": "human_symbol", "sseqid": "rev_best"})
    f = f.rename(columns={"qseqid": "salmon_gene_id", "sseqid": "human_symbol"})
    f = f.merge(r, on="human_symbol", how="left")
    f["rbh"] = f["rev_best"] == f["salmon_gene_id"]
    f["passes_filter"] = (f["evalue"] <= max_evalue) & (f["qcovhsp"] >= min_qcov)
    return f.drop(columns="rev_best")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--salmon-proteins", required=True, type=Path)
    ap.add_argument("--human-proteins", required=True, type=Path)
    ap.add_argument("--workdir", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--summary", required=True, type=Path)
    ap.add_argument("--diamond", default="diamond")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args.workdir.mkdir(parents=True, exist_ok=True)
    fwd, rev = args.workdir / "salmon_vs_human.tsv", args.workdir / "human_vs_salmon.tsv"
    # The reverse search reports salmon gene ids, so the salmon protein headers must be gene ids.
    run_diamond(args.diamond, args.salmon_proteins, args.human_proteins, fwd, args.threads)
    run_diamond(args.diamond, args.human_proteins, args.salmon_proteins, rev, args.threads)
    m = build_map(fwd, rev)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    m.to_csv(args.out, sep="\t", index=False)
    ok = m[m.passes_filter]
    summary = {
        "salmon_genes_with_protein": int(sum(1 for line in open(args.salmon_proteins) if line.startswith(">"))),
        "salmon_genes_with_any_hit": int(len(m)),
        "salmon_genes_mapped_filtered": int(len(ok)),
        "salmon_genes_mapped_rbh": int(ok.rbh.sum()),
        "human_genes_hit": int(ok.human_symbol.nunique()),
        "salmon_genes_per_human_gene_median": float(ok.groupby("human_symbol").size().median()),
        "filters": {"max_evalue": 1e-10, "min_query_coverage_percent": 50},
    }
    args.summary.write_text(json.dumps(summary, indent=1))
    log.info(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
