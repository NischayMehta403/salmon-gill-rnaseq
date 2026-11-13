"""Two checks against files that became reachable in phase 2 (DECISIONS.md D-020, D-021).

``authors-matrix``
    Score the liver and gill marker panels of the tissue-identity check (D-013) in the
    count matrix that the authors of GSE179972 deposited in GEO. If the four runs flagged
    here are liver in the authors' own counts too, the finding does not depend on this
    project's pipeline or on the SRA upload.

``refseq``
    Compare the phase-1 transcript reference, which was extracted from a BLAST database
    snapshot (D-004), with the official RefSeq transcript file of an annotation release:
    accession.version by accession.version, with sequence checksums.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import logging
import sys
from pathlib import Path

import pandas as pd
import yaml

from . import records, tissue_check

log = logging.getLogger(__name__)
GSE179972_COUNTS = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179972/suppl/"
                    "GSE179972_all_counts_gill.txt.gz")


def authors_matrix_panels(matrix_gz: Path, feature_table: Path, tx2gene: Path, markers: Path) -> pd.DataFrame:
    """Counts per million of each marker panel in a featureCounts matrix keyed by NCBI GeneID.

    The GEO file is UTF-16 text. Panel genes are found by RefSeq product name, as in the
    tissue check, and translated to GeneIDs with the RefSeq feature table."""
    raw = gzip.open(matrix_gz).read().decode("utf-16")
    m = pd.read_csv(io.StringIO(raw), sep="\t", comment="#", low_memory=False)
    m.columns = [c.strip() for c in m.columns]
    m = m.dropna(axis=1, how="all")
    counts = m.set_index(m.Geneid.astype(str).str.strip()).drop(
        columns=["Geneid", "Chr", "Start", "End", "Strand", "Length"]).astype(float)
    cfg = yaml.safe_load(open(markers))
    panels = tissue_check.panel_genes(pd.read_csv(tx2gene, sep="\t"), cfg["panels"])
    ft = pd.read_csv(feature_table, sep="\t", low_memory=False)
    ft = ft[ft["# feature"] == "gene"]
    gene_id = dict(zip(ft.symbol, ft.GeneID.astype(str)))
    out = pd.DataFrame({"library_size": counts.sum()})
    for name, genes in panels.items():
        ids = [gene_id[g] for g in genes if g in gene_id and gene_id[g] in counts.index]
        out[f"{name}_panel_genes_found"] = f"{len(ids)} of {len(genes)}"
        out[f"{name}_panel_cpm"] = (counts.loc[ids].sum() / counts.sum() * 1e6).round(1)
    out["liver_share_of_counts"] = (out.liver_panel_cpm / 1e6).round(4)
    out.index.name = "authors_column"
    return out.reset_index()


def fasta_md5(path: Path) -> dict[str, tuple[str, str]]:
    """accession.version -> (md5 of the sequence, title)."""
    out, acc, title, chunks = {}, None, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    out[acc] = (hashlib.md5("".join(chunks).encode()).hexdigest(), title)
                acc, _, title = line[1:].strip().partition(" ")
                chunks = []
            else:
                chunks.append(line.strip())
    if acc:
        out[acc] = (hashlib.md5("".join(chunks).encode()).hexdigest(), title)
    return out


def refseq_release_check(manifest: Path, rna_fna_gz: Path, release: str) -> dict:
    man = pd.read_csv(manifest, sep="\t")
    ours = dict(zip(man.accession, man.seq_md5))
    official = fasta_md5(rna_fna_gz)
    shared = set(ours) & set(official)
    our_md5 = set(ours.values())
    base = {a.split(".")[0] for a in ours}
    absent = [a for a in official if a.split(".")[0] not in base]
    kinds: dict[str, int] = {}
    for a in absent:
        kind = official[a][1].rsplit(", ", 1)[-1]
        kinds[kind] = kinds.get(kind, 0) + 1
    return {
        "release": release,
        "reference_records": len(ours),
        "official_records": len(official),
        "official_distinct_sequences": len({v[0] for v in official.values()}),
        "same_accession_and_version": len(shared),
        "of_which_identical_sequence": sum(ours[a] == official[a][0] for a in shared),
        "same_accession_other_version": len(base & {a.split(".")[0] for a in official}) - len(shared),
        "official_accessions_absent_from_reference": len(absent),
        "of_which_identical_to_a_reference_sequence": sum(official[a][0] in our_md5 for a in absent),
        "absent_by_molecule": dict(sorted(kinds.items(), key=lambda kv: -kv[1])),
        "reference_accessions_absent_from_official": len(set(ours) - set(official)),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("authors-matrix")
    a.add_argument("--feature-table", type=Path, required=True)
    a.add_argument("--tx2gene", type=Path, required=True)
    a.add_argument("--markers", type=Path, required=True)
    a.add_argument("--cache-dir", type=Path, required=True)
    a.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("refseq")
    r.add_argument("--manifest", type=Path, required=True)
    r.add_argument("--rna", nargs="+", required=True, help="RELEASE=rna.fna.gz")
    r.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.cmd == "authors-matrix":
        gz = args.cache_dir / "GSE179972_all_counts_gill.txt.gz"
        records.fetch(GSE179972_COUNTS, gz, binary=True)
        out = authors_matrix_panels(gz, args.feature_table, args.tx2gene, args.markers)
        out.insert(0, "source", GSE179972_COUNTS)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(args.out, sep="\t", index=False)
        log.info("liver panel above 1%% of counts: %s",
                 ", ".join(out.authors_column[out.liver_share_of_counts > 0.01]))
    else:
        res = [refseq_release_check(args.manifest, Path(p), rel)
               for rel, p in (x.split("=", 1) for x in args.rna)]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res, indent=1))
        for x in res:
            log.info("%s: %d of %d reference records identical; %d official accessions absent, "
                     "%d of them duplicate sequences", x["release"], x["of_which_identical_sequence"],
                     x["reference_records"], x["official_accessions_absent_from_reference"],
                     x["of_which_identical_to_a_reference_sequence"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
