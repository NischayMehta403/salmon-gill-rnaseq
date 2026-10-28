"""Reference preparation: transcript-to-gene table and sequence subsets for orthology.

RefSeq RNA titles have the form
    [PREDICTED: ]<Organism> <product> (<gene symbol or LOC id>)[, transcript variant X], <molecule>
for example ``PREDICTED: Salmo salar plexin-A1 (LOC106583586), transcript variant X1, mRNA``.
The gene identifier is the last parenthesised token before the optional transcript-variant
and molecule-type suffixes.
"""
from __future__ import annotations

import argparse
import gzip
import logging
import re
import sys
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)
# The product is matched lazily so the gene token is the first parenthesised group that is
# followed only by an optional variant clause and the molecule type. The variant clause may
# itself contain commas ("transcript variant 1, also known as A").
TITLE_RE = re.compile(
    r"^(?P<predicted>PREDICTED: )?(?P<organism>[A-Z][a-z]+ [a-z]+) (?P<product>.*?) "
    r"\((?P<gene>[^()]+)\)(?:, (?P<variant>transcript variant .*?))?,"
    r" (?P<molecule>(?:partial )?(?:mRNA|ncRNA|misc_RNA|rRNA|tRNA|lncRNA|snRNA|snoRNA|"
    r"antisense RNA|transcribed RNA|non-coding RNA)[^,]*)$")


def parse_title(title: str) -> dict | None:
    m = TITLE_RE.match(title.strip())
    if not m:
        return None
    d = m.groupdict()
    d["predicted"] = bool(d["predicted"])
    return d


def read_fasta(path: Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def build_tx2gene(manifest: Path) -> pd.DataFrame:
    """Transcript-to-gene table from a ``sgr.blastdb`` manifest (accession, length, title)."""
    m = pd.read_csv(manifest, sep="\t", dtype={"accession": str})
    rows, unparsed = [], 0
    for acc, length, title in zip(m["accession"], m["length"], m["title"]):
        p = parse_title(title)
        if p is None:
            unparsed += 1
            # Fall back to the transcript itself as its own gene, flagged for review.
            p = {"organism": None, "product": title, "gene": acc, "variant": None,
                 "molecule": None, "predicted": title.startswith("PREDICTED")}
        rows.append({
            "transcript_id": acc,
            "gene_id": p["gene"],
            "product": p["product"],
            "molecule": p["molecule"],
            "predicted": p["predicted"],
            "refseq_class": acc[:2],
            "length": int(length),
            "parsed": p["organism"] is not None,
        })
    log.info("parsed %d/%d titles", len(rows) - unparsed, len(rows))
    return pd.DataFrame(rows)


CODON = {}
_bases = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_bases):
    for j, b in enumerate(_bases):
        for k, c in enumerate(_bases):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]


def translate(seq: str) -> str:
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def longest_orf(seq: str, min_aa: int = 50) -> str | None:
    """Longest ATG-initiated ORF on the forward strand (RefSeq mRNAs are sense-oriented)."""
    seq = seq.upper()
    best = ""
    for frame in range(3):
        prot = translate(seq[frame:])
        for chunk in prot.split("*"):
            idx = chunk.find("M")
            if idx >= 0 and len(chunk) - idx > len(best):
                best = chunk[idx:]
    return best if len(best) >= min_aa else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("tx2gene", help="build transcript-to-gene table from a blastdb manifest")
    a.add_argument("--manifest", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    b = sub.add_parser("proteins", help="longest-ORF protein per gene (coding transcripts only)")
    b.add_argument("--fasta", required=True, type=Path)
    b.add_argument("--tx2gene", required=True, type=Path)
    b.add_argument("--out", required=True, type=Path)
    b.add_argument("--min-aa", type=int, default=50)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.cmd == "tx2gene":
        t = build_tx2gene(args.manifest)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        t.to_csv(args.out, sep="\t", index=False)
        log.info("%d transcripts, %d genes -> %s", len(t), t.gene_id.nunique(), args.out)
    else:
        t = pd.read_csv(args.tx2gene, sep="\t")
        coding = t[t.refseq_class.isin(["NM", "XM"])].set_index("transcript_id")
        best: dict[str, tuple[int, str, str]] = {}
        for name, seq in read_fasta(args.fasta):
            acc = name.split()[0]
            if acc not in coding.index:
                continue
            prot = longest_orf(seq, args.min_aa)
            if prot is None:
                continue
            gene = coding.at[acc, "gene_id"]
            if gene not in best or len(prot) > best[gene][0]:
                best[gene] = (len(prot), acc, prot)
        with open(args.out, "w") as fh:
            for gene, (_, acc, prot) in sorted(best.items()):
                fh.write(f">{gene} {acc}\n{prot}\n")
        log.info("%d genes with a protein -> %s", len(best), args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
