"""End-to-end test on synthetic data: reference -> fastp -> Salmon -> DESeq2 -> fgsea.

Requires the project environments. Point the test at their bin directories with
SGR_BIO_BIN (salmon, fastp) and SGR_R_BIN (Rscript); it is skipped when tools are missing.
"""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))
import synthetic  # noqa: E402
from sgr import reference  # noqa: E402

BIO = os.environ.get("SGR_BIO_BIN", "")
RBIN = os.environ.get("SGR_R_BIN", "")


def tool(bin_dir: str, name: str) -> str | None:
    p = Path(bin_dir, name) if bin_dir else shutil.which(name)
    return str(p) if p and Path(p).exists() else None


needs_tools = pytest.mark.skipif(
    not (tool(BIO, "salmon") and tool(BIO, "fastp") and tool(RBIN, "Rscript")),
    reason="salmon/fastp/Rscript not available (set SGR_BIO_BIN and SGR_R_BIN)")


@needs_tools
def test_end_to_end_recovers_planted_de(tmp_path: Path):
    ref = tmp_path / "ref"
    tx = synthetic.make_reference(ref)
    t2g = reference.build_tx2gene(ref / "tx.manifest.tsv")
    assert t2g.parsed.all()
    t2g.to_csv(ref / "tx2gene.tsv", sep="\t", index=False)
    subprocess.run([tool(BIO, "salmon"), "index", "-t", str(ref / "tx.fa"), "-i", str(ref / "idx"),
                    "-k", "25", "-p", "2"], check=True, capture_output=True)

    reads = tmp_path / "reads"
    reads.mkdir()
    samples = {f"A{i}": "A" for i in range(1, 4)} | {f"B{i}": "B" for i in range(1, 4)}
    truth = synthetic.make_reads(tx, reads, samples)

    rows = []
    for sid, group in samples.items():
        out = tmp_path / "salmon" / f"RUN_{sid}"
        subprocess.run(["bash", str(ROOT / "workflow/scripts/quantify_run.sh"),
                        "--input", str(reads / f"{sid}_1.fq.gz"), "--input2", str(reads / f"{sid}_2.fq.gz"),
                        "--layout", "PAIRED", "--index", str(ref / "idx"), "--out", str(out),
                        "--fastp-json", str(tmp_path / "qc" / f"RUN_{sid}.fastp.json"),
                        "--fastp-html", str(tmp_path / "qc" / f"RUN_{sid}.fastp.html"),
                        "--threads", "2", "--tmp", str(tmp_path / "tmp" / sid), "--bin", BIO,
                        "--salmon-extra", ""], check=True)
        assert (out / "quant.sf").stat().st_size > 0
        rows.append({"sample_id": sid, "run": f"RUN_{sid}", "group": group})
    pd.DataFrame(rows).to_csv(tmp_path / "sheet.tsv", sep="\t", index=False)
    (tmp_path / "spec.yaml").write_text(
        f"id: synthetic\nsample_sheet: {tmp_path / 'sheet.tsv'}\ndesign: \"~ group\"\n"
        "factors:\n  group: {levels: [A, B]}\n"
        "contrasts:\n  - {name: B_vs_A, factor: group, numerator: B, denominator: A}\n"
        "min_group_size: 3\n")
    de_dir = tmp_path / "de"
    subprocess.run([tool(RBIN, "Rscript"), str(ROOT / "workflow/scripts/deseq2_within_study.R"),
                    "--spec", str(tmp_path / "spec.yaml"), "--quant-dir", str(tmp_path / "salmon"),
                    "--tx2gene", str(ref / "tx2gene.tsv"), "--outdir", str(de_dir)], check=True)
    de = pd.read_csv(de_dir / "de_B_vs_A.tsv.gz", sep="\t").set_index("gene_id")
    planted = {g: lfc for g, lfc in truth.items() if lfc != 0}
    hits = [g for g, lfc in planted.items()
            if g in de.index and de.at[g, "padj"] < 0.05 and (de.at[g, "log2FC_mle"] > 0) == (lfc > 0)]
    null = [g for g, lfc in truth.items() if lfc == 0 and g in de.index]
    false_pos = [g for g in null if de.at[g, "padj"] < 0.05]
    assert len(hits) >= 14, f"recovered {len(hits)}/16 planted DE genes"
    assert len(false_pos) <= 2, f"{len(false_pos)} false positives"
    lfc_up = de.loc[[g for g, l in planted.items() if l > 0], "log2FC_mle"].median()
    assert 1.5 < lfc_up < 2.5, f"median planted log2FC {lfc_up:.2f}, expected about 2"

    # The 3'-end path (no length offset, D-015) must give the same calls on these
    # full-length reads, because isoform composition does not change between groups.
    # The spec also carries a non-ASCII comment and R runs under the C locale, a case that
    # once truncated the spec silently.
    (tmp_path / "spec_nooffset.yaml").write_text(
        "# Tromsø, Kårvik\n" + (tmp_path / "spec.yaml").read_text() + "length_offset: false\n", encoding="utf-8")
    subprocess.run([tool(RBIN, "Rscript"), str(ROOT / "workflow/scripts/deseq2_within_study.R"),
                    "--spec", str(tmp_path / "spec_nooffset.yaml"), "--quant-dir", str(tmp_path / "salmon"),
                    "--tx2gene", str(ref / "tx2gene.tsv"), "--outdir", str(tmp_path / "de_nooffset")], check=True,
                   env={**os.environ, "LC_ALL": "C", "LANG": "C"})
    de2 = pd.read_csv(tmp_path / "de_nooffset" / "de_B_vs_A.tsv.gz", sep="\t").set_index("gene_id")
    sig1, sig2 = set(de.index[de.padj < 0.05]), set(de2.index[de2.padj < 0.05])
    assert len(sig1 ^ sig2) <= 2, f"offset vs no offset differ in {len(sig1 ^ sig2)} calls"

    # fgsea: a gene set made of the up-regulated genes must be enriched positively.
    orth = pd.DataFrame({"salmon_gene_id": list(truth), "human_symbol": [f"H{g}" for g in truth],
                         "passes_filter": True})
    orth.to_csv(tmp_path / "orth.tsv", sep="\t", index=False)
    gmt = tmp_path / "gmt"
    gmt.mkdir()
    up = [f"H{g}" for g, l in planted.items() if l > 0]
    rest = [f"H{g}" for g, l in truth.items() if l == 0][:20]
    (gmt / "toy.gmt").write_text("UP_SET\tna\t" + "\t".join(up) + "\nNULL_SET\tna\t" + "\t".join(rest) + "\n")
    enr = tmp_path / "enr"
    subprocess.run([tool(RBIN, "Rscript"), str(ROOT / "workflow/scripts/fgsea_enrichment.R"),
                    "--de-dir", str(de_dir), "--orthologs", str(tmp_path / "orth.tsv"),
                    "--gmt-dir", str(gmt), "--outdir", str(enr), "--min-size", "5"], check=True)
    res = pd.read_csv(enr / "fgsea_B_vs_A__toy.tsv.gz", sep="\t").set_index("pathway")
    assert res.at["UP_SET", "NES"] > 0 and res.at["UP_SET", "padj"] < 0.05
