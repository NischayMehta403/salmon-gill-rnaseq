"""Check a reference list against PubMed Central open-access metadata.

For each reference with a PMCID, the PMC metadata record (s3://pmc-oa-opendata/metadata/)
is fetched and its DOI is compared with the DOI in the reference list. The output records
the PMC title and citation string, so author/year/journal can be checked by eye. A
reference without a PMCID, or one whose PMCID is not in the open-access subset, is
reported as "not verified here"; it is not treated as wrong.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

from . import pmc, httprange


def verify(ref: dict) -> dict:
    out = {"key": ref["key"], "doi": ref.get("doi"), "pmcid": ref.get("pmcid"), "status": "not verified here",
           "pmc_title": None, "pmc_citation": None}
    if not ref.get("pmcid"):
        return out
    ver = pmc.latest_version(ref["pmcid"])
    if ver is None:
        out["status"] = "PMCID not in PMC open-access subset"
        return out
    meta = json.loads(httprange.get(f"{pmc.BUCKET_URL}/metadata/{ver}.json"))
    out["pmc_title"], out["pmc_citation"] = meta.get("title"), meta.get("citation")
    same = (meta.get("doi") or "").lower() == (ref.get("doi") or "").lower()
    out["status"] = "verified (DOI matches PMC record)" if same else f"MISMATCH: PMC DOI {meta.get('doi')}"
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--references", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    refs = yaml.safe_load(open(args.references))
    rows = [verify({"key": k, **v}) for k, v in refs.items()]
    d = pd.DataFrame(rows)
    d.to_csv(args.out, sep="\t", index=False)
    print(d.status.value_counts().to_string())
    bad = d[d.status.str.startswith("MISMATCH")]
    if len(bad):
        print(bad[["key", "doi", "pmcid", "status"]].to_string(index=False))
    return 1 if len(bad) else 0


if __name__ == "__main__":
    sys.exit(main())
