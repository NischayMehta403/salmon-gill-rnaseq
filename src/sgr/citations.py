"""Check a reference list against PubMed Central open-access metadata and PubMed.

For each reference with a PMCID, the PMC metadata record (s3://pmc-oa-opendata/metadata/)
is fetched and its DOI is compared with the DOI in the reference list. The output records
the PMC title and citation string, so author/year/journal can be checked by eye.

A reference that cannot be checked that way is looked up in PubMed by its DOI (phase 2,
when NCBI E-utilities became reachable). If PubMed has a record with that DOI, its title
and journal are recorded. A reference found in neither is reported as "not verified here";
it is not treated as wrong.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

from . import pmc, httprange


def pubmed_by_doi(doi: str, cache: Path) -> dict | None:
    """PubMed record whose DOI equals ``doi``, or None."""
    from . import records
    key = "".join(c if c.isalnum() else "_" for c in doi)
    try:
        ids = json.loads(records.eutils("esearch.fcgi", cache / f"doi_{key}.search.json", db="pubmed",
                                        term=f"{doi}[DOI]"))["esearchresult"]["idlist"]
        if not ids:
            return None
        res = json.loads(records.eutils("esummary.fcgi", cache / f"doi_{key}.summary.json", db="pubmed",
                                        id=",".join(ids[:5])))["result"]
    except Exception:  # noqa: BLE001 - no network: leave the reference unverified
        return None
    for pmid in ids[:5]:
        r = res.get(pmid, {})
        dois = [a["value"].lower() for a in r.get("articleids", []) if a["idtype"] == "doi"]
        if doi.lower() in dois:
            return {"pmid": pmid, "title": r.get("title"),
                    "citation": f"{r.get('source')}. {r.get('pubdate')};{r.get('volume')}:{r.get('pages')}"}
    return None


def verify(ref: dict, cache: Path | None = None) -> dict:
    out = {"key": ref["key"], "doi": ref.get("doi"), "pmcid": ref.get("pmcid"), "status": "not verified here",
           "pmc_title": None, "pmc_citation": None}
    ver = pmc.latest_version(ref["pmcid"]) if ref.get("pmcid") else None
    if ver is None:
        hit = pubmed_by_doi(ref["doi"], cache) if cache is not None and ref.get("doi") else None
        if hit:
            out["status"] = f"verified (DOI matches PubMed record {hit['pmid']})"
            out["pmc_title"], out["pmc_citation"] = hit["title"], hit["citation"]
        elif ref.get("pmcid"):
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
    ap.add_argument("--pubmed-cache", type=Path, help="look up remaining references in PubMed by DOI")
    args = ap.parse_args(argv)
    refs = yaml.safe_load(open(args.references))
    rows = [verify({"key": k, **v}, args.pubmed_cache) for k, v in refs.items()]
    d = pd.DataFrame(rows)
    d.to_csv(args.out, sep="\t", index=False)
    print(d.status.value_counts().to_string())
    bad = d[d.status.str.startswith("MISMATCH")]
    if len(bad):
        print(bad[["key", "doi", "pmcid", "status"]].to_string(index=False))
    return 1 if len(bad) else 0


if __name__ == "__main__":
    sys.exit(main())
