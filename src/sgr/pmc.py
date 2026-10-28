"""Verify dataset-publication links against PubMed Central open-access full text.

Source: NCBI's PMC Article Datasets on AWS (s3://pmc-oa-opendata), read anonymously.
For each PMCID, the article metadata (title, DOI, PMID, licence) and plain text are fetched,
and evidence snippets are extracted around (a) every accession-like token and (b) search
terms such as sampling locations. Snippets, not full texts, are stored in the repository.
"""
from __future__ import annotations

import argparse
import json
import logging
import re
import sys
import time
from pathlib import Path

from . import httprange

log = logging.getLogger(__name__)
BUCKET_URL = "https://pmc-oa-opendata.s3.amazonaws.com"
ACCESSION_RE = re.compile(
    r"\b(GSE\d{4,7}|GSM\d{5,8}|E-MTAB-\d{3,6}|PRJ(?:NA|EB|DB)\d{3,8}|[SED]R[PRXS]\d{5,9}"
    r"|SAM(?:N|EA|D)\d{5,10}|GC[AF]_\d{9}\.\d+)\b")


def latest_version(pmcid: str) -> str | None:
    """Return 'PMCxxxx.N' for the most recent version present in the bucket."""
    objects, _ = httprange.s3_list("pmc-oa-opendata", f"metadata/{pmcid}.")
    versions = []
    for o in objects:
        m = re.match(rf"metadata/({re.escape(pmcid)}\.(\d+))\.json$", o["key"])
        if m:
            versions.append((int(m.group(2)), m.group(1)))
    return max(versions)[1] if versions else None


def fetch_article(pmcid: str) -> dict | None:
    ver = latest_version(pmcid)
    if ver is None:
        return None
    meta = json.loads(httprange.get(f"{BUCKET_URL}/metadata/{ver}.json"))
    text = httprange.get(f"{BUCKET_URL}/{ver}/{ver}.txt").decode("utf-8", "replace")
    return {"version_id": ver, "metadata": meta, "text": text}


def snippets(text: str, pattern: re.Pattern, width: int = 160, limit: int = 20) -> list[str]:
    out, seen = [], set()
    for m in pattern.finditer(text):
        s = max(0, m.start() - width)
        e = min(len(text), m.end() + width)
        snip = " ".join(text[s:e].split())
        if snip not in seen:
            seen.add(snip)
            out.append(snip)
        if len(out) >= limit:
            break
    return out


def evidence(pmcid: str, terms: list[str] | None = None) -> dict:
    art = fetch_article(pmcid)
    if art is None:
        return {"pmcid": pmcid, "in_pmc_open_access": False}
    text, meta = art["text"], art["metadata"]
    accessions = sorted(set(ACCESSION_RE.findall(text)))
    rec = {
        "pmcid": pmcid,
        "in_pmc_open_access": True,
        "pmc_version": art["version_id"],
        "doi": meta.get("doi"),
        "pmid": meta.get("pmid"),
        "title": meta.get("title"),
        "citation": meta.get("citation"),
        "license": meta.get("license_code"),
        "text_md5_url": meta.get("text_url"),
        "accessions_in_text": accessions,
        "accession_snippets": snippets(text, ACCESSION_RE),
        "term_snippets": {},
        "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    for term in terms or []:
        rec["term_snippets"][term] = snippets(text, re.compile(term, re.I), limit=8)
    return rec


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pmcids", nargs="+")
    ap.add_argument("--terms", nargs="*", default=[], help="regular expressions to quote")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--save-text-dir", type=Path, help="optional (uncommitted) cache of full texts")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for pmcid in args.pmcids:
        rec = evidence(pmcid, args.terms)
        (args.out_dir / f"{pmcid}.evidence.json").write_text(json.dumps(rec, indent=1, ensure_ascii=False))
        if args.save_text_dir and rec.get("in_pmc_open_access"):
            args.save_text_dir.mkdir(parents=True, exist_ok=True)
            art = fetch_article(pmcid)
            (args.save_text_dir / f"{pmcid}.txt").write_text(art["text"])
        log.info("%s: OA=%s accessions=%s", pmcid, rec.get("in_pmc_open_access"),
                 rec.get("accessions_in_text"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
