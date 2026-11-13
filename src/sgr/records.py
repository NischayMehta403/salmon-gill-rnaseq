"""Verify dataset records against GEO, BioProject, PubMed, ArrayExpress and papers
(DECISIONS.md D-021).

Three outputs, all small and committed:

* ``record_claims.tsv``: one row per claim made in this project about a dataset record, with
  the source URL, the access time, the text that was matched and the verdict.
* ``label_checks.tsv``: sample labels of the reprocessed datasets compared, sample by sample,
  with the GEO sample records or the ArrayExpress SDRF.
* ``bioprojects.tsv``: title, submitter and linked PubMed records of every gill BioProject.

Full records are cached under ``work/records`` and are not committed.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import logging
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
import yaml

log = logging.getLogger(__name__)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
BIOSTUDIES = "https://www.ebi.ac.uk/biostudies/files"
PMC_BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com"


def fetch(url: str, cache: Path, binary: bool = False, tries: int = 6, pause: float = 0.4):
    """GET with a file cache and retries (the EBI file server resets connections at times)."""
    cache.parent.mkdir(parents=True, exist_ok=True)
    if not cache.exists() or cache.stat().st_size == 0:
        last = None
        for attempt in range(tries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "sgr-feasibility/1.0"})
                with urllib.request.urlopen(req, timeout=90) as r:
                    cache.write_bytes(r.read())
                time.sleep(pause)     # NCBI asks for at most three requests per second
                break
            except Exception as exc:  # noqa: BLE001 - any network error is retried
                last = exc
                time.sleep(2 + 2 * attempt)
        else:
            raise RuntimeError(f"could not fetch {url}: {last}")
    return cache.read_bytes() if binary else cache.read_text(encoding="utf-8", errors="replace")


def eutils(endpoint: str, cache: Path, **params) -> str:
    params.setdefault("retmode", "json")
    params["tool"] = "sgr-feasibility"
    return fetch(EUTILS + endpoint + "?" + urllib.parse.urlencode(params), cache)


# ---------------------------------------------------------------------------- sources


def geo_text(acc: str, target: str, cache_dir: Path) -> str:
    """GEO record in SOFT text form; target is 'self' (series) or 'gsm' (all samples)."""
    return fetch(f"{GEO}?acc={acc}&targ={target}&form=text&view=brief", cache_dir / f"{acc}.{target}.txt")


def geo_samples(text: str) -> list[dict]:
    out, cur = [], None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("= ")[1].strip()}
            out.append(cur)
        elif cur is not None and line.startswith("!Sample_"):
            key, _, value = line[8:].partition(" = ")
            cur.setdefault(key, []).append(value)
    for s in out:
        rel = s.get("relation", [])
        s["biosample"] = next((r.rsplit("/", 1)[-1] for r in rel if "biosample" in r), None)
    return out


def sdrf(acc: str, cache_dir: Path) -> pd.DataFrame:
    text = fetch(f"{BIOSTUDIES}/{acc}/{acc}.sdrf.txt", cache_dir / f"{acc}.sdrf.txt")
    rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
    seen, cols = {}, []
    for h in rows[0]:          # SDRF repeats column names ('Protocol REF'); keep the first
        seen[h] = seen.get(h, 0) + 1
        cols.append(h if seen[h] == 1 else f"{h}.{seen[h]}")
    return pd.DataFrame(rows[1:], columns=cols)


def idf(acc: str, cache_dir: Path) -> str:
    return fetch(f"{BIOSTUDIES}/{acc}/{acc}.idf.txt", cache_dir / f"{acc}.idf.txt")


def pubmed_abstract(pmid: str, cache_dir: Path) -> str:
    return eutils("efetch.fcgi", cache_dir / f"pubmed_{pmid}.txt", db="pubmed", id=pmid,
                  rettype="abstract", retmode="text")


def pmc_text(pmcid: str, cache_dir: Path) -> str:
    """Plain text of a PMC open-access article, from the AWS bucket (latest version)."""
    for version in range(6, 0, -1):
        try:
            return fetch(f"{PMC_BUCKET}/{pmcid}.{version}/{pmcid}.{version}.txt",
                         cache_dir / f"{pmcid}.{version}.txt", tries=1)
        except RuntimeError:
            continue
    raise RuntimeError(f"{pmcid} not found in the PMC open-access bucket")


def pdf_text(url: str, cache_dir: Path, name: str) -> str:
    pdf = cache_dir / f"{name}.pdf"
    fetch(url, pdf, binary=True)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp, "t.txt")
        subprocess.run(["pdftotext", str(pdf), str(out)], check=True)
        return out.read_text(encoding="utf-8", errors="replace")


def bioproject(acc: str, cache_dir: Path) -> dict:
    s = json.loads(eutils("esearch.fcgi", cache_dir / f"bp_{acc}.search.json", db="bioproject",
                          term=f"{acc}[Project Accession]"))
    ids = s["esearchresult"]["idlist"]
    if not ids:
        return {"bioproject": acc, "found": False}
    uid = ids[0]
    summ = json.loads(eutils("esummary.fcgi", cache_dir / f"bp_{acc}.summary.json", db="bioproject",
                             id=uid))["result"][uid]
    link = json.loads(eutils("elink.fcgi", cache_dir / f"bp_{acc}.pubmed.json", dbfrom="bioproject",
                             db="pubmed", id=uid))
    pmids = sorted({p for ls in link.get("linksets", []) for db in ls.get("linksetdbs", [])
                    for p in db["links"]})
    return {"bioproject": acc, "found": True, "title": summ.get("project_title"),
            "description": summ.get("project_description"),
            "submitter": summ.get("submitter_organization"),
            "registered": (summ.get("registration_date") or "")[:10], "pmids": pmids}


def pubmed_summary(pmids: list[str], cache_dir: Path) -> dict[str, dict]:
    if not pmids:
        return {}
    key = "_".join(pmids)[:80]
    res = json.loads(eutils("esummary.fcgi", cache_dir / f"pm_{key}.json", db="pubmed",
                            id=",".join(pmids)))["result"]
    out = {}
    for p in pmids:
        r = res.get(p, {})
        ids = {a["idtype"]: a["value"] for a in r.get("articleids", [])}
        out[p] = {"first_author": r.get("sortfirstauthor"), "journal": r.get("source"),
                  "pubdate": r.get("pubdate"), "title": r.get("title"), "doi": ids.get("doi"),
                  "pmcid": ids.get("pmc")}
    return out


# ---------------------------------------------------------------------------- claims


def clean(text: str) -> str:
    """Join hyphenated line breaks and collapse white space (PDF and SOFT text)."""
    text = text.replace("­\n", "").replace("­", "")
    return re.sub(r"\s+", " ", re.sub(r"-\n", "", text))


def check_claim(claim: dict, cache_dir: Path) -> dict:
    kind, acc = claim["source"], claim["accession"]
    if kind == "geo_series":
        text, url = geo_text(acc, "self", cache_dir), f"{GEO}?acc={acc}"
    elif kind == "geo_samples":
        text, url = geo_text(acc, "gsm", cache_dir), f"{GEO}?acc={acc}"
    elif kind == "idf":
        text, url = idf(acc, cache_dir), f"{BIOSTUDIES}/{acc}/{acc}.idf.txt"
    elif kind == "pubmed":
        text, url = pubmed_abstract(acc, cache_dir), f"https://pubmed.ncbi.nlm.nih.gov/{acc}/"
    elif kind == "pmc":
        text, url = pmc_text(acc, cache_dir), f"https://pmc.ncbi.nlm.nih.gov/articles/{acc}/"
    elif kind == "pdf":
        text, url = pdf_text(claim["url"], cache_dir, acc), claim["url"]
    elif kind == "bioproject":
        rec = bioproject(acc, cache_dir)
        text = " | ".join(str(rec.get(k)) for k in ("title", "description", "submitter", "pmids"))
        url = f"https://www.ncbi.nlm.nih.gov/bioproject/{acc}"
    elif kind == "json":
        text, url = fetch(claim["url"], cache_dir / f"{acc}.json"), claim["url"]
        text = re.sub(r"<[^>]+>", " ", text)
    else:
        raise ValueError(f"unknown source {kind}")
    text = clean(text)
    m = re.search(claim["pattern"], text, re.I)
    quote = None
    if m:
        a, b = max(0, m.start() - 60), min(len(text), m.end() + 60)
        quote = text[a:b].strip()
    return {"id": claim["id"], "dataset": claim["dataset"], "claim": claim["claim"],
            "source": kind, "accession": acc, "url": url,
            "verdict": "confirmed" if m else "not found", "quote": quote,
            "accessed_utc": time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime())}


# ---------------------------------------------------------------------------- labels


def compare(sheet: pd.DataFrame, record: dict[str, tuple], columns: list[str], key: str) -> dict:
    """Count sheet rows whose labels equal the repository record's, matched on ``key``."""
    same, missing, conflicts = 0, [], []
    for row in sheet.itertuples():
        k = getattr(row, key)
        if k not in record:
            missing.append(row.sample_id)
            continue
        mine = tuple(str(getattr(row, c)) for c in columns)
        if mine == tuple(str(x) for x in record[k]):
            same += 1
        else:
            conflicts.append(f"{row.sample_id}: sheet {mine} vs record {record[k]}")
    return {"samples": len(sheet), "identical": same, "not_in_record": len(missing),
            "conflicts": len(conflicts), "detail": "; ".join(conflicts + missing)[:500]}


def label_checks(sheet_dir: Path, cache_dir: Path) -> pd.DataFrame:
    rows = []

    def sheet(ds):
        return pd.read_csv(sheet_dir / f"{ds}.tsv", sep="\t", dtype=str)

    def chars(s):
        return dict(c.split(": ", 1) for c in s.get("characteristics_ch1", []) if ": " in c)

    # GSE179972: days post infection per BioSample
    rec = {s["biosample"]: (f"d{int(chars(s)['days post infection (dpi)']):02d}",)
           for s in geo_samples(geo_text("GSE179972", "gsm", cache_dir))}
    rows.append({"dataset": "GSE179972", "source": "GEO sample records (GSE179972)",
                 "labels": "days post infection", **compare(sheet("GSE179972"), rec, ["dpi"], "biosample")})

    # GSE166760: naive / distal / lesion from the GEO sample titles
    def group(title):
        return ("naive" if title.startswith("Na") else
                "distal" if "distal to the lesion" in title else
                "derived" if "unmapped host data" in title else
                "lesion" if "at the lesion" in title else "other")
    samples = geo_samples(geo_text("GSE166760", "gsm", cache_dir))
    rec = {s["biosample"]: (group(s["title"][0]),) for s in samples
           if chars(s).get("tissue", "").startswith("gill")}
    rows.append({"dataset": "GSE166760", "source": "GEO sample records (GSE166760)",
                 "labels": "naive, distal or lesion biopsy",
                 **compare(sheet("GSE166760"), rec, ["group"], "biosample")})
    derived = sorted(b for b, g in rec.items() if g == ("derived",))
    excl = pd.read_csv(sheet_dir / "GSE166760.excluded.tsv", sep="\t")
    rows.append({"dataset": "GSE166760", "source": "GEO sample records (GSE166760)",
                 "labels": "the three excluded runs are 'unmapped host data' libraries",
                 "samples": len(excl), "identical": len(derived) if len(derived) == len(excl) else 0,
                 "not_in_record": 0, "conflicts": 0, "detail": "BioSamples " + ", ".join(derived)})

    # GSE293344 (PRJNA1244153): treatment per BioSample
    rec = {s["biosample"]: (chars(s)["treatment"],)
           for s in geo_samples(geo_text("GSE293344", "gsm", cache_dir))}
    rows.append({"dataset": "PRJNA1244153", "source": "GEO sample records (GSE293344)",
                 "labels": "treatment (Control, CGDndt, CGDdt)",
                 **compare(sheet("PRJNA1244153"), rec, ["group"], "biosample")})

    # E-MTAB-8855: site, PGD score, fish id per run
    d = sdrf("E-MTAB-8855", cache_dir)
    rec = {r["Comment[ENA_RUN]"]: (r["Characteristics[site]"], "PGD" + r["Characteristics[PGD score]"],
                                   r["Characteristics[fish id]"]) for _, r in d.iterrows()}
    rows.append({"dataset": "E-MTAB-8855", "source": "ArrayExpress SDRF (E-MTAB-8855)",
                 "labels": "site, PGD score, fish id",
                 **compare(sheet("E-MTAB-8855"), rec, ["site", "pgd", "fish_id"], "run")})

    # E-MTAB-8276: photoperiod, salinity, day per run
    d = sdrf("E-MTAB-8276", cache_dir)
    photo = {"continuous light regimen": "LL", "short day length regimen": "SP",
             "short day length regimen then continuous light regimen": "SPLL"}
    salt = {"fresh water": "FW", "salt water": "SW"}
    rec = {r["Comment[ENA_RUN]"]: (photo[r["Factor Value[growth condition]"]],
                                   salt[r["Factor Value[environmental stress]"]],
                                   f"d{int(r['Factor Value[time]']):03d}") for _, r in d.iterrows()}
    rows.append({"dataset": "E-MTAB-8276", "source": "ArrayExpress SDRF (E-MTAB-8276)",
                 "labels": "photoperiod, salinity, day",
                 **compare(sheet("E-MTAB-8276"), rec, ["photoperiod", "salinity", "day"], "run")})
    out = pd.DataFrame(rows)
    out["accessed_utc"] = time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime())
    return out


def bioproject_table(projects: list[str], cache_dir: Path) -> pd.DataFrame:
    rows = []
    for acc in projects:
        rec = bioproject(acc, cache_dir)
        pm = pubmed_summary(rec.get("pmids", []), cache_dir)
        rows.append({"bioproject": acc, "found": rec.get("found"), "title": rec.get("title"),
                     "submitter": rec.get("submitter"), "registered": rec.get("registered"),
                     "pubmed_ids": ";".join(rec.get("pmids", [])),
                     "publications": " || ".join(
                         f"{v['first_author']} ({(v['pubdate'] or '')[:4]}) {v['journal']}. doi:{v['doi']}"
                         for v in pm.values())})
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--claims", type=Path, required=True, help="config/record_claims.yaml")
    ap.add_argument("--projects", type=Path, required=True, help="gill_candidate_projects.tsv")
    ap.add_argument("--sheet-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    claims = yaml.safe_load(open(args.claims))["claims"]
    res = pd.DataFrame([check_claim(c, args.cache_dir) for c in claims])
    res.to_csv(args.out_dir / "record_claims.tsv", sep="\t", index=False)
    log.info("claims: %s", res.verdict.value_counts().to_dict())
    labels = label_checks(args.sheet_dir, args.cache_dir)
    labels.to_csv(args.out_dir / "label_checks.tsv", sep="\t", index=False)
    log.info("labels: %d of %d samples identical", int(labels.identical.sum()), int(labels.samples.sum()))
    projects = pd.read_csv(args.projects, sep="\t").bioproject.tolist()
    bioproject_table(projects, args.cache_dir).to_csv(args.out_dir / "bioprojects.tsv", sep="\t", index=False)
    return 0 if (res.verdict == "confirmed").all() else 1


if __name__ == "__main__":
    sys.exit(main())
