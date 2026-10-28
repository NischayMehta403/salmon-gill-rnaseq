"""Scan NCBI's SRA cloud metadata snapshot for all runs of one organism.

Source: the public bucket s3://sra-pub-metadata-us-east-1/sra/metadata/ (NCBI SRA "metadata"
table, one row per run, refreshed daily; the same table NCBI exposes through Athena/BigQuery).
Each snapshot is ~30 parquet files (~14 GB). Only the ``organism`` column is read for every
row group; full rows are fetched just for matching row groups (HTTP range requests), so a
whole-SRA scan transfers a few GB at most.

Output: a parquet file of matching runs (all columns except the redundant ``attributes``
list; sample/experiment attributes are kept in the JSON column ``jattr``) and a JSON
manifest recording the snapshot objects scanned.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from . import httprange

log = logging.getLogger(__name__)
BUCKET = "sra-pub-metadata-us-east-1"
PREFIX = "sra/metadata/"


def scan_object(key: str, organism: str) -> tuple[str, int, pa.Table | None]:
    url = f"https://{BUCKET}.s3.amazonaws.com/{key}"
    pf = pq.ParquetFile(httprange.RangeFile(url))
    columns = [n for n in pf.schema_arrow.names if n != "attributes"]
    parts = []
    for rg in range(pf.metadata.num_row_groups):
        org = pf.read_row_group(rg, columns=["organism"]).column("organism")
        mask = pc.equal(org, organism)
        if (pc.sum(mask).as_py() or 0) > 0:
            parts.append(pf.read_row_group(rg, columns=columns).filter(mask))
    return key, pf.metadata.num_rows, (pa.concat_tables(parts) if parts else None)


def scan(organism: str, workers: int = 6) -> tuple[pa.Table, dict]:
    objects, _ = httprange.s3_list(BUCKET, PREFIX)
    objects = [o for o in objects if o["size"] > 0]
    t0 = time.time()
    tables, total_rows = [], 0
    with ThreadPoolExecutor(workers) as pool:
        futures = [pool.submit(scan_object, o["key"], organism) for o in objects]
        for fut in as_completed(futures):
            key, n, table = fut.result()
            total_rows += n
            log.info("%s rows=%d matches=%d", key.rsplit("/", 1)[-1], n, 0 if table is None else table.num_rows)
            if table is not None:
                tables.append(table)
    result = pa.concat_tables(tables).sort_by("acc")
    manifest = {
        "source": f"s3://{BUCKET}/{PREFIX}",
        "scanned_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "organism_filter": organism,
        "objects": objects,
        "total_runs_scanned": total_rows,
        "matching_runs": result.num_rows,
        "elapsed_s": round(time.time() - t0, 1),
    }
    return result, manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", default="Salmo salar")
    ap.add_argument("--out-parquet", required=True, type=Path)
    ap.add_argument("--out-manifest", required=True, type=Path)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    table, manifest = scan(args.organism, args.workers)
    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(table, args.out_parquet, compression="zstd")
    args.out_manifest.write_text(json.dumps(manifest, indent=1))
    log.info("%d of %d runs match %r", manifest["matching_runs"], manifest["total_runs_scanned"], args.organism)
    return 0


if __name__ == "__main__":
    sys.exit(main())
