"""Download SRA runs from NCBI's AWS open-data mirror with parallel range requests.

URL pattern: https://sra-pub-run-odp.s3.amazonaws.com/sra/<RUN>/<RUN> (anonymous, no charge).
A single HTTP stream reached ~27 MB/s in the cloud session; 8 parallel range requests
reached ~110 MB/s. The file is written to ``<out>.part`` and renamed only after its size
matches the server's Content-Length; ``vdb-validate`` (sra-tools) can then check the
archive's internal checksums.
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import httprange

log = logging.getLogger(__name__)
ODP = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"


def download(url: str, out: Path, connections: int = 8, chunk_mb: int = 64) -> int:
    size = httprange.head_size(url)
    part = out.with_suffix(out.suffix + ".part")
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(part, "wb") as fh:
        fh.truncate(size)
    chunk = chunk_mb * 1024 * 1024
    ranges = [(s, min(s + chunk, size) - 1) for s in range(0, size, chunk)]
    fd = os.open(part, os.O_WRONLY)

    def fetch(r):
        data = httprange.get(url, r[0], r[1], timeout=600)
        os.pwrite(fd, data, r[0])
        return len(data)

    t0 = time.time()
    try:
        with ThreadPoolExecutor(connections) as pool:
            written = sum(pool.map(fetch, ranges))
    finally:
        os.close(fd)
    if written != size or part.stat().st_size != size:
        raise IOError(f"incomplete download of {url}: {written} of {size} bytes")
    part.rename(out)
    log.info("%s: %.2f GB in %.0f s (%.0f MB/s)", out.name, size / 1e9, time.time() - t0,
             size / 1e6 / max(time.time() - t0, 1e-9))
    return size


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run", help="SRA run accession (SRR/ERR/DRR)")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--connections", type=int, default=8)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    download(ODP.format(run=args.run), args.out, args.connections)
    return 0


if __name__ == "__main__":
    sys.exit(main())
