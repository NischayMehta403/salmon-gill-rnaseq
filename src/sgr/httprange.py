"""Read-only HTTP helpers: range requests, seekable remote files and anonymous S3 listing.

All access is anonymous and read-only against public open-data buckets
(NCBI SRA / BLAST / PMC open data on AWS). Nothing here writes to a remote.
"""
from __future__ import annotations

import io
import logging
import time
import urllib.parse
import xml.etree.ElementTree as ET

import requests

log = logging.getLogger(__name__)
S3_NS = {"s": "http://s3.amazonaws.com/doc/2006-03-01/"}


def _session() -> requests.Session:
    s = requests.Session()
    adapter = requests.adapters.HTTPAdapter(pool_connections=64, pool_maxsize=64)
    s.mount("https://", adapter)
    return s


_SESSION = _session()


def get(url: str, start: int | None = None, end: int | None = None, retries: int = 6,
        timeout: int = 120, session: requests.Session | None = None) -> bytes:
    """GET a URL, optionally the inclusive byte range [start, end], with exponential back-off."""
    s = session or _SESSION
    headers = {}
    if start is not None:
        headers["Range"] = f"bytes={start}-{'' if end is None else end}"
    for attempt in range(retries):
        try:
            r = s.get(url, headers=headers, timeout=timeout)
            r.raise_for_status()
            data = r.content
            if start is not None and end is not None and len(data) != end - start + 1:
                raise IOError(f"short read {len(data)} != {end - start + 1} for {url}")
            return data
        except requests.HTTPError as exc:
            code = exc.response.status_code if exc.response is not None else None
            if code is not None and 400 <= code < 500 and code != 429:
                raise  # client errors (404 missing object, 403 denied) are not transient
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
        except Exception as exc:  # network errors are retried, then re-raised
            if attempt == retries - 1:
                raise
            wait = 2 ** attempt
            log.warning("GET %s failed (%s); retry in %ss", url, exc, wait)
            time.sleep(wait)
    raise RuntimeError("unreachable")


def head_size(url: str, session: requests.Session | None = None) -> int:
    r = (session or _SESSION).head(url, timeout=60)
    r.raise_for_status()
    return int(r.headers["Content-Length"])


class RangeFile(io.RawIOBase):
    """Seekable read-only file object backed by HTTP range requests (for pyarrow/parquet)."""

    def __init__(self, url: str, session: requests.Session | None = None):
        self.url = url
        self.session = session or _SESSION
        self.size = head_size(url, self.session)
        self.pos = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = 0) -> int:
        if whence == 0:
            self.pos = offset
        elif whence == 1:
            self.pos += offset
        else:
            self.pos = self.size + offset
        return self.pos

    def read(self, n: int = -1) -> bytes:
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        end = min(self.pos + n, self.size) - 1
        data = get(self.url, self.pos, end, session=self.session)
        self.pos += len(data)
        return data

    def readinto(self, b) -> int:
        data = self.read(len(b))
        b[: len(data)] = data
        return len(data)


def s3_list(bucket: str, prefix: str = "", delimiter: str | None = None) -> tuple[list[dict], list[str]]:
    """List all objects (key, size, last_modified) under a prefix of a public S3 bucket."""
    objects, prefixes, token = [], [], None
    while True:
        q = {"list-type": "2", "max-keys": "1000", "prefix": prefix}
        if delimiter:
            q["delimiter"] = delimiter
        if token:
            q["continuation-token"] = token
        url = f"https://{bucket}.s3.amazonaws.com/?" + urllib.parse.urlencode(q)
        root = ET.fromstring(get(url))
        for c in root.findall("s:Contents", S3_NS):
            objects.append({
                "key": c.find("s:Key", S3_NS).text,
                "size": int(c.find("s:Size", S3_NS).text),
                "last_modified": c.find("s:LastModified", S3_NS).text,
            })
        prefixes += [p.find("s:Prefix", S3_NS).text for p in root.findall("s:CommonPrefixes", S3_NS)]
        nt = root.find("s:NextContinuationToken", S3_NS)
        token = nt.text if nt is not None else None
        if not token:
            return objects, prefixes
