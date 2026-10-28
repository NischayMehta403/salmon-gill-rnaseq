"""Extract every sequence of one NCBI taxid from a BLAST v5 nucleotide database.

Why this exists
---------------
The cloud session used for this project could not reach NCBI/Ensembl FTP, but it could
reach NCBI's official BLAST open-data bucket (s3://ncbi-blast-databases). That bucket
stores each database *unpacked*, so the ~97k Atlantic salmon RefSeq transcripts inside
``refseq_rna`` (89 GB) can be pulled with targeted HTTP range requests (~0.2 GB).
In an unrestricted environment the simpler route is the RefSeq FASTA for assembly
GCF_905237065.1 from NCBI FTP; see docs/data_access_and_provenance.md.

Format notes (BLAST database format version 5, nucleotide), as used below
--------------------------------------------------------------------------
* ``<db>.ntf``  LMDB environment; sub-database ``taxid2offset``: key = int32 LE taxid,
  value = uint64 LE byte offset into ``<db>.nto``.
* ``<db>.nto``  at that offset: uint32 LE count, then ``count`` uint32 LE global OIDs.
* ``<db>.nal``  alias file whose DBLIST line names the volumes in OID order.
* ``<vol>.nin`` Int4 BE version, Int4 BE sequence type, Int4 BE volume number, then three
  length-prefixed strings (title, LMDB name, date), Int4 BE number of OIDs, Int8 LE total
  length, Int4 BE max length, then three arrays of (num_oids + 1) uint32 BE offsets:
  headers (.nhr), sequences (.nsq) and ambiguity tables (.nsq).
* ``<vol>.nhr`` one ASN.1 BER ``Blast-def-line-set`` per OID.
* ``<vol>.nsq`` NCBI2na: four bases per byte, most-significant bits first; the low two
  bits of the final byte give the number of bases stored in it. The ambiguity table for
  OID i lies between amb[i] and seq[i + 1].

The decoder is validated against ``blastdbcmd`` in tests/test_blastdb.py.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import struct
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import httprange

log = logging.getLogger(__name__)
BUCKET = "ncbi-blast-databases"
BUCKET_URL = f"https://{BUCKET}.s3.amazonaws.com"
NCBI4NA = "-ACMGRSVTWYHKDBN"
_ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)

# --------------------------------------------------------------------------- sources


class HttpSource:
    """Database files under an HTTP(S) base URL (e.g. one BLAST open-data snapshot)."""

    def __init__(self, base_url: str):
        self.base = base_url.rstrip("/")

    def read(self, name: str, start: int, end: int) -> bytes:
        """Bytes [start, end) of file ``name``."""
        if end <= start:
            return b""
        return httprange.get(f"{self.base}/{name}", start, end - 1)

    def read_all(self, name: str) -> bytes:
        return httprange.get(f"{self.base}/{name}")


class LocalSource:
    """Database files in a local directory (used for tests and cached index files)."""

    def __init__(self, directory: str | os.PathLike):
        self.dir = Path(directory)

    def read(self, name: str, start: int, end: int) -> bytes:
        if end <= start:
            return b""
        with open(self.dir / name, "rb") as fh:
            fh.seek(start)
            return fh.read(end - start)

    def read_all(self, name: str) -> bytes:
        return (self.dir / name).read_bytes()


# --------------------------------------------------------------------------- index


@dataclass
class VolumeIndex:
    name: str
    version: int
    seq_type: int
    title: str
    date: str
    num_oids: int
    total_length: int
    max_length: int
    hdr: np.ndarray
    seq: np.ndarray
    amb: np.ndarray
    oid_start: int = 0


def parse_nin(name: str, data: bytes) -> VolumeIndex:
    p = 0

    def i4() -> int:
        nonlocal p
        v = struct.unpack(">i", data[p:p + 4])[0]
        p += 4
        return v

    def string() -> str:
        nonlocal p
        n = i4()
        v = data[p:p + n].decode("latin-1").rstrip("\x00")
        p += n
        return v

    version, seq_type = i4(), i4()
    if version != 5:
        raise ValueError(f"{name}: unsupported BLAST DB version {version}")
    if seq_type != 0:
        raise ValueError(f"{name}: not a nucleotide database")
    i4()  # volume number
    title = string()
    string()  # LMDB file name
    date = string()
    num_oids = i4()
    total_length = struct.unpack("<q", data[p:p + 8])[0]
    p += 8
    max_length = i4()
    n = num_oids + 1
    arrays = np.frombuffer(data, dtype=">u4", count=3 * n, offset=p).astype(np.int64)
    if len(data) != p + 12 * n:
        raise ValueError(f"{name}: unexpected index size {len(data)}")
    return VolumeIndex(name, version, seq_type, title, date, num_oids, total_length,
                       max_length, arrays[:n], arrays[n:2 * n], arrays[2 * n:])


def volumes_from_alias(nal_text: str) -> list[str]:
    for line in nal_text.splitlines():
        if line.startswith("DBLIST"):
            return line.split()[1:]
    raise ValueError("no DBLIST line in alias file")


# --------------------------------------------------------------------------- sequences


def decode_sequence(packed: bytes, amb: bytes) -> str:
    """Decode an NCBI2na-packed sequence plus its ambiguity table to IUPAC letters."""
    if not packed:
        return ""
    a = np.frombuffer(packed, dtype=np.uint8)
    codes = np.stack([(a >> 6) & 3, (a >> 4) & 3, (a >> 2) & 3, a & 3], axis=1).ravel()
    length = (len(a) - 1) * 4 + int(a[-1] & 3)
    letters = bytearray(_ACGT[codes[:length]].tobytes())
    if amb:
        words = struct.unpack(f">{len(amb) // 4}I", amb[: len(amb) // 4 * 4])
        count = words[0]
        new_format = bool(count & 0x80000000)
        count &= 0x7FFFFFFF
        i = 1
        while i < count + 1:
            w = words[i]
            residue = NCBI4NA[w >> 28].encode()
            if new_format:
                run = ((w >> 16) & 0x0FFF) + 1
                pos = words[i + 1]
                i += 2
            else:
                run = ((w >> 24) & 0x0F) + 1
                pos = w & 0x00FFFFFF
                i += 1
            letters[pos:pos + run] = residue * run
    return letters.decode("ascii")


# --------------------------------------------------------------------------- headers (BER)


def _ber_node(buf: bytes, pos: int):
    """Return (tag_class, constructed, tag_number, content_start, content_end, next_pos)."""
    b = buf[pos]
    pos += 1
    cls, constructed, num = b >> 6, bool(b & 0x20), b & 0x1F
    if num == 0x1F:
        num = 0
        while True:
            b = buf[pos]
            pos += 1
            num = (num << 7) | (b & 0x7F)
            if not b & 0x80:
                break
    length = buf[pos]
    pos += 1
    if length == 0x80:  # indefinite length: children until end-of-contents
        p = pos
        while not (buf[p] == 0 and buf[p + 1] == 0):
            p = _ber_node(buf, p)[5]
        return cls, constructed, num, pos, p, p + 2
    if length & 0x80:
        nbytes = length & 0x7F
        length = int.from_bytes(buf[pos:pos + nbytes], "big")
        pos += nbytes
    return cls, constructed, num, pos, pos + length, pos + length


def _children(buf: bytes, start: int, end: int):
    p = start
    while p < end:
        node = _ber_node(buf, p)
        yield node
        p = node[5]


def _first_child(buf: bytes, node):
    return next(_children(buf, node[3], node[4]))


_TEXTSEQ = {4: "gb", 5: "emb", 6: "pir", 7: "sp", 9: "ref", 12: "dbj", 13: "prf",
            15: "tpg", 16: "tpe", 17: "tpd", 18: "gpp", 19: "nat"}


def _seqid(buf: bytes, node) -> tuple[str, str | None]:
    num = node[2]
    if num == 11:  # gi
        inner = _first_child(buf, node)
        return "gi", str(int.from_bytes(buf[inner[3]:inner[4]], "big"))
    if num in _TEXTSEQ:
        textseq = _first_child(buf, node)
        acc = ver = None
        for field in _children(buf, textseq[3], textseq[4]):
            inner = _first_child(buf, field)
            value = buf[inner[3]:inner[4]]
            if field[2] == 1:
                acc = value.decode("latin-1")
            elif field[2] == 3:
                ver = int.from_bytes(value, "big", signed=True)
        return _TEXTSEQ[num], (f"{acc}.{ver}" if ver is not None else acc)
    return f"choice{num}", None


def parse_deflines(hdr: bytes) -> list[dict]:
    """Decode a Blast-def-line-set into [{'title', 'seqids', 'taxid'}, ...]."""
    out = []
    root = _ber_node(hdr, 0)
    for defline in _children(hdr, root[3], root[4]):
        rec = {"title": None, "seqids": [], "taxid": None}
        for field in _children(hdr, defline[3], defline[4]):
            if field[0] != 2:  # context-specific tags only
                continue
            if field[2] == 0:
                inner = _first_child(hdr, field)
                rec["title"] = hdr[inner[3]:inner[4]].decode("latin-1")
            elif field[2] == 1:
                seq_of = _first_child(hdr, field)
                rec["seqids"] = [_seqid(hdr, s) for s in _children(hdr, seq_of[3], seq_of[4])]
            elif field[2] == 2:
                inner = _first_child(hdr, field)
                rec["taxid"] = int.from_bytes(hdr[inner[3]:inner[4]], "big", signed=True)
        out.append(rec)
    return out


def best_accession(seqids: list[tuple[str, str | None]]) -> str | None:
    for kind in ("ref", "gb", "emb", "dbj", "tpg", "tpe", "tpd", "sp"):
        for k, v in seqids:
            if k == kind and v:
                return v
    return next((v for _, v in seqids if v), None)


# --------------------------------------------------------------------------- taxid lookup


def oids_for_taxid(source, db: str, taxid: int) -> np.ndarray:
    """Global OIDs for ``taxid`` using the ``.ntf`` (LMDB) and ``.nto`` lookup files."""
    import lmdb  # optional dependency, only needed here

    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "data.mdb").write_bytes(source.read_all(f"{db}.ntf"))
        env = lmdb.open(tmp, readonly=True, lock=False, subdir=True, max_dbs=4)
        sub = env.open_db(b"taxid2offset", create=False)
        with env.begin(db=sub) as txn:
            value = txn.get(struct.pack("<i", taxid))
        env.close()
    if value is None:
        return np.array([], dtype=np.int64)
    offset = struct.unpack("<Q", value[:8])[0]
    count = struct.unpack("<I", source.read(f"{db}.nto", offset, offset + 4))[0]
    raw = source.read(f"{db}.nto", offset + 4, offset + 4 + 4 * count)
    return np.frombuffer(raw, dtype="<u4").astype(np.int64)


# --------------------------------------------------------------------------- extraction


def database_volumes(source, db: str) -> list[str]:
    """Volume names in OID order; a single-volume database has no ``.nal`` alias file."""
    try:
        return volumes_from_alias(source.read_all(f"{db}.nal").decode())
    except (FileNotFoundError, OSError):
        return [db]
    except Exception as exc:  # HTTP 403/404 for a missing alias file
        if "404" in str(exc) or "403" in str(exc):
            return [db]
        raise


def load_volume_indexes(source, db: str, cache_dir: Path | None = None) -> list[VolumeIndex]:
    volumes = database_volumes(source, db)
    out, start = [], 0
    for vol in volumes:
        cached = cache_dir / f"{vol}.nin" if cache_dir else None
        if cached and cached.exists():
            data = cached.read_bytes()
        else:
            data = source.read_all(f"{vol}.nin")
            if cached:
                cached.parent.mkdir(parents=True, exist_ok=True)
                cached.write_bytes(data)
        idx = parse_nin(vol, data)
        idx.oid_start = start
        start += idx.num_oids
        out.append(idx)
    return out


def fetch_record(source, vol: VolumeIndex, local_oid: int) -> dict:
    h0, h1 = vol.hdr[local_oid], vol.hdr[local_oid + 1]
    s0, a0, s1 = vol.seq[local_oid], vol.amb[local_oid], vol.seq[local_oid + 1]
    hdr = source.read(f"{vol.name}.nhr", h0, h1)
    blob = source.read(f"{vol.name}.nsq", s0, s1)
    seq = decode_sequence(blob[: a0 - s0], blob[a0 - s0:])
    deflines = parse_deflines(hdr)
    return {"deflines": deflines, "sequence": seq}


def extract_taxon(source, db: str, taxid: int, out_fasta: Path, out_manifest: Path,
                  workers: int = 32, cache_dir: Path | None = None,
                  provenance: dict | None = None) -> dict:
    t0 = time.time()
    oids = oids_for_taxid(source, db, taxid)
    log.info("taxid %s: %d OIDs in %s", taxid, len(oids), db)
    vols = load_volume_indexes(source, db, cache_dir)
    starts = np.array([v.oid_start for v in vols])
    tasks = []
    for oid in oids:
        vi = int(np.searchsorted(starts, oid, side="right") - 1)
        tasks.append((int(oid), vi, int(oid - vols[vi].oid_start)))

    def work(task):
        oid, vi, local = task
        rec = fetch_record(source, vols[vi], local)
        rec["oid"] = oid
        return rec

    records = []
    with ThreadPoolExecutor(workers) as pool:
        for i, rec in enumerate(pool.map(work, tasks), 1):
            records.append(rec)
            if i % 5000 == 0:
                log.info("fetched %d/%d (%.0fs)", i, len(tasks), time.time() - t0)

    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    md5 = hashlib.md5()
    n_written, bad_taxid = 0, 0
    with open(out_fasta, "w") as fa, open(out_manifest, "w") as mf:
        mf.write("oid\taccession\ttaxid\tlength\tseq_md5\ttitle\n")
        for rec in sorted(records, key=lambda r: r["oid"]):
            # A non-redundant entry can carry several deflines; keep the one for this taxid.
            dl = next((d for d in rec["deflines"] if d["taxid"] == taxid), rec["deflines"][0])
            if dl["taxid"] != taxid:
                bad_taxid += 1
            acc = best_accession(dl["seqids"])
            seq = rec["sequence"]
            title = dl["title"] or ""
            entry = f">{acc} {title}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n"
            fa.write(entry)
            md5.update(entry.encode())
            mf.write(f"{rec['oid']}\t{acc}\t{dl['taxid']}\t{len(seq)}\t"
                     f"{hashlib.md5(seq.encode()).hexdigest()}\t{title}\n")
            n_written += 1
    summary = {
        "database": db, "taxid": taxid, "n_oids": int(len(oids)), "n_written": n_written,
        "n_taxid_mismatch": bad_taxid, "fasta_md5": md5.hexdigest(),
        "volumes": [{"name": v.name, "title": v.title, "date": v.date, "num_oids": v.num_oids}
                    for v in vols],
        "elapsed_s": round(time.time() - t0, 1),
    }
    if provenance:
        summary.update(provenance)
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--db", default="refseq_rna")
    ap.add_argument("--taxid", type=int, default=8030, help="NCBI taxid (8030 = Salmo salar)")
    ap.add_argument("--snapshot", default="latest",
                    help="BLAST open-data snapshot directory, e.g. 2026-10-22-01-05-01, or 'latest'")
    ap.add_argument("--local-dir", help="read a local database directory instead of S3")
    ap.add_argument("--out-fasta", required=True, type=Path)
    ap.add_argument("--out-manifest", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--cache-dir", type=Path)
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    provenance = {"retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if args.local_dir:
        source = LocalSource(args.local_dir)
        provenance["source"] = str(args.local_dir)
    else:
        snap = args.snapshot
        if snap == "latest":
            snap = httprange.get(f"{BUCKET_URL}/latest-dir").decode().strip()
        source = HttpSource(f"{BUCKET_URL}/{snap}")
        provenance.update({"source": f"s3://{BUCKET}/{snap}/", "snapshot": snap})
        meta = json.loads(source.read_all(f"{args.db}-nucl-metadata.json"))
        provenance["db_metadata"] = {k: meta.get(k) for k in
                                     ("dbname", "description", "last-updated",
                                      "number-of-sequences", "number-of-letters", "version")}
    summary = extract_taxon(source, args.db, args.taxid, args.out_fasta, args.out_manifest,
                            args.workers, args.cache_dir, provenance)
    args.out_json.write_text(json.dumps(summary, indent=1))
    log.info("done: %s", {k: summary[k] for k in ("n_oids", "n_written", "n_taxid_mismatch")})
    return 0 if summary["n_taxid_mismatch"] == 0 else 2


if __name__ == "__main__":
    sys.exit(main())
