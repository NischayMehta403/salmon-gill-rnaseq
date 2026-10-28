"""BLAST v5 decoder tests.

The pure-Python tests run everywhere. The round-trip test builds a database with NCBI
makeblastdb (IUPAC ambiguity codes, long N runs, two taxids) and requires the decoder
to agree with blastdbcmd on every record; set SGR_BIO_BIN or put BLAST+ on PATH.
"""
import os
import random
import shutil
import struct
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sgr import blastdb  # noqa: E402

BIO = os.environ.get("SGR_BIO_BIN", "")


def pack(seq: str) -> bytes:
    """NCBI2na packing used by BLAST (ambiguous bases must be handled by the caller)."""
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    out = bytearray()
    full = len(seq) // 4 * 4
    for i in range(0, full, 4):
        b = 0
        for ch in seq[i:i + 4]:
            b = (b << 2) | code[ch]
        out.append(b)
    rem = len(seq) - full
    last = 0
    for j, ch in enumerate(seq[full:]):
        last |= code[ch] << (6 - 2 * j)
    out.append(last | rem)
    return bytes(out)


@pytest.mark.parametrize("seq", ["A", "ACG", "ACGT", "ACGTA", "TTTTGGGGCCCCAAAAT" * 7])
def test_decode_sequence_roundtrip(seq):
    assert blastdb.decode_sequence(pack(seq), b"") == seq


def test_decode_ambiguity_old_format():
    seq = "ACGTACGTACGT"
    # old format: count=1; residue N (15) run length 3 (stored as 2) at position 4
    amb = struct.pack(">II", 1, (15 << 28) | (2 << 24) | 4)
    assert blastdb.decode_sequence(pack(seq), amb) == "ACGTNNNTACGT"


def test_decode_ambiguity_new_format():
    seq = "A" * 40
    # new format: count word has the high bit set and counts 32-bit words (2 per entry)
    amb = struct.pack(">III", 0x80000000 | 2, (15 << 28) | (19 << 16), 5)
    assert blastdb.decode_sequence(pack(seq), amb) == "A" * 5 + "N" * 20 + "A" * 15


def _tool(name):
    p = Path(BIO, name) if BIO else shutil.which(name)
    return str(p) if p and Path(p).exists() else None


@pytest.mark.skipif(not (_tool("makeblastdb") and _tool("blastdbcmd")), reason="BLAST+ not available")
def test_roundtrip_against_blastdbcmd(tmp_path):
    rng = random.Random(1)
    with open(tmp_path / "in.fa", "w") as fa, open(tmp_path / "taxmap.txt", "w") as tm:
        for i in range(200):
            n = rng.choice([1, 3, 4, 5, 9, 300, 6001])
            s = [rng.choice("ACGT") for _ in range(n)]
            if n > 10 and i % 3 == 0:
                for _ in range(3):
                    s[rng.randrange(n)] = rng.choice("RYSWKMBDHVN")
            if n > 5000 and i % 2 == 0:
                s[100:2600] = ["N"] * 2500
            acc = f"XM_{500000 + i}.1"
            fa.write(f">ref|{acc}| test {i} (LOC{i}), mRNA\n{''.join(s)}\n")
            tm.write(f"{acc} {8030 if i % 2 else 7955}\n")
    subprocess.run([_tool("makeblastdb"), "-in", str(tmp_path / "in.fa"), "-dbtype", "nucl",
                    "-parse_seqids", "-taxid_map", str(tmp_path / "taxmap.txt"),
                    "-blastdb_version", "5", "-out", str(tmp_path / "db")], check=True, capture_output=True)
    ref = {}
    out = subprocess.run([_tool("blastdbcmd"), "-db", str(tmp_path / "db"), "-entry", "all",
                          "-outfmt", "%a\t%T\t%s"], check=True, capture_output=True, text=True).stdout
    for line in out.splitlines():
        a, t, s = line.split("\t")
        ref[a] = (int(t), s)
    src = blastdb.LocalSource(tmp_path)
    for vol in blastdb.load_volume_indexes(src, "db"):
        for oid in range(vol.num_oids):
            rec = blastdb.fetch_record(src, vol, oid)
            d = rec["deflines"][0]
            assert ref[blastdb.best_accession(d["seqids"])] == (d["taxid"], rec["sequence"])
    assert len(blastdb.oids_for_taxid(src, "db", 8030)) == 100
