import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sgr import reference  # noqa: E402


@pytest.mark.parametrize("title,gene,molecule", [
    ("PREDICTED: Salmo salar plexin-A1 (LOC106583586), transcript variant X1, mRNA", "LOC106583586", "mRNA"),
    ("Salmo salar interleukin 1 beta (il1b), mRNA", "il1b", "mRNA"),
    ("Homo sapiens alcohol dehydrogenase 1A (class I), alpha polypeptide (ADH1A), mRNA", "ADH1A", "mRNA"),
    ("Homo sapiens abhydrolase domain containing 11 (ABHD11), transcript variant 1, also known as A, mRNA",
     "ABHD11", "mRNA"),
    ("Homo sapiens actinin alpha 3 (ACTN3), transcript variant 1, coding, mRNA", "ACTN3", "mRNA"),
    ("PREDICTED: Salmo salar uncharacterized LOC106601234 (LOC106601234), ncRNA", "LOC106601234", "ncRNA"),
    ("PREDICTED: Salmo salar 5S ribosomal RNA (LOC123740001), rRNA", "LOC123740001", "rRNA"),
])
def test_parse_title(title, gene, molecule):
    p = reference.parse_title(title)
    assert p is not None and p["gene"] == gene and p["molecule"] == molecule


def test_parse_title_rejects_non_refseq():
    assert reference.parse_title("random text without structure") is None


def test_longest_orf_finds_atg_to_stop():
    orf = "ATG" + "GCT" * 60 + "TAA"
    seq = "CC" + orf + "GGGG"
    prot = reference.longest_orf(seq, min_aa=50)
    assert prot == "M" + "A" * 60


def test_longest_orf_minimum_length():
    assert reference.longest_orf("ATGGCTTAA", min_aa=50) is None
