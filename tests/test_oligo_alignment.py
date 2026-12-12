import pytest

from neoedit.analysis.oligo_alignment import oligo_hits


def test_overlaps_and_ambiguity():
    hits = list(oligo_hits("aUaTa", " a u R ", 1))
    assert [(h.start, h.end, h.marks) for h in hits] == [(0, 3, "|||"), (2, 5, "|||")]
    assert list(oligo_hits("RY", "AC", 1))[0].marks == "||"
    assert not list(oligo_hits("RY", "CA", 1))


@pytest.mark.parametrize("template, query", [
    ("AnnT", "ACGT"), ("ACGT", "ANNT"), ("ANNT", "ANNT"),
])
def test_n_always_mismatches(template, query):
    assert not list(oligo_hits(template, query, 1, max_mismatches=1))
    hit, = oligo_hits(template, query, 1, max_mismatches=2)
    assert hit.marks == "|..|"


def test_continuous_ns():
    assert not list(oligo_hits("N" * 1000, "ACGT", 1, max_mismatches=2))


def test_reverse_and_mismatches():
    assert not list(oligo_hits("ATGC", "GCTT", -1))
    hit, = oligo_hits("ATGC", "GCTT", -1, max_mismatches=1)
    assert (hit.site, hit.query, hit.marks) == ("ATGC", "AAGC", "|.||")
    assert not list(oligo_hits("AAGC", "GCTT", 1))


def test_circular_hit_only_once():
    assert not list(oligo_hits("AAGC", "CAA", 1))
    hit, = oligo_hits("AAGC", "CAA", 1, circular=True)
    assert (hit.start, hit.end, hit.site) == (3, 6, "CAA")
    assert not list(oligo_hits("AAGC", "AAGCA", 1, circular=True))


@pytest.mark.parametrize("query", ["", "   ", "AT!", "A-C"])
def test_bad_input(query):
    with pytest.raises(ValueError, match="IUPAC"):
        list(oligo_hits("ACGT", query, 1))
