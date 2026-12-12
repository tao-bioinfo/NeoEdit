"""Full-length oligo alignments in ungapped template coordinates."""
from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from Bio.Seq import reverse_complement

from .primer_design import IUPAC_SETS


# Compatible IUPAC symbols have at least one possible base in common.
_MASKS = {code: sum(1 << "ACGT".index(base) for base in bases)
          for code, bases in IUPAC_SETS.items()}
_MASKS["U"] = _MASKS["T"]
_MASKS["N"] = 0  # Unknown bases always mismatch, including N versus N.
_TABLE = bytes(_MASKS.get(chr(i), 0) for i in range(256))


def _encode(text: str) -> np.ndarray:
    return np.frombuffer(text.encode("ascii", "replace").translate(_TABLE), dtype=np.uint8)


@dataclass(frozen=True)
class OligoHit:
    start: int
    site: str
    query: str
    marks: str

    @property
    def end(self) -> int:
        return self.start + len(self.query)


def oligo_hits(template: str, oligo: str, strand: int, *, circular: bool = False,
               max_mismatches: int = 0) -> Iterator[OligoHit]:
    """Find overlapping sites in an ungapped template, in template orientation.

    Coordinates are zero-based, half-open. A wrapped end can exceed len(template).
    """
    query = "".join(oligo.split()).upper().replace("U", "T")
    if not query or any(c not in _MASKS for c in query):
        raise ValueError("Enter a nonempty sequence of IUPAC nucleotide letters.")
    if strand not in (1, -1):
        raise ValueError("Strand must be +1 or -1.")
    if strand == -1:
        query = reverse_complement(query)
    width = len(query)
    if width > len(template):
        return

    text = template.upper()
    if circular:
        text += text[:width - 1]
    pattern = _encode(query)
    windows = np.lib.stride_tricks.sliding_window_view(_encode(text), width)
    # Only materialize comparisons for a small block, even on genome-sized rows.
    step = max(1, 1_000_000 // width)
    for offset in range(0, len(windows), step):
        different = (windows[offset:offset + step] & pattern) == 0
        counts = np.count_nonzero(different, axis=1)
        for i in np.flatnonzero(counts <= max_mismatches):
            start = offset + int(i)
            marks = "".join("." if mm else "|" for mm in different[i])
            yield OligoHit(start, text[start:start + width], query, marks)
