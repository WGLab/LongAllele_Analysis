"""Route-C completeness projector tests: strand-aware missing5/missing3 against
hand-computed values on a synthetic multi-exon world (both strands, spliced spans)."""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.tools.derive_completeness import TranscriptProjector


def test_projector_plus_strand():
    # exons [100,200) + [300,400): tx length 200
    p = TranscriptProjector([(100, 200), (300, 400)])
    assert p.length == 200
    # full-span read
    assert p.project(100, 400) == (0, 199)
    # read covering [150, 350): tx 50..149 (50 into ex1 .. 50 into ex2)
    assert p.project(150, 350) == (50, 149)
    # read entirely in the intron
    assert p.project(210, 290) is None
    # read overhanging both sides clips to exonic
    assert p.project(50, 450) == (0, 199)


def test_missing_ends_by_strand():
    p = TranscriptProjector([(100, 200), (300, 400)])
    tx_first, tx_last = p.project(150, 350)      # covered tx [50,149]
    L = p.length
    # plus strand: 5' = genomic left
    m5_plus, m3_plus = tx_first, L - 1 - tx_last
    assert (m5_plus, m3_plus) == (50, 50)
    # asymmetric case: read [120, 400) → tx [20,199]
    tf, tl = p.project(120, 400)
    assert (tf, L - 1 - tl) == (20, 0)           # plus: missing 20 at 5', 0 at 3'
    # minus strand: same genomic span, ends swap
    m5_minus, m3_minus = L - 1 - tl, tf
    assert (m5_minus, m3_minus) == (0, 20)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
