"""§0b coordinate-contract tests (ROADMAP §5.2): round-trips including exon
boundaries, positions inside insertions/deletions (explicit unmappable), and
boundary-spanning intervals — not just random interior positions.

Synthetic world (contig chr1, ref length 1000):
  - 10 bp deletion of ref [100,110) on the hap
  - 5 bp insertion between ref 209|210 (hap gains [200,205))
  hap length = 1000 - 10 + 5 = 995
Chain blocks (ref->hap): [0,100)->0 ; [110,210)->100 ; [210,1000)->205
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.coords import (LiftMap, LiftStatus, IntervalLift,
                                      IntervalLiftResult, parse_chain_file,
                                      vcf_pos_to_internal, gtf_interval_to_internal)

CHAIN_TEXT = """chain 1000 chr1 1000 + 0 1000 chr1 995 + 0 995 1
100 10 0
100 0 5
790
"""


def make_lift_map():
    with tempfile.NamedTemporaryFile("w", suffix=".chain", delete=False) as fh:
        fh.write(CHAIN_TEXT)
        path = fh.name
    try:
        return LiftMap.from_chain_file(path)
    finally:
        os.unlink(path)


def test_position_lifts():
    lm = make_lift_map()
    # interior mapped
    assert lm.ref_to_hap("chr1", 50) == (50, LiftStatus.MAPPED)
    assert lm.ref_to_hap("chr1", 150) == (140, LiftStatus.MAPPED)
    # exon-boundary exactness around the deletion
    assert lm.ref_to_hap("chr1", 99) == (99, LiftStatus.MAPPED)
    assert lm.ref_to_hap("chr1", 110) == (100, LiftStatus.MAPPED)
    # inside the deletion: explicit unmappable, never clamped
    for pos in (100, 105, 109):
        assert lm.ref_to_hap("chr1", pos) == (None, LiftStatus.DELETED)
    # around the insertion
    assert lm.ref_to_hap("chr1", 209) == (199, LiftStatus.MAPPED)
    assert lm.ref_to_hap("chr1", 210) == (205, LiftStatus.MAPPED)
    # bounds
    assert lm.ref_to_hap("chr1", 999) == (994, LiftStatus.MAPPED)
    assert lm.ref_to_hap("chr1", 1000) == (None, LiftStatus.OUT_OF_BOUNDS)
    assert lm.ref_to_hap("chrX", 5) == (None, LiftStatus.UNKNOWN_CONTIG)


def test_inverse_and_roundtrip():
    lm = make_lift_map()
    # inserted hap bases have NO ref coordinate
    for pos in (200, 202, 204):
        assert lm.hap_to_ref("chr1", pos) == (None, LiftStatus.DELETED)
    assert lm.hap_to_ref("chr1", 100) == (110, LiftStatus.MAPPED)
    assert lm.hap_to_ref("chr1", 205) == (210, LiftStatus.MAPPED)
    # round-trip every mapped ref position
    for pos in (0, 99, 110, 209, 210, 500, 999):
        hpos, st = lm.ref_to_hap("chr1", pos)
        assert st is LiftStatus.MAPPED
        assert lm.hap_to_ref("chr1", hpos) == (pos, LiftStatus.MAPPED)


def _ivl(res):
    return (res.start, res.end, res.kind)


def test_interval_lifts():
    lm = make_lift_map()
    # exact: exon fully within one block, no adjacent insertion
    assert _ivl(lm.ref_interval_to_hap("chr1", 110, 200)) == (100, 190, IntervalLift.EXACT)
    assert _ivl(lm.ref_interval_to_hap("chr1", 210, 215)) == (205, 210, IntervalLift.EXACT)
    # interior deletion shortens the interval: SHIFTED_LEN, ends mapped
    assert _ivl(lm.ref_interval_to_hap("chr1", 90, 120)) == (90, 110, IntervalLift.SHIFTED_LEN)
    # interior insertion lengthens: SHIFTED_LEN
    assert _ivl(lm.ref_interval_to_hap("chr1", 150, 250)) == (140, 245, IntervalLift.SHIFTED_LEN)
    # end falls inside deletion → truncated to mapped core
    assert _ivl(lm.ref_interval_to_hap("chr1", 95, 105)) == (95, 100, IntervalLift.TRUNCATED)
    assert _ivl(lm.ref_interval_to_hap("chr1", 105, 115)) == (100, 105, IntervalLift.TRUNCATED)
    # interval entirely inside the deletion → LOST with explicit cause (Codex-CR SF4)
    res = lm.ref_interval_to_hap("chr1", 100, 110)
    assert res.kind is IntervalLift.LOST and res.cause is LiftStatus.DELETED
    # unknown contig / out of bounds carry their causes, never collapsed
    assert lm.ref_interval_to_hap("chrX", 0, 10).cause is LiftStatus.UNKNOWN_CONTIG
    assert lm.ref_interval_to_hap("chr1", 1000, 1010).cause is LiftStatus.OUT_OF_BOUNDS
    # invalid interval raises
    try:
        lm.ref_interval_to_hap("chr1", 10, 10)
        raise AssertionError("empty interval must raise")
    except ValueError:
        pass


def test_insertion_anchor_ownership():
    """Codex-CR B2: insertions at interval boundaries follow VCF-anchor ownership."""
    lm = make_lift_map()
    # anchor base 209 (insertion's anchor) is the interval's LAST base → included:
    # exon [110,210) picks up hap [100,205) — the 5 inserted bases belong to it
    assert _ivl(lm.ref_interval_to_hap("chr1", 110, 210)) == (100, 205, IntervalLift.SHIFTED_LEN)
    assert _ivl(lm.ref_interval_to_hap("chr1", 160, 210)) == (150, 205, IntervalLift.SHIFTED_LEN)
    # interval starting at 210: anchor 209 is OUTSIDE → insertion excluded
    assert _ivl(lm.ref_interval_to_hap("chr1", 210, 260)) == (205, 255, IntervalLift.EXACT)
    # adjacent intervals share no bases: [110,210) + [210,260) tile hap [100,255)
    a = lm.ref_interval_to_hap("chr1", 110, 210)
    b = lm.ref_interval_to_hap("chr1", 210, 260)
    assert a.end == b.start
    # deletion-side boundary is NOT insertion: exon ending at 100 gains nothing
    assert _ivl(lm.ref_interval_to_hap("chr1", 50, 100)) == (50, 100, IntervalLift.EXACT)


def test_parser_boundary_conversions():
    assert vcf_pos_to_internal(1) == 0
    assert gtf_interval_to_internal(1, 100) == (0, 100)
    assert gtf_interval_to_internal(5, 5) == (4, 5)   # 1-bp feature stays valid
    for bad in ((0, 1), (10, 9)):
        try:
            gtf_interval_to_internal(*bad)
            raise AssertionError(f"{bad} must raise")
        except ValueError:
            pass


def _expect_parse_error(text, why):
    with tempfile.NamedTemporaryFile("w", suffix=".chain", delete=False) as fh:
        fh.write(text)
        path = fh.name
    try:
        parse_chain_file(path)
        raise AssertionError(f"must raise: {why}")
    except ValueError:
        pass
    finally:
        os.unlink(path)


def test_chain_parser_rejects_malformed():
    # minus strand
    _expect_parse_error("chain 1 chr1 1000 + 0 1000 chr1 995 - 0 995 1\n100\n",
                        "minus-strand chain")
    # block accounting mismatch vs declared ends (Codex-CR SF5)
    _expect_parse_error("chain 1 chr1 1000 + 0 1000 chr1 995 + 0 995 1\n"
                        "100 10 0\n100 0 5\n700\n", "cursor/end mismatch")
    # negative gap
    _expect_parse_error("chain 1 chr1 1000 + 0 1000 chr1 995 + 0 995 1\n"
                        "100 -10 0\n890\n", "negative gap")
    # header coordinates out of range
    _expect_parse_error("chain 1 chr1 1000 + 0 1200 chr1 995 + 0 995 1\n100\n",
                        "tEnd > tSize")
    # unterminated chain
    _expect_parse_error("chain 1 chr1 1000 + 0 1000 chr1 995 + 0 995 1\n100 10 0\n",
                        "unterminated chain")


def test_chain_nonzero_start():
    """A chain not starting at position 0 (partial contig coverage) parses and
    lifts correctly (Codex-CR SF12 gap)."""
    text = "chain 1 chr2 500 + 100 300 chr2 195 + 0 195 1\n100 5 0\n95\n"
    with tempfile.NamedTemporaryFile("w", suffix=".chain", delete=False) as fh:
        fh.write(text)
        path = fh.name
    try:
        lm = LiftMap.from_chain_file(path)
    finally:
        os.unlink(path)
    assert lm.ref_to_hap("chr2", 100) == (0, LiftStatus.MAPPED)
    assert lm.ref_to_hap("chr2", 50) == (None, LiftStatus.OUT_OF_BOUNDS)
    assert lm.ref_to_hap("chr2", 202) == (None, LiftStatus.DELETED)
    assert lm.ref_to_hap("chr2", 205) == (100, LiftStatus.MAPPED)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
