"""REAL-bcftools chain fixture integration test (ROADMAP pilot acceptance item,
Codex-CR2 N7 / snow-confirmed): validates the §0b coordinate contract against
output produced by the PRODUCTION bcftools (1.19, server, 2026-08-25 —
research/transfers handshake) rather than hand-written chains, so a chain-format
interpretation error shared by fixture and implementation cannot hide.

Fixture world (chrTest, 1kb):  het SNV G>A @1-based 100 (0|1 → hap2 alt);
het DEL TAC>T @300 (0|1 → hap2 loses 0-based [300,302)); het INS T>TGG @500
(1|0 → hap1 gains 2bp after 0-based 499); hom-alt SNV G>C @700 (both haps).
"""

import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.coords import LiftMap, LiftStatus, IntervalLift

FIX = os.path.join(os.path.dirname(__file__), "fixtures", "bcftools_1.19")


def _read_fasta_seq(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq)


def test_real_chain_positions_and_intervals():
    h1 = LiftMap.from_chain_file(os.path.join(FIX, "h1.chain"))
    h2 = LiftMap.from_chain_file(os.path.join(FIX, "h2.chain"))

    # hap1: 2bp insertion after 0-based 499 → downstream +2
    assert h1.ref_to_hap("chrTest", 499) == (499, LiftStatus.MAPPED)
    assert h1.ref_to_hap("chrTest", 500) == (502, LiftStatus.MAPPED)
    assert h1.ref_to_hap("chrTest", 999) == (1001, LiftStatus.MAPPED)
    # inserted hap bases have no ref coordinate
    for p in (500, 501):
        assert h1.hap_to_ref("chrTest", p) == (None, LiftStatus.DELETED)
    # anchor-ownership: ref interval ending at 500 owns the insertion
    res = h1.ref_interval_to_hap("chrTest", 400, 500)
    assert (res.start, res.end, res.kind) == (400, 502, IntervalLift.SHIFTED_LEN)
    assert h1.ref_interval_to_hap("chrTest", 500, 600).kind is IntervalLift.EXACT

    # hap2: deletion of 0-based [300,302) → downstream -2
    assert h2.ref_to_hap("chrTest", 299) == (299, LiftStatus.MAPPED)
    for p in (300, 301):
        assert h2.ref_to_hap("chrTest", p) == (None, LiftStatus.DELETED)
    assert h2.ref_to_hap("chrTest", 302) == (300, LiftStatus.MAPPED)
    assert h2.ref_to_hap("chrTest", 999) == (997, LiftStatus.MAPPED)
    res = h2.ref_interval_to_hap("chrTest", 290, 310)
    assert (res.start, res.end, res.kind) == (290, 308, IntervalLift.SHIFTED_LEN)


def test_real_consensus_base_content():
    """Allele placement verified base-by-base on the production consensus FASTAs
    (the standalone version of s01's self-check, incl. hom-alt on BOTH haps)."""
    ref = _read_fasta_seq(os.path.join(FIX, "ref.fa"))
    hap1 = _read_fasta_seq(os.path.join(FIX, "hap1.fa"))
    hap2 = _read_fasta_seq(os.path.join(FIX, "hap2.fa"))
    h1 = LiftMap.from_chain_file(os.path.join(FIX, "h1.chain"))
    h2 = LiftMap.from_chain_file(os.path.join(FIX, "h2.chain"))
    assert len(hap1) == 1002 and len(hap2) == 998

    # het SNV @0-based 99: alt on hap2 only
    assert ref[99] == "G" and hap1[99] == "G" and hap2[99] == "A"
    # hom-alt SNV @0-based 699: alt on BOTH haps at LIFTED positions (Codex-CR4 N4)
    p1, s1 = h1.ref_to_hap("chrTest", 699)
    p2, s2 = h2.ref_to_hap("chrTest", 699)
    assert s1 is LiftStatus.MAPPED and s2 is LiftStatus.MAPPED
    assert ref[699] == "G" and hap1[p1] == "C" and hap2[p2] == "C"
    # exact-diff assertions: each hap differs from its structural expectation at
    # PRECISELY its variant positions and nowhere else
    exp1 = ref[:500] + "GG" + ref[500:]                  # ref + INS after 499
    assert [(i, exp1[i], hap1[i]) for i in range(len(hap1)) if exp1[i] != hap1[i]] \
        == [(701, "G", "C")]                              # hom-alt only
    exp2 = ref[:300] + ref[302:]                          # ref − DEL [300,302)
    assert [(i, exp2[i], hap2[i]) for i in range(len(hap2)) if exp2[i] != hap2[i]] \
        == [(99, "G", "A"), (697, "G", "C")]              # het SNV + hom-alt


def test_real_vcf_through_s01_truth_tables():
    """Full s01 truth path on the production VCF/chains: admission tiers + hap
    coordinates + in_other_hap_deletion, exactly as S1 will run on HG005."""
    import pysam  # noqa: F401  (skip cleanly if unavailable)
    from simulation.s01_build_diploid_genome import build_truth_tables

    lift_maps = {"A": LiftMap.from_chain_file(os.path.join(FIX, "h1.chain")),
                 "B": LiftMap.from_chain_file(os.path.join(FIX, "h2.chain"))}
    counters = Counter()
    snv_rows, indel_rows = build_truth_tables(
        os.path.join(FIX, "mini.vcf.gz"), lift_maps, counters, "SAMPLE")
    assert counters["het_snv"] == 1 and counters["het_indel"] == 2
    assert counters["homalt_substrate_only"] == 1        # hom-alt: substrate only
    snv = snv_rows[0]
    assert snv["pos_ref"] == 99 and snv["hap_with_alt"] == "B"
    assert snv["pos_hapA"] == 99 and snv["pos_hapB"] == 99
    assert snv["in_other_hap_deletion"] == 0
    by_alt = {r["hap_with_alt"]: r for r in indel_rows}
    assert by_alt["B"]["pos_ref"] == 299                  # deletion anchor
    assert by_alt["A"]["pos_ref"] == 499                  # insertion anchor


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
