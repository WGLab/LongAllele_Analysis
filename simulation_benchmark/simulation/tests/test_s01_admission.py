"""S1 admission-gate tests (Codex-CR2 B1 + CR3 B1/SF3): the applied VCF is the
sole shared input; substrate admission (het + hom-alt) vs allelic-truth admission
(phased het only) are distinct tiers; FILTER policy PASS/'.' only; the interval
index scales without a quadratic tail (CR3 SF2)."""

import json
import os
import sys
import tempfile
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.coords import LiftMap, parse_chain_file
from simulation.s01_build_diploid_genome import (write_applied_vcf,
                                                 build_truth_tables,
                                                 ExonIntervalIndex)

VCF_TEXT = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FILTER=<ID=LowQual,Description="low">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002
chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0|1
chr1\t20\t.\tC\tT\t50\t.\t.\tGT\t1|0
chr1\t30\t.\tG\tA\t50\tPASS\t.\tGT\t1|1
chr1\t40\t.\tT\tC\t50\tLowQual\t.\tGT\t0|1
chr1\t50\t.\tAT\tGC\t50\tPASS\t.\tGT\t0|1
chr1\t60\t.\tA\tN\t50\tPASS\t.\tGT\t0|1
chr1\t70\t.\tA\t*\t50\tPASS\t.\tGT\t0|1
chr1\t80\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
chr1\t90\t.\tAGG\tA\t50\tPASS\t.\tGT\t1|0
chr1\t95\t.\tT\tA\t50\tPASS\t.\tGT\t0|1
chr1\t95\t.\tT\tG\t50\tPASS\t.\tGT\t1|0
"""

IDENTITY_CHAIN = "chain 1 chr1 1000 + 0 1000 chr1 1000 + 0 1000 1\n1000\n"


def _admitted_and_truth():
    with tempfile.TemporaryDirectory() as tmp:
        vcf_path = os.path.join(tmp, "in.vcf")
        with open(vcf_path, "w") as fh:
            fh.write(VCF_TEXT)
        applied = os.path.join(tmp, "applied_variants.vcf.gz")
        counters = Counter()
        write_applied_vcf(vcf_path, applied, "HG002", counters)

        chain = os.path.join(tmp, "id.chain")
        with open(chain, "w") as fh:
            fh.write(IDENTITY_CHAIN)
        lm = LiftMap(parse_chain_file(chain))
        snv_rows, indel_rows = build_truth_tables(applied, {"A": lm, "B": lm},
                                                  counters, "HG002")
        ledger = json.load(open(applied + ".ledger.json"))
        return counters, snv_rows, indel_rows, ledger


def test_admission_tiers_and_filter_policy():
    counters, snv_rows, indel_rows, ledger = _admitted_and_truth()
    # substrate admission: 3 phased het SNVs? rows: pos10 het snv PASS ✓, pos20 het
    # snv '.' ✓, pos30 HOM-ALT snv ✓(substrate), pos40 LowQual ✗, pos50 MNP ✗,
    # pos60 N ✗, pos70 symbolic ✗, pos80 unphased het ✗, pos90 het indel ✓
    assert counters["admitted_het"] == 3          # pos 10, 20, 90
    assert counters["admitted_homalt"] == 1       # pos 30 — applied to BOTH haps
    assert counters["excluded_filtered"] == 1     # pos 40 (CR3 SF3)
    assert counters["excluded_mnp"] == 1          # pos 50
    assert counters["excluded_ambiguous_base"] == 1   # pos 60 (N)
    assert counters["excluded_symbolic"] == 1     # pos 70
    assert counters["excluded_gt"] == 1           # pos 80 unphased het
    # multiallelic split pair @95 (norm -m -any signature): excluded WHOLE (policy v3
    # — GT 2|1 sites: neither hap is REF, "other hap = REF" truth would be false)
    assert counters["excluded_multiallelic_split"] == 2
    assert all(r["pos_ref"] != 94 for r in snv_rows)
    # allelic truth: phased het only — hom-alt is substrate-only (CR3 B1)
    assert len(snv_rows) == 2 and len(indel_rows) == 1
    assert counters["homalt_substrate_only"] == 1
    assert {r["pos_ref"] for r in snv_rows} == {9, 19}     # 0-based
    assert indel_rows[0]["pos_ref"] == 89
    # ledger persisted beside the applied VCF with sample/policy metadata
    # (CR3 N4 + CR4 SF1 — reuse mode verifies these before rebuilding truth)
    assert ledger["counters"]["admitted_het"] == 3
    assert ledger["counters"]["admitted_homalt"] == 1
    assert ledger["sample"] == "HG002"
    assert ledger["admission_policy_version"].startswith("v4:")
    assert ledger["applied_vcf"]["size"] > 0


def test_interval_index_no_quadratic_tail():
    """CR3 SF2 adversarial layout: one huge exon first, then many short ones.
    Queries overlapping only the long exon must not visit the whole array."""
    rows = [(0, 1_000_000, "GLONG", "TLONG")]
    rows += [(10_000 + i * 100, 10_050 + i * 100, f"G{i}", f"T{i}")
             for i in range(5000)]
    idx = ExonIntervalIndex(rows)
    idx.visits = 0
    n_queries = 500
    for q in range(n_queries):
        start = 600_000 + q            # far past all short exons' ends? no —
        hits = idx.query(start, start + 10)
        # every query overlaps ONLY the long exon
        assert len(hits) == 1 and hits[0][2] == "GLONG"
    # near-linear: a prefix-max sweep would visit ~5000 rows per query (2.5M);
    # the segment tree stays ~O(log n) per query
    assert idx.visits < n_queries * 60, idx.visits
    # correctness on a mixed query
    hits = idx.query(10_040, 10_160)
    assert {h[2] for h in hits} == {"GLONG", "G0", "G1"}




def test_confident_bed_restriction():
    """yuyu 批复 #4: full-footprint containment in the GIAB high-confidence BED —
    outside variants excluded from substrate AND truth, counted."""
    from simulation.s01_build_diploid_genome import ConfidentRegions
    with tempfile.TemporaryDirectory() as tmp:
        vcf_path = os.path.join(tmp, "in.vcf")
        with open(vcf_path, "w") as fh:
            fh.write(VCF_TEXT)
        bed = os.path.join(tmp, "conf.bed")
        with open(bed, "w") as fh:
            fh.write("chr1\t0\t85\n")          # covers 0-based [0,85)
        applied = os.path.join(tmp, "applied_variants.vcf.gz")
        counters = Counter()
        conf = ConfidentRegions(bed)
        write_applied_vcf(vcf_path, applied, "HG002", counters, conf)
        # footprints outside [0,85): indel @90 ([89,92)) + multiallelic pair @95 → 3
        assert counters["excluded_outside_confident_bed"] == 3
        assert counters["admitted_het"] == 2          # pos 10, 20 only
        assert counters["admitted_homalt"] == 1
        assert "excluded_multiallelic_split" not in counters   # died at BED first
        # containment edge: footprint straddling the boundary is OUT
        assert conf.contains("chr1", 80, 85) and not conf.contains("chr1", 84, 86)
        assert not conf.contains("chr2", 10, 20)      # unknown contig = outside


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
