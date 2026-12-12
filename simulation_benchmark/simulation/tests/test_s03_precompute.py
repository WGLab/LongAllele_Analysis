"""S3-precompute tests on the synthetic diploid world (test_s02 GTF):
known SNV placements → hand-computed density strata + panel constructibility.

World transcripts (hap A): tx_plus(G1, +, exons hap [50,100)+[140,245)),
tx_minus(G2, −, [60,90)), tx_del(G3, +, [295,345)), tx_anchor(G4, +,
[150,205)+[205,255)), tx_minus2(G5, −, [215,255)+[275,315))."""

import os
import sys
import tempfile

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.s03_precompute import (compute_gene_precompute, density_stratum,
                                       main as s03_main)
from simulation.tests.test_s05_s06 import _build_world


def _snvs():
    # hap positions (identity: ref<100 same; [110,210)→-10; >=210→-5)
    return pd.DataFrame([
        dict(snv_id=f"s{i}", chrom="chr1", pos_hapA=p, pos_hapA_status="mapped",
             pos_hapB=p, pos_hapB_status="mapped")
        for i, p in enumerate([60,    # tx_plus ex1 + tx_minus (G1, G2)
                               70,    # ditto
                               155,   # tx_plus ex2 + tx_anchor ex1 (G1, G4)
                               300,   # tx_del (G3)
                               220])  # tx_minus2 ex1 (G5) + nothing else? tx_plus ends 245: hap220 ∈ [140,245) → G1 too
    ])


def test_density_stratum_bins():
    assert [density_stratum(n) for n in (0, 1, 2, 3, 5, 6, 40)] == \
        ["0", "1", "2", "3-5", "3-5", "6+", "6+"]


def test_gene_precompute_semantics():
    with tempfile.TemporaryDirectory() as tmp:
        _build_world(tmp)
        em = pd.read_csv(os.path.join(tmp, "transcript_exon_map_A.csv"))
        em_b = em.copy()
        em_b["hap"] = "B"
        gene_df, ledger = compute_gene_precompute(
            _snvs(), {"A": em, "B": em_b})
        g = gene_df.set_index("gene_id")
        # G1 (tx_plus): covers s0,s1,s2,s4 → density 3-5
        assert g.loc["G1", "n_exonic_het_snv"] == 4
        assert g.loc["G1", "snv_density_stratum"] == "3-5"
        # G2 (tx_minus): s0,s1 → 2
        assert g.loc["G2", "n_exonic_het_snv"] == 2
        # G3 (tx_del): hap 300 ∈ [295,345) → 1
        assert g.loc["G3", "n_exonic_het_snv"] == 1
        # G4 (tx_anchor [150,205)+[205,255)): s2@155 + s4@220 → 2
        assert g.loc["G4", "n_exonic_het_snv"] == 2
        # G5 (tx_minus2 [210,255)+[275,315)): s4@220 + s3@300 → 2
        assert g.loc["G5", "n_exonic_het_snv"] == 2
        # single-isoform genes: Panel-F needs >=2 covering isoforms → none qualify
        assert (g["panel_f_constructible"] == 0).all()
        # Panel-P needs covering + uncovered mix → none here (each gene's single
        # isoform either covers or not)
        assert (g["panel_p_constructible"] == 0).all()
        led = dict((k, n) for k, n, _ in ledger)
        assert led["annotation_genes"] == 5
        assert led["zero_exonic_snv_excluded"] == 0


def test_multi_isoform_panel_constructibility():
    # synthetic exon map: gene GX with 3 isoforms — two covering, one not
    em = pd.DataFrame([
        dict(hap="A", transcript_id="t1", gene_id="GX", chrom="chr9", strand="+",
             exon_ordinal=0, hap_start=100, hap_end=200),
        dict(hap="A", transcript_id="t2", gene_id="GX", chrom="chr9", strand="+",
             exon_ordinal=0, hap_start=150, hap_end=250),
        dict(hap="A", transcript_id="t3", gene_id="GX", chrom="chr9", strand="+",
             exon_ordinal=0, hap_start=300, hap_end=400),
    ])
    em_b = em.copy(); em_b["hap"] = "B"
    snvs = pd.DataFrame([dict(snv_id="x1", chrom="chr9", pos_hapA=160,
                              pos_hapA_status="mapped", pos_hapB=160,
                              pos_hapB_status="mapped")])
    gene_df, _ = compute_gene_precompute(snvs, {"A": em, "B": em_b})
    row = gene_df.iloc[0]
    assert row["n_isoforms_covering"] == 2          # t1, t2 cover; t3 not
    assert row["panel_f_constructible"] == 1        # >=2 covering
    assert row["panel_p_constructible"] == 1        # covering + uncovered mix
    # both-hap conservatism: B-side missing coverage kills the flag
    em_b2 = em_b.copy()
    em_b2.loc[em_b2["transcript_id"] == "t1", "hap_start"] = 300  # t1-B misses SNV
    em_b2.loc[em_b2["transcript_id"] == "t1", "hap_end"] = 400
    gene_df2, _ = compute_gene_precompute(snvs, {"A": em, "B": em_b2})
    assert gene_df2.iloc[0]["n_isoforms_covering"] == 1
    assert gene_df2.iloc[0]["panel_f_constructible"] == 0


def test_cli_end_to_end_annotates_truth_snv():
    with tempfile.TemporaryDirectory() as tmp:
        _build_world(tmp)
        # duplicate hap A exon map as hap B (identity world)
        em = pd.read_csv(os.path.join(tmp, "transcript_exon_map_A.csv"))
        em_b = em.copy(); em_b["hap"] = "B"
        em_b.to_csv(os.path.join(tmp, "transcript_exon_map_B.csv"), index=False)
        snvs = _snvs()
        # add a non-exonic SNV (intron/intergenic)
        snvs = pd.concat([snvs, pd.DataFrame([dict(
            snv_id="s_out", chrom="chr1", pos_hapA=980, pos_hapA_status="mapped",
            pos_hapB=980, pos_hapB_status="mapped")])], ignore_index=True)
        snv_path = os.path.join(tmp, "truth_snv.csv")
        snvs.to_csv(snv_path, index=False)
        s03_main(["--truth-snv", snv_path, "--exon-maps-dir", tmp,
                  "--out-dir", tmp])
        ann = pd.read_csv(os.path.join(tmp, "truth_snv_annotated.csv"))
        ann = ann.set_index("snv_id")
        assert ann.loc["s0", "exonic"] == 1 and "G1" in ann.loc["s0", "gene_id"]
        assert ann.loc["s_out", "exonic"] == 0
        assert os.path.exists(os.path.join(tmp, "gene_precompute.csv"))
        assert os.path.exists(os.path.join(tmp, "sampling_ledger_precompute.csv"))


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
