"""Frozen artifact schemas (ROADMAP §3) + validators.

Columns listed here are the hard contract (design v2.2 §2.8: every column has a
downstream consumer). KEYS defines each artifact's primary key (Codex-R2 SF6).
"""

from simulation.common.config import ALL_RUNS

SCHEMAS = {
    "cell_manifest": {
        "keys": ["run", "cell_barcode"],
        "columns": ["run", "cell_barcode", "ell_c"],
    },
    "molecule_manifest": {
        "keys": ["molecule_id"],
        "columns": ["molecule_id", "run", "cell_barcode", "hap", "gene_id",
                     "isoform_id", "panel"],
    },
    "read_realization": {  # per (run, platform); the S5 realization ledger
        "keys": ["read_id", "molecule_id", "run", "platform"],
        "columns": ["read_id", "molecule_id", "run", "platform", "cell_barcode",
                     "umi", "tx_edit_map", "strand_flip", "snv_loci_covered",
                     "engine_status"],
    },
    "gene_manifest": {  # single file, run-independent (D8/SF7)
        # (gene_id, panel), not gene_id: the paired design (§4 F1) gives every
        # gene an F and a P row. Under the old disjoint panels gene_id happened
        # to be unique, which is why this key held.
        "keys": ["gene_id", "panel"],
        "columns": ["gene_id", "panel", "stratum_snv", "stratum_depth", "K_g",
                     "isoform_set", "p_g", "assigned_e", "s_g", "delta_g",
                     "p_hapA", "p_hapB", "rho_g",
                     "t_assigned", "v_g", "e_g_ph",
                     "k_star", "k_star_covers_het_snv",
                     "structural_unphasable_frac_A", "structural_unphasable_frac_B",
                     "n_g_real", "n_g_sim"],
    },
    "sampling_ledger": {
        "keys": ["step"],
        "columns": ["step", "n_genes", "note"],
    },
    "truth_snv": {
        "keys": ["snv_id"],
        "columns": ["snv_id", "gene_id", "chrom", "pos_ref", "ref", "alt",
                     "hap_with_alt", "pos_hapA", "pos_hapA_status", "pos_hapB",
                     "pos_hapB_status", "exonic", "in_other_hap_deletion",
                     "dist_to_nearest_het_indel"],
    },
    "truth_indel": {
        "keys": ["indel_id"],
        "columns": ["indel_id", "chrom", "pos_ref", "ref", "alt", "genotype",
                     "hap_with_alt", "pos_hapA", "pos_hapA_status", "pos_hapB",
                     "pos_hapB_status", "chain_status", "overlaps_exon", "gene_ids",
                     "isoform_ids_affected", "boundary_class"],
    },
    "truth_read_flags": {  # per platform (Codex-R2 B1)
        "keys": ["read_id", "molecule_id", "run", "platform"],
        "columns": ["read_id", "molecule_id", "run", "platform", "phasable"],
    },
    "truth_gene_run_parameter": {  # S4 output (Codex-R3 #2)
        # panel joins the key with the paired design: the same gene now appears
        # in both versions of every run.
        "keys": ["gene_id", "panel", "run"],
        "columns": ["gene_id", "panel", "run", "alpha_run", "effective_e",
                     "effective_p_hapA", "effective_p_hapB",
                     "effective_structural_unphasable_frac_A",
                     "effective_structural_unphasable_frac_B"],
    },
    "truth_gene_run": {  # S7 final (platform-keyed, Codex-R2 B1)
        "keys": ["gene_id", "panel", "run", "platform"],
        "columns": ["gene_id", "panel", "run", "platform", "alpha_run", "effective_e",
                     "effective_p_hapA", "effective_p_hapB",
                     "effective_structural_unphasable_frac_A",
                     "effective_structural_unphasable_frac_B", "f_g_realized",
                     "oracle_power_astu", "oracle_power_ase", "K_prime",
                     "detectable_astu", "detectable_ase", "identification_truth"],
    },
    "mixture_cell_type_df": {  # S8 cross-run recipes (yuyu advisory #1: freeze early)
        "keys": ["recipe", "phas", "platform", "cell_barcode"],
        "columns": ["recipe", "phas", "platform", "cell_barcode", "source_run",
                     "ct_label"],
    },
    "mixture_truth_ct": {  # per-CT truth labels for one mixture
        "keys": ["recipe", "phas", "platform", "ct_label"],
        "columns": ["recipe", "phas", "platform", "ct_label", "source_run",
                     "truth_kind", "truth_value"],
    },
    "const_null_cell_type_df": {  # per-run split labels (arm/platform-agnostic, D12)
        "keys": ["run", "cell_barcode"],
        "columns": ["run", "cell_barcode", "ct_label"],
    },
    "transcript_exon_map": {  # s02 output: per-exon hap intervals, feeds S5's
        # genomic→transcript SNV coordinate builder (tx offsets derived in S5)
        "keys": ["hap", "transcript_id", "exon_ordinal"],
        "columns": ["hap", "transcript_id", "gene_id", "chrom", "strand",
                     "exon_ordinal", "hap_start", "hap_end"],
    },
    "transcriptome_build_log": {  # s02 boundary/indel classification per isoform
        "keys": ["hap", "transcript_id"],
        "columns": ["hap", "transcript_id", "gene_id", "n_exons", "n_exact",
                     "n_shifted_len", "n_truncated", "n_lost", "ref_len",
                     "realized_len"],
    },
}


# Domain rules (Codex-CR SF8): column -> (checker(series) -> bool-mask-of-bad, desc).
# Applied when the column exists in the artifact's schema; NaN keys always rejected.
def _enum(vals):
    return (lambda s: ~s.isin(vals), f"must be one of {sorted(vals)}")


def _in_range(lo, hi, lo_open=False, hi_open=False, nullable=False):
    def bad(s):
        import pandas as pd
        x = pd.to_numeric(s, errors="coerce")
        valid = x.notna()
        m = valid & ((x <= lo) if lo_open else (x < lo))
        m |= valid & ((x >= hi) if hi_open else (x > hi))
        if not nullable:
            m |= x.isna()
        return m
    return bad, (f"must be in {'(' if lo_open else '['}{lo},{hi}"
                 f"{')' if hi_open else ']'}" + (" (or null)" if nullable else ""))


_DOMAIN_RULES = {
    "hap": _enum({"A", "B"}),
    # F/P are the paired arms; R is the natural arm (panels.mode=natural), which
    # copies the real composition instead of manufacturing one. Kept in ONE enum
    # rather than made mode-dependent: a manifest carries its arm in the rows, so
    # a file mixing R with F/P is a real error whichever mode produced it.
    "panel": _enum({"F", "P", "R"}),
    # ⇒ From the ONE home for run names (simulation/common/config.py), not a
    # second copy: the ASTU arm's runs must pass the same schema validation the
    # ASE arm's do — a hard-coded set here silently rejected astu_* manifests,
    # which is exactly the "new arm forks off a private path" failure I15 exists
    # to prevent.
    # third copy of the same lesson (Codex 2026-09-13): the ASE alpha-scan tiers
    # a20/a40 were registered in config.py, admitted by s04's gate and by s05's
    # argparse — and then rejected HERE, because this enum still named three
    # registries out of four. The arm was unrunnable and every test was green.
    # ⇒ Hence ALL_RUNS: the union lives in ONE place now, so a fifth registry
    # cannot be half-wired the way the third and fourth were.
    "run": _enum(set(ALL_RUNS)),
    "engine_status": _enum({"ok", "retried", "failed"}),
    "phasable": _enum({0, 1}),
    "strand_flip": _enum({0, 1}),
    "rho_g": _in_range(0.0, 1.0, hi_open=True),
    # nullable since the ACTV arm: a per-cell-type run has no single alpha (its
    # truth is the alpha_by_ct JSON column). The lost strictness is restored in
    # generate_all_runs, which raises on a null alpha_run in any NON-actv row —
    # and split_haps itself still rejects a bad scalar before anything is drawn.
    "alpha_run": _in_range(0.0, 1.0, lo_open=True, hi_open=True, nullable=True),
    "ell_c": _in_range(0.0, float("inf"), lo_open=True),
    "pos_ref": _in_range(0, float("inf")),
    "n_g_real": _in_range(0, float("inf")),
    # nullable: legitimately empty on the S3-produced manifest, filled by S4 (B1)
    "n_g_sim": _in_range(0, float("inf"), nullable=True),
}


def validate_columns(df, schema_name):
    """Raise if df is missing schema columns, key columns are non-unique/null, or
    a domain-ruled column contains out-of-domain values (Codex-CR SF8)."""
    spec = SCHEMAS[schema_name]
    missing = [c for c in spec["columns"] if c not in df.columns]
    if missing:
        raise ValueError(f"{schema_name}: missing columns {missing}")
    for k in spec["keys"]:
        if df[k].isna().any():
            raise ValueError(f"{schema_name}: null values in key column {k!r}")
    if df.duplicated(subset=spec["keys"]).any():
        raise ValueError(f"{schema_name}: duplicate rows on key {spec['keys']}")
    if len(df):
        for col, (bad_fn, desc) in _DOMAIN_RULES.items():
            if col in spec["columns"]:
                bad = bad_fn(df[col])
                if hasattr(bad, "any") and bad.any():
                    example = df.loc[bad, col].iloc[0]
                    raise ValueError(f"{schema_name}.{col}: {desc} "
                                     f"(offending value: {example!r})")
    return True


def assert_arm_shape(manifest):
    """A manifest is EITHER an F/P pair for every gene OR one R row per gene.

    The column validator only checks that each panel value is one of F/P/R, so
    two manifests concatenated pass it: with (gene_id, panel) still unique, S04
    happily simulates three copies of those genes and folds all three into the
    depth calibration -- wrong molecule totals and a wrong scaling factor, no
    error anywhere (Codex 2026-08-30). The per-row check cannot see this; only a
    check on the shape of the whole file can.
    """
    arms = set(manifest["panel"].unique())
    counts = manifest.groupby("gene_id")["panel"].nunique()
    if arms == {"R"}:
        bad = counts[counts != 1]
        expect = "exactly one R row per gene"
    elif arms == {"F", "P"}:
        bad = counts[counts != 2]
        expect = "an F row and a P row per gene"
    else:
        raise ValueError(
            f"manifest carries arms {sorted(arms)}: expected either the paired "
            f"arms {{F, P}} or the natural arm {{R}}, never a mix. A file with "
            f"both is two manifests concatenated, and every stage downstream "
            f"would treat the extra rows as legitimate genes.")
    if len(bad):
        raise ValueError(f"{len(bad)} gene(s) do not have {expect}, e.g. "
                         f"{sorted(bad.index)[:5]}")
