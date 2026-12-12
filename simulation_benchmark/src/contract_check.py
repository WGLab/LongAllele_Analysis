"""contract_check — validator for the LongAllele upstream input contract (v0.3 §8).

Validates a <target_dir> against
docs/upstream_input_contract.md.

Two profiles (§8):
  * generic       — contract validation for ANY target (SCOTCH-native included)
  * adapter-policy— additional IsoQuant-adapter checks (provenance, v1 exclusions);
                    enabled with --profile adapter (default: generic)

SKELETON STATUS (2026-08-25, post Codex review round 2): check inventory + result
plumbing defined; individual checks are stubs with pass/fail criteria pinned in
docstrings.

Usage: python src/contract_check.py --target_dir <dir> [--profile generic|adapter]
       [--bam <bam>] [--cell_type_df <csv>] [--source_gtf <gtf>]
       [--bulk_mode] [--bulk_cell_placeholder <name>]
       [--barcode_match_threshold 0.9]
Exit code 0 = all required checks pass; 1 = any failure (each printed with §ref).
"""

import argparse
import dataclasses

# Reuse the canonical name logic — the contract's uniqueness is defined
# post-canonicalization (§2.2), so the validator must use the pipeline's own function.
from src.utils import canonicalize_read_name  # noqa: F401  (used by check_tsv_uniqueness)


@dataclasses.dataclass
class CheckResult:
    name: str
    section: str          # contract §ref
    passed: bool
    detail: str = ''
    required: bool = True # False = warning-only (e.g. sidecar absent)


# --- Artifact A checks (generic) -------------------------------------------

def check_tsv_schema(tsv_path):
    """§2: eight required columns present; Keep strictly numeric 0/1 (no NaN/text);
    extra columns listed (info only)."""
    raise NotImplementedError


def check_tsv_uniqueness(tsv_path):
    """§2.2.1: among Keep==1 rows, (geneID, canonicalize(Read)) unique and each
    canonicalized read in at most one gene. Reports raw-name collision groups."""
    raise NotImplementedError


def check_cell_barcodes(tsv_path, cell_type_df_path, threshold,
                        bulk_mode, bulk_cell_placeholder):
    """§2.5. Single-cell mode: non-empty Cell required for every Keep==1 row (this
    check runs even when no cell-type table is supplied); match rate vs the cell-type
    table >= threshold (skipped, warning-only, when --cell_type_df absent).
    Bulk mode: every Keep==1 Cell equals the declared placeholder."""
    raise NotImplementedError


def check_gene_consistency(tsv_path, pickle_path):
    """§2.4: within A, one (geneName, geneChr) per geneID; A↔B agreement on
    geneID/geneName/geneChr; pickle dict key == gene_info['geneID']. Every geneID
    referenced by a Keep==1 row exists in B. (A carries no gene coordinates —
    geneStart/geneEnd are validated against the GTF in check_coordinate_conventions.)"""
    raise NotImplementedError


def check_sidecar(tsv_path):
    """§2.6 (full verification — the core's own runtime check is weaker): for EVERY
    index entry, seek the block, confirm all rows carry the declared geneID, the
    Keep==1 count equals n_reads_kept (total rows validated independently — they
    differ under --emit-dropped), blocks line-aligned, non-overlapping, no gaps
    between consecutive blocks, no duplicate index keys, offsets exclude the header.
    Sidecar absent -> warning-only (core falls back to the full read path)."""
    raise NotImplementedError


# --- Artifact B checks (generic) -------------------------------------------

def check_pickle_schema(pickle_path):
    """§3: dict geneID -> 3-tuple; gene_info has the 5 consumed keys; exon_positions
    sorted, deduplicated, positive-length, non-overlapping within the exon union;
    exon_isoform_dict indices in range, unique, ascending."""
    raise NotImplementedError


def check_coordinate_conventions(pickle_path, source_gtf_path):
    """§3.1 — validated by RECONSTRUCTION, not naive exon spot-checks (atomic
    sub-exons are usually fragments of source exons split by other transcripts'
    boundaries): rebuild the full expected atomic partition per gene from the
    normalized source GTF (build_sub_exon_partition semantics) and compare to B's
    exon_positions + exon_isoform_dict exactly. Separately verify the gene bounds
    conversion is 0-based INCLUSIVE (geneStart = gtf_start-1, geneEnd = gtf_end-1)
    against the GTF gene records. An off-by-one here silently corrupts every pileup
    window — this is the single most important check in the file."""
    raise NotImplementedError


# --- Artifact C / cross-artifact checks (generic) --------------------------

def check_gtf_structure(gtf_path):
    """§6.5: exon records well-formed (1 <= start <= end); every transcript_id maps
    to exactly one gene_id; ids non-empty after whitespace normalization."""
    raise NotImplementedError


def check_isoform_identity(tsv_path, pickle_path, gtf_path):
    """§2.2.2 + §2.3: every non-uncategorized Keep==1 Isoform exists in B's
    exon_isoform_dict for its gene; when the GTF is present, also as that gene's
    transcript_id (exact match — downstream junction lookup has no fallback).
    Transcript ids globally unique across genes in both B and C. Gene ids consistent
    across A/B/C under one normalization (no versioned/stripped mixtures)."""
    raise NotImplementedError


def check_contig_naming(tsv_path, pickle_path, bam_path):
    """§6.5/§8: geneChr values and pickle geneChr subset of BAM header contigs."""
    raise NotImplementedError


# --- Adapter-policy checks (--profile adapter, §8) --------------------------

def check_provenance(target_dir):
    """§9/§8: adapter_provenance.json present and JSON-parseable, with required
    fields: config (policy, thresholds, versions), counters (row accounting),
    normalization_maps, junction_source, high_artifact_mode_supported == false."""
    raise NotImplementedError


def check_v1_exclusions(target_dir):
    """§6.3/§6.6 v1 policy: no novel-gene ids and no ineligible-model ids anywhere
    in A/B/C (every novel id in A must exist in B and C — implied by identity checks,
    re-asserted here for novel ids specifically); NO base pickle
    (geneStructureInformation.pkl / metageneStructureInformation.pkl) present."""
    raise NotImplementedError


GENERIC_CHECKS = [
    ('tsv_schema', '§2', check_tsv_schema),
    ('tsv_uniqueness', '§2.2', check_tsv_uniqueness),
    ('cell_barcodes', '§2.5', check_cell_barcodes),
    ('gene_consistency', '§2.4', check_gene_consistency),
    ('sidecar', '§2.6', check_sidecar),
    ('pickle_schema', '§3', check_pickle_schema),
    ('coordinate_conventions', '§3.1', check_coordinate_conventions),
    ('gtf_structure', '§6.5', check_gtf_structure),
    ('isoform_identity', '§2.3', check_isoform_identity),
    ('contig_naming', '§6.5', check_contig_naming),
]

ADAPTER_CHECKS = [
    ('provenance', '§9', check_provenance),
    ('v1_exclusions', '§6.3/§6.6', check_v1_exclusions),
]


def main(argv=None):
    p = argparse.ArgumentParser(description='Validate a LongAllele upstream target '
                                            'dir against INPUT_CONTRACT.md v0.3.')
    p.add_argument('--target_dir', required=True)
    p.add_argument('--profile', choices=['generic', 'adapter'], default='generic')
    p.add_argument('--bam', default=None)
    p.add_argument('--cell_type_df', default=None)
    p.add_argument('--source_gtf', default=None,
                   help='GTF the pickle was built from (enables §3.1 reconstruction)')
    p.add_argument('--bulk_mode', action='store_true')
    p.add_argument('--bulk_cell_placeholder', default=None,
                   help='expected Cell value in bulk mode (default: sample name '
                        'from provenance when --profile adapter)')
    p.add_argument('--barcode_match_threshold', type=float, default=0.9)
    p.parse_args(argv)
    raise SystemExit('contract_check is a skeleton: checks pending implementation '
                     '(criteria pinned in each docstring).')


if __name__ == '__main__':
    main()
