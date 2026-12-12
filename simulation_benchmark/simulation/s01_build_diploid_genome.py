"""S1 — build the diploid ground-truth genome + truth variant tables (ROADMAP S1).

HG005 phased truth VCF (SNV+indel) + GRCh38   [底座第十二轮: HG005 —
  HG002 is competitor training data (longcallR/Clair3-RNA), benchmark fairness]
  → G_A.fa / G_B.fa                (bcftools consensus -H 1 / -H 2, SNV+indel applied)
  → ref→hap chain per hap          (--chain; §0b contract; inverse derived in coords.py)
  → truth_snv.csv + truth_indel.csv (het variants; hap coords via LiftMap)

Runs on the server (bcftools required for consensus); with --skip-consensus it only
(re)builds the truth tables from existing FASTAs/chains — that path is pure Python
+ pysam and is what the unit tests exercise.

Direction/content SELF-CHECK (§0b): after building, sample up to --self-check-n het
SNVs and assert the hap FASTA base at the lifted position equals the expected allele
(alt on hap_with_alt, ref on the other). A chain-direction mistake fails loudly here,
not three stages later.

Usage:
  python -m simulation.s01_build_diploid_genome --config simulation/sim_config.yaml \
      --vcf hg005.vcf.gz --ref-fasta grch38.fa --out-dir simdata/base \
      [--gtf annotation.gtf] [--skip-consensus] [--self-check-n 500]
"""

import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

from simulation.common.config import load_config, config_hash
from simulation.common.coords import LiftMap, LiftStatus, vcf_pos_to_internal
from simulation.common.provenance import write_provenance, tool_version, file_fingerprint
from simulation.common.rng import child_rng
from simulation.common.schemas import validate_columns

HAPS = ("A", "B")

# stderr markers meaning bcftools consensus silently skipped a record — truth and
# FASTA would then disagree, so these are HARD errors (Codex-CR B3)
_CONSENSUS_SKIP_MARKERS = ("Skipping", "skipping", "overlap", "not applied")

# Two-tier admission policy (Codex-CR3 B1), versioned for the reuse-mode ledger:
#   substrate tier  = PASS/'.' literal-ACGT biallelic SNV/indel, GT phased-het OR
#                     hom-alt (1|1, 1/1) — these shape BOTH haplotype genomes;
#   allelic tier    = phased het only — these alone enter truth_snv/truth_indel.
ADMISSION_POLICY = ("v4: substrate=het+homalt PASS/., allelic-truth=phased-het, "
                    "same-pos split groups excluded (multiallelic), confident-BED "
                    "restriction when supplied")


def classify_variant(ref, alt):
    """'snv' | 'indel' | 'mnp' | 'ambiguous_base' | 'symbolic' — the ALLELE-CLASS
    gate (one of the two admission tiers, see ADMISSION_POLICY). Only 'snv' and
    'indel' pass this gate; which of them reach the truth tables is then decided
    by the GENOTYPE tier (_admissible_gt: het → allelic truth, hom-alt →
    substrate only). 'mnp', 'ambiguous_base' (any non-ACGT literal, incl. N —
    Codex-CR2 SF6) and 'symbolic' (*, <...>, breakends) are counted and excluded
    everywhere."""
    if any(c in alt for c in "<>[]*.") or any(c in ref for c in "<>[]*."):
        return "symbolic"
    if not ref or not alt:
        return "symbolic"
    if set(ref.upper()) - set("ACGT") or set(alt.upper()) - set("ACGT"):
        return "ambiguous_base"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnp"
    return "indel"


def _admissible_gt(gt_rec):
    """Consensus-admission genotype class (Codex-CR3 B1): 'het' (phased 0|1 / 1|0
    — allelic truth eligible), 'homalt' (1|1 or 1/1 — deterministically on BOTH
    haplotypes, applied to the substrate but NOT allelic truth), or None."""
    gt = gt_rec["GT"]
    if gt is None or len(gt) != 2 or None in gt:
        return None
    if set(gt) == {0, 1}:
        return "het" if gt_rec.phased else None   # het needs phase
    if gt == (1, 1):
        return "homalt"                            # phase-independent
    return None


class ConfidentRegions:
    """GIAB high-confidence BED membership (yuyu 批复 #4: truth 位点宁缺毋假 — one
    false truth poisons a chain of truth tables). A variant is admitted only if
    its FULL reference footprint [pos, pos+len(ref)) lies inside one confident
    interval; per-chrom sorted arrays + searchsorted."""

    def __init__(self, bed_path):
        by_chrom = {}
        with open(bed_path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split("\t")
                by_chrom.setdefault(f[0], []).append((int(f[1]), int(f[2])))
        self._idx = {}
        for chrom, ivs in by_chrom.items():
            ivs.sort()
            self._idx[chrom] = (np.array([s_ for s_, _ in ivs], dtype=np.int64),
                                np.array([e_ for _, e_ in ivs], dtype=np.int64))

    def contains(self, chrom, start, end):
        if chrom not in self._idx:
            return False
        starts, ends = self._idx[chrom]
        i = int(np.searchsorted(starts, start, side="right")) - 1
        return i >= 0 and start >= starts[i] and end <= ends[i]


def _passes_filter(rec):
    """FILTER policy (Codex-CR3 SF3, frozen): PASS or '.' only."""
    f = list(rec.filter.keys())
    return not f or f == ["PASS"]


def write_applied_vcf(norm_vcf, out_vcf, sample, counters, confident=None):
    """Write the FILTERED applied VCF — the SOLE variant input for both consensus
    and truth tables (Codex-CR2 B1). Two admission tiers (Codex-CR3 B1):
    substrate admission = literal ACGT biallelic SNV/indel, PASS/'.', GT het
    (phased) or hom-alt — hom-alts shape BOTH haplotype genomes; allelic-truth
    admission (phased het only) is applied later by build_truth_tables.

    MULTIALLELIC RULE (policy v3 — HG005 首跑自检 catch, chr3:132008680 GT 2|1):
    `bcftools norm -m -any` splits a multiallelic site into same-POS records
    (2|1 → 0|1 + 1|0). Admitting them is wrong TWICE over: (a) bcftools consensus
    mis-applies overlapping same-pos records (observed: hap allele silently not
    applied); (b) the truth semantics break regardless — each split record would
    enter truth_snv asserting "other hap = REF", but at a 2|1 site NEITHER hap is
    REF. Design admission is biallelic-only, so any group of >1 admitted records
    sharing (chrom, pos) is excluded WHOLE and counted
    (`excluded_multiallelic_split`, ~1% of het sites in GIAB).

    All exclusions counted here; the ledger is persisted beside the VCF (CR3 N4)."""
    import json

    import pysam

    with pysam.VariantFile(norm_vcf) as vin:
        with pysam.VariantFile(out_vcf, "wz", header=vin.header) as vout:
            pending, cur_key = [], None      # admitted records at one (chrom, pos)

            def flush():
                if len(pending) == 1:
                    rec_, gt_class_ = pending[0]
                    vout.write(rec_)
                    counters[f"admitted_{gt_class_}"] += 1
                elif len(pending) > 1:
                    counters["excluded_multiallelic_split"] += len(pending)
                pending.clear()

            for rec in vin:
                if len(rec.alts or ()) != 1:
                    counters["multiallelic_or_missing_alt"] += 1
                    continue
                if not _passes_filter(rec):
                    counters["excluded_filtered"] += 1
                    continue
                if confident is not None:
                    pos0 = vcf_pos_to_internal(rec.pos)
                    if not confident.contains(rec.chrom, pos0, pos0 + len(rec.ref)):
                        counters["excluded_outside_confident_bed"] += 1
                        continue
                kind = classify_variant(rec.ref.upper(), rec.alts[0].upper())
                if kind not in ("snv", "indel"):
                    counters[f"excluded_{kind}"] += 1
                    continue
                gt_class = _admissible_gt(rec.samples[sample])
                if gt_class is None:
                    counters["excluded_gt"] += 1
                    continue
                key = (rec.chrom, rec.pos)
                if key != cur_key:
                    flush()
                    cur_key = key
                pending.append((rec, gt_class))
            flush()
    # index via pysam's bundled htslib (no external bcftools needed for this step)
    pysam.tabix_index(out_vcf, preset="vcf", force=True)
    from simulation.common.provenance import file_fingerprint
    ledger = {"counters": dict(counters), "sample": sample,
              "admission_policy_version": ADMISSION_POLICY,
              "confident_bed": getattr(confident, "fingerprint", None),
              "source_vcf": file_fingerprint(norm_vcf),
              "applied_vcf": file_fingerprint(out_vcf)}
    with open(out_vcf + ".ledger.json", "w") as fh:
        json.dump(ledger, fh, indent=2, sort_keys=True)
    return out_vcf


def normalize_command(vcf, ref_fasta, out_vcf):
    """bcftools norm: left-align + split multiallelics; the normalized VCF is S1's
    SOLE variant input — consensus and truth tables read the same records."""
    return ["bcftools", "norm", "-f", ref_fasta, "-m", "-any",
            "-Oz", "-o", out_vcf, vcf]


def consensus_commands(vcf, ref_fasta, out_dir, sample):
    """The exact bcftools invocations (recorded verbatim in provenance)."""
    cmds = {}
    for hap, hidx in zip(HAPS, ("1", "2")):
        fasta = os.path.join(out_dir, f"G_{hap}.fa")
        chain = os.path.join(out_dir, f"ref_to_hap{hap}.chain")
        cmds[hap] = (
            ["bcftools", "consensus", "-H", hidx, "--samples", sample,
             "-f", ref_fasta, "--chain", chain, "-o", fasta, vcf],
            fasta, chain,
        )
    return cmds


def run_consensus(vcf, ref_fasta, out_dir, sample):
    executed = []
    for hap, (cmd, fasta, chain) in consensus_commands(vcf, ref_fasta, out_dir,
                                                       sample).items():
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"bcftools consensus hap{hap} failed:\n{res.stderr}")
        skipped = [ln for ln in res.stderr.splitlines()
                   if any(m in ln for m in _CONSENSUS_SKIP_MARKERS)]
        if skipped:
            raise RuntimeError(
                f"bcftools consensus hap{hap} skipped records — truth tables would "
                "disagree with the FASTA (Codex-CR B3). Normalize/resolve first:\n"
                + "\n".join(skipped[:20]))
        executed.append(" ".join(cmd))
    return executed


def resolve_sample(vcf_path, requested):
    """Explicit sample selection (Codex-CR SF6): single-sample VCFs may omit
    --sample; multi-sample VCFs require it and it must exist."""
    import pysam
    with pysam.VariantFile(vcf_path) as vf:
        samples = list(vf.header.samples)
    if requested is not None:
        if requested not in samples:
            raise ValueError(f"sample {requested!r} not in VCF (has {samples})")
        return requested
    if len(samples) != 1:
        raise ValueError(f"multi-sample VCF ({samples}) — --sample is required")
    return samples[0]


def _phased_het(gt):
    """(keep, hap_with_alt) for a phased biallelic GT tuple; het only."""
    if gt is None or len(gt) != 2 or None in gt:
        return False, None
    a, b = gt
    if {a, b} != {0, 1}:
        return False, None   # hom-ref, hom-alt, or multiallelic index
    return True, "A" if a == 1 else "B"


def build_truth_tables(applied_vcf, lift_maps, counters, sample):
    """Scan the APPLIED (pre-filtered) VCF → (truth_snv rows, truth_indel rows).
    Substrate admission already happened in write_applied_vcf — every record here
    MUST be an admitted SNV/indel with an admissible GT (phased het OR hom-alt);
    anything else is a hard error (shared-input invariant, Codex-CR2 B1). The
    GENOTYPE tier applies here: phased hets become allelic-truth rows; hom-alts
    are substrate-only (counted, no truth row — Codex-CR3 B1)."""
    import pysam  # server/env dependency; imported here so coords tests stay pure

    snv_rows, indel_rows = [], []
    with pysam.VariantFile(applied_vcf) as vf:
        for rec in vf:
            if len(rec.alts or ()) != 1:
                raise ValueError(f"applied VCF contains non-biallelic record at "
                                 f"{rec.chrom}:{rec.pos} — admission gate breached")
            ref, alt = rec.ref.upper(), rec.alts[0].upper()
            kind = classify_variant(ref, alt)
            if kind not in ("snv", "indel"):
                raise ValueError(f"applied VCF contains {kind} record at "
                                 f"{rec.chrom}:{rec.pos} — admission gate breached")
            gt_class = _admissible_gt(rec.samples[sample])
            if gt_class is None:
                raise ValueError(f"applied VCF contains inadmissible GT at "
                                 f"{rec.chrom}:{rec.pos} — admission gate breached")
            if gt_class == "homalt":
                # substrate-only: shapes BOTH haplotypes, not allelic truth (CR3 B1)
                counters["homalt_substrate_only"] += 1
                continue
            _, hap_with_alt = _phased_het(rec.samples[sample]["GT"])
            pos = vcf_pos_to_internal(rec.pos)
            lifted = {}
            for hap in HAPS:
                p, status = lift_maps[hap].ref_to_hap(rec.chrom, pos)
                lifted[hap] = (p, status.value)
            row_common = dict(chrom=rec.chrom, pos_ref=pos, ref=ref, alt=alt,
                              hap_with_alt=hap_with_alt,
                              pos_hapA=lifted["A"][0], pos_hapA_status=lifted["A"][1],
                              pos_hapB=lifted["B"][0], pos_hapB_status=lifted["B"][1])
            if kind == "snv":
                other = "B" if hap_with_alt == "A" else "A"
                row_common["in_other_hap_deletion"] = int(
                    lifted[other][1] == LiftStatus.DELETED.value)
                snv_rows.append(row_common)
                counters["het_snv"] += 1
            else:
                row_common["genotype"] = "0|1" if hap_with_alt == "B" else "1|0"
                indel_rows.append(row_common)
                counters["het_indel"] += 1
    return snv_rows, indel_rows


class ExonIntervalIndex:
    """Static per-chrom interval index: start-sorted rows + a max-end segment
    tree. `query(i_start, i_end)` enumerates overlapping rows in O(log n + k) —
    a long early exon cannot force a quadratic prefix-max tail (Codex-CR3 SF2).
    `visits` counts tree-node touches; the stress test asserts near-linear
    scaling on the adversarial long-exon layout."""

    def __init__(self, rows):
        rows = sorted(rows, key=lambda r: (r[0], r[1]))
        self.rows = rows
        self.starts = np.array([r[0] for r in rows], dtype=np.int64)
        n = max(1, len(rows))
        size = 1
        while size < n:
            size *= 2
        self.size = size
        self.tree = np.zeros(2 * size, dtype=np.int64)
        if rows:
            self.tree[size:size + len(rows)] = [r[1] for r in rows]
        for i in range(size - 1, 0, -1):
            self.tree[i] = max(self.tree[2 * i], self.tree[2 * i + 1])
        self.visits = 0

    def query(self, i_start, i_end):
        hi = int(np.searchsorted(self.starts, i_end, side="left"))
        out = []
        stack = [(1, 0, self.size)]
        while stack:
            node, lo, hi_node = stack.pop()
            self.visits += 1
            if lo >= hi or self.tree[node] <= i_start:
                continue                    # no overlap anywhere in this subtree
            if hi_node - lo == 1:
                out.append(self.rows[lo])   # leaf passing both prunes = overlap
                continue
            mid = (lo + hi_node) // 2
            stack.append((2 * node + 1, mid, hi_node))
            stack.append((2 * node, lo, mid))
        return out


def annotate_snv_indel_distance(snv_df, indel_df):
    """Unsigned bp distance to the nearest het indel FOOTPRINT [pos, pos+len(ref))
    on the same contig — inside a footprint = 0 (snow ①②③-review #1: the
    alignment-perturbation field radiates from the whole footprint, not the anchor
    point; a SNV hugging the tail of a 50bp deletion is distance ~0, not ~50).
    NA when the contig carries no het indel (Codex-R B3)."""
    snv_df["dist_to_nearest_het_indel"] = pd.NA
    for chrom, snvs in snv_df.groupby("chrom"):
        sub = indel_df[indel_df["chrom"] == chrom]
        if sub.empty:
            continue
        starts = sub["pos_ref"].to_numpy(dtype=np.int64)
        ends = starts + sub["ref"].str.len().to_numpy(dtype=np.int64)  # half-open
        order = np.argsort(starts, kind="stable")
        starts, ends = starts[order], ends[order]
        prefix_max_end = np.maximum.accumulate(ends)
        spos = snvs["pos_ref"].to_numpy(dtype=np.int64)
        idx = np.searchsorted(starts, spos, side="right")  # intervals starting <= pos
        # distance to the nearest interval on/left of pos (0 if inside any)
        left_end = np.where(idx > 0, prefix_max_end[np.clip(idx - 1, 0, None)], -1)
        left_dist = np.where(idx > 0,
                             np.maximum(0, spos - (left_end - 1)), np.iinfo(np.int64).max)
        # distance to the nearest interval starting right of pos
        right_dist = np.where(idx < starts.size,
                              starts[np.clip(idx, 0, starts.size - 1)] - spos,
                              np.iinfo(np.int64).max)
        snv_df.loc[snvs.index, "dist_to_nearest_het_indel"] =             np.minimum(left_dist, right_dist)
    return snv_df


def annotate_indels_vs_gtf(indel_df, gtf_path):
    """Per het indel: exon overlap, affected genes/isoforms, boundary_class
    {interior, boundary, covers_exon} (Codex-R B3 / SF12: classify + record,
    never exclude here). Overlap uses the REFERENCE footprint [pos, pos+len(ref))
    — the genomic span a VCF record occupies; insertion anchor-base ownership at
    exon boundaries follows the same rule as coords.ref_interval_to_hap (the
    anchor base decides membership)."""
    from simulation.common.gtf import parse_exons

    by_chrom = {}
    for c, s, e, _, g, t in parse_exons(gtf_path):
        by_chrom.setdefault(c, []).append((s, e, g, t))
    index = {c: ExonIntervalIndex(rows) for c, rows in by_chrom.items()}

    overlaps, genes, isos, classes = [], [], [], []
    for _, r in indel_df.iterrows():
        i_start, i_end = r["pos_ref"], r["pos_ref"] + len(r["ref"])
        hits = index[r["chrom"]].query(i_start, i_end) if r["chrom"] in index else []
        if not hits:
            overlaps.append(0); genes.append(""); isos.append(""); classes.append("interior")
            continue
        overlaps.append(1)
        genes.append(",".join(sorted({h[2] for h in hits})))
        isos.append(",".join(sorted({h[3] for h in hits})))
        if any(i_start <= h[0] and i_end >= h[1] for h in hits):
            classes.append("covers_exon")
        elif any(i_start < h[0] or i_end > h[1] for h in hits):
            classes.append("boundary")
        else:
            classes.append("interior")
    indel_df["overlaps_exon"] = overlaps
    indel_df["gene_ids"] = genes
    indel_df["isoform_ids_affected"] = isos
    indel_df["boundary_class"] = classes
    return indel_df


def self_check(snv_df, indel_df, out_dir, rng, n_check):
    """§0b self-check on SNVs AND indel gap placement (Codex-CR SF5):
    - sampled SNVs: hap FASTA base at lifted position == expected allele;
    - sampled het indels: on hap_with_alt, the hap sequence starting at the lifted
      anchor equals the ALT allele string (verifies inserted bases are placed and
      deleted bases removed at the right offset, not just that points map)."""
    import pysam

    fastas = {h: pysam.FastaFile(os.path.join(out_dir, f"G_{h}.fa")) for h in HAPS}
    failures = []
    try:
        checkable = snv_df[(snv_df["pos_hapA_status"] == "mapped") &
                           (snv_df["pos_hapB_status"] == "mapped")]
        if checkable.empty:
            raise RuntimeError("self-check: no dual-mapped het SNVs — chains look wrong")
        take = checkable.sample(n=min(n_check, len(checkable)),
                                random_state=int(rng.integers(2**31)))
        for _, r in take.iterrows():
            for hap in HAPS:
                base = fastas[hap].fetch(r["chrom"], int(r[f"pos_hap{hap}"]),
                                         int(r[f"pos_hap{hap}"]) + 1).upper()
                expected = r["alt"] if r["hap_with_alt"] == hap else r["ref"]
                if base != expected:
                    failures.append(("snv", r["chrom"], r["pos_ref"], hap, base, expected))

        ind_checkable = indel_df[
            indel_df.apply(lambda r: r[f"pos_hap{r['hap_with_alt']}_status"] == "mapped",
                           axis=1)] if len(indel_df) else indel_df
        n_ind = 0
        if len(ind_checkable):
            take_ind = ind_checkable.sample(n=min(n_check, len(ind_checkable)),
                                            random_state=int(rng.integers(2**31)))
            n_ind = len(take_ind)
            for _, r in take_ind.iterrows():
                hap = r["hap_with_alt"]
                anchor = int(r[f"pos_hap{hap}"])
                got = fastas[hap].fetch(r["chrom"], anchor, anchor + len(r["alt"])).upper()
                if got != r["alt"]:
                    failures.append(("indel", r["chrom"], r["pos_ref"], hap, got, r["alt"]))
    finally:
        for f in fastas.values():
            f.close()
    if failures:
        raise RuntimeError(
            f"self-check FAILED ({len(failures)} mismatches; first 5: {failures[:5]}) "
            "— chain direction or consensus content is wrong (§0b)")
    return len(take), n_ind


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--vcf", required=True)
    p.add_argument("--ref-fasta", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--gtf", default=None, help="optional: annotate indels vs exons")
    p.add_argument("--confident-bed", default=None,
                   help="GIAB high-confidence BED — variants whose full ref "
                        "footprint falls outside are excluded from substrate AND "
                        "truth (yuyu 批复 #4; counted in the ledger)")
    p.add_argument("--sample", default=None,
                   help="VCF sample name (required for multi-sample VCFs — SF6)")
    p.add_argument("--skip-consensus", action="store_true",
                   help="FASTAs/chains/normalized VCF already exist; truth tables only")
    p.add_argument("--skip-normalize", action="store_true",
                   help="input VCF is already bcftools-norm'd (left-aligned, biallelic)")
    p.add_argument("--self-check-n", type=int, default=500)
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    chash = config_hash(cfg)
    os.makedirs(args.out_dir, exist_ok=True)

    sample = resolve_sample(args.vcf, args.sample)

    # Pipeline invariant (Codex-CR B3 + CR2 B1): normalize → ADMISSION-FILTER →
    # one applied VCF that is the SOLE variant input for consensus AND truth tables.
    from collections import Counter
    counters = Counter()
    commands = []
    applied_vcf = os.path.join(args.out_dir, "applied_variants.vcf.gz")
    if not args.skip_consensus:
        norm_vcf = args.vcf
        if not args.skip_normalize:
            norm_vcf = os.path.join(args.out_dir, "normalized.vcf.gz")
            cmd = normalize_command(args.vcf, args.ref_fasta, norm_vcf)
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"bcftools norm failed:\n{res.stderr}")
            idx_cmd = ["bcftools", "index", "-t", "-f", norm_vcf]
            subprocess.run(idx_cmd, check=True, capture_output=True)
            commands += [" ".join(cmd), " ".join(idx_cmd)]
        confident = None
        if args.confident_bed:
            confident = ConfidentRegions(args.confident_bed)
            confident.fingerprint = file_fingerprint(args.confident_bed)
        write_applied_vcf(norm_vcf, applied_vcf, sample, counters, confident)
        commands.append(f"(pysam) admission-filter {norm_vcf} -> {applied_vcf}; "
                        f"bcftools index -t -f {applied_vcf}")
        commands += run_consensus(applied_vcf, args.ref_fasta, args.out_dir, sample)
    elif not os.path.exists(applied_vcf):
        raise FileNotFoundError(
            f"--skip-consensus requires the existing applied VCF at {applied_vcf} "
            "(truth tables must read the same records consensus applied)")
    else:
        # reuse mode: recover the original admission ledger AND verify the applied
        # VCF belongs to the current sample/policy (Codex-CR3 N4 + CR4 SF1 — a
        # sample-A applied VCF must not silently build sample-B truth tables)
        import json
        ledger_path = applied_vcf + ".ledger.json"
        if not os.path.exists(ledger_path):
            raise FileNotFoundError(
                f"--skip-consensus: missing {ledger_path} — cannot verify the "
                "applied VCF's sample/policy; regenerate without --skip-consensus")
        with open(ledger_path) as fh:
            ledger = json.load(fh)
        if ledger.get("sample") != sample:
            raise ValueError(
                f"applied VCF was built for sample {ledger.get('sample')!r}, "
                f"current run selects {sample!r} — refusing to mix (CR4 SF1)")
        if ledger.get("admission_policy_version") != ADMISSION_POLICY:
            raise ValueError(
                f"applied VCF admission policy {ledger.get('admission_policy_version')!r} "
                f"!= current {ADMISSION_POLICY!r} — regenerate (CR4 SF1)")
        prev_bed = (ledger.get("confident_bed") or {}).get("sha256_head1MB")
        cur_bed = (file_fingerprint(args.confident_bed)["sha256_head1MB"]
                   if args.confident_bed else None)
        if prev_bed != cur_bed:
            raise ValueError("applied VCF was built with a different confident-BED "
                             "— regenerate (yuyu #4)")
        counters.update(ledger.get("counters", {}))

    lift_maps = {h: LiftMap.from_chain_file(os.path.join(args.out_dir, f"ref_to_hap{h}.chain"))
                 for h in HAPS}
    snv_rows, indel_rows = build_truth_tables(applied_vcf, lift_maps, counters, sample)

    snv_df = pd.DataFrame(snv_rows)
    indel_df = pd.DataFrame(indel_rows)
    snv_df.insert(0, "snv_id", [f"snv{n}" for n in range(len(snv_df))])
    indel_df.insert(0, "indel_id", [f"ind{n}" for n in range(len(indel_df))])
    snv_df["gene_id"] = ""      # filled by S3 (gene assignment happens at sampling)
    snv_df["exonic"] = pd.NA    # filled by S3 against the annotation
    indel_df["chain_status"] = indel_df["pos_hapA_status"] + ";" + indel_df["pos_hapB_status"]

    snv_df = annotate_snv_indel_distance(snv_df, indel_df)
    if args.gtf:
        indel_df = annotate_indels_vs_gtf(indel_df, args.gtf)
    else:
        for col, default in (("overlaps_exon", pd.NA), ("gene_ids", ""),
                              ("isoform_ids_affected", ""), ("boundary_class", "")):
            indel_df[col] = default

    validate_columns(snv_df, "truth_snv")
    validate_columns(indel_df, "truth_indel")
    snv_df.to_csv(os.path.join(args.out_dir, "truth_snv.csv"), index=False)
    indel_df.to_csv(os.path.join(args.out_dir, "truth_indel.csv"), index=False)

    rng = child_rng(cfg["meta"]["master_seed"], "s1", "self_check")
    n_snv_checked, n_ind_checked = self_check(snv_df, indel_df, args.out_dir, rng,
                                              args.self_check_n)

    tool_versions = {}
    if not args.skip_consensus:   # only report the tool actually used (SF11)
        tool_versions["bcftools"] = tool_version(["bcftools", "--version"])
    write_provenance(
        args.out_dir, "s01", chash,
        seeds={"self_check": "s1/self_check"},
        commands=commands,
        tool_versions=tool_versions,
        extra={"variant_ledger": dict(counters), "sample": sample,
               "self_check": {"snvs": n_snv_checked, "indels": n_ind_checked},
               "admission_policy": ADMISSION_POLICY + " — substrate tier (het + "
                                   "hom-alt, PASS/'.', literal ACGT biallelic "
                                   "SNV/indel) shapes BOTH haplotype genomes; "
                                   "allelic-truth tier (phased het only) enters "
                                   "truth tables; mnp/ambiguous_base/symbolic/"
                                   "filtered excluded everywhere (Codex-CR4 SF2)",
               "inputs": {k: file_fingerprint(v) for k, v in
                           (("vcf", args.vcf), ("applied_vcf", applied_vcf),
                            ("applied_vcf_index", applied_vcf + ".tbi"
                             if os.path.exists(applied_vcf + ".tbi") else None),
                            ("ref_fasta", args.ref_fasta), ("gtf", args.gtf))
                           if v is not None},
               "outputs": {k: file_fingerprint(p) for k, p in
                            [(f"G_{h}", os.path.join(args.out_dir, f"G_{h}.fa"))
                             for h in HAPS] +
                            [(f"chain_{h}", os.path.join(args.out_dir,
                                                          f"ref_to_hap{h}.chain"))
                             for h in HAPS]
                            if os.path.exists(p)}},
    )
    print(f"[s01] het SNVs={counters['het_snv']} het indels={counters['het_indel']} "
          f"self-check OK ({n_snv_checked} SNVs, {n_ind_checked} indels)")


if __name__ == "__main__":
    sys.exit(main())
