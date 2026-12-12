#!/usr/bin/env python3
"""S6b — WITHDRAWN 2026-08-30. Kept as a record, not run.

老板's reason for withdrawing it: the design already makes the simulation
resemble real data, so a gate on the OUTPUT asking "does it look alike" is the
wrong place to spend the check — get the generation right instead. The
withdrawal is not a judgement on this code; the whole idea of grading the output
against real marginals was retired.

⚠️ EVERYTHING BELOW DESCRIBED A GATE THAT NO LONGER GATES. It is left in place
because the arguments in it were paid for and are worth keeping — but read every
"must" here as past tense. This is the residue xiaoxiong named on the day: when
a decision is withdrawn because its precondition went away, the code survives
while every sentence around it silently inverts.

What survives the withdrawal, as general principles (design F10, kept there):
  * a quantity the calibration was tuned to hit cannot witness that the thing it
    was tuned for is right;
  * two same-named quantities with different denominators are two quantities;
  * a gate built from one-dimensional marginals is a necessary condition, never
    a sufficient one.

Also NOT withdrawn: the depth-scale correction 4000 -> 1000. It is a fix to the
GENERATION, and it is precisely the step that makes "the design itself resembles
real data" true — withdrawing the gate and fixing the scale point the same way.

--- what it was, kept for the record ---

S6b — the release gate: does this simulated data look like the real thing?

    python3 -m simulation.tools.s06b_diagnostic_gate \
        --config simulation/sim_config.yaml --dir <s05 out dir> \
        --molecules <molecule_manifest_*.parquet, comma separated>

`check_deliverables` asks whether the twelve files are the twelve files. It does
not ask, anywhere, whether what is inside them resembles real data — S6b is the
only check that does, and `ROADMAP.md` makes it the release gate: S7/S8 may be
computed early, but nothing is released until this passes.

Five metrics, their statistics and tolerances all frozen in
`sim_config.yaml: diagnostic_gate`. Nothing here invents a threshold; a missing
key stops the run rather than becoming a default.

THREE THINGS THIS GATE REFUSES TO DO, each because of a specific way the check
could look green while meaning nothing:

  * It will not accept a REFERENCE DESCRIBED IN PROSE. The config shipped
    `reference_dataset: "PBMC sample7/8 v1 matrices"`, which no program can
    resolve; a gate whose reference is a sentence is a gate whose reference can
    quietly become whatever the reader assumes. Each metric must name a file and
    its md5, and the gate re-checks the md5 (zhanggui 2026-08-30: the reference
    must be a record, not a declaration).
  * It will not compare POOLED simulated data against a SINGLE donor. `ℓ_c` was
    drawn from both donors pooled (design §2.2, `lc_pooling: pooled`), and that
    section says in as many words that a mismatched reference makes this gate
    misjudge. Pooling is therefore read from the config and asserted, not left
    to whoever assembles the reference files.
  * It will not let an UNEVALUATED metric pass. `pass_rule: all_metrics_within_tol`
    cannot be satisfied by a metric that was never computed, so an unresolvable
    reference is reported as NOT EVALUATED and the gate fails. "We did not check
    it" must not arrive dressed as "it was fine" — that is the same shape as a
    partial verification reported as a clean bill of health (2026-08-29).

Written by snow; s05 is xiaoxiong's, and the gate on a stage must not share an
author with it (DISPATCH_PROTOCOL §2f). Reviewed by xiaoxiong.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import load_config  # noqa: E402
from simulation.common.io import read_table  # noqa: E402

# `phasable_reads_per_gene` was here and was REMOVED (老板 2026-08-30), not
# postponed. Phasability is a factor this simulation MANIPULATES — Panel-F and
# Panel-P are its two levels, as a10/a30/a50 are α's — so asking it to match an
# observed distribution inverts the design: a match would mean the panel
# construction had not taken effect. The real-side number also needs no
# reference of its own; how many reads are unphasable in real data is already a
# LongAllele output.
METRICS = ("reads_per_cell", "genes_per_cell", "zero_fraction_per_cell",
           "reads_per_gene")


# --------------------------------------------------------------- statistics
def _finite(sim, ref):
    """Both sides, non-finite dropped, with the count. A NaN sailing into a
    statistic comes out as `nan > tol` — the gate reddens, but it reports an
    UNDEFINED computation as a tolerance failure, which sends the reader to look
    at the data instead of at the hole (Codex 2026-08-30)."""
    sim, ref = np.asarray(sim, dtype=float), np.asarray(ref, dtype=float)
    s_ok, r_ok = np.isfinite(sim), np.isfinite(ref)
    dropped = int((~s_ok).sum() + (~r_ok).sum())
    return sim[s_ok], ref[r_ok], dropped


def median_ratio(sim, ref):
    """|median(sim)/median(ref) - 1|. Undefined rather than infinite when the
    reference median is zero: a metric that cannot be formed is NOT a failure of
    the data, and reporting it as a huge deviation would blame the wrong thing."""
    sim, ref, dropped = _finite(sim, ref)
    if sim.size == 0 or ref.size == 0:
        return None, f"no finite values on one side ({dropped} dropped)"
    ms, mr = float(np.median(sim)), float(np.median(ref))
    if mr == 0:
        return None, f"reference median is 0 (sim median {ms:.4g})"
    return abs(ms / mr - 1.0), f"median sim {ms:.4g} vs ref {mr:.4g}"


def abs_diff(sim, ref):
    sim, ref, dropped = _finite(sim, ref)
    if sim.size == 0 or ref.size == 0:
        return None, f"no finite values on one side ({dropped} dropped)"
    ms, mr = float(np.median(sim)), float(np.median(ref))
    return abs(ms - mr), f"median sim {ms:.4g} vs ref {mr:.4g}"


def q50_q90_ratio(sim, ref):
    """Deviation of the shape, not only the level: a distribution can match at
    the median and be wrong in the tail, which is exactly where read depth
    matters. Compares q90/q50 on each side."""
    sim, ref, dropped = _finite(sim, ref)
    if sim.size == 0 or ref.size == 0:
        return None, f"no finite values on one side ({dropped} dropped)"

    def shape(x):
        q50, q90 = float(np.quantile(x, 0.5)), float(np.quantile(x, 0.9))
        return None if q50 == 0 else q90 / q50
    ss, sr = shape(sim), shape(ref)
    if ss is None or sr is None:
        return None, "q50 is 0 on one side, the ratio is undefined"
    return abs(ss / sr - 1.0), f"q90/q50 sim {ss:.4g} vs ref {sr:.4g}"


STATS = {"median_ratio": median_ratio, "abs_diff": abs_diff,
         "q50_q90_ratio": q50_q90_ratio}

# Which family each statistic belongs to. Design F10.1 makes this load-bearing:
# an axis carrying only a SHAPE statistic passes any overall shift, because the
# shape statistics here are scale-invariant by construction.
#
# The rule exists because the obvious defence failed. Told that q50_q90_ratio
# cannot see a global depth error, I answered that reads_per_cell would catch
# it — and it cannot: `depth.scaling_factor` is calibrated at runtime precisely
# so that E[reads/cell] hits `scaling_target_reads_per_cell`. reads_per_cell is
# the knob's target, so using it as evidence that depth is right is using a knob
# we tuned to witness the thing we tuned it for (yuyu, F10.1).
STAT_FAMILY = {"median_ratio": "location", "abs_diff": "location",
               "q50_q90_ratio": "shape"}


# ------------------------------------------------------------ the reference
def _md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def load_reference(cfg):
    """{metric: (values, provenance_string)} or {metric: (None, why_not)}.

    The config must carry, per metric, a `path` and an `md5` and a `column`.
    Anything less is treated as absent: an unpinned reference is not a weaker
    reference, it is no reference.
    """
    gate = cfg.get("diagnostic_gate") or {}
    ref_cfg = gate.get("reference")
    out = {}
    if not isinstance(ref_cfg, dict):
        why = (f"diagnostic_gate.reference is not a mapping of metric -> "
               f"{{path, md5, column}}; the config still describes the reference "
               f"in prose ({gate.get('reference_dataset')!r}), which no program "
               f"can resolve")
        return {m: (None, why) for m in METRICS}
    pooling = gate.get("reference_pooling")
    for metric in METRICS:
        spec = ref_cfg.get(metric)
        if not spec:
            out[metric] = (None, "no reference declared for this metric")
            continue
        missing = [k for k in ("path", "md5", "column") if k not in spec]
        if missing:
            out[metric] = (None, f"reference spec lacks {missing}")
            continue
        # The pooled/single-donor distinction decides whether the two sides are
        # even the same quantity (design §2.2), so it is checked, not assumed.
        if pooling != "pooled":
            out[metric] = (None, f"diagnostic_gate.reference_pooling is "
                                 f"{pooling!r}; the simulation draws ℓ_c pooled "
                                 f"over both donors, and design §2.2 says a "
                                 f"mismatched reference makes this gate misjudge")
            continue
        paths = [p.strip() for p in str(spec["path"]).split(",") if p.strip()]
        md5s = [m.strip() for m in str(spec["md5"]).split(",") if m.strip()]
        if len(paths) != len(md5s):
            out[metric] = (None, "path and md5 lists differ in length")
            continue
        vals, seen = [], []
        for path, want in zip(paths, md5s):
            if not os.path.exists(path):
                vals = None
                out[metric] = (None, f"reference file absent: {path}")
                break
            got = _md5(path)
            if got != want:
                vals = None
                out[metric] = (None, f"{path} md5 {got[:8]} != declared "
                                     f"{want[:8]} — the reference on disk is not "
                                     f"the one this tolerance was set against")
                break
            df = pd.read_csv(path)
            if spec["column"] not in df.columns:
                vals = None
                out[metric] = (None, f"{path} has no column {spec['column']!r}")
                break
            vals.append(df[spec["column"]].to_numpy(dtype=float))
            seen.append(os.path.basename(path))
        # F10.2: zero_fraction is only comparable when both sides are computed
        # over THE SAME gene list. The simulated denominator is the sampled gene
        # set (|G| = 996); a real matrix filtered its own way holds tens of
        # thousands, and a zero fraction over 996 expressed, pair-eligible genes
        # is necessarily far below one over the whole transcriptome — the whole
        # difference would come from the denominator and say nothing about
        # whether the simulation resembles reality. So the reference for this
        # metric must declare the list it was computed on and how many of those
        # genes were absent from the real matrix; absent genes are never dropped
        # in silence (design F10.2, "md5 pins numbers, not meanings").
        if metric == "zero_fraction_per_cell":
            need = ("gene_list_size", "genes_absent")
            lack = [k for k in need if k not in spec]
            if lack:
                out[metric] = (None, f"reference lacks {lack}: this metric is "
                                     f"only comparable on a declared, shared "
                                     f"gene list (F10.2)")
                continue
            cap = (gate.get("max_absent_share"))
            if cap is None:
                out[metric] = (None, "diagnostic_gate.max_absent_share is not "
                                     "set: how much absence makes the two sides "
                                     "incomparable is a specification (@yuyu), "
                                     "and this gate will not pick a permissive "
                                     "default")
                continue
            share = float(spec["genes_absent"]) / max(float(spec["gene_list_size"]), 1)
            if share > float(cap):
                out[metric] = (None, f"{spec['genes_absent']}/"
                                     f"{spec['gene_list_size']} genes "
                                     f"({share:.1%}) of the shared list are "
                                     f"absent from the real matrix, above "
                                     f"max_absent_share {cap}; the two zero "
                                     f"fractions are then over different gene "
                                     f"sets and are not the same quantity")
                continue
        if vals:
            arr = np.concatenate(vals)
            finite = arr[np.isfinite(arr)]
            # A one-row "distribution" has a median and a q90/q50 of 1, so it
            # satisfies every statistic here while describing nothing. Refusing
            # it is not pedantry: the cheapest way to fake this gate is to point
            # it at a single number (Codex 2026-08-30).
            if finite.size < 2:
                out[metric] = (None, f"reference has {finite.size} finite "
                                     f"value(s) in {', '.join(seen)}; a "
                                     f"distribution cannot be summarised from "
                                     f"fewer than two")
                continue
            out[metric] = (finite,
                           f"pooled over {len(seen)} file(s): {', '.join(seen)}"
                           f"; n={finite.size}"
                           + (f"; {arr.size - finite.size} non-finite dropped"
                              if arr.size != finite.size else ""))
    return out


# ----------------------------------------------------------- the simulation
def simulated_metrics(directory, molecule_paths, cfg, run=None, platform=None,
                      panel=None):
    """The five metrics on the simulated side, from the S5 ledgers.

    `phasable` uses the frozen definition (design §2.8): a read is phasable when
    the realization ledger recorded SNV loci for it — the generation-side record,
    never a post-alignment span.

    Two population rules, both because dropping an empty thing is how a loss
    becomes invisible (Codex 2026-08-30):

      * a cell whose molecules ALL failed still exists, with zero reads and zero
        genes. Defining cells by grouping the surviving reads deletes exactly the
        cells that went wrong — 999 dead cells out of 1000 would leave the gate
        looking at the one that worked.
      * a gene with no realized (or no phasable) read still exists, with a zero.
        Grouping only what survived turns 99% gene dropout into a short array
        whose q90/q50 is unchanged.
    """
    mol = []
    for path in [x.strip() for x in molecule_paths.split(",") if x.strip()]:
        df = read_table(path)[["molecule_id", "gene_id", "panel"]]
        df["_src"] = os.path.basename(path)
        mol.append(df)
    if not mol:
        raise SystemExit("--molecules is required: gene-level metrics cannot be "
                         "formed without molecule -> gene")
    mol = pd.concat(mol, ignore_index=True)
    # Two manifests disagreeing about a molecule is resolved here by refusing.
    # `drop_duplicates` would keep whichever came first, so the answer would
    # depend on the order of a comma-separated CLI argument.
    clash = mol.groupby("molecule_id")["gene_id"].nunique()
    clash = clash[clash > 1]
    if len(clash):
        raise SystemExit(
            f"{len(clash)} molecule(s) map to more than one gene across the "
            f"supplied manifests (e.g. {clash.index[0]}); the manifests disagree "
            f"and the answer would otherwise depend on their order on the "
            f"command line")
    mol = mol.drop_duplicates("molecule_id")[["molecule_id", "gene_id", "panel"]]

    # Ledgers: exactly the ones the config implies, never "whatever matches the
    # glob". A stray copy of one ledger is counted twice, and both gene metrics
    # are ratios that would not move (Codex 2026-08-30).
    #
    # `cfg` is REQUIRED, not defaulted. It was optional for one revision, and in
    # that revision the whole ledger check was skipped whenever a caller omitted
    # it: a duplicated ledger double-counted every read, and a run of four
    # ledgers produced complete metrics from one (xiaoxiong measured both). The
    # production path did pass it — which is exactly the trap: a fix that only
    # holds when the caller remembers differs from no fix by luck alone. Same
    # shape as `--panels` defaulting to F,P and `MOLS` defaulting to empty; the
    # rule we keep re-learning is that a load-bearing check must not have an
    # off switch.
    if cfg is None:
        raise SystemExit("simulated_metrics needs the config: without it the "
                         "expected ledger set is unknown and duplicate or "
                         "missing ledgers pass unremarked")
    # ONE library — one (run, platform) — is the comparable unit, and the scope
    # must be stated rather than defaulted.
    #
    # Pooling every ledger was wrong, and quietly so. ROADMAP D13: the platforms
    # realize THE SAME molecules, so a cell barcode appears in both the ONT and
    # the PacBio ledger of its run; D9 only makes barcodes disjoint ACROSS runs.
    # Concatenating all eight therefore counted each cell twice (reads_per_cell,
    # genes_per_cell) and each gene up to eight times (reads_per_gene, which is
    # extensive and scales with however many libraries are pooled) — while the
    # reference is one donor's library. Every number would have been off by a
    # whole factor against a tolerance of 0.25-0.30, and nothing would have
    # looked wrong.
    if not run or not platform or not panel:
        raise SystemExit(
            "--run, --platform and --panel are all required. The unit is "
            "(run, platform, panel) — the same unit F9 uses for the twelve "
            "primary deliverables, deliberately: a gate whose 'one dataset' "
            "differs from the products' 'one dataset' is measuring something "
            "nobody ships. Coarser units break in two known ways: pooling "
            "platforms double-counts cells that D13 makes shared, and pooling "
            "panels makes every ONT unit twice a PacBio one — ONT realizes both "
            "panels, PacBio only F — which is the design, so comparing them "
            "against one reference would red every ONT unit while nothing is "
            "wrong (yuyu 2026-08-30).")
    if run not in cfg["runs"] or platform not in cfg["platforms"]:
        raise SystemExit(f"run {run!r} / platform {platform!r} is not in the "
                         f"config's matrix")
    carried = (cfg["platforms"][platform] or {}).get("panels", [])
    if panel not in carried:
        raise SystemExit(f"platform {platform!r} carries panels {list(carried)}, "
                         f"not {panel!r} — this unit is not one of the twelve "
                         f"deliverables")
    want = {f"read_realization_{run}_{platform}"}
    # Three cases, because the delivery directory holds ALL the libraries by
    # construction and only one of them is being graded:
    #   * this library's ledger            -> use it
    #   * another library's ledger         -> ignore, it belongs to a run we are
    #                                         not grading (this is the normal
    #                                         state of the directory)
    #   * anything else read_realization_* -> refuse: a copy, a rename, a leftover
    others = {f"read_realization_{r}_{p}"
              for p in cfg["platforms"] for r in cfg["runs"]} - want
    found, unexpected = {}, []
    for f in sorted(os.listdir(directory)):
        if not f.startswith("read_realization_"):
            continue
        stem = f[:-len(".csv.gz")] if f.endswith(".csv.gz") else os.path.splitext(f)[0]
        if stem in others:
            continue
        if stem not in want or stem in found:
            unexpected.append(f)
            continue
        found[stem] = f
    if unexpected:
        raise SystemExit(
            f"ledger files outside the requested library {run}/{platform}: "
            f"{unexpected}. Reads they hold would be counted again, and the "
            f"shape statistics are ratios that would not move to show it.")
    if want - set(found):
        raise SystemExit(f"missing ledger(s): {sorted(want - set(found))}")
    if not found:
        raise SystemExit(f"no read_realization_* ledger in {directory}")

    frames = []
    for f in found.values():
        df = read_table(os.path.join(directory, f))
        keep = ["molecule_id", "cell_barcode", "snv_loci_covered", "engine_status"]
        frames.append(df[[c for c in keep if c in df.columns]])
    reads = pd.concat(frames, ignore_index=True)

    # The schema allows exactly ok / retried / failed. Excluding only the literal
    # lowercase "failed" lets FAILED, failure, error or a blank through as
    # successful reads, inflating every metric.
    status = reads["engine_status"].fillna("").astype(str)
    allowed = {"ok", "retried", "failed"}
    bad = sorted(set(status) - allowed)
    if bad:
        raise SystemExit(
            f"engine_status values outside the frozen schema {sorted(allowed)}: "
            f"{bad}. Anything not recognised as a failure would be counted as an "
            f"emitted read.")

    reads = reads.merge(mol, on="molecule_id", how="left", validate="many_to_one")
    orphan = int(reads["gene_id"].isna().sum())
    if orphan:
        raise SystemExit(
            f"{orphan} read(s) name a molecule absent from the supplied "
            f"manifests. They would still count toward the per-cell metrics "
            f"while silently vanishing from the per-gene ones (groupby drops "
            f"NaN), leaving the two sides of this gate internally inconsistent.")

    # Restrict to this unit's panel BEFORE any population is defined, so the
    # cell and gene universes are this deliverable's, not the run's.
    in_panel = reads["panel"].to_numpy() == panel
    reads = reads[in_panel]
    status = status[in_panel]
    if reads.empty:
        raise SystemExit(f"no reads for panel {panel!r} in {run}/{platform}")
    mol_panel_rows = mol[mol["panel"] == panel]
    all_cells = pd.Index(reads["cell_barcode"].unique(), name="cell_barcode")
    all_genes = pd.Index(mol_panel_rows["gene_id"].unique(), name="gene_id")
    ok = reads[status.to_numpy() != "failed"]

    reads_per_cell = ok.groupby("cell_barcode").size().reindex(all_cells, fill_value=0)
    genes_per_cell = (ok.groupby("cell_barcode")["gene_id"].nunique()
                        .reindex(all_cells, fill_value=0))
    loci = ok["snv_loci_covered"].fillna("").astype(str).str.strip()
    loci = loci.where(~loci.str.lower().isin(["nan", "none", "<na>"]), "")
    phasable = ok[loci.to_numpy() != ""]
    n_genes = max(len(all_genes), 1)
    return {
        "reads_per_cell": reads_per_cell.to_numpy(dtype=float),
        "genes_per_cell": genes_per_cell.to_numpy(dtype=float),
        "zero_fraction_per_cell":
            1.0 - genes_per_cell.to_numpy(dtype=float) / n_genes,
        "reads_per_gene":
            ok.groupby("gene_id").size().reindex(all_genes, fill_value=0)
              .to_numpy(dtype=float),
        "phasable_reads_per_gene":
            phasable.groupby("gene_id").size().reindex(all_genes, fill_value=0)
                    .to_numpy(dtype=float),
    }, {"library": f"{run}/{platform}/{panel}",
        "n_cells": len(all_cells), "n_genes": len(all_genes),
        "n_reads_ok": int(len(ok)), "n_reads_failed": int(len(reads) - len(ok)),
        "ledgers": sorted(found.values()),
        "zero_fraction_denominator":
            f"{len(all_genes)} genes present in the molecule manifest(s)"}


# ------------------------------------------------------------------- the gate
def check(cfg, sim_values, reference):
    gate = cfg.get("diagnostic_gate") or {}
    metrics_cfg = gate.get("metrics") or {}
    if gate.get("pass_rule") != "all_metrics_within_tol":
        raise SystemExit(f"unknown pass_rule {gate.get('pass_rule')!r}")
    lines, problems, unevaluated, notes = [], [], [], []
    for metric in METRICS:
        spec = metrics_cfg.get(metric)
        if not spec:
            raise SystemExit(f"config has no diagnostic_gate.metrics.{metric}")
        # `stat` may name one statistic or several: an axis needs a location
        # statistic AND a shape statistic (F10.1), and both are computed from the
        # same arrays, so the second one costs nothing.
        report_only = bool(spec.get("report_only"))
        stats = spec.get("stat")
        stats = [stats] if isinstance(stats, str) else list(stats or [])
        tol = spec.get("tol")
        tols = tol if isinstance(tol, dict) else {st: tol for st in stats}
        bad = [st for st in stats if st not in STATS]
        if bad or not stats or any(tols.get(st) is None for st in stats):
            raise SystemExit(f"{metric}: stat {spec.get('stat')!r} / tol {tol!r} "
                             f"unusable (unknown: {bad})")
        families = {STAT_FAMILY[st] for st in stats}
        # F10.1 states the rule as "every axis needs a location statistic AND a
        # shape statistic", but the rationale it gives is one-directional: a
        # SHAPE-ONLY axis passes any overall shift, which is the hole that was
        # demonstrated. A location-only axis has a different, undemonstrated gap.
        # So the demonstrated half is enforced and the other half is raised as a
        # question rather than decided here — the general rule is the spec
        # author's to extend, not the gate author's (@yuyu).
        if "location" not in families:
            raise SystemExit(
                f"{metric} carries only shape statistic(s) {sorted(stats)}. "
                f"Design F10.1: a shape-only axis passes ANY overall shift, "
                f"because these shape statistics are scale-invariant by "
                f"construction; and 'two errors would have to coincide' is not a "
                f"defence when the two deviations share a cause. Add a location "
                f"statistic to diagnostic_gate.metrics.{metric}.stat "
                f"(spec decision: @yuyu).")
        if "shape" not in families:
            notes.append(
                f"{metric} carries only location statistic(s) {sorted(stats)}. "
                f"F10.1's general rule asks every axis for both families, but "
                f"the rationale it gives covers only the shape-only case, so "
                f"this is reported rather than enforced: a location-only axis "
                f"misses a change in spread that leaves the median alone. "
                f"@yuyu to say whether the rule extends here.")
        ref, why = reference.get(metric, (None, "not looked up"))
        if ref is None:
            # A report-only metric that cannot resolve is not a gate failure:
            # it was already outside `pass_rule` by decision, so its absence
            # cannot make the rule unsatisfiable.
            if not report_only:
                unevaluated.append(metric)
            lines.append(f"  {metric:26s} {'(report)' if report_only else ''} "
                         f"NOT EVALUATED — {why}")
            continue
        for st in stats:
            this_tol = float(tols[st])
            if not np.isfinite(this_tol) or this_tol < 0:
                raise SystemExit(f"{metric}/{st}: tol {this_tol!r} must be finite "
                                 f"and >= 0; a non-finite tolerance passes "
                                 f"everything while looking like a threshold")
            dev, detail = STATS[st](sim_values[metric], ref)
            if dev is None:
                unevaluated.append(f"{metric}/{st}")
                lines.append(f"  {metric:26s} {st:14s} NOT EVALUATED — {detail}")
                continue
            ok = dev <= this_tol
            if report_only:
                # Reported with the value the calibration PREDICTS, so the number
                # still does work: if the observed ratio is not the predicted
                # one, either the median calibration did not take or the per-cell
                # sum is not composed the way we think — both real findings. It
                # is out of `pass_rule` because a quantity the scaling factor was
                # tuned to hit cannot witness that the depth is right (F10.1),
                # not because nobody wants to look at it (yuyu 2026-08-30).
                exp = spec.get("expected_ratio")
                lines.append(
                    f"  {metric:26s} {st:14s} REPORT dev={dev:.4f} "
                    + (f"predicted={exp} " if exp is not None else
                       "predicted=<unset: @yuyu to derive it from the calibration> ")
                    + f"({detail})")
                continue
            lines.append(f"  {metric:26s} {st:14s} {'ok ' if ok else 'OUT'} "
                         f"{dev:.4f} tol={this_tol}  ({detail})")
            if not ok:
                # the reference provenance travels with the failure: without it
                # the reader knows a number missed but not which file
                problems.append(f"{metric}/{st}: {dev:.4f} exceeds tol "
                                f"{this_tol} — {detail}; reference {why}")
    if unevaluated:
        problems.append(
            f"NOT EVALUATED: {', '.join(unevaluated)} — `pass_rule` is "
            f"all_metrics_within_tol, which a metric that was never computed "
            f"cannot satisfy. This gate fails rather than reporting the rest as "
            f"a pass, because 'we did not check it' must not arrive dressed as "
            f"'it was fine'.")
    return lines, problems, notes


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--dir", required=True, help="directory holding S5 ledgers")
    ap.add_argument("--molecules", required=True,
                    help="molecule manifest(s), comma separated — one per run")
    ap.add_argument("--run", required=True,
                    help="which run's library to grade (one library = one BAM = "
                         "the unit the reference describes)")
    ap.add_argument("--platform", required=True, help="ont | pacbio")
    ap.add_argument("--panel", required=True,
                    help="F | P — the unit is (run, platform, panel), matching "
                         "the twelve F9 deliverables")
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    sim_values, sim_prov = simulated_metrics(a.dir, a.molecules, cfg,
                                            a.run, a.platform, a.panel)
    reference = load_reference(cfg)
    lines, problems, notes = check(cfg, sim_values, reference)
    print(f"S6b diagnostic gate — simulated ({a.dir}) vs reference "
          f"({(cfg.get('diagnostic_gate') or {}).get('reference_dataset')!r})")
    print(f"  library {sim_prov['library']}: {sim_prov['n_cells']} cells, {sim_prov['n_genes']} "
          f"genes, {sim_prov['n_reads_ok']} reads ({sim_prov['n_reads_failed']} "
          f"failed slots excluded); ledgers {sim_prov['ledgers']}")
    print(f"  zero-fraction denominator: {sim_prov['zero_fraction_denominator']}")
    for ln in lines:
        print(ln)
    if notes:
        print("\nOPEN SPEC QUESTIONS (reported, not enforced):")
        for n in notes:
            print(f"  - {n}")
    if problems:
        print("\nFAILED:")
        for p in problems:
            print(f"  - {p}")
        print("\n[S6b was withdrawn 2026-08-30 — this is a record, not a gate. "
              "Nothing is blocked by this exit code.]")
        return 1
    print("  PASSED: marginal distributions only — structure NOT examined. "
          "Permuting gene identities within every cell leaves all five of these "
          "summaries unmoved while destroying cell types, marker programmes and "
          "gene-gene correlation. This gate is a necessary condition for the "
          "simulation resembling reality, not a sufficient one.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
