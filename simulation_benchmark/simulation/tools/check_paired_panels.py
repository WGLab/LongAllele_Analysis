"""Acceptance checks for the paired-panel gene manifest (design §4 F7).

Run after S3/S4 write gene_manifest.csv, before S5 realizes any reads:

    python3 simulation/tools/check_paired_panels.py --manifest <gene_manifest.csv>

Exit status is 1 if any check fails. Checks 4 and 6 in the design's list live
downstream (cell registry / read realization) and are not manifest properties;
they are reported here as skipped rather than silently dropped.

Check 10 is retired: it asserted (frac_A + frac_B)/2 == t as an exact identity,
which does not hold, because the effect is applied multiplicatively in log
space. Measured over 6000 genes it failed for 100% of them (max deviation
0.069), and it blamed simplex truncation, which this injection cannot produce.
It is replaced by 10', the closed form for the realized fractions -- an
identity, not an approximation, so the tolerance is numerical precision. Any
step that renormalized a realized fraction back onto the assigned t would fail
it immediately.
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.s04_generate_truth_manifest import (  # noqa: E402
    inject_effect_direction)

TOL = 1e-6


def _vec(cell):
    x = np.asarray(json.loads(cell), dtype=float)
    if not np.isfinite(x).all():
        raise ValueError(f"non-finite values in a stored vector: {cell[:80]}")
    return x


def _worse(current, candidate):
    """max() keeps the finite side when compared against nan, so a nan deviation
    would leave a running maximum looking clean. Fail loudly instead."""
    if not math.isfinite(candidate):
        raise ValueError("non-finite deviation encountered")
    return max(current, candidate)


def _covers(cell):
    return np.array([bool(d["covers_het_snv"]) for d in json.loads(cell)])


def _ids(cell):
    return [d["id"] for d in json.loads(cell)]


def check(manifest):
    """Return (results, diagnostics). results: list of (id, ok, message).

    REFUSES a natural-arm manifest instead of grading it. Fourteen of these
    checks compare an F row against a P row; given a manifest whose only arm is
    R, every one of them would compare an empty frame against an empty frame and
    report equal. The tool would print fourteen greens having examined nothing --
    the exact shape 老板 warned about when she asked for the knob: 一个永远不红
    的检查等于没有. A check that cannot apply must say so, not pass
    (zhanggui 2026-08-30, trap 2).
    """
    out, diag = [], {}
    arms = set(manifest["panel"].unique())
    if arms != {"F", "P"}:
        raise ValueError(
            f"this tool grades the PAIRED arms and the manifest carries "
            f"{sorted(arms)}. Fourteen of its checks are F-vs-P comparisons, "
            f"which on a single-arm manifest compare nothing to nothing and "
            f"come out green. The natural arm needs its own acceptance checks "
            f"-- it does not get to inherit these by having them pass vacuously.")
    f = manifest[manifest.panel == "F"].set_index("gene_id").sort_index()
    p = manifest[manifest.panel == "P"].set_index("gene_id").sort_index()

    ok = set(f.index) == set(p.index) and len(f) == len(p)
    out.append((1, ok, f"gene sets equal: |F|={len(f)} |P|={len(p)} "
                       f"|F∩P|={len(set(f.index) & set(p.index))}"))
    if not ok:
        return out, diag
    shared = ["n_g_real", "assigned_e", "s_g", "rho_g", "t_assigned",
              "stratum_snv", "stratum_depth"]
    # Everything indexed by ISOFORM is deliberately absent: v_g, k_star,
    # delta_g. The two versions hold different isoform sets by construction, so
    # those quantities cannot match and are not required to (老板 8-29). What
    # the pairing rests on is gene identity, gene expression, and the designed
    # effect parameters -- which is what this checks.
    bad = [c for c in shared if not f[c].equals(p[c])]
    out.append((2, not bad, f"shared per-gene truth identical across versions"
                            + (f" -- MISMATCH in {bad}" if bad else "")))

    f_zero = ((f.structural_unphasable_frac_A == 0)
              & (f.structural_unphasable_frac_B == 0)).all()
    p_pos = ((p.structural_unphasable_frac_A > 0)
             & (p.structural_unphasable_frac_B > 0)).all()
    out.append((3, bool(f_zero and p_pos),
                f"F frac == 0 everywhere: {bool(f_zero)}; P frac > 0 everywhere: "
                f"{bool(p_pos)}"))

    out.append((4, None, "cell barcode sets -- S4 property, checked there"))

    n_bad = 0
    for gid in f.index:
        if _ids(f.at[gid, "isoform_set"]) != [i for i, c in
                                              zip(_ids(p.at[gid, "isoform_set"]),
                                                  _covers(p.at[gid, "isoform_set"]))
                                              if c]:
            n_bad += 1
    out.append((5, n_bad == 0, f"F isoform set == P covering isoforms: "
                               f"{len(f) - n_bad}/{len(f)} genes"))

    out.append((6, None, "read conservation -- S5 property, checked there"))

    worst7 = 0.0
    for gid in p.index:
        base = _vec(p.at[gid, "p_g"])
        cov = _covers(p.at[gid, "isoform_set"])
        worst7 = _worse(worst7, abs(base[~cov].sum()
                                    - float(p.at[gid, "t_assigned"])))
    out.append((7, worst7 < TOL,
                f"baseline unphasable mass == assigned t (max dev {worst7:.2e})"))

    worst8 = 0.0
    for gid in f.index:
        fp = _vec(f.at[gid, "p_g"])
        pb = _vec(p.at[gid, "p_g"])
        cov = _covers(p.at[gid, "isoform_set"])
        worst8 = _worse(worst8,
                        float(np.abs(fp - pb[cov] / pb[cov].sum()).max()))
    out.append((8, worst8 < TOL,
                f"F baseline == P baseline renormalized on covering isoforms "
                f"(max dev {worst8:.2e})"))

    out.append((9, None, "retired by design (frac_A == frac_B == t would erase "
                         "the cross-block movement the panel tests for)"))

    out.append((10, None, "retired: the mean identity (frac_A+frac_B)/2 == t "
                          "does not hold under a multiplicative log-space "
                          "effect, and blamed a truncation that cannot occur"))

    # 10' -- the closed form. frac_h is fully determined by the baseline, the
    # anchored direction and delta; recomputing it from those and comparing to
    # what the manifest stored is an identity, so the tolerance is float noise.
    worst10p = 0.0
    for _, r in manifest.iterrows():
        base, v, d = _vec(r.p_g), _vec(r.v_g), float(r.delta_g)
        cov = _covers(r.isoform_set)
        for sign, stored in ((+1.0, r.structural_unphasable_frac_A),
                             (-1.0, r.structural_unphasable_frac_B)):
            w = base * np.exp(sign * d / 2.0 * v)
            worst10p = _worse(worst10p, abs(float((w / w.sum())[~cov].sum())
                                            - float(stored)))
    out.append(("10'", worst10p < 1e-7,
                f"realized unphasable fractions match the closed form "
                f"(max dev {worst10p:.2e})"))

    bad11 = []
    for _, r in manifest.iterrows():
        v, cov = _vec(r.v_g), _covers(r.isoform_set)
        if np.ptp(v[cov]) <= 0 or (r.panel == "P" and np.ptp(v[~cov]) <= 0) \
                or len(np.unique(v)) != v.size:
            bad11.append((r.gene_id, r.panel))
    out.append((11, not bad11,
                f"direction non-degenerate in both blocks, all components "
                f"distinct: {len(manifest) - len(bad11)}/{len(manifest)} rows"
                + (f" -- first offender {bad11[0]}" if bad11 else "")))

    need = ["v_g", "e_g_ph", "k_star_covers_het_snv"]
    miss = [c for c in need if c not in manifest.columns
            or manifest[c].isna().any()]
    out.append((12, not miss, f"truth columns present and non-null: {need}"
                              + (f" -- missing/null {miss}" if miss else "")))

    # 13: the exact null. A run with the effect switched off must reproduce the
    # baseline exactly; if any perturbation leaks in, the false-positive
    # denominator built on that run is not a null denominator. Checked here on
    # the zero-effect tier; the dnull RUN is s04's to check the same way.
    # 14: the equation the whole artifact is defined by. Nothing above checks
    # it -- 10' recomputes the aggregate unphasable fraction, which is a
    # different quantity -- so a haplotype pair that realizes the wrong effect
    # would pass every other check while looking entirely reasonable. Since
    # every downstream accuracy number is scored against this, it has to be
    # verified where it is stored, not only where it is computed.
    worst14 = 0.0
    for _, r in manifest.iterrows():
        a, b = _vec(r.p_hapA), _vec(r.p_hapB)
        ids = _ids(r.isoform_set)
        # .index() takes the first match, so a repeated isoform id would send
        # this check to a different component than the one k_star names -- and
        # nothing upstream enforces uniqueness within a gene.
        if len(set(ids)) != len(ids):
            raise ValueError(f"{r.gene_id}/{r.panel}: repeated isoform id in "
                             f"isoform_set, k_star cannot be resolved")
        k = ids.index(r.k_star)
        worst14 = _worse(worst14, abs(math.log2(a[k] / b[k])
                                      - float(r.assigned_e)))
    out.append((14, worst14 < 1e-6,
                f"log2(p_hapA[k*]/p_hapB[k*]) == assigned_e as stored "
                f"(max dev {worst14:.2e})"))

    z = manifest[manifest.assigned_e == 0]
    zp = z[z.panel == "P"]
    ok13 = bool(len(z) == 0 or (
        np.allclose(zp.structural_unphasable_frac_A, zp.t_assigned, atol=1e-8)
        and np.allclose(zp.structural_unphasable_frac_B, zp.t_assigned, atol=1e-8)
        and (z.delta_g == 0).all()))
    out.append((13, ok13, f"zero-effect genes are an exact null "
                          f"(delta == 0, frac_A == frac_B == t): n={len(z)}"))

    dev = ((p.structural_unphasable_frac_A + p.structural_unphasable_frac_B) / 2
           - p.t_assigned)
    diag["mean_frac_minus_t"] = dict(
        mean=float(dev.mean()), max_abs=float(dev.abs().max()),
        frac_over_0p01=float((dev.abs() > 0.01).mean()))
    diag["k_star_uncovered_share"] = float(1 - p.k_star_covers_het_snv.mean())
    if len(p) >= 20:
        bins = pd.cut(p.t_assigned, [0.1, 0.3, 0.5, 0.7, 0.9],
                      include_lowest=True)
        diag["k_star_uncovered_by_t"] = (
            1 - p.groupby(bins, observed=True).k_star_covers_het_snv.mean()
        ).round(3).to_dict()
    return out, diag


# Which of the paired checks survive the arm being switched off, and which do
# not. yuyu 2026-08-30: 「旋钮关掉之后，挂在它上面的检查会静默不跑」-- a capability
# that is turned off takes its checks with it, and nothing announces the loss.
# So the natural arm gets the checks that still apply, and the rest are PRINTED
# as NOT EVALUATED with the reason. Not silence, and not a green either: a run
# whose report reads all-PASS because eight checks never executed is exactly
# F9.6d (a job that did not run does not report that it did not run).
_PAIRED_ONLY = {
    1: "compares the F and P gene sets",
    2: "compares shared truth across the two versions",
    3: "asserts F's realized unphasable fraction is 0 and P's is positive",
    5: "asserts F's isoform set equals P's covering isoforms",
    7: "compares the covering block between the versions",
    8: "compares F's composition against P's baseline restricted to covering",
}
# 10' was in this list and should not have been. It recomputes the realized
# unphasable fractions from p_g, v_g and delta -- none of which is a paired
# quantity -- and never touches t at all; I classified it from its NAME
# ("unphasable mass", which sounds like t) instead of from what it computes
# (Codex 2026-08-30). Corrupting frac_A/B on an R manifest passed every other
# natural check; this one catches it unchanged.


def check_natural(manifest, counts=None):
    """The arm-agnostic subset, plus an explicit list of what was NOT checked.

    Every check here holds for any single-arm manifest -- they are about a row
    being internally consistent, not about two rows agreeing. #14 in particular
    is the equation the artifact is defined by, and it applies unchanged.

    `counts` is {(gene_id, isoform_id): count} from the isoform counts file. It
    is what makes #R1 able to fail: without an independent source, "p_g is the
    real composition" can only be checked against another field the same line
    wrote, and a check that cannot fail is not a check.
    """
    arms = set(manifest["panel"].unique())
    if arms != {"R"}:
        raise ValueError(f"expected the natural arm, got {sorted(arms)}")
    out, diag = [], {}

    bad11 = []
    for _, r in manifest.iterrows():
        v = _vec(r.v_g)
        # no per-block clause: the natural arm does not hide a block, so the
        # requirement that each block vary internally is not one it makes
        if len(np.unique(v)) != v.size or np.ptp(v) <= 0:
            bad11.append(r.gene_id)
    out.append((11, not bad11,
                f"direction all-distinct and non-constant: "
                f"{len(manifest) - len(bad11)}/{len(manifest)} rows"
                + (f" -- first offender {bad11[0]}" if bad11 else "")))

    # e_g_ph is NaN BY DESIGN for a gene no expressed isoform gives a marker to,
    # so it is checked where it is defined and counted where it is not. Demanding
    # non-null everywhere would fail on the genes the natural arm exists to
    # include; not mentioning them would hide how many cannot be scored.
    need = ["v_g", "k_star_covers_het_snv"]
    miss = [c for c in need if c not in manifest.columns
            or manifest[c].isna().any()]
    # ROW BY ROW, not two totals. Comparing counts passes a manifest that puts
    # the NaN on the wrong gene -- a finite e_g_ph on a gene that has no marker
    # to compute it from, and a NaN on one that does (Codex 2026-08-30). Also
    # requires the defined values to be FINITE: inf is not null and would slip
    # through an isna() check.
    bad12 = []
    for _, r in manifest.iterrows():
        has_marker = any(d["covers_het_snv"] for d in json.loads(r.isoform_set))
        val = float(r.e_g_ph)
        if has_marker and not np.isfinite(val):
            bad12.append((r.gene_id, "has a marker but e_g_ph is not finite"))
        elif not has_marker and not np.isnan(val):
            bad12.append((r.gene_id, "no marker-bearing isoform but e_g_ph is set"))
    unphasable = sum(1 for cell in manifest["isoform_set"]
                     if not any(d["covers_het_snv"] for d in json.loads(cell)))
    ok12 = (not miss) and not bad12
    out.append((12, ok12,
                f"truth columns non-null {need}; e_g_ph finite exactly where a "
                f"marker exists ({unphasable} gene(s) legitimately null)"
                + (f" -- missing/null {miss}" if miss else "")
                + (f" -- first offender {bad12[0]}" if bad12 else "")))

    worst14 = 0.0
    for _, r in manifest.iterrows():
        a, b = _vec(r.p_hapA), _vec(r.p_hapB)
        ids = _ids(r.isoform_set)
        if len(set(ids)) != len(ids):
            raise ValueError(f"{r.gene_id}: repeated isoform id in isoform_set")
        k = ids.index(r.k_star)
        worst14 = _worse(worst14, abs(math.log2(a[k] / b[k])
                                      - float(r.assigned_e)))
    out.append((14, worst14 < 1e-6,
                f"log2(p_hapA[k*]/p_hapB[k*]) == assigned_e as stored "
                f"(max dev {worst14:.2e})"))

    # Both haplotypes must equal the BASELINE, not merely each other. Two
    # identical but arbitrary vectors satisfy "no difference between haplotypes"
    # and #14 sees a zero log ratio, so a null run could carry a composition
    # that is not the baseline at all and every check would pass
    # (Codex 2026-08-30).
    z = manifest[manifest.assigned_e == 0]
    ok13 = bool(len(z) == 0 or ((z.delta_g == 0).all() and all(
        np.allclose(_vec(r.p_hapA), _vec(r.p_g), atol=1e-12)
        and np.allclose(_vec(r.p_hapB), _vec(r.p_g), atol=1e-12)
        for _, r in z.iterrows())))
    out.append((13, ok13, f"zero-effect genes are an exact null "
                          f"(delta == 0 and both haplotypes == the baseline): "
                          f"n={len(z)}"))

    # 10' applies here unchanged -- see the note on _PAIRED_ONLY.
    worst10p = 0.0
    for _, r in manifest.iterrows():
        base, v, d = _vec(r.p_g), _vec(r.v_g), float(r.delta_g)
        cov = _covers(r.isoform_set)
        for sign, stored in ((+1.0, r.structural_unphasable_frac_A),
                             (-1.0, r.structural_unphasable_frac_B)):
            w = base * np.exp(sign * d / 2.0 * v)
            worst10p = _worse(worst10p, abs(float((w / w.sum())[~cov].sum())
                                            - float(stored)))
    out.append(("10'", worst10p < 1e-7,
                f"realized unphasable fractions match the closed form "
                f"(max dev {worst10p:.2e})"))

    # R1: the property this arm IS -- the baseline is the REAL composition,
    # untouched. It needs an INDEPENDENT source, and that is the whole point:
    # the first version compared p_g against isoform_set[*].p, and s03 writes
    # both from the same variable one line apart, so it could not fail. Apply
    # block_scale to R by accident and both copies carry the scaled vector, the
    # sum is still 1, and the check reports green (Codex 2026-08-30 -- this is
    # F9.6b in my own tool, the shape I have caught three times this week).
    if counts is None:
        out.append(("R1", None,
                    "p_g is the real composition: NOT EVALUATED -- needs the "
                    "isoform counts (--isoform-counts). Comparing p_g against "
                    "isoform_set inside the manifest compares two copies of one "
                    "variable and can never fail"))
    else:
        worstR = 0.0
        n_seen = 0
        for _, r in manifest.iterrows():
            ids = _ids(r.isoform_set)
            c = np.array([counts.get((r.gene_id, i), np.nan) for i in ids],
                         dtype=float)
            if not np.isfinite(c).all():
                raise ValueError(
                    f"{r.gene_id}: isoform(s) absent from the counts file, so "
                    f"the manifest and the counts are not the same batch; a "
                    f"comparison between them would be meaningless, not lenient")
            worstR = _worse(worstR,
                            float(np.abs(c / c.sum() - _vec(r.p_g)).max()))
            n_seen += 1
        out.append(("R1", worstR < 1e-9,
                    f"p_g equals the real counts renormalized, over {n_seen} "
                    f"genes, from an independent file (max dev {worstR:.2e})"))

    diag["not_evaluated"] = {str(k): v for k, v in _PAIRED_ONLY.items()}
    diag["unphasable_at_any_read_length"] = unphasable
    return out, diag


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--isoform-counts", default=None,
                    help="the counts file s03 read. Natural arm only, and "
                         "without it check R1 reports NOT EVALUATED rather "
                         "than comparing the manifest against itself")
    a = ap.parse_args(argv)
    m = pd.read_csv(a.manifest)
    arms = set(m["panel"].unique())
    natural = arms == {"R"}
    print(f"  manifest arms: {sorted(arms)} -> "
          f"{'natural' if natural else 'paired'} check set")
    counts = None
    if a.isoform_counts:
        c = pd.read_csv(a.isoform_counts)
        counts = {(r.gene_id, r.isoform_id): float(r.count)
                  for r in c.itertuples(index=False)}
    results, diag = (check_natural(m, counts) if natural else check(m))
    failed = 0
    for cid, ok, msg in results:
        tag = "SKIP" if ok is None else ("PASS" if ok else "FAIL")
        failed += (ok is False)
        print(f"  [{tag}] #{str(cid):<3} {msg}")
    if natural:
        # Printed, always, above the diagnostics: the danger of a knob is that
        # switching it off removes checks without removing the all-PASS line.
        print("\n  NOT EVALUATED (these check the paired construction, which "
              "this arm does not build):")
        for cid, why in _PAIRED_ONLY.items():
            print(f"    #{cid}: {why}")
    print("\n  diagnostics (not pass/fail):")
    for k, v in diag.items():
        print(f"    {k}: {v}")
    if failed:
        print(f"\n{failed} check(s) FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
