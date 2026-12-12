"""ACTV pre-registration tables (contract §6) — pure DESIGN view, written
BEFORE anything runs; the finished runs are compared back against it (I-E12:
per group × per mode, |measured − exp_power| <= 0.05).

    python -m simulation.tools.actv_prereg \
        --config   simulation/sim_config_actv.yaml \
        --gene-map research/transfers/natural_v1_yuyu/gene_manifest_final.csv \
        --roster   simulation/rosters/cell_type_roster.csv \
        --cells    <cell_manifest_dnull.csv> \
        --out-dir  revision/results/actv_sim \
        --date     YYYY-MM-DD

Outputs (both with '#' provenance headers — read them with comment='#'):
    PREREG_truth_{date}.csv        one row = run x gene (⛔ no observed columns)
    PREREG_equiv_curve_perct_{date}.csv
        the ASTU-e <-> ASE-delta exchange rate RE-SOLVED at per-CT depth
        (I-E22 eats only this file; ⛔ never re-solve at eval time — a ruler
        forged in the same furnace as the data is the August disease)

Machinery: hap_props / solve_delta / merge_rare / power are IMPORTED from
revision/results/sim_eval/code/astu_level_solve.py — the ratified provenance
of the tiers (⛔ never re-spelled here; one 口径, one home). The chi-square
noncentrality generalizes to unequal hap depths (the ACTV runs hold ASE at
alpha=0.3, so hapA/hapB read counts differ):

    lambda = (nA*nB/(nA+nB)) * sum_i (a_i - b_i)^2 / pbar_i,
    pbar = (nA*a + nB*b)/(nA+nB),  df = k_merged - 1

which at nA == nB == d/2 reduces EXACTLY to the machine's
(d/4)*sum (a-b)^2 / ((a+b)/2) — pinned by a test. Recipes come from the
config via load_config (⛔ never hand-copied); directions from
draw_astu_signs with the arms' shared seed path.

Exact per-CT depths (❄️ thorn 2, contract §6): the ACTV runs REUSE dnull's
cells, so each CT's expected depth is an identity, not an approximation —
n_ct_exact = n_g_sim x (sum of ell_c over that CT's cells / sum over all).
"""
import argparse
import hashlib
import importlib.util
import os
import subprocess
import sys

import numpy as np
import pandas as pd

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, _REPO)
from simulation.common.config import ACTV_ARM_RUNS, load_config  # noqa: E402
from simulation.s04_generate_truth_manifest import draw_astu_signs  # noqa: E402

_SOLVE_PATH = os.path.join(_REPO, "revision", "results", "sim_eval", "code",
                           "astu_level_solve.py")


def load_solver():
    """The §四 machine, file-loaded (that directory is not a package)."""
    spec = importlib.util.spec_from_file_location("astu_level_solve", _SOLVE_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def general_lambda_df(a, b, n_A, n_B):
    """2 x k chi-square noncentrality at UNEQUAL hap depths; reduces to the
    machine's astu_lambda_df at n_A == n_B (see module docstring)."""
    if n_A <= 0 or n_B <= 0:
        return 0.0, len(a) - 1
    pbar = (n_A * a + n_B * b) / (n_A + n_B)
    m = pbar > 0
    lam = (n_A * n_B / (n_A + n_B)) * float(
        np.sum((a[m] - b[m]) ** 2 / pbar[m]))
    return lam, len(a) - 1


def ct_depth_shares(roster_path, cells_path, labels):
    """Exact ell_c share per CT. The cells file must BE dnull's manifest and
    the roster must cover it exactly (the same I-A1 stance as s04)."""
    roster = pd.read_csv(roster_path)
    cells = pd.read_csv(cells_path)
    if "run" in cells.columns and not (cells["run"] == "dnull").all():
        raise SystemExit(f"⛔ {cells_path} carries run(s) "
                         f"{sorted(cells['run'].unique())}, expected 'dnull'")
    if not {"Cell", "CellType"} <= set(roster.columns):
        raise SystemExit(f"⛔ roster lacks Cell/CellType columns (got "
                         f"{list(roster.columns)}) — stale pre-2026-09-07 "
                         f"spelling; the roster carries the pipeline's names")
    for name, df, col in (("roster", roster, "Cell"),
                          ("cell manifest", cells, "cell_barcode")):
        if not df[col].is_unique:
            # set equality is blind to duplicates, and a duplicated barcode
            # multiplies its ell_c through the merge — silently wrong depth
            # shares (Codex 2026-09-06)
            raise SystemExit(f"⛔ {name} has duplicate barcodes")
    if set(roster["Cell"]) != set(cells["cell_barcode"]):
        raise SystemExit("⛔ roster and cell manifest disagree on the cell "
                         "set — wrong file on one side (I-A1)")
    merged = cells.merge(roster, left_on="cell_barcode", right_on="Cell")
    total = float(merged["ell_c"].sum())
    shares = {L: float(merged.loc[merged["CellType"] == L, "ell_c"].sum())
              / total for L in labels}
    return shares


def load_genes(mod, gene_map_path):
    """Per-gene (p, v, k*, depth) exactly the way the machine loads them."""
    import json
    g = pd.read_csv(gene_map_path)
    rows = []
    for _, r in g.iterrows():
        p = np.array(json.loads(r.p_g), float)
        v = np.array(json.loads(r.v_g), float)
        ks = int(np.argmax(p))
        if abs(v[ks] - 1.0) > 1e-9:
            raise SystemExit(f"⛔ {r.gene_id}: v_g[argmax p_g] = {v[ks]} != 1")
        rows.append(dict(gene_id=r.gene_id, p=p, v=v, ks=ks,
                         d=float(r.n_g_sim)))
    return rows


def _suffix_of(labels):
    """Column suffixes: contract §6 spells ct1/ct2; map each roster label by
    lowercasing and refuse anything that doesn't land on exactly {ct1, ct2} —
    ⛔ never by position (the index-vs-label fork)."""
    m = {L: L.lower() for L in labels}
    if sorted(m.values()) != ["ct1", "ct2"]:
        raise SystemExit(f"⛔ roster labels {labels} do not map onto the "
                         f"contract's ct1/ct2 column suffixes")
    return m


def ase_power(mod, depth, alpha):
    return mod.power(depth * (2.0 * alpha - 1.0) ** 2, 1)


def signed_hap_vectors(mod, gene, delta, eff_sign):
    """(p_A, p_B) realizing a SIGNED effective e: solve at |e|, swap when the
    effective sign is negative. ⚠️ eff_sign is sign(s_g x e_recipe) — the
    recipe carries its own sign (flip-ASTU's CT2 is −tier) and the first
    draft swapped on s_g alone, flipping CT2's truth the wrong way (caught
    by test_signs_come_from_the_shared_direction_draw)."""
    if delta == 0.0:
        return gene["p"], gene["p"]
    a, b = mod.hap_props(gene["p"], gene["v"], delta)
    return (b, a) if eff_sign < 0 else (a, b)


def astu_power_at(mod, gene, delta, eff_sign, alpha, depth):
    """God ASTU power for one gene under (delta, effective sign, alpha, depth)."""
    a, b = signed_hap_vectors(mod, gene, delta, eff_sign)
    am, bm = mod.merge_rare(a, b, "either", gene["p"])
    lam, df = general_lambda_df(am, bm, alpha * depth, (1 - alpha) * depth)
    return mod.power(lam, df)


def build_prereg(mod, cfg, genes, shares, labels):
    signs = draw_astu_signs([g["gene_id"] for g in genes],
                            int(cfg["meta"]["master_seed"]))
    suf = _suffix_of(labels)
    rows = []
    for run in sorted(ACTV_ARM_RUNS):
        rc = cfg["runs"][run]
        alpha = {L: float(rc["alpha_A_by_ct"][L]) for L in labels}
        e_rec = {L: float(rc["astu_e_by_ct"][L]) for L in labels}
        for g in genes:
            s = signs[g["gene_id"]]
            row = {"run": run, "gene_id": g["gene_id"], "n_g_sim": g["d"]}
            d_ct = {L: g["d"] * shares[L] for L in labels}
            delta_astu, delta_ct, eff_sign = {}, {}, {}
            for L in labels:
                row[f"n_{suf[L]}_exact"] = d_ct[L]
                row[f"truth_alpha_{suf[L]}"] = alpha[L]
                row[f"truth_delta_ase_{suf[L]}"] = 2.0 * alpha[L] - 1.0
                e_eff = 0.0 if e_rec[L] == 0.0 else s * e_rec[L]
                row[f"truth_e_{suf[L]}"] = e_eff
                eff_sign[L] = 1.0 if e_eff >= 0 else -1.0
                delta_ct[L] = mod.solve_delta(g["p"], g["v"], g["ks"],
                                              abs(e_rec[L]))
                a, b = signed_hap_vectors(mod, g, delta_ct[L], eff_sign[L])
                delta_astu[L] = float(a[g["ks"]] - b[g["ks"]])
                row[f"truth_delta_astu_{suf[L]}"] = delta_astu[L]
            # 极差 across CTs, per axis (design §一-9: nonnegative range;
            # the direction lives in the signed per-CT columns)
            d_ase = [2.0 * alpha[L] - 1.0 for L in labels]
            row["truth_actv_ase"] = max(d_ase) - min(d_ase)
            row["truth_actv_astu"] = (max(delta_astu.values())
                                      - min(delta_astu.values()))
            # expected detection, chi-square machine, each mode at ITS depth
            share_tot = sum(shares[L] for L in labels)
            alpha_bulk = sum(shares[L] * alpha[L] for L in labels) / share_tot
            row["exp_power_ase_bulk"] = ase_power(mod, g["d"], alpha_bulk)
            for L in labels:
                pw = ase_power(mod, d_ct[L], alpha[L])
                row[f"exp_power_ase_{suf[L]}"] = pw
                row[f"exp_power_ase_single_{suf[L]}"] = pw
            # bulk ASTU: the two CTs' hap pools mix weighted by their hap
            # read masses; merge + general lambda on the mixture
            hapA_mass, hapB_mass = {}, {}
            vec = {}
            for L in labels:
                vec[L] = signed_hap_vectors(mod, g, delta_ct[L], eff_sign[L])
                hapA_mass[L] = alpha[L] * d_ct[L]
                hapB_mass[L] = (1 - alpha[L]) * d_ct[L]
            nA = sum(hapA_mass.values())
            nB = sum(hapB_mass.values())
            a_bulk = sum(hapA_mass[L] * vec[L][0] for L in labels) / nA
            b_bulk = sum(hapB_mass[L] * vec[L][1] for L in labels) / nB
            am, bm = mod.merge_rare(a_bulk, b_bulk, "either", g["p"])
            lam, df = general_lambda_df(am, bm, nA, nB)
            row["exp_power_astu_bulk"] = mod.power(lam, df)
            for L in labels:
                pw = astu_power_at(mod, g, delta_ct[L], eff_sign[L],
                                   alpha[L], d_ct[L])
                row[f"exp_power_astu_{suf[L]}"] = pw
                row[f"exp_power_astu_single_{suf[L]}"] = pw
            rows.append(row)
    return pd.DataFrame(rows)


def astu_axis_alpha_bg(cfg, labels):
    """The ASE background alpha the ASTU-axis measurements live under, read
    from the config (❄️ review 🔴: ⛔ never hard-coded): the runs whose e
    recipe VARIES across cell types are where ASTU-ACTV is measured; their
    alpha must be one constant value — across CTs and across runs — or the
    curve has no single regime to price and we refuse."""
    vals = set()
    for r in ACTV_ARM_RUNS:
        rc = cfg["runs"][r]
        e_vals = {float(v) for v in rc["astu_e_by_ct"].values()}
        if len(e_vals) > 1:                       # e varies by CT: ASTU axis
            vals |= {float(rc["alpha_A_by_ct"][L]) for L in labels}
    if len(vals) != 1:
        raise SystemExit(f"⛔ the ASTU-axis runs carry alphas {sorted(vals)} "
                         f"— the equivalence curve needs ONE background "
                         f"alpha; the design holds it constant")
    return vals.pop()


# The e grid's ceiling: the ratified tiers top out at 4.43
# (astu_level_solve.py provenance), so 8.0 is comfortable headroom for the
# curve while staying far from the merge-collapse region that made naked
# bisection misbehave at e≈40 (that script's own lesson).
E_GRID_MAX = 8.0


def build_equiv_curve(mod, genes, shares, labels, alpha_bg, e_max=E_GRID_MAX):
    """The e <-> delta_ase exchange rate re-solved at PER-CT depth: for each
    e on the grid, the mean god ASTU power over all genes at that CT's depth,
    and the ASE delta whose mean god power matches it at the same depth.

    ⚠️ The ASTU side splits hap depths by alpha_bg — the regime the ASTU-axis
    measurements actually live under (α=0.3 ⇒ 0.3d/0.7d, information factor
    0.21d, ⛔ not the 0.25d of an equal split; ~19% apart). The first draft
    solved the curve at d/2,d/2 while the power table next to it used the
    true unequal split — two regimes in one file, and the exchange rate
    priced ASTU too cheap, planting a fake "real divergence" in I-E22
    (❄️ line-by-line review 2026-09-06). alpha_bg=0.5 reproduces the old
    behaviour exactly — pinned by a test."""
    from scipy.optimize import brentq
    suf = _suffix_of(labels)
    grid = np.concatenate([np.arange(0.05, 2.0, 0.05),
                           np.arange(2.0, e_max + 0.01, 0.25)])
    rows = []
    for L in labels:
        depths = np.array([g["d"] * shares[L] for g in genes])

        def mean_ase(delta_ase):
            return float(np.nanmean([mod.power(d * delta_ase ** 2, 1)
                                     for d in depths]))
        for e in grid:
            pws = []
            for g, d in zip(genes, depths):
                delta = mod.solve_delta(g["p"], g["v"], g["ks"], float(e))
                a, b = mod.hap_props(g["p"], g["v"], delta)
                am, bm = mod.merge_rare(a, b, "either", g["p"])
                lam, df = general_lambda_df(am, bm, alpha_bg * d,
                                            (1.0 - alpha_bg) * d)
                pws.append(mod.power(lam, df))
            target = float(np.nanmean(pws))
            lo, hi = mean_ase(1e-9), mean_ase(1.0)
            if not lo < target < hi:
                equiv = np.nan          # off the invertible range — report NaN,
                                        # ⛔ never clamp to an endpoint
            else:
                equiv = float(brentq(lambda x: mean_ase(x) - target,
                                     1e-9, 1.0, xtol=1e-9))
            rows.append({"ct": L, "ct_suffix": suf[L],
                         "depth_share": shares[L], "alpha_bg": alpha_bg,
                         "e": float(e), "mean_power_astu": target,
                         "delta_ase_equiv": equiv})
    return pd.DataFrame(rows)


def _provenance_lines(args):
    try:
        r = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                           capture_output=True, text=True, cwd=_REPO)
        # a failed rev-parse returns nonzero, ⛔ not OSError — without the
        # returncode check provenance records an empty commit (Codex)
        commit = r.stdout.strip() if r.returncode == 0 and r.stdout.strip()             else "unknown"
    except OSError:
        commit = "unknown"
    md5 = hashlib.md5(open(args.gene_map, "rb").read()).hexdigest()
    return [f"# generated by simulation/tools/actv_prereg.py @ {commit}",
            f"# date: {args.date}",
            f"# gene_map: {args.gene_map} (md5 {md5})",
            f"# roster: {args.roster} · cells: {args.cells}",
            f"# machine: {_SOLVE_PATH}",
            "# design view only — ⛔ no observed columns; eval compares "
            "against this file (I-E12/I-E22), never re-solves"]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--gene-map", required=True)
    p.add_argument("--roster", required=True)
    p.add_argument("--cells", required=True,
                   help="dnull's cell manifest (for exact ell_c shares)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--date", required=True, help="YYYY-MM-DD, goes in the "
                   "file names (identity in the name)")
    args = p.parse_args(argv)
    mod = load_solver()
    cfg = load_config(args.config)
    labels = sorted(cfg["runs"][ACTV_ARM_RUNS[0]]["alpha_A_by_ct"])
    shares = ct_depth_shares(args.roster, args.cells, labels)
    genes = load_genes(mod, args.gene_map)
    prereg = build_prereg(mod, cfg, genes, shares, labels)
    curve = build_equiv_curve(mod, genes, shares, labels,
                              astu_axis_alpha_bg(cfg, labels))
    os.makedirs(args.out_dir, exist_ok=True)
    header = "\n".join(_provenance_lines(args)) + "\n"
    for name, df in ((f"PREREG_truth_{args.date}.csv", prereg),
                     (f"PREREG_equiv_curve_perct_{args.date}.csv", curve)):
        path = os.path.join(args.out_dir, name)
        with open(path + ".tmp", "w") as f:
            f.write(header)
            df.to_csv(f, index=False)
        os.replace(path + ".tmp", path)
        print(f"[prereg] {path}: {len(df)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
