"""⛔ The ASE arm's S4 output must not move — a golden-hash pin.

老板 2026-09-02 (verbatim): 「不是改代码。是新加 astu arm，之前的 sim 是 ase arm。
别弄丢了。」 掌柜 the same day asked for the automatic form of it: 「改完之后，用原
命令重跑 ASE 臂必须得到和以前一样的东西 —— 这是发车前的 A 类判据之一，请写成能自动
判的。」

The hashes below were taken from the ASE arm at commit 4b461350, BEFORE any of
the ASTU-arm work, by running S4 on the fixture this file rebuilds. They pin the
CONTENT of every artifact S4 writes.

⚠️ Content, not the file bytes, for the .csv.gz outputs: gzip stores an mtime in
its header, so two runs of identical data hash differently as files. Hashing the
file would fail every time and teach the next person to ignore this test.

⛔ If this fails, the ASE arm changed. Do not update the hashes to make it pass:
the hash is the record of what the delivered ASE runs were built from, and a run
that no longer reproduces them is the thing this test exists to report.
"""
import hashlib
import json
import os

import pandas as pd
import pytest
import yaml

from simulation.common.io import read_table
from simulation.s04_generate_truth_manifest import (inject_effect_logit,
                                                     main as s04_main)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CFG_PATH = os.path.join(ROOT, "simulation", "sim_config.yaml")

# commit 4b461350, 2026-09-02, simulation/s04_generate_truth_manifest.py
# Plain-CSV artifacts: hash of the file bytes.
GOLDEN_CSV = {
    "cell_manifest_a10.csv": "21558b93519c4448d862b6ed961911ef",
    "cell_manifest_a30.csv": "31c014a5216ddf95ed07ded0b831b235",
    "cell_manifest_a50.csv": "0cd18d26a1753f0c6209314f161964ac",
    "cell_manifest_dnull.csv": "d0220792f823e250e53e5ed347c4d807",
    "gene_manifest_final.csv": "f9e480e4cd14ffdc8c4b4835ddb3d13b",
    "truth_gene_run_parameter.csv": "f931fd4029944938896b540b9cc6ee81",
}
# Molecule manifests: hash of the TABLE, re-serialized canonically, because
# write_table picks parquet or csv.gz by what is installed. Hashing the file
# would make the pin environment-dependent -- and the first version of this test
# handled that by SKIPPING when the .csv.gz was absent, i.e. it reported green
# having checked nothing on any machine with pyarrow (snow 2026-09-02).
GOLDEN_TABLE = {
    "molecule_manifest_a10": "30fb9125fd73ec8c12bb0d5c28acc98f",
    "molecule_manifest_a30": "447ef392573e04d464b519104088ee0e",
    "molecule_manifest_a50": "37edf010789539288ee5fc68cf82fcdb",
    "molecule_manifest_dnull": "0d29fb0a27436b7acef0dc1c4c6b0420",
}


def _file_md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def _table_md5(out, stem):
    """Hash the molecule manifest's CONTENT, whichever container it landed in.

    ⛔ A missing artifact raises rather than skipping: the file not being there
    is itself a change to the ASE arm, which is the one thing this test exists
    to report. read_table already accepts either physical name and raises
    FileNotFoundError when neither exists.
    """
    df = read_table(os.path.join(out, stem + ".parquet"))
    return hashlib.md5(df.to_csv(index=False).encode("utf-8")).hexdigest()


def _build_ase_arm(out):
    cfg_raw = yaml.safe_load(open(CFG_PATH))
    cfg_raw["cells"]["n_per_run"] = 20
    cfg_raw["depth"]["scaling_target_reads_per_cell"] = 30
    cfg_path = os.path.join(out, "cfg.yaml")
    yaml.safe_dump(cfg_raw, open(cfg_path, "w"))
    p_A, p_B, delta = inject_effect_logit([0.6, 0.4], 0.25)

    def _row(panel):
        return dict(
            gene_id="G1", panel=panel, stratum_snv="1", stratum_depth="mid",
            K_g=2,
            isoform_set=json.dumps([{"id": "t1", "covers_het_snv": 1, "p": 0.6},
                                    {"id": "t2", "covers_het_snv": 1, "p": 0.4}]),
            p_g=json.dumps([0.6, 0.4]), assigned_e=0.25, s_g=1, delta_g=delta,
            p_hapA=json.dumps(list(p_A)), p_hapB=json.dumps(list(p_B)),
            rho_g=0.02, t_assigned=0.4, v_g=json.dumps([1.0, -0.3]),
            v_shared=json.dumps([0.2, -0.3]), e_g_ph=0.25, k_star="t1",
            k_star_covers_het_snv=1, structural_unphasable_frac_A=0.0,
            structural_unphasable_frac_B=0.0, n_g_real=400.0, n_g_sim=None)

    gm_path = os.path.join(out, "gm.csv")
    pd.DataFrame([_row("F"), _row("P")]).to_csv(gm_path, index=False)
    s04_main(["--config", cfg_path, "--gene-map", gm_path, "--out-dir", out])


def _compare_against_golden(out):
    """The comparison, separated from the build so the guard-on-the-guard below
    can point it at a directory it damaged on purpose."""
    golden, got = dict(GOLDEN_CSV), {}
    for name in GOLDEN_CSV:
        path = os.path.join(out, name)
        # ⛔ assert, never skip: a missing artifact IS a change to the ASE arm.
        assert os.path.exists(path), f"⛔ {name} was not produced at all"
        got[name] = _file_md5(path)
    for stem, want in GOLDEN_TABLE.items():
        golden[stem] = want
        got[stem] = _table_md5(out, stem)
    changed = {k: (golden[k], got[k]) for k in golden if golden[k] != got[k]}
    assert not changed, (
        "⛔ the ASE arm's S4 output changed — 老板 2026-09-02: 「之前的 sim 是 ase "
        f"arm。别弄丢了。」\nchanged (golden, now): {changed}")


def test_the_ase_arm_s4_output_is_unchanged(tmp_path):
    out = str(tmp_path)
    _build_ase_arm(out)
    _compare_against_golden(out)


def test_this_test_cannot_pass_by_skipping(tmp_path):
    """The guard on the guard. The first version of the pin called pytest.skip
    when an artifact was absent, so on any machine with a parquet engine it
    reported green having compared nothing (snow 2026-09-02). This asserts the
    behaviour that replaced it: a missing artifact FAILS.

    ⭐ The rule it enforces is one xiaoxiong wrote for himself that same morning
    and then broke here: a criterion's PROSE and its EXECUTABLE part must be the
    same thing. The old comment said "a missing file here is a real change" --
    while the code below it skipped.
    """
    out = str(tmp_path)
    _build_ase_arm(out)
    os.remove(os.path.join(out, "gene_manifest_final.csv"))
    with pytest.raises(AssertionError, match="was not produced at all"):
        _compare_against_golden(out)
    # and the same for a molecule manifest, whichever container it landed in
    _build_ase_arm(out)
    for ext in (".parquet", ".csv.gz"):
        f = os.path.join(out, "molecule_manifest_a50" + ext)
        if os.path.exists(f):
            os.remove(f)
    with pytest.raises(FileNotFoundError):
        _compare_against_golden(out)


def test_the_ase_arm_emits_exactly_its_four_runs(tmp_path):
    """A new run leaking into the ASE arm would add rows to
    truth_gene_run_parameter.csv — a changed product, even if every existing row
    were identical."""
    out = str(tmp_path)
    _build_ase_arm(out)
    gr = pd.read_csv(os.path.join(out, "truth_gene_run_parameter.csv"))
    assert set(gr["run"]) == {"a10", "a30", "a50", "dnull"}
    # and no ASTU-arm column may appear on an ASE-arm row
    assert not [c for c in gr.columns if c.startswith("astu_")]
