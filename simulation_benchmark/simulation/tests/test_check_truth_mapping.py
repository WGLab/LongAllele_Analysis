"""The truthiso acceptance gate — both questions asked of every gate: reds on
wrong data, stays green on right data, and says so when it cannot read its own
inputs."""
import pandas as pd
import pytest

from simulation.tools.check_truth_mapping import main as gate


def _tsv(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


@pytest.fixture
def world(tmp_path):
    truth = [
        {"Read": "r:C1:A:0:0", "Isoform": "ENST_A0", "geneID": "G1", "Keep": 1},
        {"Read": "r:C2:B:1:1", "Isoform": "ENST_A1", "geneID": "G1", "Keep": 1},
        {"Read": "r:C3:A:0:2", "Isoform": "ENST_B0", "geneID": "G2", "Keep": 1},
    ]
    scotch = [
        {"Read": "r:C1:A:0:0", "Isoform": "ENST_A0", "geneID": "G1", "Keep": 1},
        {"Read": "r:C2:B:1:1", "Isoform": "ENST_A0", "geneID": "G1", "Keep": 1},
        {"Read": "r:C3:A:0:2", "Isoform": "ENST_B0", "geneID": "G2", "Keep": 0},
    ]
    mols = [
        {"molecule_id": "m0", "run": "r", "gene_id": "G1"},
        {"molecule_id": "m1", "run": "r", "gene_id": "G1"},
        {"molecule_id": "m2", "run": "r", "gene_id": "G2"},
    ]
    t, s, m = tmp_path / "t.tsv", tmp_path / "s.tsv", tmp_path / "m.csv"
    _tsv(t, truth); _tsv(s, scotch)
    pd.DataFrame(mols).to_csv(m, index=False)
    lab = tmp_path / "labels.txt"
    lab.write_text("ENST_A0\nENST_A1\nENST_B0\n")
    return tmp_path, str(t), str(s), str(m), str(lab)


def _args(t, s, m, lab, genes=None):
    a = ["--truth", t, "--scotch", s, "--molecules", m, "--run", "r",
         "--pkl-labels", lab]
    return a + (["--genes", genes] if genes else [])


def test_green_and_the_disagreement_is_reported_not_gated(world, capsys):
    """SCOTCH mis-assigns one isoform (the measurand) and drops one read to
    Keep==0 — neither may red the gate."""
    _, t, s, m, lab = world
    assert gate(_args(t, s, m, lab)) == 0
    out = capsys.readouterr().out
    assert "50.0%" in out and "never" in out and "gated" in out


def test_c1_reds_on_a_read_from_another_build(world, capsys):
    tmp, t, s, m, lab = world
    sc = pd.read_csv(s, sep="\t")
    sc.loc[0, "Read"] = "otherbuild:C9:A:0:99"
    sc.to_csv(s, sep="\t", index=False)
    assert gate(_args(t, s, m, lab)) == 1
    assert "C1 RED" in capsys.readouterr().out


def test_c2_reds_when_a_molecule_never_became_a_row(world, capsys):
    """The generator only sees the BAM — a molecule missing from the BAM is
    invisible to its own checks, so THIS gate owns that direction."""
    tmp, t, s, m, lab = world
    mols = pd.read_csv(m)
    mols.loc[len(mols)] = {"molecule_id": "m3", "run": "r", "gene_id": "G1"}
    mols.to_csv(m, index=False)
    assert gate(_args(t, s, m, lab)) == 1
    assert "C2 RED" in capsys.readouterr().out


def test_c2_scope_limits_to_the_probe_genes(world):
    """Probe fixture: the manifest covers 1000 genes, the tables three —
    out-of-scope genes must not red the count check."""
    tmp, t, s, m, lab = world
    mols = pd.read_csv(m)
    mols.loc[len(mols)] = {"molecule_id": "m9", "run": "r", "gene_id": "G999"}
    mols.to_csv(m, index=False)
    assert gate(_args(t, s, m, lab, genes="G1,G2")) == 0


def test_c3_reds_on_a_label_the_pickle_never_heard_of(world, capsys):
    tmp, t, s, m, lab = world
    open(lab, "w").write("ENST_A0\nENST_A1\n")     # ENST_B0 gone
    assert gate(_args(t, s, m, lab)) == 1
    assert "C3 RED" in capsys.readouterr().out


def test_a_missing_input_is_undecided_not_judged(world, capsys):
    tmp, t, s, m, lab = world
    assert gate(_args(t, s, str(tmp / "nope.csv"), lab)) == 5
    assert "COULD NOT DECIDE" in capsys.readouterr().out


def test_full_scope_accepts_the_engine_failed_gap(world, capsys):
    """An engine-failed molecule is a FAILED ledger row, never a read — the
    truth table correctly lacks it. With --emitted-reads the gate compares
    against what actually exists, not against intent."""
    tmp, t, s, m, lab = world
    mols = pd.read_csv(m)
    mols.loc[len(mols)] = {"molecule_id": "m3", "run": "r", "gene_id": "G1"}
    mols.to_csv(m, index=False)          # 4 requested, 3 realized
    assert gate(_args(t, s, m, lab) + ["--emitted-reads", "3"]) == 0
    assert "engine-failed" in capsys.readouterr().out


def test_full_scope_still_reds_on_a_lost_read(world, capsys):
    tmp, t, s, m, lab = world
    assert gate(_args(t, s, m, lab) + ["--emitted-reads", "4"]) == 1
    assert "ledger-emitted" in capsys.readouterr().out


def test_full_scope_reds_on_duplication_even_when_totals_look_right(world, capsys):
    """One gene duplicated, another short — totals can cancel; per-gene
    truth <= manifest must not."""
    tmp, t, s, m, lab = world
    tr = pd.read_csv(t, sep="\t")
    tr.loc[1, "geneID"] = "G2"           # G2 now 2 truth rows vs 1 molecule
    tr.to_csv(t, sep="\t", index=False)
    assert gate(_args(t, s, m, lab) + ["--emitted-reads", "3"]) == 1
    assert "duplication" in capsys.readouterr().out
