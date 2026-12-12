"""I19/I20 — both questions asked of every gate: reds on wrong data, stays
green on right data, and says so when it cannot read its own inputs."""
import os

import pandas as pd
import pytest

from simulation.tools.check_astu_seams import main as seams_main


@pytest.fixture
def world(tmp_path):
    genes = [f"ENSG{i:011d}" for i in range(20)]
    man = tmp_path / "gene_manifest_final.csv"
    pd.DataFrame({"gene_id": genes}).to_csv(man, index=False)
    return tmp_path, genes, str(man)


def _mapping(path, genes, keep_frac=0.9):
    n = len(genes) * 10
    rows = {"readname": [f"r{i}" for i in range(n)],
            # the gene column is deliberately NOT called 'gene' — the checker
            # must find it by content, since SCOTCH's header has drifted
            "gene_maybe_renamed": [genes[i % len(genes)] for i in range(n)],
            "Keep": [1 if i < n * keep_frac else 0 for i in range(n)]}
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def test_seam1_green_when_every_gene_comes_back(world, capsys):
    tmp, genes, man = world
    _mapping(tmp / "map.tsv", genes)
    assert seams_main(["seam1", "--manifest", man,
                       "--mapping", str(tmp / "map.tsv")]) == 0
    assert "keep fraction" in capsys.readouterr().out


def test_seam1_reds_when_a_manufactured_gene_never_returns(world, capsys):
    """The identity: every read was BUILT from these genes, so one missing is
    an upstream mapping loss, not sampling."""
    tmp, genes, man = world
    _mapping(tmp / "map.tsv", genes[:-1])          # one gene lost upstream
    assert seams_main(["seam1", "--manifest", man,
                       "--mapping", str(tmp / "map.tsv")]) == 1
    assert "I19 RED" in capsys.readouterr().out


def test_seam1_keep_zero_rows_do_not_count_as_recovered(world):
    """A gene present only in Keep==0 rows is NOT recovered — sc_ase consumes
    Keep==1 rows only, so counting the others would green a gene the pipeline
    will never see."""
    tmp, genes, man = world
    n = len(genes)
    df = pd.DataFrame({"g": genes, "Keep": [1] * (n - 1) + [0]})
    df.to_csv(tmp / "map.tsv", sep="\t", index=False)
    assert seams_main(["seam1", "--manifest", man,
                       "--mapping", str(tmp / "map.tsv")]) == 1


def test_seam1_says_so_when_it_cannot_find_the_gene_column(world, capsys):
    """⛔ Unrecognisable identifiers are neither pass nor fail — exit 5, the
    third state, never dressed up as either (掌柜's taxonomy)."""
    tmp, genes, man = world
    pd.DataFrame({"a": ["x", "y"], "b": [1, 2]}).to_csv(
        tmp / "map.tsv", sep="\t", index=False)
    assert seams_main(["seam1", "--manifest", man,
                       "--mapping", str(tmp / "map.tsv")]) == 5
    assert "COULD NOT DECIDE" in capsys.readouterr().out


def _em_dir(tmp, name, genes):
    d = tmp / name
    d.mkdir()
    for g in genes:
        (d / f"{g}_read_matrices.npz").write_bytes(b"x")
    return str(d)


def test_seam2_green_on_identical_sets_and_reports_counts(world, capsys):
    tmp, genes, _ = world
    dirs = [_em_dir(tmp, r, genes[:15]) for r in ("null", "mid", "high")]
    assert seams_main(["seam2", "--em-input-dirs", *dirs]) == 0
    out = capsys.readouterr().out
    assert "reported, never gated" in out       # the count is class B, always


def test_seam2_reds_when_the_effect_size_changed_who_entered_em(world, capsys):
    tmp, genes, _ = world
    a = _em_dir(tmp, "null", genes[:15])
    b = _em_dir(tmp, "high", genes[:14])         # one gene fell out
    assert seams_main(["seam2", "--em-input-dirs", a, b]) == 1
    assert "I20 RED" in capsys.readouterr().out


def test_seam2_an_empty_upstream_is_undecided_not_judged(world, capsys):
    tmp, genes, _ = world
    a = _em_dir(tmp, "null", genes[:15])
    empty = tmp / "mid"
    empty.mkdir()
    assert seams_main(["seam2", "--em-input-dirs", a, str(empty)]) == 5
    assert "COULD NOT DECIDE" in capsys.readouterr().out
