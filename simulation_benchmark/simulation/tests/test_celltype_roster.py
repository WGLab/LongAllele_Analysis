"""Contract §1 gates for the frozen ACTV roster (v2: built over dnull's real
cell set — the pure-null run reuses dnull, and all runs share ONE roster, so
the roster must map exactly those 5000 barcodes)."""
import pandas as pd
import pytest

from simulation.s03c_make_celltype_roster import (CT_LABELS, N_CELLS,
                                                  N_PER_CT, OUT, build_roster)


def test_i_r1_shape_and_uniqueness():
    df = pd.read_csv(OUT)
    assert len(df) == N_CELLS
    assert df["Cell"].is_unique
    assert dict(df["CellType"].value_counts()) == {c: N_PER_CT for c in CT_LABELS}


def test_i_r2_rebuild_from_the_same_cells_is_byte_identical():
    df = pd.read_csv(OUT)
    again = build_roster(df["Cell"])
    assert again.to_csv(index=False) == open(OUT).read()


def test_wrong_cell_count_refuses():
    with pytest.raises(SystemExit, match="5000 unique barcodes"):
        build_roster(["AAAA", "CCCC"])


def test_a_tampered_roster_refuses_overwrite(tmp_path, monkeypatch):
    import simulation.s03c_make_celltype_roster as m
    fake = tmp_path / "cell_type_roster.csv"
    fake.write_text("cell_barcode,cell_type\nAAAA,CT1\n")
    monkeypatch.setattr(m, "OUT", str(fake))
    cells = pd.read_csv(OUT)["Cell"]
    src = tmp_path / "cells.csv"
    pd.DataFrame({"cell_barcode": cells}).to_csv(src, index=False)
    assert m.main(["--cells", str(src)]) == 1
    assert "AAAA" in fake.read_text()          # untouched
