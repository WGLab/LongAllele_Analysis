"""One-time frozen cell-type roster for the ACTV sim (contract §1, v1-draft5).

The roster is built OVER dnull's real 5000 cell barcodes — forced by two of
老板's own design rulings taken together: the pure-null run is 「dnull + 花名
册」 (reuse, no new molecules), and 「所有 run 共用同一张花名册」. Since every
sim run historically draws its own disjoint barcode set, both can only hold
if the five new ACTV runs REUSE dnull's cell set and the roster maps exactly
those barcodes. (First version of this script drew fresh random barcodes —
they matched no existing run; caught before anything consumed it.)

    python -m simulation.s03c_make_celltype_roster --cells <dnull cell or
        molecule manifest (.csv/.parquet with cell_barcode column)>

⚠️ Feed the MANIFEST ITSELF, not a barcode extract: a bare-barcode file has
no `run` column, which silently skips the wrong-run refusal below (❄️ note).

Split: sorted barcodes, one frozen-seed shuffle, 2500/2500 CT1/CT2 — rerun
with the same input reproduces the committed file byte for byte (I-R2); a
differing existing file refuses overwrite (a roster change is a design
change: 老板 + a new versioned filename).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

N_CELLS = 5000
N_PER_CT = 2500
CT_LABELS = ("CT1", "CT2")
FROZEN_SEED = 20260906          # the day the design was frozen — never change
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "rosters", "cell_type_roster.csv")


def build_roster(barcodes):
    cells = sorted(set(map(str, barcodes)))
    if len(cells) != N_CELLS:
        raise SystemExit(f"⛔ expected exactly {N_CELLS} unique barcodes "
                         f"(dnull's frozen cell set), got {len(cells)} — "
                         f"wrong input file, refusing.")
    rng = np.random.default_rng(FROZEN_SEED)
    ct = np.array([CT_LABELS[0]] * N_PER_CT + [CT_LABELS[1]] * N_PER_CT)
    rng.shuffle(ct)                                     # the ONE frozen split
    # column names are the PIPELINE's (utils.py cell_type_df: Cell/CellType)
    # — 契约 §4: 「roster 列名即按管线要求出，⛔ 不做第二张表」. The first cut
    # used cell_barcode/cell_type (契约 §1's stale spelling, since corrected)
    # and 展堂's pre-flight gate stopped the launch on it (2026-09-07).
    return pd.DataFrame({"Cell": cells, "CellType": ct})


def load_barcodes(path):
    if path.endswith(".parquet"):
        df = pd.read_parquet(path)
    else:
        df = pd.read_csv(path)
    if "run" in df.columns and not (df["run"] == "dnull").all():
        # any 5000-cell file would otherwise pass the count check and mint a
        # roster over the WRONG run's cells (Codex 2026-09-06). A barcode-only
        # extract skips this — prefer handing the manifest itself.
        raise SystemExit(f"⛔ {path} carries run(s) "
                         f"{sorted(df['run'].unique())}, expected only "
                         f"'dnull' — the roster is defined over dnull's cells.")
    return df["cell_barcode"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cells", required=True,
                    help="dnull cell or molecule manifest carrying cell_barcode")
    a = ap.parse_args(argv)
    df = build_roster(load_barcodes(a.cells))
    content = df.to_csv(index=False)
    if os.path.exists(OUT):
        if open(OUT).read() == content:
            print(f"roster verified byte-identical: {OUT}")
            return 0
        print(f"⛔ {OUT} exists and DIFFERS — the roster is frozen history; "
              f"refusing to overwrite. An intentional change is a DESIGN "
              f"change: 老板's ruling plus a new versioned filename.")
        return 1
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT + ".tmp", "w") as f:
        f.write(content)
    os.replace(OUT + ".tmp", OUT)
    print(f"roster written: {OUT} ({N_CELLS} dnull cells, "
          f"{N_PER_CT}/{N_PER_CT} {'/'.join(CT_LABELS)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
