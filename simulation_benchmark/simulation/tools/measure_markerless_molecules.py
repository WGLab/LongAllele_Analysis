"""How many Panel-F molecules sit on an isoform that carries no marker at all.

    python -m simulation.tools.measure_markerless_molecules \
        --molecules <paired_v2>/molecule_manifest_<run>.parquet \
        --gene-map  <paired_v2>/gene_manifest_final.csv \
        --truth-snv <base>/truth_snv_annotated.csv \
        --exon-maps-dir <base> [--panel F]

WHY
Panel-F is built from isoforms that cover a het SNV, so every molecule it emits
should sit on an isoform with at least one marker, and its phasable rate should
be bounded only by whether reads reach those markers. It came out at 41% while
real data -- a MIXTURE of phasable and unphasable isoforms -- reached 68%. The
inequality is the wrong way round, so something upstream of read length is
removing markers (zhanggui 2026-08-30).

The specific suspect: the covering flag is decided ONCE, in S3's precompute,
against the SNV-to-transcript map built there. S5 rebuilds that map from its own
inputs at realization time. Nothing checks the two agree. If they were built
over different annotation builds -- and the transcripts were rebuilt at the v32
refresh while other material stayed on v39 -- an isoform can be flagged covering
in the manifest and carry no SNV when the reads are made. Every file involved is
individually valid; only the combination is wrong.

WHAT THIS MEASURES, and it is deliberately one number: among the molecules of
one panel, the share whose (hap, isoform) has NO SNV in the map S5 WOULD build
today. Theory says 0.

READ IT AGAINST THIS, WRITTEN BEFORE THE RUN (zhanggui):
  ~30-40%  the missing markers are HERE and read length is not the issue for
           those molecules -- though "here" locates the symptom, not the cause:
           being handed the wrong input files produces the same number
  exactly 0 nothing found HERE under these inputs -- narrower than "the
           hypothesis is dead", since it cannot show these are the inputs the
           existing reads were made from, nor see a marker set that CHANGED
           while staying non-empty. Go back to read span
  in between report it as-is -- a partial explanation is not a smaller version
           of the whole one, and today has already produced one round of three
           people explaining a difference that should not have existed

It does not rebuild the map a second way. It calls S5's own builder, so a
disagreement it reports is a disagreement with what S5 will actually do -- not
with a third implementation written to check the other two.
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.schemas import validate_columns      # noqa: E402
from simulation.s05_realize_reads import build_snv_tx_map   # noqa: E402


def markerless(molecules_df, truth_snv_df, exon_maps, panel=None):
    """Per-molecule verdict. Returns (rows_df, summary dict).

    Keyed by (hap, isoform): a marker on hap A does not help a molecule realized
    from hap B's sequence, and collapsing the two would hide exactly the
    asymmetry worth finding.
    """
    if panel is not None:
        if "panel" not in molecules_df.columns:
            raise ValueError(
                "molecule manifest has no `panel` column, so it cannot be "
                "filtered to one. Refusing rather than measuring both panels "
                "under a Panel-F label")
        molecules_df = molecules_df[molecules_df["panel"] == panel]
        if molecules_df.empty:
            raise ValueError(f"no molecules of panel {panel!r} in this manifest")
    cov = {hap: build_snv_tx_map(truth_snv_df, exon_maps[hap], hap)
           for hap in ("A", "B")}
    have = {hap: {t for t, v in m.items() if v} for hap, m in cov.items()}
    empty_haps = sorted(h for h, t in have.items() if not t)

    for col in ("hap", "isoform_id"):
        if col not in molecules_df.columns:
            raise ValueError(f"molecule manifest lacks {col!r}: "
                             f"{sorted(molecules_df.columns)}")
    # Identifiers are validated before anything is counted, because every way
    # they can be wrong lands in the SAME bucket as the finding: a null hap, or
    # haps written as 0/1 by some future serialization, all fail the lookup and
    # are reported markerless -- producing exactly the dramatic result this tool
    # was built to look for, out of a wiring change (Codex 2026-08-30).
    if molecules_df["hap"].isna().any() or molecules_df["isoform_id"].isna().any():
        raise ValueError("molecule manifest has null hap or isoform_id; those "
                         "would be counted as markerless and read as a finding")
    hap = molecules_df["hap"].astype(str)
    iso = molecules_df["isoform_id"].astype(str)
    unknown = set(hap) - {"A", "B"}
    if unknown:
        raise ValueError(
            f"hap values {sorted(unknown)} are not A/B, which is what S5 builds "
            f"its maps for. Every molecule carrying one would be reported "
            f"markerless -- a relabelling upstream would arrive looking like the "
            f"answer to this question")
    if "molecule_id" in molecules_df.columns:
        dup = int(molecules_df["molecule_id"].duplicated().sum())
        if dup:
            raise ValueError(
                f"{dup} duplicated molecule_id(s): a shard concatenated twice "
                f"gives those molecules double weight and moves the percentage "
                f"without changing anything real")
    bad = [i not in have.get(h, set()) for h, i in zip(hap, iso)]
    rows = molecules_df.assign(markerless=bad)

    n = len(rows)
    summary = {
        "panel": panel, "n_molecules": n,
        "n_markerless": int(sum(bad)),
        "frac_markerless": (sum(bad) / n) if n else float("nan"),
        # Split by haplotype: one side losing its markers and the other not is a
        # different fault from both sides losing them, and the fix differs too.
        "by_hap": {h: {"n": int((hap == h).sum()),
                       "markerless": int(rows.loc[hap == h, "markerless"].sum())}
                   for h in sorted(set(hap))},
        # Concentrated in a few genes vs everywhere: a handful of genes is a data
        # problem, everywhere is a wiring problem, and the number alone cannot
        # tell them apart.
        "n_isoforms_affected": int(rows.loc[rows["markerless"], "isoform_id"]
                                   .nunique()),
        "n_isoforms_total": int(iso.nunique()),
        # A hap whose map carries no marker-bearing transcript at all reports
        # 100% for that hap, and that is indistinguishable from a real finding
        # unless it is said out loud.
        "haps_with_empty_map": empty_haps,
    }
    if "gene_id" in rows.columns:
        summary["n_genes_affected"] = int(
            rows.loc[rows["markerless"], "gene_id"].nunique())
        summary["n_genes_total"] = int(rows["gene_id"].nunique())
    return rows, summary


def render(summary):
    out = [f"panel {summary['panel']}: {summary['n_molecules']} molecules",
           f"  markerless (hap,isoform) : {summary['n_markerless']} "
           f"({summary['frac_markerless']:.2%})  -- theory says 0"]
    for h, d in summary["by_hap"].items():
        share = d["markerless"] / d["n"] if d["n"] else float("nan")
        out.append(f"    hap {h}: {d['markerless']}/{d['n']} ({share:.2%})")
    out.append(f"  isoforms affected : {summary['n_isoforms_affected']} of "
               f"{summary['n_isoforms_total']}")
    if "n_genes_affected" in summary:
        out.append(f"  genes affected    : {summary['n_genes_affected']} of "
                   f"{summary['n_genes_total']}")
    if summary.get("haps_with_empty_map"):
        out.append(f"  ⚠️ hap(s) {summary['haps_with_empty_map']} have NO "
                   f"marker-bearing transcript in the map at all -- their 100% "
                   f"is a statement about the inputs given to this run, not a "
                   f"finding about the simulation. Check the exon map first")
    if summary["n_markerless"] == 0:
        out.append("  => nothing found HERE: under the inputs given to this run, "
                   "every molecule sits on an isoform carrying a marker. That is "
                   "narrower than calling the hypothesis dead -- it does not "
                   "show "
                   "these are the same inputs the existing reads were made from, "
                   "and it cannot see a marker set that CHANGED while staying "
                   "non-empty. Next place to look is read span.")
    else:
        out.append("  => under the inputs given to this run these molecules "
                   "carry no marker, so no read length would phase them. That "
                   "locates where the markers are missing, NOT why -- wrong "
                   "input files produce this too. Compare the share against the "
                   "phasable-rate shortfall before calling it the whole cause.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--truth-snv", required=True)
    ap.add_argument("--exon-maps-dir", required=True)
    ap.add_argument("--panel", default="F",
                    help="an arm present in the manifest (F / P / R), or 'all'")
    ap.add_argument("--out-csv", default=None,
                    help="per-molecule table, for looking at WHICH ones")
    a = ap.parse_args(argv)

    mols = (pd.read_parquet(a.molecules) if a.molecules.endswith(".parquet")
            else pd.read_csv(a.molecules))
    truth = pd.read_csv(a.truth_snv)
    exon_maps = {}
    for hap in ("A", "B"):
        df = pd.read_csv(os.path.join(a.exon_maps_dir,
                                      f"transcript_exon_map_{hap}.csv"))
        validate_columns(df, "transcript_exon_map")
        exon_maps[hap] = df
    rows, summary = markerless(mols, truth, exon_maps,
                               None if a.panel == "all" else a.panel)
    for line in render(summary):
        print(line)
    if a.out_csv:
        rows[rows["markerless"]].to_csv(a.out_csv, index=False)
        print(f"wrote the affected molecules to {a.out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
