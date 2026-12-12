"""Print the comma-separated S4 molecule manifests for every configured run.

Split out of the shell wrapper so the derivation is testable and so the wrapper
has no place for an operator to type a path. A missing manifest is an error and
not a warning: absent means those runs' deliverables would go unverified, which
is the state the gate exists to refuse.
"""
import os
import sys

import yaml


def manifest_paths(base, cfg_path="simulation/sim_config.yaml"):
    cfg = yaml.safe_load(open(cfg_path))
    # Two layouts exist. s04 --out-dir writes the manifests flat into the run
    # directory (what paired_v2 does); the older per-run layout nested them under
    # s04_<run>/. Both are checked because deriving only the nested one made the
    # delivery gate fail on a paired_v2 run whose twelve deliverables were all
    # correct -- and, being on an afterok chain, that stopped the work behind it
    # (Codex 2026-08-30).
    paths, missing = [], []
    for r in sorted(cfg["runs"]):
        cands = [os.path.join(base, f"molecule_manifest_{r}.parquet"),
                 os.path.join(base, f"s04_{r}", f"molecule_manifest_{r}.parquet")]
        hits = [c for c in cands if os.path.exists(c)]
        if not hits:
            missing.append(f"run {r}: none of " + " | ".join(cands))
        elif len(hits) > 1:
            # Picking one would mean picking silently, and the two layouts can
            # hold manifests from different S4 runs -- the gate would then verify
            # panel identity against the wrong S4 record and report green
            # (Codex 2026-08-30, on my own "accept both" fix).
            missing.append(f"run {r}: AMBIGUOUS, both layouts present: "
                           + " | ".join(hits))
        else:
            paths.append(hits[0])
    if missing:
        raise FileNotFoundError("unusable molecule manifest(s):\n  "
                                + "\n  ".join(missing))
    return paths


if __name__ == "__main__":
    # The optional second argument is the CONFIG (白展堂 2026-09-03): the run
    # list this derives from must be the same config the delivery gate checks
    # against, or an astu_v1 tree gets judged by the ASE run list. Default
    # unchanged, so every existing invocation behaves identically.
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: _derive_molecule_manifests.py <sim base dir> "
                         "[config.yaml]")
    try:
        args = {"cfg_path": sys.argv[2]} if len(sys.argv) == 3 else {}
        print(",".join(manifest_paths(sys.argv[1], **args)))
    except FileNotFoundError as exc:
        raise SystemExit(str(exc))
