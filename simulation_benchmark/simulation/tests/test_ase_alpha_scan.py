"""The two extra ASE alpha tiers (α=0.2 / 0.4).

老板 2026-09-13 (verbatim):「lcr 投机取巧的地方在于 alpha 0.3 是他们最厉害的一个地方。
0.4 就不行。我估计 0.2 也不行。要不要补两个 arm」⇒「补吧两个。」「发单」

Three things must hold, and each has a test here:
  1. the scan config is the ASE config verbatim apart from its `runs:` block —
     same panel, same cells, same depth, or it is not a scan but two other
     experiments;
  2. the four built runs keep the cell barcodes they were built with, and the
     two new ones do not reuse them;
  3. a scan build cannot rebuild the four.
"""
import os
import re
import sys

import pytest
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from simulation.common.config import (ASE_ARM_RUNS, ASE_SCAN_RUNS,  # noqa: E402
                                      _validate_run_indices, load_config)
from simulation.s04_generate_truth_manifest import (make_barcodes,  # noqa: E402
                                                    run_index_of)

BASE = os.path.join(ROOT, "simulation", "sim_config.yaml")
SCAN = os.path.join(ROOT, "simulation", "sim_config_ase_scan.yaml")


class _NoDupLoader(yaml.SafeLoader):
    """SafeLoader that refuses duplicate mapping keys.

    Codex 2026-09-13 broke the first version of the identity test with exactly
    this: a second top-level `"meta":` block later in the scan file silently
    overrides the first under PyYAML, so the config could carry a different
    master_seed while a text comparison saw no difference. Parsing is only safe
    if a duplicate key is an error.
    """


def _no_dup_mapping(loader, node, deep=False):
    seen = set()
    for key_node, _ in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in seen:
            raise yaml.constructor.ConstructorError(
                None, None, f"duplicate key {key!r}", key_node.start_mark)
        seen.add(key)
    return yaml.SafeLoader.construct_mapping(loader, node, deep=deep)


_NoDupLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _no_dup_mapping)


def _without_runs(path):
    """The parsed config minus its `runs` mapping. Comparing PARSED documents,
    not text: a text diff cannot see a duplicate key overriding an earlier one,
    and a regex that stops at the next column-zero word character does not even
    find the end of the block when the next key is quoted."""
    with open(path, encoding="utf-8") as fh:
        doc = yaml.load(fh, Loader=_NoDupLoader)
    doc.pop("runs", None)
    return doc


def test_the_scan_config_is_the_ase_config_apart_from_its_runs_block():
    """yuyu's acceptance #2. If anything else drifts — panel, cell count, depth,
    seed — the new tiers are not comparable to the built ones and the sweep
    measures two things at once."""
    assert _without_runs(SCAN) == _without_runs(BASE)


def test_the_identity_check_catches_a_seed_override_hidden_in_a_duplicate_key(tmp_path):
    """The counterexample Codex used against the first version of this test."""
    text = open(SCAN, encoding="utf-8").read()
    text = text.replace("\ncells:", '\n"meta":\n  master_seed: 99\n\ncells:', 1)
    bad = tmp_path / "bad.yaml"
    bad.write_text(text, encoding="utf-8")
    with pytest.raises(yaml.constructor.ConstructorError, match="duplicate key"):
        _without_runs(str(bad))


def test_the_scan_config_adds_exactly_the_two_tiers():
    cfg = load_config(SCAN)
    assert set(cfg["runs"]) == set(ASE_ARM_RUNS) | set(ASE_SCAN_RUNS)
    assert cfg["runs"]["a20"]["alpha_A"] == pytest.approx(0.20)
    assert cfg["runs"]["a40"]["alpha_A"] == pytest.approx(0.40)
    # only alpha_A (and the deliberately pinned run_index) may differ between
    # the assigned tiers — a new per-run field on a20/a40 would make them a
    # different design, which is what acceptance #2 is guarding
    shapes = {r: {k: v for k, v in cfg["runs"][r].items()
                  if k not in ("alpha_A", "run_index")}
              for r in ("a10", "a20", "a30", "a40", "a50")}
    assert len(set(map(str, shapes.values()))) == 1, shapes


def test_the_built_runs_keep_the_barcodes_they_were_built_with():
    """The four exist on disk already. Their index must be what the OLD rule
    (sorted order in the four-run config) produced, or every barcode moves."""
    base, scan = load_config(BASE), load_config(SCAN)
    for r in ASE_ARM_RUNS:
        assert run_index_of(scan, r) == run_index_of(base, r), r
        assert (make_barcodes(run_index_of(scan, r), 50, 16)
                == make_barcodes(run_index_of(base, r), 50, 16)), r


def test_the_new_tiers_do_not_reuse_a_built_runs_barcodes():
    """Under the old sorted() rule a20 would have taken index 1 (a30's) and a40
    index 3 (dnull's) — no error anywhere, just two runs wearing other runs'
    barcodes. This is the test that would have caught it."""
    cfg = load_config(SCAN)
    blocks = {r: run_index_of(cfg, r) for r in cfg["runs"]}
    assert len(set(blocks.values())) == len(blocks)
    old_rule = {r: sorted(cfg["runs"]).index(r) for r in cfg["runs"]}
    assert old_rule["a20"] == blocks["a30"] and old_rule["a40"] == blocks["dnull"]
    for new in ASE_SCAN_RUNS:
        for built in ASE_ARM_RUNS:
            assert not (set(make_barcodes(blocks[new], 200, 16))
                        & set(make_barcodes(blocks[built], 200, 16)))


def test_a_half_pinned_or_colliding_config_is_refused():
    runs = {"a10": {"run_index": 0}, "a30": {}, "a50": {}, "dnull": {}}
    with pytest.raises(ValueError, match="every run or for none"):
        _validate_run_indices(runs)
    runs = {"a10": {"run_index": 0}, "a30": {"run_index": 0},
            "a50": {"run_index": 2}, "dnull": {"run_index": 3}}
    with pytest.raises(ValueError, match="collides"):
        _validate_run_indices(runs)
    runs = {"a10": {"run_index": -1}, "a30": {"run_index": 1}}
    with pytest.raises(ValueError, match="non-negative"):
        _validate_run_indices(runs)
    _validate_run_indices({"a10": {}, "a30": {}})          # legacy: no key, fine


def test_configs_without_run_index_keep_the_old_ordering():
    """Every other config (ASTU, ACTV, the calibration replicas) declares no
    run_index, so nothing they already built may move."""
    base = load_config(BASE)
    for r in base["runs"]:
        assert "run_index" not in base["runs"][r]
        assert run_index_of(base, r) == sorted(base["runs"]).index(r)


# same fixture the ASTU gate test uses (test_astu_arm.py:36)
MANIFEST = os.path.join(ROOT, "research", "transfers", "natural_v1_yuyu",
                        "gene_manifest_final.csv")


@pytest.mark.skipif(not os.path.exists(MANIFEST), reason="gene manifest absent")
def test_a_scan_build_cannot_rebuild_the_four(tmp_path):
    """Same shape as the ASTU/ACTV I18 gates: the four stay in the file so the
    tiers are provably the same design, not so they can be remade."""
    from simulation.s04_generate_truth_manifest import main as s04_main
    out = tmp_path / "scan_dir"
    with pytest.raises(SystemExit, match="I18-scan"):
        s04_main(["--config", SCAN, "--gene-map", MANIFEST,
                  "--out-dir", str(out)])
    with pytest.raises(SystemExit, match="I18-scan"):
        s04_main(["--config", SCAN, "--gene-map", MANIFEST,
                  "--out-dir", str(out), "--runs", "a20,a40,a30"])


def test_s05_accepts_the_two_new_runs():
    src = open(os.path.join(ROOT, "simulation", "s05_realize_reads.py"),
               encoding="utf-8").read()
    assert "list(ASE_SCAN_RUNS)" in src


def test_the_new_runs_pass_the_shared_artifact_schema():
    """🔴 The defect Codex 2026-09-13 found, pinned. a20/a40 were registered in
    config.py, admitted by s04's gate and by s05's argparse — and then REJECTED
    by schemas.py, whose run enum still named three registries out of four. The
    arm was unrunnable and every test was green. The same omission had already
    happened once for the ASTU arm; this is the test that was missing."""
    import pandas as pd
    from simulation.common.schemas import validate_columns
    for run in ASE_SCAN_RUNS:
        df = pd.DataFrame([{"molecule_id": "m0", "run": run,
                            "cell_barcode": "AAAA", "hap": "A",
                            "gene_id": "G1", "isoform_id": "t1", "panel": "F"}])
        validate_columns(df, "molecule_manifest")     # must not raise
        cm = pd.DataFrame([{"run": run, "cell_barcode": "AAAA", "ell_c": 1.0}])
        validate_columns(cm, "cell_manifest")


def test_every_legal_run_comes_from_one_union():
    """Two places used to hand-write the union of the run registries (s05's
    argparse and the schema enum) and the schema one was forgotten. Whatever a
    future registry is called, these must agree with ALL_RUNS by SET, not by
    matching source text."""
    from simulation.common.config import (ACTV_ARM_RUNS, ALL_RUNS,
                                          ASTU_ARM_RUNS)
    from simulation.common.schemas import SCHEMAS
    assert set(ALL_RUNS) == (set(ASE_ARM_RUNS) | set(ASE_SCAN_RUNS)
                             | set(ASTU_ARM_RUNS) | set(ACTV_ARM_RUNS))
    # the schema enum IS the union: every legal run passes, nothing else does
    import pandas as pd
    from simulation.common.schemas import validate_columns
    for run in ALL_RUNS:
        validate_columns(pd.DataFrame([{"run": run, "cell_barcode": "A",
                                        "ell_c": 1.0}]), "cell_manifest")
    with pytest.raises(Exception):
        validate_columns(pd.DataFrame([{"run": "a99", "cell_barcode": "A",
                                        "ell_c": 1.0}]), "cell_manifest")
    # and s05's argparse admits exactly the union — compared by SET of
    # registries, so a renamed registry cannot slip through a source-text match
    import simulation.s05_realize_reads as s05
    src = open(s05.__file__, encoding="utf-8").read()
    block = src[src.index('"--run"'):]
    block = block[:block.index("p.add_argument", 10)]
    names = re.findall(r"list\((\w+)\)", block)
    assert names, "could not locate s05's --run choices"
    reg = {"ASE_ARM_RUNS": ASE_ARM_RUNS, "ASE_SCAN_RUNS": ASE_SCAN_RUNS,
           "ASTU_ARM_RUNS": ASTU_ARM_RUNS, "ACTV_ARM_RUNS": ACTV_ARM_RUNS}
    admitted = set()
    for n in names:
        assert n in reg, f"s05 --run choices name an unknown registry {n}"
        admitted |= set(reg[n])
    assert admitted == set(ALL_RUNS)
