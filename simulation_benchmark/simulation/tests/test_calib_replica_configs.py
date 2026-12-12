"""Trap-calibration replica configs — yuyu's acceptance criterion as a
STANDING test: apart from the seed (+ its ratification key) and, on the astu
side, the I1 fingerprint block, each replica is PARSED-CONTENT-equal to its
base (yaml.safe_load equality — comments/formatting are not part of the
claim; the generator, not hand edits, keeps those aligned).
If the base config ever changes, this goes red until the replicas are
regenerated — drift cannot ride silently."""
import os

import pytest
import yaml

from simulation.common.config import load_config

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SIM = os.path.join(ROOT, "simulation")
SEEDS = {"s2": 43, "s3": 44, "s4": 45}


def _scrub(cfg, astu):
    cfg = dict(cfg)
    cfg["meta"] = {k: v for k, v in cfg["meta"].items()
                   if k not in ("master_seed", "seed_ratification")}
    if astu:
        cfg["astu_arm"] = {k: v for k, v in cfg["astu_arm"].items()
                           if k not in ("manifest_path", "manifest_md5")}
    return cfg


@pytest.mark.parametrize("base,astu", [("sim_config", False),
                                       ("sim_config_astu", True)])
@pytest.mark.parametrize("tag", list(SEEDS))
def test_replica_differs_only_where_sanctioned(base, astu, tag):
    parent = yaml.safe_load(open(os.path.join(SIM, f"{base}.yaml")))
    rep = yaml.safe_load(open(os.path.join(SIM, f"{base}_{tag}.yaml")))
    assert rep["meta"]["master_seed"] == SEEDS[tag]
    assert "在陷阱数据设置cutoff" in rep["meta"]["seed_ratification"]
    if astu:
        # two legitimate lifecycle states (the chain fills these mid-run and
        # commits them back — baizhantang's accepted sed-fill): the unfilled
        # placeholder, or a real value pointing at THIS replica's tree
        import re
        mp = rep["astu_arm"]["manifest_path"]
        md = str(rep["astu_arm"]["manifest_md5"])
        assert mp.startswith("FILL_ME") or f"_{tag}/" in mp,             f"filled manifest_path must point at the {tag} replica tree: {mp}"
        assert (md.startswith("FILL_ME") or md.startswith("FILL_AFTER")
                or re.fullmatch(r"[0-9a-f]{32}", md)), md
    assert _scrub(rep, astu) == _scrub(parent, astu)


def test_replica_configs_pass_the_seed_gate():
    """The opened gate accepts a NAMED ratification and still refuses a bare
    non-42 seed."""
    cfg = load_config(os.path.join(SIM, "sim_config_s2.yaml"))
    assert cfg["meta"]["master_seed"] == 43
    import copy
    bare = copy.deepcopy(cfg)
    bare["meta"].pop("seed_ratification")
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".yaml",
                                     delete=False) as f:
        yaml.safe_dump(bare, f)
    with pytest.raises(ValueError, match="seed_ratification"):
        load_config(f.name)
    os.unlink(f.name)


def test_the_gate_refuses_lossy_or_boolean_seeds(tmp_path):
    """Codex 2026-09-08: int(42.9) == 42 slid past the frozen-seed gate."""
    import copy
    base = yaml.safe_load(open(os.path.join(SIM, "sim_config.yaml")))
    for bad in (42.9, 42.0, True, "42"):
        cfg = copy.deepcopy(base)
        cfg["meta"]["master_seed"] = bad
        p = tmp_path / "bad.yaml"
        yaml.safe_dump(cfg, open(p, "w"))
        with pytest.raises(ValueError, match="must be an integer"):
            load_config(str(p))
