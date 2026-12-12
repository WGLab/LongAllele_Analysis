"""Determinism + config contract tests (ROADMAP §0.3/§0.4, §5.1 seed determinism)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.rng import child_rng, engine_seed
from simulation.common.config import load_config, config_hash

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")


def test_rng_determinism_and_independence():
    a1 = child_rng(42, "s4", "a30", "block", 7).integers(0, 2**32, 100)
    a2 = child_rng(42, "s4", "a30", "block", 7).integers(0, 2**32, 100)
    b = child_rng(42, "s4", "a50", "block", 7).integers(0, 2**32, 100)
    assert (a1 == a2).all(), "same path must be byte-identical"
    assert (a1 != b).any(), "different paths must differ"
    assert engine_seed(42, "s5", "ont", "a10") == engine_seed(42, "s5", "ont", "a10")
    assert engine_seed(42, "s5", "ont", "a10") != engine_seed(42, "s5", "pacbio", "a10")
    try:
        child_rng(42)
        raise AssertionError("bare master seed draw must raise")
    except ValueError:
        pass


def test_config_loads_and_hashes():
    cfg = load_config(CFG_PATH)
    assert cfg["meta"]["master_seed"] == 42
    assert set(cfg["runs"]) == {"a10", "a30", "a50", "dnull"}
    assert cfg["runs"]["dnull"]["astu_effects"] == "zero"
    assert cfg["astu"]["effect_tiers"] == [0.0, 0.05, 0.25, 0.5]
    assert cfg["cell_noise"]["c0"] == 63 and cfg["cell_noise"]["phi"] == 1.0
    h1, h2 = config_hash(cfg), config_hash(load_config(CFG_PATH))
    assert h1 == h2 and len(h1) == 16


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
