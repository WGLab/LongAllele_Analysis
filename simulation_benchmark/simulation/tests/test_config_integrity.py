"""The config's top-level sections exist.

Written because deleting three of them passed a full green suite (2026-08-30,
`e202084e` swallowed `truth:` / `reads:` / `engines:`). zhanggui's diagnosis is
the reason this file exists and a normal test would not have caught it:

    Tests cover CODE PATHS, not FILE INTEGRITY. A YAML section that no test
    reads can be deleted without a single test turning red.

`engines:` is the sharp case: it holds the NanoSim and IsoSeqSim profile paths,
so its absence stops anyone from starting a new s05 — while every test passes,
because no test starts an engine. `load_config` does not help either: it parses
a shorter file perfectly happily.

So this asserts the SET of sections, not the behaviour of any one of them. It is
deliberately dumb: a section is either declared here or it is not part of the
spec. Adding one means adding a line here, which is the point — the list is the
place where "the config should contain this" is written down mechanically rather
than remembered.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import load_config  # noqa: E402

CFG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "sim_config.yaml")

REQUIRED_SECTIONS = {
    "meta", "runs", "cells", "panels", "genes", "astu", "cell_noise", "depth",
    "s05_door", "truth", "reads", "engines", "platforms", "alignment", "tags",
    "mixtures", "diagnostic_gate", "benchmark", "paths", "scaling_test",
}


def test_every_required_section_is_present():
    cfg = load_config(CFG)
    missing = sorted(REQUIRED_SECTIONS - set(cfg))
    assert not missing, (
        f"sim_config.yaml is missing {missing}. If a section was deliberately "
        f"removed, delete it from REQUIRED_SECTIONS in the same commit — that "
        f"edit is the record that it went on purpose.")


def test_new_sections_are_declared_here():
    """The other direction: a section added to the config and not to this list
    is a section nobody has claimed. Fails loudly rather than drifting."""
    cfg = load_config(CFG)
    undeclared = sorted(set(cfg) - REQUIRED_SECTIONS)
    assert not undeclared, (
        f"sim_config.yaml has sections this list does not know about: "
        f"{undeclared}. Add them here so their disappearance would be caught.")
