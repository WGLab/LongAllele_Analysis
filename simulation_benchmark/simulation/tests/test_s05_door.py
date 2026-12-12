"""The s05 door, exercised by putting each failure back in.

The door is what the rest of the chain hangs off (`--dependency=afterok`), so a
false green here does not stop at the door: every stage below it runs on outputs
nobody graded. Each case below is therefore a shape that must reach the EXIT
CODE, not merely the log.
"""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import load_config  # noqa: E402
from simulation.tools.s05_door import check, expected_provenance  # noqa: E402

CFG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "sim_config.yaml")


@pytest.fixture
def cfg():
    return load_config(CFG)


# PacBio was shelved in the production config 2026-08-30 (老板: 主要攻克 ont 吧现在).
# Tests that exercise MULTI-PLATFORM behaviour build their own two-platform config
# instead of borrowing production's -- the production config is not a fixture for
# behaviour it no longer exhibits, and quietly letting those tests collapse onto
# one platform would leave the cross-platform logic untested while staying green.
def _two_platform(cfg):
    c = dict(cfg, platforms={"ont": {"panels": ["F"]},
                             "pacbio": {"panels": ["F"]}})
    c["panels"] = dict(cfg["panels"], mode="paired")
    return c


def _prov(d, run, plat, panel="F", requested=1000, emitted=1000, failed=0):
    """One provenance file in the per-panel layout s05 writes since 2026-08-30:
    s05_<run>_<plat>_<panel>/provenance_s05_<run>_<plat>_<panel>.json."""
    stem = f"{run}_{plat}_{panel}"
    payload = {"stage": f"s05_{stem}", "config_hash": "x",
               "extra": {"reconciliation": {"requested": requested,
                                            "emitted": emitted,
                                            "failed": failed}}}
    sub = d / f"s05_{stem}"
    sub.mkdir(exist_ok=True)
    (sub / f"provenance_s05_{stem}.json").write_text(json.dumps(payload))


def _path(d, run, plat, panel="F"):
    stem = f"{run}_{plat}_{panel}"
    return d / f"s05_{stem}" / f"provenance_s05_{stem}.json"


def _all_good(d, cfg, **kw):
    for run, plat, panel in expected_provenance(cfg):
        _prov(d, run, plat, panel, **kw)


def test_a_complete_healthy_batch_passes(cfg, tmp_path):
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    assert check(cfg, str(tmp_path))[2] == []


def test_a_run_that_never_started_is_caught(cfg, tmp_path):
    """The failure the whole door exists for: nothing on disk to grade, because
    the job did not run, and a job that did not run says nothing (F9.6d)."""
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    os.remove(_path(tmp_path, "a30", "pacbio"))
    problems = check(cfg, str(tmp_path))[2]
    assert any("MISSING PROVENANCE" in p and "a30" in p for p in problems)


def test_verify_rate_below_threshold(cfg, tmp_path):
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    _prov(tmp_path, "a50", "ont", requested=1000, emitted=900, failed=100)
    problems = check(cfg, str(tmp_path))[2]
    assert any("VERIFY RATE" in p and "a50/ont" in p for p in problems)


def test_the_identity_is_recomputed_not_trusted(cfg, tmp_path):
    """s05 raises on this itself; a second path exists because the first path's
    bug is not visible from inside it."""
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    _prov(tmp_path, "a10", "ont", requested=1000, emitted=990, failed=5)
    problems = check(cfg, str(tmp_path))[2]
    assert any("ACCOUNTING" in p and "a10/ont" in p for p in problems)


def test_one_run_a_fraction_of_the_others(cfg, tmp_path):
    """Every per-file check passes: the identity holds, the rate is 1.0. Only
    comparing the batch shows that one run produced a tenth of the rest."""
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    _prov(tmp_path, "dnull", "ont", requested=100, emitted=100, failed=0)
    problems = check(cfg, str(tmp_path))[2]
    assert [p for p in problems if p.startswith("RUN SPREAD")], problems
    assert not [p for p in problems if p.startswith(("VERIFY", "ACCOUNTING"))]


def test_a_missing_threshold_refuses_rather_than_defaults(cfg, tmp_path):
    """An unset specification must not become a permissive default — that is how
    a gate ends up passing everything while looking configured."""
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    stripped = dict(cfg)
    stripped["s05_door"] = {"max_run_spread": 1.1}
    with pytest.raises(SystemExit, match="min_verify_rate"):
        check(stripped, str(tmp_path))


def test_reconciliation_absent_from_provenance(cfg, tmp_path):
    cfg = _two_platform(cfg)
    _all_good(tmp_path, cfg)
    _path(tmp_path, "a10", "pacbio").write_text(
        json.dumps({"stage": "s05_a10_pacbio", "extra": {}}))
    assert any("NO RECONCILIATION" in p for p in check(cfg, str(tmp_path))[2])


def test_platforms_of_different_sizes_are_not_compared_to_each_other(cfg, tmp_path):
    """Kept after the per-panel split, with a different reason.

    It used to be that ONT carried both panels in one run and so was twice
    PacBio's size by design, and comparing across platforms flagged everything
    while nothing was wrong. One panel per run makes the sizes comparable, so
    that particular false red is gone -- but the grouping stays, because the two
    engines fail differently and a shared median lets one platform's problem hide
    inside the other's spread. Here PacBio is given a different size on purpose:
    the door must not care."""
    cfg = _two_platform(cfg)
    for run, plat, panel in expected_provenance(cfg):
        n = 16_000_000 if plat == "ont" else 8_000_000
        _prov(tmp_path, run, plat, panel, requested=n, emitted=n, failed=0)
    assert check(cfg, str(tmp_path))[2] == []


def test_a_run_out_of_line_within_its_own_platform_still_reds(cfg, tmp_path):
    """The grouping must not become an excuse: inside one platform the runs are
    built from the same gene set, so one of them at half size is a real finding."""
    cfg = _two_platform(cfg)
    for run, plat, panel in expected_provenance(cfg):
        n = 16_000_000 if plat == "ont" else 8_000_000
        if (run, plat) == ("a30", "pacbio"):
            n = 4_000_000
        _prov(tmp_path, run, plat, panel, requested=n, emitted=n, failed=0)
    problems = check(cfg, str(tmp_path))[2]
    assert any("RUN SPREAD" in p and "a30/pacbio" in p for p in problems)
    assert len([p for p in problems if "RUN SPREAD" in p]) == 1, problems


def test_report_only_never_blocks_but_says_so(cfg, tmp_path, capsys):
    """老板 2026-08-30 demoted this from a gate to a report. An exit code of 0
    beside a list of problems is the exact shape we spent two days removing, so
    the output has to say why it is acceptable here: a person is the gate now."""
    from simulation.tools.s05_door import main
    _all_good(tmp_path, cfg)
    # Derived from the config main() will actually read, not hard-coded: these
    # two drive the CLI, so the arm they must delete is whatever the live config
    # declares -- and the campaign has changed arms three times this week.
    _k = next(k for k in sorted(expected_provenance(cfg)) if k[0] == "a30")
    os.remove(_path(tmp_path, *_k))     # a real problem
    rc = main(["--config", CFG, "--dir", str(tmp_path), "--report-only"])
    out = capsys.readouterr().out
    assert rc == 0                                   # blocks nothing
    assert "MISSING PROVENANCE" in out               # still reports it
    assert "REPORT ONLY" in out and "human decision" in out


def test_the_blocking_mode_is_still_reachable(cfg, tmp_path):
    """Kept, not deleted: the precondition that made it a gate (nobody watching)
    can come back, and then it should be one flag to restore, not a rewrite.
    Blocking is still what you get WITHOUT --report-only."""
    from simulation.tools.s05_door import main
    _all_good(tmp_path, cfg)
    # Derived from the config main() will actually read, not hard-coded: these
    # two drive the CLI, so the arm they must delete is whatever the live config
    # declares -- and the campaign has changed arms three times this week.
    _k = next(k for k in sorted(expected_provenance(cfg)) if k[0] == "a30")
    os.remove(_path(tmp_path, *_k))
    assert main(["--config", CFG, "--dir", str(tmp_path)]) == 1
