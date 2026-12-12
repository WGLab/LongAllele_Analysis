#!/usr/bin/env python3
"""The s05 door — now a REPORT, not a gate (老板 2026-08-30: 「s05door 改成人工审核。毕竟现在不睡觉。」).

It still computes and prints all four checks; it no longer blocks anything. Run
it after the twelve s05 jobs and paste the whole output to zhanggui, who releases
the chain by hand. That is better than copying numbers out of twelve provenance
files: the arithmetic is done here, and nothing gets skipped by accident.

WHY IT WAS BUILT AND WHY IT WAS DEMOTED — both hold, and the difference matters:
  * Building it was right. On the night of 8-29 nobody was watching, and
    `--dependency=afterok` turned "one red stops everything below" into a real
    guarantee. It made an unattended run acceptable.
  * Demoting it is right. Its value was standing watch in a human's place. With
    the human there, it is only cost — 老板's words: 「毕竟现在不睡觉」.

That is NOT the same as the S6b metrics that got cut. Those were wrong from the
start (a knob cannot witness the thing it was tuned for). This one was correct
and its precondition went away. Two different kinds of withdrawal; recording them
as one "we reversed another decision" would lose the distinction.

One consequence worth noting: `max_run_spread` no longer needs recalibrating
after the depth target changed. Fewer molecules per cell means larger relative
scatter, which would have moved the threshold — but a person reading twelve
numbers sees whether they are alike without one.

--- original purpose, kept for the record ---

    python3 -m simulation.tools.s05_door --config simulation/sim_config.yaml \
        --dir <s05 out dir>

Exit 1 if anything below fails, so `sbatch --dependency=afterok:<door>` leaves
everything downstream in DependencyNeverSatisfied. 老板's words: 「中间哪个地方
出错后面都是 never satisfied」. That only works if every failure reaches the exit
code -- a printed warning with exit 0 lets afterok wave the whole chain through,
which is the same shape as a log line that said the truth while the exit code
lied (2026-08-29).

Written by snow rather than by whoever wrote s05: the stage and its gate must
not share an author, or the gate inherits the blind spot (§2f).

Four checks, and why each one is not covered by the others:

  1. every provenance file the config implies is present. A job that never ran
     does not report that it never ran, so a check that reads what is on disk
     can only ever grade the jobs that finished (F9.6d). The expected set is
     DERIVED from runs x platforms -- never a hardcoded count, because a count goes
     stale the moment the matrix changes and a gate that goes stale silently is
     worse than no gate.
  2. the verify rate clears the threshold. This is the door's actual job.
  3. the three-way identity requested == emitted + failed, recomputed here from
     the recorded numbers. s05 raises on this itself; recomputing is a second
     path over the same claim, and the point of a second path is that it does
     not share the first one's bug.
  4. the twelve invocations are of a comparable size. Each of 1-3 passes per file, so a
     batch that is uniformly wrong, or one run that quietly produced a fraction
     of the others, satisfies all of them.

Thresholds live in the config, not here: they are specification, they will be
argued about, and a number edited in a script is a number nobody can find.
"""
import argparse
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import load_config  # noqa: E402


def expected_provenance(cfg, platforms=None):
    """{(run, platform, panel): relative path} -- derived, never a count.

    `platforms` narrows the door to one platform. That is a blast-radius
    control, not a convenience: one door covering everything means an unproven
    threshold on one platform takes down the chain of a platform whose threshold
    has evidence behind it. ONT and PacBio are independent; neither should be a
    prerequisite for the other (xiaoxiong 2026-08-29, option (a)).
    """
    want = set(platforms) if platforms else set(cfg["platforms"])
    bad = want - set(cfg["platforms"])
    if bad:
        raise SystemExit(f"unknown platform(s) {sorted(bad)}; config declares "
                         f"{sorted(cfg['platforms'])}")
    # One invocation per (run, platform, PANEL) since 2026-08-30, each writing
    # into its own directory. The old form derived eight flat panel-less names
    # against the base dir; against the new layout it found nothing, reported all
    # eight missing, and -- being --report-only -- exited 0. A wholly stale
    # report with a successful exit status is worse than a red one (Codex).
    out = {}
    for plat in sorted(want):
        panels = cfg["platforms"][plat]["panels"]
        for run in cfg["runs"]:
            for panel in panels:
                stem = f"{run}_{plat}_{panel}"
                out[(run, plat, panel)] = os.path.join(
                    f"s05_{stem}", f"provenance_s05_{stem}.json")
    return out


def _threshold(cfg, key, human):
    door = cfg.get("s05_door") or {}
    if key not in door:
        raise SystemExit(
            f"config has no s05_door.{key} ({human}). This door will not invent "
            f"one: a missing specification must not quietly become a permissive "
            f"default, which is how a gate ends up passing everything. Add it to "
            f"sim_config.yaml (owner: the people who decide the criterion, not "
            f"this script).")
    return float(door[key])


def check(cfg, directory, platforms=None):
    problems, lines = [], []
    expected = expected_provenance(cfg, platforms)
    min_rate = _threshold(cfg, "min_verify_rate", "fraction of requested "
                                                  "molecules that must be emitted")
    max_spread = _threshold(cfg, "max_run_spread", "largest allowed ratio between "
                                                   "the biggest and smallest run")

    recon = {}
    for key, fname in sorted(expected.items()):
        path = os.path.join(directory, fname)
        if not os.path.exists(path):
            problems.append(
                f"MISSING PROVENANCE {fname} — run={key[0]} platform={key[1]} "
                f"panel={key[2]} left no provenance, so that invocation did not "
                f"finish, or never started; look for its SLURM log")
            continue
        try:
            with open(path) as fh:
                payload = json.load(fh)
        except Exception as exc:
            problems.append(f"UNREADABLE {fname} — {exc}")
            continue
        r = (payload.get("extra") or {}).get("reconciliation") or {}
        req, emi, fail = r.get("requested"), r.get("emitted"), r.get("failed")
        if None in (req, emi, fail):
            problems.append(
                f"NO RECONCILIATION {fname} — extra.reconciliation lacks "
                f"requested/emitted/failed; the door cannot grade what it cannot "
                f"read (path: {path})")
            continue
        recon[key] = r
        # 3. the identity, recomputed rather than trusted
        if req != emi + fail:
            problems.append(
                f"ACCOUNTING {key[0]}/{key[1]}/{key[2]} — requested {req} != emitted {emi} "
                f"+ failed {fail} (off by {req - emi - fail}); s05 raises on this "
                f"itself, so seeing it here means the recorded numbers disagree "
                f"with the run that wrote them (path: {path})")
        # 2. the rate
        rate = (emi / req) if req else 0.0
        if rate < min_rate:
            problems.append(
                f"VERIFY RATE {key[0]}/{key[1]}/{key[2]} — {rate:.4f} < {min_rate} "
                f"({emi}/{req} emitted, {fail} failed) (path: {path})")
        lines.append(f"  {key[0]:6s} {key[1]:7s} {key[2]:1s} requested {req:>9} emitted "
                     f"{emi:>9} failed {fail:>7} rate {rate:.4f}")

    # 4. the batch, not the file: one run at a fraction of the others passes 1-3.
    # Grouped WITHIN a platform, never across. This mattered more when ONT ran
    # both panels in one invocation and was therefore twice PacBio's size; with
    # one panel per run the sizes are comparable, but the grouping stays because
    # the two platforms' engines fail differently and a shared median would let
    # one platform's problem hide inside the other's spread —
    # comparing across platforms would flag everything while nothing is wrong
    # (xiaoxiong caught this before it ran, 2026-08-29). That is the worst kind
    # of false red: not an occasional misfire but one that appears EVERY time the
    # design is correct, which is precisely how a gate teaches people to skip it.
    by_platform = {}
    for key, v in recon.items():
        by_platform.setdefault(key[1], {})[key] = v["emitted"]
    for plat, sizes in sorted(by_platform.items()):
        if len(sizes) < 2:
            continue                    # nothing to compare a lone run against
        med = statistics.median(sizes.values())
        for key, n in sorted(sizes.items()):
            if med and (max(n, med) / max(min(n, med), 1)) > max_spread:
                problems.append(
                    f"RUN SPREAD {key[0]}/{key[1]}/{key[2]} — emitted {n} against a median "
                    f"of {med:.0f} across the {len(sizes)} {plat} runs (allowed "
                    f"ratio {max_spread}); compared within {plat} only, since "
                    f"platforms carry different panel sets by design. Every "
                    f"per-file check passed, so this is one run being out of "
                    f"line with its own platform, not any single file being wrong")
    return expected, lines, problems


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--dir", required=True, help="directory holding s05 outputs")
    ap.add_argument("--report-only", action="store_true",
                    help="compute and print everything, then exit 0 regardless. "
                         "老板 2026-08-30: this door is no longer on the afterok "
                         "chain — a human reads the numbers. The checks are kept "
                         "because reading twelve provenance files by hand is where "
                         "a number gets missed, but they no longer block anything")
    ap.add_argument("--platform", default=None,
                    help="comma-separated; restrict this door to these "
                         "platforms so one platform's failure cannot block "
                         "another's chain (default: all)")
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    plats = [x.strip() for x in a.platform.split(",")] if a.platform else None
    expected, lines, problems = check(cfg, a.dir, plats)
    print(f"s05 door: expecting {len(expected)} provenance file(s) implied by "
          f"{a.config}; reading {a.dir}")
    for ln in lines:
        print(ln)
    if problems:
        print("\nPROBLEMS:" if a.report_only else "\nFAILED:")
        for p in problems:
            print(f"  - {p}")
        if a.report_only:
            # Saying this out loud matters: an exit code of 0 next to a list of
            # problems is exactly the shape we spent two days removing, and it is
            # only acceptable here because a person is the gate now.
            print("\nREPORT ONLY — exit code is 0 and nothing is blocked. "
                  "Release is a human decision (老板 2026-08-30); paste this "
                  "output to zhanggui rather than acting on the exit code.")
            return 0
        print("\nThe chain below this door stays in DependencyNeverSatisfied. "
              "Fix or scancel; nothing downstream ran on these outputs.")
        return 1
    print("  all runs present, reconciled, above threshold, comparable in size")
    if a.report_only:
        print("  REPORT ONLY — no exit code was staked on this; a person "
              "releases the chain.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
