"""Config loading + canonical hashing (ROADMAP §0.3).

`sim_config.yaml` is the single source of truth for every design §5 parameter.
Stages receive the loaded dict; the canonical hash goes into every provenance file
so any output can be traced to the exact parameter set that produced it.
"""

import hashlib
import json
import os

import yaml

_REQUIRED_TOP_KEYS = (
    "meta", "runs", "cells", "panels", "genes", "astu", "cell_noise", "depth",
    "truth", "reads", "engines", "alignment", "tags", "diagnostic_gate",
    "scaling_test", "mixtures", "benchmark", "paths",
)


def load_config(path):
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    missing = [k for k in _REQUIRED_TOP_KEYS if k not in cfg]
    if missing:
        raise ValueError(f"sim_config.yaml missing top-level keys: {missing}")
    if not isinstance(cfg.get("meta"), dict):
        raise ValueError("meta must be a mapping (got "
                         f"{type(cfg.get('meta')).__name__}) — the seed gate "
                         "cannot judge a config without one")
    _ms = cfg["meta"].get("master_seed")
    # exact integer identity — int() coercion let 42.9 truncate to 42 and
    # booleans slide through (Codex 2026-09-08); a seed that is not literally
    # an integer is refused before any comparison
    if isinstance(_ms, bool) or not isinstance(_ms, int):
        raise ValueError(f"meta.master_seed must be an integer, got {_ms!r}")
    if _ms != 42:
        # seed 42 is ratified (design §5); changing it is a design decision,
        # not a tweak. The ONE sanctioned opening: replicate simulations whose
        # reseeding was itself ratified — the config must then carry
        # meta.seed_ratification naming that ruling (trap-calibration
        # replicates, 老板 2026-09-08:「我现在觉得我们定cutoff，是不是应该在
        # 陷阱数据设置cutoff」; yuyu ruled whole-tree reseeding = independent
        # replicates). ⛔ An empty or missing key still refuses: the gate
        # opens to a NAMED decision, never to convenience.
        if not str((cfg["meta"] or {}).get("seed_ratification") or "").strip():
            raise ValueError(
                "meta.master_seed != 42 — ratified value; a replicate config "
                "must carry meta.seed_ratification naming the ruling that "
                "sanctioned its seed (see trap-calibration replicates, "
                "2026-09-08); anything else requires design re-ratification")
    # The arms are named in TWO places -- panels.mode decides what S3 builds,
    # platforms.<plat>.panels decides what S5 may realize and what the gates
    # expect -- and nothing downstream compares them. Left unchecked, the two
    # can describe different benchmarks and the disagreement surfaces late and
    # in the wrong place: mode=natural with platforms [F] makes S3 emit only R
    # rows, S5 accept a request for F because the config permits it, and the
    # panel filter then fail on "no molecules" -- a message about molecules for
    # a fault in the config (Codex 2026-08-30).
    #
    # Not derived one from the other, on purpose. A mismatch is a real error --
    # someone asking to deliver an arm the manifest never built -- and deriving
    # would silently repair it.
    mode = (cfg.get("panels") or {}).get("mode")
    if mode not in ("paired", "natural"):
        # Not "unknown means paired": every stage after S3 calls load_config and
        # none of them calls S3's _mode, so an invalid value would be accepted
        # and operated under everywhere except the one place that checks it
        # (Codex 2026-08-30).
        raise ValueError(f"panels.mode must be 'paired' or 'natural', got "
                         f"{mode!r}; there is no default")
    want = {"R"} if mode == "natural" else {"F", "P"}
    plats = cfg.get("platforms")
    if not plats:
        # Absent platforms used to pass, so S3 and S4 could run and write
        # expensive outputs before anything noticed there was no platform to
        # deliver on -- exactly the late disagreement this check exists to stop.
        raise ValueError("platforms is missing or empty; S3 and S4 would run to "
                         "completion before anything noticed")
    for plat, spec in plats.items():
        panels = (spec or {}).get("panels")
        if not isinstance(panels, (list, tuple)):
            # set("FP") == {"F","P"} and set("R") == {"R"}, so a scalar string
            # passes a membership check while being the wrong type -- reported
            # as valid here and rejected much later by s05.
            raise ValueError(f"platforms.{plat}.panels must be a list, got "
                             f"{panels!r}: a scalar string splits into letters "
                             f"and would validate by accident")
        got = set(panels)
        bad = got - want
        if bad:
            raise ValueError(
                f"platforms.{plat}.panels {sorted(got)} carries {sorted(bad)}, "
                f"which panels.mode={mode!r} never builds (it builds "
                f"{sorted(want)}). The platform arms must be a non-empty SUBSET "
                f"of the built arms -- delivering fewer than were built is a "
                f"choice (ONT-only today), delivering one that was never built "
                f"is an error. Nothing later compares these two keys.")
        if not got:
            raise ValueError(f"platforms.{plat}.panels is empty")
    _validate_runs(cfg["runs"])
    return cfg


# The ASE arm (D7). 老板 2026-09-02 (verbatim): 「不是改代码。是新加 astu arm，之前的
# sim 是 ase arm。别弄丢了。」 -- so these four stay REQUIRED, and the ASTU arm can
# only ever be an addition beside them.
ASE_ARM_RUNS = ("a10", "a30", "a50", "dnull")
# Extra TIERS of that same arm, optional. 老板 2026-09-13 (verbatim):「lcr 投机取巧
# 的地方在于 alpha 0.3 是他们最厉害的一个地方。0.4 就不行。我估计 0.2 也不行。要不要
# 补两个 arm」⇒「补吧两个。」「发单」. They are NOT added to ASE_ARM_RUNS: that tuple is
# what every config must CONTAIN (老板 2026-09-02「别弄丢了」), and requiring the new
# tiers everywhere would force them into the ASTU and ACTV configs too, which
# would renumber those arms' barcode blocks for nothing.
ASE_SCAN_RUNS = ("a20", "a40")
# The ASTU arm. 老板 2026-09-02 (verbatim): 「astu arm。定了 ase 是 0.5。然后模拟现在
# 的 ase arm。给一个 astu null。给 astu median 给 astu high。」
ASTU_ARM_RUNS = ("astu_null", "astu_mid", "astu_high")
# The ACTV arm (contract v1-draft5 §2, design ACTV_SIM_DESIGN.md §三). 老板's
# scale ruling (verbatim): 「咱们是不是做太多了？…做一个方向相反的。再做一个有无
# 反差够不够？」 ⇒ flip×2 + onoff×2 + constitutive. The pure null is NOT a run
# here — 老板 (verbatim): 「纯null…就变成一组」 = dnull + roster, nothing
# regenerated. Names carry `actv` (identity in the name, 老板 9-02 铁律).
ACTV_ARM_RUNS = ("actv_flip_ase", "actv_flip_astu", "actv_onoff_ase",
                 "actv_onoff_astu", "actv_const")

# ⇒ Every run name the pipeline may ever see, in ONE place. Codex 2026-09-13
# found a20/a40 registered in this file, admitted by s04's gate and s05's
# argparse, and then REJECTED by schemas.py, whose enum still named three
# registries out of four — the arm was unrunnable and every test was green. The
# same omission had already happened once for the ASTU arm (see the comment on
# that enum). ⇒ Anything that needs "all legal runs" reads this, never a
# hand-written union.
ALL_RUNS = tuple(ASE_ARM_RUNS + ASE_SCAN_RUNS + ASTU_ARM_RUNS + ACTV_ARM_RUNS)


def _validate_run_indices(runs):
    """`run_index` pins each run's cell-barcode block; enforce it or leave it out.

    Barcodes are base-4 encodings of run_index * 10^6 + i (s04.make_barcodes),
    so the index IS the identity of a run's barcode space. It used to be
    `sorted(runs).index(run)`, which renumbers every later run the moment one is
    inserted — adding a20/a40 to the ASE config would have moved a30 1->2,
    a50 2->4, dnull 3->5, and nothing would have said so. Configs that declare
    the key must declare it for EVERY run (a half-pinned config is the same trap
    wearing a seatbelt) and the values must be distinct.
    """
    declared = [r for r, v in runs.items() if "run_index" in v]
    if not declared:
        return                      # legacy configs keep sorted-order behaviour
    missing = sorted(set(runs) - set(declared))
    if missing:
        raise ValueError(
            f"run_index is declared for {sorted(declared)} but not for "
            f"{missing}: declare it for every run or for none — a config where "
            f"only some runs are pinned still renumbers the others when a run "
            f"is inserted")
    idx = {}
    for r in sorted(runs):
        v = runs[r]["run_index"]
        if not isinstance(v, int) or isinstance(v, bool) or v < 0:
            raise ValueError(f"runs.{r}.run_index must be a non-negative int, "
                             f"got {v!r}")
        if v in idx:
            raise ValueError(f"runs.{r}.run_index={v} collides with "
                             f"{idx[v]}: two runs sharing an index share their "
                             f"cell barcodes (s04.make_barcodes)")
        idx[v] = r


def _validate_runs(runs):
    got = set(runs)
    missing = [r for r in ASE_ARM_RUNS if r not in got]
    if missing:
        raise ValueError(f"runs is missing the ASE arm's {missing} (D7); the ASE "
                         f"arm is required whatever else is configured, got "
                         f"{sorted(got)}")
    _validate_run_indices(runs)
    if runs["dnull"]["astu_effects"] != "zero":
        raise ValueError("dnull.astu_effects must be 'zero' (Codex-R2 B2)")
    extra = sorted(got - set(ASE_ARM_RUNS))
    if not extra:
        return
    # All-or-nothing PER ARM: a half-configured arm would produce output that
    # reads like the arm and is missing a tier, and nothing downstream knows how
    # many tiers the arm is supposed to have.
    # ⛔ ONE extra arm per config file, never the union: each arm's s04 entry
    # gate demands --runs equal exactly ITS runs, so a config carrying both is
    # unbuildable by construction (Codex 2026-09-06) — refuse it here, where
    # the message can say why, not at launch with two contradictory gates.
    allowed = {frozenset(ASTU_ARM_RUNS), frozenset(ACTV_ARM_RUNS),
               frozenset(ASE_SCAN_RUNS)}
    if frozenset(extra) not in allowed:
        raise ValueError(
            f"the only runs allowed beside the ASE arm are the ASTU arm's "
            f"{sorted(ASTU_ARM_RUNS)}, the ACTV arm's "
            f"{sorted(ACTV_ARM_RUNS)}, or the ASE scan tiers "
            f"{sorted(ASE_SCAN_RUNS)} — one arm per config file, all-or-none "
            f"(their entry gates contradict on --runs); got {extra}")
    if set(ACTV_ARM_RUNS) <= got:
        _validate_actv_runs(runs)
    if not set(ASTU_ARM_RUNS) <= got:
        return
    for r in ASTU_ARM_RUNS:
        mode = runs[r].get("astu_effects")
        if mode != "tier_e":
            raise ValueError(f"{r}.astu_effects must be 'tier_e', got {mode!r}")
        if "astu_e" not in runs[r]:
            raise ValueError(f"{r} needs astu_e (this run's effect size); "
                             f"⛔ there is no default")
        try:
            float(runs[r]["astu_e"])
        except (TypeError, ValueError):
            raise ValueError(f"{r}.astu_e must be a number, got "
                             f"{runs[r]['astu_e']!r}")
        # 老板 2026-09-02 (verbatim): 「定了 ase 是 0.5」 -- the ASTU arm holds ASE
        # at the null so that what moves between its tiers is ASTU alone.
        if float(runs[r]["alpha_A"]) != 0.5:
            raise ValueError(f"{r}.alpha_A must be 0.5: the ASTU arm holds ASE "
                             f"at the null, got {runs[r]['alpha_A']}")
    if float(runs["astu_null"]["astu_e"]) != 0.0:
        # The null run is the denominator of every false-positive rate the arm
        # reports; an "almost zero" tier would poison it silently.
        raise ValueError("astu_null.astu_e must be exactly 0.0, got "
                         f"{runs['astu_null']['astu_e']!r}")


def _validate_actv_runs(runs):
    """The ACTV arm's five per-cell-type runs (contract v1-draft5 §2).

    Structure, not numbers: every actv run carries `alpha_A_by_ct` and
    `astu_e_by_ct` as dicts keyed by the SAME two roster labels (键=花名册 CT
    标签逐字, 🐟 列名定案 — JSON dicts, ⛔ never positional _ct1/_ct2 columns).
    The tier values themselves live in the config with their provenance
    comments (design §三 recipes; 1.24 from astu_level_solve.py).
    """
    label_sets = set()
    for r in ACTV_ARM_RUNS:
        c = runs[r]
        if c.get("astu_effects") != "ct_e":
            raise ValueError(f"{r}.astu_effects must be 'ct_e', got "
                             f"{c.get('astu_effects')!r}")
        if "alpha_A" in c:
            raise ValueError(f"{r}: scalar alpha_A is forbidden beside "
                             f"alpha_A_by_ct — one source of truth per run")
        for key in ("alpha_A_by_ct", "astu_e_by_ct"):
            d = c.get(key)
            if not isinstance(d, dict) or len(d) != 2:
                raise ValueError(f"{r}.{key} must be a dict with exactly two "
                                 f"cell-type keys, got {d!r}")
            for v in d.values():
                float(v)
            label_sets.add(frozenset(d))
        for a in c["alpha_A_by_ct"].values():
            if not 0.0 < float(a) < 1.0:
                raise ValueError(f"{r}.alpha_A_by_ct value {a!r} outside (0,1)")
    if len(label_sets) != 1:
        raise ValueError(f"actv runs disagree on cell-type labels: "
                         f"{sorted(sorted(s) for s in label_sets)} — one roster, "
                         f"one label set, every run")


def config_hash(cfg):
    """Canonical sha256 over the config content (key-sorted JSON)."""
    payload = json.dumps(cfg, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]


def resolve_path(cfg_dir, maybe_relative):
    if maybe_relative is None:
        return None
    return maybe_relative if os.path.isabs(maybe_relative) else os.path.join(cfg_dir, maybe_relative)
