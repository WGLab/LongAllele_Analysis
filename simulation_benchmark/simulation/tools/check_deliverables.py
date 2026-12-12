#!/usr/bin/env python3
"""Assert the BAM deliverable set is exactly what the design asks for (§4 F6).

    python3 simulation/tools/check_deliverables.py --config simulation/sim_config.yaml \
        --dir <deliver> [--stage primary|mixtures|all]

Exit status is 1 if the set on disk is not exactly the expected set.

Why this exists, and why it is not part of the pipeline that produces the files:
every acceptance check we have (check_paired_panels, the split tool's own verify,
the test suite) runs INSIDE the step that makes the thing it checks. They can all
pass while the step never runs at all -- which is exactly the shape that got
through on 2026-08-29: the design asks for 12 per-panel BAMs, the pipeline emitted
one merged file per run, and nothing said so because nothing was looking at the
SET of files. A missing deliverable has no code path to fail in.

Two rules follow, and both are deliberate:

  * the expected set's DIMENSIONS are derived from the config's platform x panel
    matrix and run list, never hardcoded. A count (like "12") goes stale the
    moment the matrix changes, and a gate that goes stale silently is worse than
    no gate. The name GRAMMAR itself is hardcoded here, because the grammar is
    the design's rule rather than a config value -- so changing the ratified
    naming convention means changing this file too, and the docstring says so
    instead of implying the gate follows automatically (Codex 2026-08-29).
  * set equality is checked in BOTH directions. An unexpected file is a failure,
    not a curiosity: `sim_*_P_pacbio.bam` was producible by omitting one optional
    flag, arrived empty, and looked like a deliverable to anyone running `ls`.

What this gate still does NOT establish (stated so nobody reads a green as more
than it is): it checks the SET, that the run in the name matches the run in the
reads, and -- given the molecule manifest -- that the reads belong to the PANEL
the name claims. It does not verify the right platform's reads, the right
mixture recipe or cell composition, or that the index matches the BAM.

On the panel check after 2026-08-30, when panels became separate simulations and
the splitter was deleted: this check was NOT dropped, and the reason is worth
stating because dropping it looks reasonable. Simulating one panel per run makes
it impossible for a read to be in the wrong panel's file. It does NOT make it
impossible for the file to be MISNAMED -- `--panel F` written out as `..._P_...`
produces a self-consistent, correctly partitioned, wrongly labelled deliverable,
and every set-level property survives it. The construction guarantee moved the
risk from routing to labelling; it did not remove it, and this is the only check
that sees the difference.

snow, 2026-08-29. Written by the auditor rather than by the producer on purpose:
a producer and its own verify are by the same hand, so they can be wrong
together. Hardened after a Codex adversarial review the same day.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import config_hash, load_config  # noqa: E402
# The D4 QNAME grammar has one authoritative reader, and s06 already uses it. This gate was hand-splitting on ':' instead -- so a change to D4 would have
# carried the other two consumers along and left only this one silently
# misreading (zhanggui 2026-08-29). Sharing HOW TO READ is not the same as
# sharing WHAT COUNTS AS RIGHT: the expected file set and the panel verdict stay
# here, derived independently of anything the producer computes.
from simulation.s05_realize_reads import parse_qname  # noqa: E402

# config names the mixture dimension `arms: [full, part]` while the file name
# carries the panel (`mix_{recipe}_{phas}_{plat}.bam`, design §2.5). They are the
# same distinction under two names -- full arm = Panel-F, part arm = Panel-P.
# Mapped explicitly, and an unknown label is an error rather than a guess: this
# is precisely the kind of quiet rename that produces a deliverable set nobody
# can match against the design.
ARM_TO_PANEL = {"full": "F", "part": "P"}


def expected_primary(cfg):
    """{name: (run, panel, platform, expected_run_set)} from
    platforms.<plat>.panels x runs. The run set is what the QNAMEs must carry."""
    out = {}
    for plat, spec in cfg["platforms"].items():
        panels = spec.get("panels")
        if not panels:
            raise ValueError(f"platforms.{plat}.panels is empty or missing")
        for run in cfg["runs"]:
            for panel in panels:
                out[f"sim_{run}_{panel}_{plat}.bam"] = (run, panel, plat, {run})
    return out


def expected_mixtures(cfg):
    mix = cfg.get("mixtures")
    if not mix:
        return {}
    if mix.get("on_hold"):
        # 老板 2026-08-30 put the cell view on hold ("cell 这个我们之后还得单独
        # 讨论设计。目前专注于前面 bulk。"). Refusing here rather than returning
        # {} is deliberate: an empty expectation set passes, and a gate that
        # passes is indistinguishable from a gate that checked something. The
        # caller asked what the mixture deliverables are; the honest answer is
        # that the question does not currently have one.
        raise ValueError(
            "mixtures.on_hold is true — the cell view is on hold (老板 "
            "2026-08-30) and the 8 mixture BAMs are not produced, so this gate "
            "has nothing to expect. Run with --stage primary, which checks the "
            "12 deliverables that ARE in scope. If mixtures are back in scope, "
            "clear mixtures.on_hold in the config; do not special-case it here.")
    out = {}
    for plat in mix["platforms"]:
        for recipe in mix["recipes"]:
            for arm in mix["arms"]:
                if arm not in ARM_TO_PANEL:
                    raise ValueError(
                        f"mixtures.arms carries {arm!r}, which this gate cannot "
                        f"map to a panel; known: {sorted(ARM_TO_PANEL)}. Fix the "
                        f"mapping here and in the design's file-naming rule "
                        f"together -- do not guess.")
                panel = ARM_TO_PANEL[arm]
                # A KNOWN arm label can still map onto a panel the platform does
                # not carry -- mixtures on a PacBio-like platform would expect a
                # `_P_` file the matrix forbids. Raising on the unknown label was
                # never enough (Codex 2026-08-29).
                carried = cfg["platforms"].get(plat, {}).get("panels", [])
                if panel not in carried:
                    raise ValueError(
                        f"mixtures ask for arm {arm!r} (panel {panel}) on "
                        f"platform {plat!r}, whose matrix carries {list(carried)}. "
                        f"The mixture dimension and the platform matrix disagree; "
                        f"fix the config rather than emit an impossible name.")
                # A mixture is a merge of the two runs its recipe names, so the
                # set of runs in its QNAMEs is knowable from the config too.
                # Exempting mixtures entirely (the earlier choice) let one
                # mixture pass under another mixture's name whenever their run
                # pairs differ (Codex 2026-08-29).
                spec = mix["recipes"][recipe]
                want = {spec[k]["run"] for k in ("ct1", "ct2") if k in spec}
                out[f"mix_{recipe}_{panel}_{plat}.bam"] = (
                    recipe, panel, plat, want or None)
    return out


def _pysam():
    """Hard requirement, not a nicety. An earlier version degraded to a
    name-only check when pysam was missing -- and a name-only check reports
    GREEN on a directory of correctly named non-BAM files (Codex 2026-08-29).
    A gate that cannot inspect content must refuse to answer, not pass."""
    try:
        import pysam
    except ImportError as exc:
        raise RuntimeError(
            "pysam is required: without it this gate can only compare names, "
            "and would report success on correctly named files that are not "
            "BAMs at all. Refusing to run rather than answer with less than "
            "was asked.") from exc
    return pysam


def panel_mismatches(path, want_panel, mol_panel):
    """How many reads in this file belong to a molecule assigned to the OTHER
    panel (0 when the file is what its name says).

    Applies to mixtures too: a mixture merges two RUNS, but each molecule still
    carries its panel, so `mix_{recipe}_{F|P}_{plat}.bam` is checkable by exactly
    the same route. Restricting this to `sim_*` was an oversight, not a design
    limit -- and it would have left the mixture half of the delivery with its
    identity unverified while the gate reported green.

    This is the discriminative form of design F9's P4. xiaoxiong proposed it as
    "P's isoform set strictly contains F's, and the difference is all
    non-covering isoforms" -- right in spirit, but not computable from the
    deliverables alone: the QNAME carries an isoform ORDINAL and no gene id, so
    an ordinal cannot be attributed to a gene without the manifest, and the
    ordinal-level statement already lives at the manifest layer
    (check_paired_panels #5). Routed by molecule instead, it is stronger for the
    case that matters: two files whose contents are SWAPPED keep every set-level
    property -- disjoint, non-empty, correctly named, right run -- and only the
    molecule's own panel assignment tells them apart.
    """
    pysam = _pysam()
    bad = unresolved = 0
    with pysam.AlignmentFile(path, "rb") as fh:
        for rec in fh:
            try:
                serial = parse_qname(rec.query_name or "")["serial"]
            except ValueError:
                continue                      # already reported as BAD QNAME
            got = mol_panel.get(f"m{serial}")
            if got is None:
                unresolved += 1               # NOT innocent -- see below
            elif got != want_panel:
                bad += 1
    return bad, unresolved


def read_stats(path):
    """(n_reads, runs_seen, n_malformed). `runs_seen` comes from the QNAME's run
    field (`{run}:{cell}:{hap}:{isoform_ordinal}:{serial}`, ROADMAP D4). It is
    what lets the gate say something about WHICH deliverable a file is, not
    merely that a file by that name exists -- permuted run labels, or one BAM
    copied under every expected name, are otherwise invisible to a set check.

    Every read is examined, not a head sample: an earlier version looked at the
    first 64, which passes a file whose first 64 reads are right and whose
    remainder is not (Codex 2026-08-29). The scan is already iterating every
    record to count them, and the run set stays tiny, so this costs nothing.

    A QNAME with no run field is counted as malformed rather than skipped.
    Skipping it was a false green: a BAM whose names carry no run field at all
    would satisfy the run check vacuously.
    """
    pysam = _pysam()
    runs, n, malformed, bad_alpha = set(), 0, 0, 0
    with pysam.AlignmentFile(path, "rb") as fh:
        if not fh.has_index():
            raise RuntimeError(f"{os.path.basename(path)}: index unusable")
        for rec in fh:
            n += 1
            try:
                runs.add(parse_qname(rec.query_name or "")["run"])
            except ValueError:
                # Strict D4: a four-field or six-field name, a hap that is not
                # A/B, or a non-numeric serial all land here. The hand-rolled
                # split accepted every one of them.
                malformed += 1
            # F9.5 contract 1, checked where the contract is actually consumed:
            # SCOTCH folds on (CB, UMI) and reads both as nucleotide sequence, so
            # a tag outside ACGT is wrong for the consumer even though nothing on
            # the generation side would notice. The producer asserts this at
            # write time; this is the same claim checked on the delivered file,
            # by someone who did not write it.
            for tag in ("CB", "UB"):
                try:
                    val = rec.get_tag(tag)
                except KeyError:
                    continue
                if set(str(val)) - set("ACGT"):
                    bad_alpha += 1
                    break
    return n, runs, malformed, bad_alpha


def load_molecule_panels(paths):
    """molecule_id -> panel, from the S4 molecule manifests (the same input the
    split tool routes on). Optional: without them the gate still checks shape,
    name and run, and says so rather than implying it checked identity.

    Accepts SEVERAL paths, comma-separated. The manifest is written per run
    (`molecule_manifest_{run}.parquet`), so one path covers one of the four runs
    -- and a molecule missing from the map is unresolvable, not innocent. Passing
    a single manifest against all twelve deliverables would leave nine of them
    unchecked while the gate reported no problems; `panel_mismatches` therefore
    counts unresolvable reads and the caller reports them.
    """
    from simulation.common.io import read_table
    out = {}
    for path in [p.strip() for p in str(paths).split(",") if p.strip()]:
        df = read_table(path)
        for mol, panel in zip(df["molecule_id"], df["panel"]):
            prior = out.get(mol)
            if prior is not None and prior != panel:
                raise ValueError(
                    f"molecule {mol} is assigned to {prior!r} in one manifest "
                    f"and {panel!r} in another; the manifests disagree")
            out[mol] = panel
    if not out:
        raise ValueError(f"no molecules loaded from {paths!r}")
    return out


# The four-way partition s06 writes. Checked as a SET, not just for value
# sanity: an extra integer key silently inflates the sum and reds a correct
# delivery, and a subset can sum to the right number by luck (Codex 2026-08-30).
# If s06 ever adds a category this gate must be looked at, not adapt quietly.
_RECORD_CLASSES = frozenset(("primary", "secondary", "supplementary", "unmapped"))


def producer_counts(directory, expected_names):
    """{deliverable name: (record_count | None | "unreadable", path)} from the
    s06 provenance the producer wrote when it published that BAM.

    Restores the one guarantee the deleted splitter's `audit_*.json` had carried:
    an expected record count from BEFORE the file was published, so a deliverable
    replaced or truncated AFTERWARDS is visible. Every other check here passes on
    such a file -- the name, the index, the run field, the panel, non-empty -- and
    on 2026-08-30 this project actually lost a result to a file being overwritten
    after it was produced, so it is not a hypothetical failure mode.

    Not circular, and the reason is the separation rather than the arithmetic:
    the producer counts while it writes, in tag_bam, and this gate re-opens the
    published file later through different code. Two observations of the same
    records, separated by time and by code path -- which is what it takes to see
    a change that happened in between (§2f, zhanggui 2026-08-30).

    WHAT A GREEN HERE DOES NOT MEAN: the counts matching says the record count
    did not change. It does NOT say the file was not swapped -- another BAM with
    the same number of records passes. Catching that needs a fingerprint of the
    published file, which s06 does not currently write. Stated here because the
    next reader will otherwise take this for an integrity check (xiaoxiong).

    Names are DERIVED from the expected set, never discovered by listing: a scan
    checks the files that happen to have provenance, which is the same shape as
    a gate that grades the jobs that happened to run.

    NOTHING RAISES OUT OF HERE. Every failure to read one file becomes that
    file's verdict, because the first version let a single malformed json --
    invalid syntax, a top-level array, a permission error -- end the whole report
    and take the other eleven deliverables with it (Codex 2026-08-30). A gate
    that dies on the first bad file cannot say which files were fine.
    """
    out = {}
    for name in expected_names:
        path = os.path.join(directory, f"provenance_s06_tag_{name}.json")
        if not os.path.exists(path):
            out[name] = (None, path)
            continue
        try:
            with open(path) as fh:
                payload = json.load(fh)
            counts = payload["extra"]["audit"]["record_counts"]
        except Exception:
            out[name] = ("unreadable", path)
            continue
        if not isinstance(counts, dict) or set(counts) != _RECORD_CLASSES:
            out[name] = ("unreadable", path)
            continue
        if any(isinstance(v, bool) or not isinstance(v, int) or v < 0
               for v in counts.values()):
            out[name] = ("unreadable", path)
            continue
        out[name] = (sum(counts.values()), path)
    return out


def check(cfg, directory, stage="all", mol_panel=None):
    """Returns (expected, actual, lines, problems). No molecule map is itself a
    problem, not a footnote: panel identity is the ONLY check that separates two
    deliverables whose contents were swapped -- every set-level property (present,
    named right, non-empty, right run, mutually disjoint) survives a swap intact.
    Printing a note and exiting 0 let an operator who forgot one environment
    variable collect a green light for a delivery nobody had checked
    (zhanggui 2026-08-29). A gate that cannot run its load-bearing check must not
    report success."""
    expected = {}
    if stage in ("primary", "all"):
        expected.update(expected_primary(cfg))
    if stage in ("mixtures", "all"):
        expected.update(expected_mixtures(cfg))
    if mol_panel is None:
        problems_head = ["NO IDENTITY CHECK -- --molecules was not supplied, so "
                         "no file's panel identity was verified; swapped or "
                         "mis-routed contents keep every other property this "
                         "gate looks at, so the rest of a green means less than "
                         "it appears"]
    else:
        problems_head = []
    _pysam()          # once, up front: "this gate cannot run without pysam" has
                      # to be checked before the set comparison, or a directory
                      # with nothing to inspect exits 0 without it ever being
                      # imported (Codex 2026-08-29).
    entries = os.listdir(directory)
    actual = {f for f in entries
              if f.endswith(".bam") and os.path.isfile(os.path.join(directory, f))}
    problems, lines, per_file_counts = list(problems_head), [], {}

    # Near-misses are the point: a set check that only looks at exact `.bam`
    # names ignores `x.bam.partial`, `x.BAM`, `x.bam.tmp`, and a DIRECTORY named
    # `x.bam` -- each of which looks like a deliverable to a person running `ls`,
    # which is the audience this gate has (Codex 2026-08-29).
    for f in sorted(entries):
        full = os.path.join(directory, f)
        low = f.lower()
        if f in actual:
            continue
        # s06 writes provenance_s06_tag_<deliverable>.json BESIDE the BAM, so
        # every one of the twelve contains ".bam." and would be flagged STRAY by
        # the rule below -- twelve false reds on a correct delivery, which is the
        # kind that teaches people to skim the section (F9.6). Exempted by the
        # exact name this gate itself derives, not by a loose ".json" pattern:
        # a json that is not one of ours is still a stray.
        if f.startswith("provenance_s06_tag_") and f.endswith(".json") and \
                f[len("provenance_s06_tag_"):-len(".json")] in expected and \
                os.path.isfile(full):
            # `isfile` because the exemption reserves a NAME, and a directory or
            # a broken symlink sitting on that name is not our provenance -- the
            # comment claimed "our own", so the code has to check more than the
            # spelling (Codex 2026-08-30).
            continue
        if os.path.isdir(full) and low.endswith(".bam"):
            problems.append(f"NOT A FILE {f} -- a directory named like a deliverable")
        # Suffix boundaries, not a substring test: `.bam in low` flagged
        # `notes.bamboo`, and `endswith(".tmp")` alone flagged `run.log.tmp`
        # (Codex 2026-08-29). Only names that are, or are leftovers of, a BAM.
        elif low.endswith(".bam") or low.endswith(".cram") or \
                (".bam." in low and not low.endswith((".bai", ".csi"))) or \
                (low.endswith((".partial", ".tmp")) and ".bam" in low):
            problems.append(f"STRAY     {f} -- looks like a deliverable or a "
                            f"leftover of one, but is not part of the expected set")

    missing = sorted(set(expected) - actual)
    unexpected = sorted(actual - set(expected))
    for name in missing:
        problems.append(f"MISSING   {name}")
    for name in unexpected:
        problems.append(f"UNEXPECTED {name} -- not implied by the config's "
                        f"platform x panel matrix")

    for name in sorted(set(expected) & actual):
        path = os.path.join(directory, name)
        meta = expected[name]
        link = " (symlink)" if os.path.islink(path) else ""
        # .csi as well as .bai: htslib writes either, and rejecting a usable
        # index on its name alone is a false red (Codex 2026-08-29).
        idxs = [path + ext for ext in (".bai", ".csi")]
        present = [i for i in idxs if os.path.exists(i)]
        if not present:
            problems.append(f"NO INDEX  {name} (neither .bai nor .csi)")
        elif all(os.path.getsize(i) == 0 for i in present):
            problems.append(f"EMPTY INDEX {os.path.basename(present[0])} "
                            f"(present but zero bytes)")
        if os.path.getsize(path) == 0:
            problems.append(f"ZERO BYTES {name}")
            lines.append(f"  {name}  0 bytes{link}")
            continue
        try:
            n, runs, malformed, bad_alpha = read_stats(path)
        except Exception as exc:
            # One unreadable file must not end the report. The audience for this
            # gate wants the whole list of what is wrong, not the first thing
            # that raised -- a traceback hides the other eleven files.
            problems.append(f"UNREADABLE {name} -- {exc}")
            lines.append(f"  {name}  unreadable{link}")
            continue
        note = f"{n} reads" + (f", runs {sorted(runs)}" if runs else "")
        if n and bad_alpha:
            problems.append(
                f"TAG ALPHABET {name} -- {bad_alpha}/{n} reads carry a CB/UB tag "
                f"outside {{A,C,G,T}}; SCOTCH folds on (CB, UMI) as nucleotide "
                f"sequence, so this is wrong downstream while nothing upstream "
                f"would report it (design F9.5 contract 1)")
        if n and malformed:
            problems.append(
                f"BAD QNAME {name} -- {malformed}/{n} reads carry no run field; "
                f"ROADMAP D4 says every QNAME does, so the run check would pass "
                f"vacuously on them")
        # Primary deliverables carry exactly one run; the run is in the name and
        # in every QNAME, so they must agree. This is the cheap half of the class
        # a pure set check misses entirely: permuted run labels, or one BAM
        # copied under every expected name. Mixtures merge two runs by design and
        # are exempt.
        want_runs = meta[3]
        if n and want_runs is not None and runs != want_runs:
            problems.append(
                f"WRONG RUN {name} -- expected reads from {sorted(want_runs)}, "
                f"found {sorted(runs)}; the file is not the deliverable it is "
                f"named as")
        if n and mol_panel is not None:
            bad, unresolved = panel_mismatches(path, meta[1], mol_panel)
            if unresolved:
                # Silently skipping molecules the map does not know would turn a
                # partial check into a clean bill of health: hand the gate one
                # run's manifest against twelve deliverables and nine of them go
                # unverified while it reports nothing.
                problems.append(
                    f"UNVERIFIED {name} -- {unresolved}/{n} reads name a molecule "
                    f"absent from the supplied manifest(s); pass every run's "
                    f"manifest (comma-separated) or this file's panel identity "
                    f"is not actually checked")
            if bad:
                problems.append(
                    f"WRONG PANEL {name} -- {bad}/{n} reads belong to molecules "
                    f"assigned to the other panel; swapped or mis-routed "
                    f"contents keep every set-level property, so only this "
                    f"catches them")
        if n == 0:
            # An empty file for a panel the platform IS supposed to carry means
            # no read was routed there. Under the paired design every gene is in
            # both panels, so this is a real failure, not an informative empty.
            problems.append(f"NO READS  {name} (file exists but holds 0 reads)")
        per_file_counts[name] = n
        lines.append(f"  {name}  {note}{link}")
    # Compare what the producer recorded writing against what is on disk now.
    # Only for files we actually counted: a MISSING file has already said so, and
    # repeating it as "no provenance either" is the same fact twice -- noise that
    # trains a reader to skim the section (F9.6c).
    # Primary deliverables only. Mixtures are S8 products; no s06 invocation
    # writes a provenance for them, so asking for one would red every valid
    # mixture the moment mixtures come off hold -- a check that fires on correct
    # work, discovered before it could (Codex 2026-08-30).
    for name, (declared, ppath) in sorted(
            producer_counts(directory,
                            sorted(n for n in expected
                                   if n.startswith("sim_"))).items()):
        if name not in per_file_counts:
            continue
        if declared is None:
            problems.append(
                f"NO PRODUCER RECORD {name} — the file is present but "
                f"{os.path.basename(ppath)} is not, and s06 writes it after "
                f"publishing the BAM, so that invocation did not finish. Nothing "
                f"says how many records this file is supposed to hold")
        elif declared == "unreadable":
            problems.append(
                f"UNREADABLE PRODUCER RECORD {name} — "
                f"{os.path.basename(ppath)} has no usable "
                f"extra.audit.record_counts (missing, or a non-integer / "
                f"negative entry). Not treated as absent: a malformed record is "
                f"a different problem from a missing one")
        elif declared != per_file_counts[name]:
            problems.append(
                f"RECORD COUNT {name} holds {per_file_counts[name]} records, "
                f"s06 recorded writing {declared} (difference "
                f"{per_file_counts[name] - declared:+d}) — the file changed "
                f"after it was published")

    return expected, actual, lines, problems, per_file_counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--dir", required=True, help="directory holding the BAMs")
    ap.add_argument("--molecules", default=None,
                    help="S4 molecule manifest(s), comma-separated — one per "
                         "run; enables the panel-identity check (without them, "
                         "contents are unverified)")
    ap.add_argument("--stage", default="all",
                    choices=("primary", "mixtures", "all"),
                    help="mixtures come from S8; use 'primary' before it "
                         "exists, and while mixtures.on_hold is set (any stage "
                         "that includes mixtures then fails rather than passing "
                         "on an empty expectation)")
    a = ap.parse_args(argv)

    cfg = load_config(a.config)
    mol = load_molecule_panels(a.molecules) if a.molecules else None
    expected, actual, lines, problems, per_file_counts = check(
        cfg, a.dir, a.stage, mol)
    print(f"expected {len(expected)} deliverable(s) from {a.config} "
          f"[stage={a.stage}]; found {len(actual)} BAM(s) in {a.dir}")
    for ln in lines:
        print(ln)

    # Config drift, kept after S6c was deleted. It used to be recorded by the
    # splitter (S5's hash vs the hash at split time); the same signal is in each
    # deliverable's own s06 provenance, so it is recomputed here instead of being
    # lost with the stage that reported it.
    #
    # NOT a failure and not on the exit code: config files legitimately change
    # between producing a batch and checking it, and a red for that would be a
    # false red every time (F9.6). It is printed because this gate is the single
    # post-array page a person reads, and a record nobody reads is worth what it
    # is read (F9.6c) -- with WHICH deliverable drifted and both hashes, so the
    # note says where to look rather than only that something moved.
    now_hash = config_hash(cfg)   # the config THIS invocation was given
    drifted = []
    for name in sorted(actual):
        ppath = os.path.join(a.dir, f"provenance_s06_tag_{name}.json")
        if not os.path.exists(ppath):
            continue
        try:
            with open(ppath) as fh:
                was = json.load(fh).get("config_hash")
        except Exception:
            continue
        if was and was != now_hash:
            drifted.append(f"{name}: produced under {str(was)[:8]}, this check "
                           f"was given {str(now_hash)[:8]}")
    if drifted:
        print("\nNOTE  produced under a different config than the one passed to "
              "--config (not a failure, exit code unaffected). This is "
              "disagreement with THIS invocation's config, which is not the same "
              "claim as one config file having changed over time — passing a "
              "different but valid config prints exactly this:")
        for line in drifted:
            print(f"  - {line}")

    if problems:
        print("\nFAILED:")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("  deliverable set matches the config exactly")
    return 0


if __name__ == "__main__":
    sys.exit(main())
