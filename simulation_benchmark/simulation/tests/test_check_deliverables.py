"""The deliverable-set gate, exercised by putting each defect back in.

Every case here is a shape that actually reached, or could have reached, a
delivery directory on 2026-08-29: a merged BAM instead of per-panel files, an
extra empty PacBio-P file from an omitted flag, a `.partial` left by a failed
run. A green from this gate is only worth what these cases prove, so they live
in the suite rather than in someone's scratch directory.

Cases I-VI came from my own adversarial pass, VII-IX from a Codex review of the
gate (a name with no run field passed vacuously; a head sample missed a wrong
tail; a substring test flagged `notes.bamboo`).
"""
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

pysam = pytest.importorskip("pysam")

from simulation.common.config import load_config  # noqa: E402
from simulation.tools.check_deliverables import (  # noqa: E402
    check, expected_primary, expected_mixtures)

CFG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "sim_config.yaml")
HDR = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10000}]}


def _write_bam(path, qnames):
    with pysam.AlignmentFile(path, "wb", header=HDR) as fh:
        for q in qnames:
            rec = pysam.AlignedSegment()
            rec.query_name = q
            rec.query_sequence = "ACGT"
            rec.flag = 0
            rec.reference_id = 0
            rec.reference_start = 100
            rec.mapping_quality = 60
            rec.cigar = [(0, 4)]
            rec.query_qualities = pysam.qualitystring_to_array("IIII")
            fh.write(rec)
    pysam.index(path)


def _good_dir(tmp_path, cfg):
    """The 12 primary deliverables, QNAMEs carrying the run (ROADMAP D4)."""
    d = tmp_path / "deliver"
    d.mkdir()
    for name in expected_primary(cfg):
        run = name.split("_")[1]
        _write_bam(str(d / name), [f"{run}:c1:A:0:{i}" for i in range(8)])
    return d


@pytest.fixture
def cfg():
    # Paired/ONT-F: the arm these deliverable tests are written against. See
    # _paired_cfg above for why it is stated rather than read.
    return _paired_cfg(load_config(CFG))


# PacBio was shelved in the production config 2026-08-30 (老板: 主要攻克 ont 吧现在).
# Tests of MULTI-PLATFORM behaviour build their own config rather than borrowing
# production's: letting them collapse onto one platform would leave that logic
# untested while staying green.
# The production config is whatever the campaign runs today (natural / ONT / [R]
# since 2026-08-31). These tests are about the DERIVATION and about F/P
# deliverables, so they state the matrix they want instead of borrowing the live
# one -- otherwise they go red when the campaign moves, which says nothing about
# the code.
def _paired_cfg(cfg):
    c = dict(cfg, platforms={"ont": {"panels": ["F"]}})
    c["panels"] = dict(cfg["panels"], mode="paired")
    return c


def _two_platform(cfg):
    c = dict(cfg, platforms={"ont": {"panels": ["F"]},
                             "pacbio": {"panels": ["F"]}})
    c["panels"] = dict(cfg["panels"], mode="paired")
    return c


def _problems(cfg, d):
    return check(cfg, str(d), "primary")[3]


def test_derivation_is_not_hardcoded(cfg):
    # 4 = ONT x {F} x 4 runs. Was 12 until 老板 cut Panel-P and then shelved
    # PacBio, both 2026-08-30.
    assert len(expected_primary(cfg)) == 4
    assert len(expected_primary(_two_platform(cfg))) == 8
    # 6 = 2 arms x 3 recipes x ONT. Was 8 until 老板 cut `unbalanced` 2026-08-30.
    # The hold is lifted on this local copy because what is under test is the
    # DERIVATION, not whether the stage is currently in scope -- the same reason
    # the depth tests state their own target instead of reading production's.
    # Both the hold and the arm/matrix inconsistency are lifted on this local
    # copy: what is under test is the DERIVATION. Leaving `part` in while ONT
    # carries only Panel-F is a real latent conflict, pinned by its own test
    # below -- the gate refuses that pairing rather than emitting a name that
    # cannot exist.
    unheld = dict(cfg, mixtures=dict(cfg["mixtures"], on_hold=False,
                                     arms=["full"]))
    assert len(expected_mixtures(unheld)) == 3
    assert expected_primary(cfg)["sim_a10_F_ont.bam"][3] == {"a10"}
    # A platform carrying two panels must still expand to two deliverables. The
    # production config has no such platform since Panel-P was cut, so without a
    # synthetic one this stopped being tested at all (Codex 2026-08-30).
    both = dict(cfg, platforms={"ont": {"panels": ["F", "P"]},
                                "pacbio": {"panels": ["F"]}})
    names = set(expected_primary(both))
    assert len(names) == 12 and "sim_a10_P_ont.bam" in names
    # a mixture's run set comes from its recipe, so a mixture cannot pass under
    # another mixture's name when their run pairs differ
    assert expected_mixtures(unheld)["mix_ctase_mid_F_ont.bam"][3] == {"a30", "a50"}


def test_a_mixture_arm_the_platform_no_longer_carries_is_refused(cfg):
    """Cutting Panel-P left mixtures.arms still asking for `part`, which maps to
    Panel-P. Latent while mixtures are on hold; the gate must not paper over it
    by emitting a name no platform can produce."""
    import pytest as _pt
    unheld = dict(cfg, mixtures=dict(cfg["mixtures"], on_hold=False))
    with _pt.raises(ValueError, match="whose matrix carries"):
        expected_mixtures(unheld)


def test_correct_set_passes(cfg, tmp_path):
    """Green requires the identity check to have actually run."""
    d = tmp_path / "deliver"
    d.mkdir()
    mols = {}
    for i, name in enumerate(sorted(expected_primary(cfg))):
        run, panel = name.split("_")[1], name.split("_")[2]
        _write_bam(str(d / name), [f"{run}:c1:A:0:{i * 8 + k}" for k in range(8)])
        for k in range(8):
            mols[f"m{i * 8 + k}"] = panel
        _prov6(d, name)
    assert check(cfg, str(d), "primary", mols)[3] == []


def test_no_molecules_is_not_a_green(cfg, tmp_path):
    """An operator who forgot MOLS used to collect a green for a delivery whose
    identity nobody had checked (zhanggui 2026-08-29)."""
    d = _good_dir(tmp_path, cfg)
    assert any("NO IDENTITY CHECK" in p for p in _problems(cfg, d))


def test_missing_deliverable(cfg, tmp_path):
    """The 2026-08-29 shape: the step never ran, so a file simply is not there."""
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_a50_F_ont.bam")
    assert any("MISSING" in p for p in _problems(cfg, d))


def test_unexpected_deliverable(cfg, tmp_path):
    """Omitting the split tool's --panels used to emit an empty PacBio-P BAM."""
    d = _good_dir(tmp_path, cfg)
    _write_bam(str(d / "sim_a50_P_pacbio.bam"), [])
    assert any("UNEXPECTED" in p for p in _problems(cfg, d))


def test_missing_and_empty_index(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_a10_F_ont.bam.bai")
    assert any("NO INDEX" in p for p in _problems(cfg, d))
    open(d / "sim_a10_F_ont.bam.bai", "w").close()
    assert any("EMPTY INDEX" in p for p in _problems(cfg, d))


def test_zero_read_file(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_dnull_F_ont.bam")
    os.remove(d / "sim_dnull_F_ont.bam.bai")
    _write_bam(str(d / "sim_dnull_F_ont.bam"), [])
    assert any("NO READS" in p for p in _problems(cfg, d))


def test_stray_leftovers(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    (d / "sim_a10_P_pacbio.bam.partial").write_text("x")
    assert any("STRAY" in p for p in _problems(cfg, d))


def test_uppercase_extension_is_not_invisible(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    _write_bam(str(d / "sim_a10_P_pacbio.BAM"), ["a10:c1:A:0:0"])
    assert any("STRAY" in p for p in _problems(cfg, d))


def test_directory_named_like_a_deliverable(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    (d / "sim_a10_P_pacbio.bam").mkdir()
    assert any("NOT A FILE" in p for p in _problems(cfg, d))


def test_right_name_wrong_run(cfg, tmp_path):
    """A set check alone cannot see this: correct names, wrong artifacts."""
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_a10_F_ont.bam")
    os.remove(d / "sim_a10_F_ont.bam.bai")
    _write_bam(str(d / "sim_a10_F_ont.bam"), [f"a50:c1:A:0:{i}" for i in range(8)])
    assert any("WRONG RUN" in p for p in _problems(cfg, d))


def test_wrong_run_in_the_tail_only(cfg, tmp_path):
    """Head sampling passed this; every read is examined instead."""
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_a30_F_ont.bam")
    os.remove(d / "sim_a30_F_ont.bam.bai")
    _write_bam(str(d / "sim_a30_F_ont.bam"),
               [f"a30:c1:A:0:{i}" for i in range(70)]
               + [f"a50:c1:A:0:{i}" for i in range(5)])
    assert any("WRONG RUN" in p for p in _problems(cfg, d))


def test_qnames_without_a_run_field_are_not_a_free_pass(cfg, tmp_path):
    d = _good_dir(tmp_path, cfg)
    os.remove(d / "sim_a10_F_ont.bam")
    os.remove(d / "sim_a10_F_ont.bam.bai")
    _write_bam(str(d / "sim_a10_F_ont.bam"), [f"read{i}" for i in range(8)])
    assert any("BAD QNAME" in p for p in _problems(cfg, d))


def test_ordinary_sidecars_are_not_flagged(cfg, tmp_path):
    """False reds cost trust: a gate people learn to ignore protects nothing."""
    d = _good_dir(tmp_path, cfg)
    for f in ("README", "run.log", "provenance.json", "run.log.tmp",
              "README.partial", "notes.bamboo"):
        (d / f).write_text("x")
    problems = _problems(cfg, d)
    assert not any("STRAY" in p or "NOT A FILE" in p for p in problems)


def test_mixture_arm_must_exist_in_the_platform_matrix(cfg):
    """A KNOWN arm label can still name a panel the platform does not carry."""
    bad = dict(cfg)
    bad["platforms"] = {"pacbio": {"panels": ["F"]}}
    bad["mixtures"] = dict(cfg["mixtures"], on_hold=False)  # testing the arm/panel
    bad["mixtures"]["platforms"] = ["pacbio"]               # check, not the hold
    with pytest.raises(ValueError, match="platform matrix|carries"):
        expected_mixtures(bad)


def test_swapped_panels_are_caught_only_with_the_molecule_manifest(cfg, tmp_path):
    """F and P swapped keep every set-level property: both exist, both are named
    correctly, both carry the right run, and they are disjoint. Only the
    molecule's own panel assignment separates them (xiaoxiong's P4, routed by
    molecule because a QNAME's isoform ordinal has no gene attached)."""
    d = tmp_path / "deliver"
    d.mkdir()
    for name in expected_primary(cfg):
        run = name.split("_")[1]
        _write_bam(str(d / name), [f"{run}:c1:A:0:{i}" for i in range(4)])
    # molecules 0..1 are F, 2..3 are P -- but sim_a10_F_ont.bam holds all four
    mol_panel = {"m0": "F", "m1": "F", "m2": "P", "m3": "P"}
    # blind without it -- and now says so instead of exiting green
    blind = check(cfg, str(d), "primary")[3]
    assert any("NO IDENTITY CHECK" in p for p in blind)
    problems = check(cfg, str(d), "primary", mol_panel)[3]
    assert any("WRONG PANEL" in p for p in problems)


def test_one_run_manifest_does_not_quietly_pass_the_other_runs(cfg, tmp_path):
    """The manifest is per run. Handing the gate one of four against all twelve
    deliverables used to leave nine unverified while it reported nothing."""
    d = tmp_path / "deliver"
    d.mkdir()
    for i, name in enumerate(sorted(expected_primary(cfg))):
        run = name.split("_")[1]
        _write_bam(str(d / name),
                   [f"{run}:c1:A:0:{i * 4 + k}" for k in range(4)])
    # serials are unique across runs, so one run's manifest resolves only its
    # own molecules; the map below is the a10 manifest alone
    only_a10 = {}
    for i, name in enumerate(sorted(expected_primary(cfg))):
        run = name.split("_")[1]
        panel = name.split("_")[2]
        if run == "a10":
            for k in range(4):
                only_a10[f"m{i * 4 + k}"] = panel
    problems = check(cfg, str(d), "primary", only_a10)[3]
    assert any("UNVERIFIED" in p for p in problems)
    assert not any("WRONG PANEL" in p for p in problems)


def test_non_d4_qnames_that_the_hand_rolled_split_used_to_accept(cfg, tmp_path):
    """Four fields, a hap that is not A/B, a non-numeric serial: each satisfies
    "has a colon", which is all the gate used to require. The shared D4 parser
    rejects them, which is the point of using it rather than splitting by hand."""
    d = _good_dir(tmp_path, cfg)
    for bad in (["a10:c1:A:0"],                       # four fields
                ["a10:c1:X:0:1"],                     # hap not A/B
                ["a10:c1:A:0:notanumber"]):           # serial not numeric
        os.remove(d / "sim_a10_F_ont.bam")
        os.remove(d / "sim_a10_F_ont.bam.bai")
        _write_bam(str(d / "sim_a10_F_ont.bam"), bad * 4)
        assert any("BAD QNAME" in p for p in _problems(cfg, d)), bad


def test_tag_alphabet_is_checked_where_the_consumer_reads_it(cfg, tmp_path):
    """F9.5 contract 1. The generator asserts it at write time; this is the same
    claim re-checked on the delivered file by someone who did not write it —
    a base-32 UMI is perfectly legal to the producer and wrong to SCOTCH."""
    d = _good_dir(tmp_path, cfg)
    p = d / "sim_a10_F_ont.bam"
    os.remove(p)
    os.remove(str(p) + ".bai")
    with pysam.AlignmentFile(str(p), "wb", header=HDR) as fh:
        for i in range(4):
            rec = pysam.AlignedSegment()
            rec.query_name = f"a10:c1:A:0:{i}"
            rec.query_sequence = "ACGT"
            rec.flag = 0
            rec.reference_id = 0
            rec.reference_start = 100
            rec.mapping_quality = 60
            rec.cigar = [(0, 4)]
            rec.query_qualities = pysam.qualitystring_to_array("IIII")
            rec.set_tag("CB", "ACGTACGT")
            rec.set_tag("UB", "MZ27QRS4")        # base-32, legal upstream
            fh.write(rec)
    pysam.index(str(p))
    assert any("TAG ALPHABET" in x for x in _problems(cfg, d))


def _prov6(d, name, records=8, config_hash="cfg0", counts=None):
    """One s06 provenance beside a deliverable, in the shape the producer writes
    (extra.audit.record_counts, keyed by record class)."""
    import json
    if counts is None:
        counts = {"primary": records, "secondary": 0, "supplementary": 0,
                  "unmapped": 0}
    (d / f"provenance_s06_tag_{name}.json").write_text(json.dumps(
        {"stage": f"s06_tag_{name}", "config_hash": config_hash,
         "extra": {"audit": {"record_counts": counts}}}))


def _prov6_all(d, cfg, config_hash="cfg0"):
    for name in expected_primary(cfg):
        if (d / name).exists():
            _prov6(d, name, config_hash=config_hash)


def test_producer_count_is_compared_against_a_rescan(cfg, tmp_path):
    """The guarantee the deleted splitter's audit used to carry: an expected
    count from BEFORE publication, so a file changed AFTERWARDS is visible.
    Producer and verifier stay two pieces of code separated by time (§2f)."""
    d = _good_dir(tmp_path, cfg)                       # 8 records per file
    _prov6_all(d, cfg)
    assert not any("RECORD COUNT" in p for p in _problems(cfg, d))
    # truncated after publication: every other check still passes on this file
    os.remove(d / "sim_a30_F_ont.bam")
    os.remove(d / "sim_a30_F_ont.bam.bai")
    _write_bam(str(d / "sim_a30_F_ont.bam"), ["a30:c1:A:0:0"])
    problems = _problems(cfg, d)
    assert any("RECORD COUNT" in p and "sim_a30_F_ont.bam" in p and "-7" in p
               for p in problems), problems


def test_a_malformed_producer_record_is_not_the_same_as_a_missing_one(cfg, tmp_path):
    """Two different problems: an invocation that never finished, and one that
    wrote something unusable.

    Every shape that cannot be read is one file's verdict, never an exception:
    the first version opened these without a guard, so one bad json ended the
    whole report and took the other eleven deliverables with it. Collapsing them sends the reader to the wrong
    place -- the first says look for a SLURM log, the second says look at the
    file (F9.6c)."""
    d = _good_dir(tmp_path, cfg)
    _prov6_all(d, cfg)
    _prov6(d, "sim_a10_F_ont.bam", counts={"primary": -3, "secondary": 0,
                                           "supplementary": 0, "unmapped": 0})
    _prov6(d, "sim_a30_F_ont.bam", counts={})                    # no classes
    # an EXTRA integer key silently inflates the sum and reds a correct file
    _prov6(d, "sim_a50_F_ont.bam", counts={"primary": 8, "secondary": 0,
                                           "supplementary": 0, "unmapped": 0,
                                           "metadata": 1})
    (d / "provenance_s06_tag_sim_dnull_F_ont.bam.json").write_text("{not json")
    (d / "provenance_s06_tag_sim_a30_F_ont.bam.json").write_text("[]")   # not an object
    problems = _problems(cfg, d)
    for who in ("sim_a10_F_ont", "sim_a30_F_ont", "sim_a50_F_ont",
                "sim_dnull_F_ont", "sim_a30_F_ont"):
        assert any("UNREADABLE PRODUCER RECORD" in p and who in p
                   for p in problems), (who, problems)
    # and the rest of the report still happened -- the bad files did not end it
    assert any("sim_a50_F_ont" in ln for ln in check(cfg, str(d), "primary")[2])


def test_a_whole_platform_absent_is_reported_once_not_twice(cfg, tmp_path):
    """PacBio never generated. MISSING already names each absent file; adding
    "no producer record either" repeats the same fact and trains a reader to
    skim the section (F9.6c). The problems should read as exactly the missing
    files, nothing else.

    Two-platform config built here: production shelved PacBio, and this test is
    about what happens when ONE of several platforms is absent -- which cannot
    happen at all with a single platform configured."""
    cfg = _two_platform(cfg)
    d = tmp_path / "deliver"
    d.mkdir()
    mols = {}
    for i, (name, meta) in enumerate(sorted(expected_primary(cfg).items())):
        if meta[2] != "ont":
            continue                                  # PacBio absent entirely
        _write_bam(str(d / name), [f"{meta[0]}:c1:A:0:{i * 8 + k}" for k in range(8)])
        _prov6(d, name)
        for k in range(8):
            mols[f"m{i * 8 + k}"] = meta[1]
    problems = check(cfg, str(d), "primary", mols)[3]
    assert all(p.startswith("MISSING") for p in problems), problems
    assert len(problems) == 4 and all("pacbio" in p for p in problems), problems

def test_a_present_file_with_no_producer_record_never_finished(cfg, tmp_path):
    """s06 writes its provenance AFTER publishing the BAM, so a deliverable that
    is on disk with no provenance beside it is the signature of an invocation
    that stopped in between -- and nothing then says how many records that file
    is supposed to hold."""
    d = _good_dir(tmp_path, cfg)
    _prov6_all(d, cfg)
    os.remove(d / "provenance_s06_tag_sim_a30_F_ont.bam.json")
    problems = _problems(cfg, d)
    assert any("NO PRODUCER RECORD" in p and "sim_a30_F_ont" in p
               for p in problems), problems


def test_config_drift_is_surfaced_on_the_page_people_read(tmp_path, capsys):
    """Each s06 job records the config it ran under in its own log; this gate is
    the single post-array summary anyone reads, so a record that never reaches it
    is worth what it is read (F9.6c). Surfaced, never checked: a config can move
    legitimately between producing a batch and checking it, so a red for it would
    fire when nothing is wrong (F9.6)."""
    from simulation.tools.check_deliverables import main
    from simulation.common.config import config_hash
    # The LIVE config, because this test drives the CLI: main() reads the file
    # from disk, so the deliverables have to be the ones that file implies. The
    # arm does not matter here -- what is under test is the drift note.
    cfg = load_config(CFG)
    d = _good_dir(tmp_path, cfg)
    _prov6_all(d, cfg, config_hash=config_hash(cfg))          # in step
    _drifted = sorted(expected_primary(cfg))[0]
    _prov6(d, _drifted, config_hash="aaaa1111")    # produced earlier
    # "exit code unaffected" has to be tested where the exit code CAN move:
    # asserting rc == 1 next to a missing identity check proves nothing, since
    # that already forces 1 and the assertion would hold with the note wired
    # straight into problems (Codex 2026-08-30). So check the problem list.
    mols = {f"m{k}": "F" for k in range(8)}
    assert not any("config" in p.lower() for p in check(cfg, str(d), "primary",
                                                        mols)[3])
    rc = main(["--config", CFG, "--dir", str(d), "--stage", "primary"])
    out = capsys.readouterr().out
    assert "different config than the one passed to --config" in out
    assert _drifted in out and "aaaa1111" in out
    note = out.split("NOTE  produced under")[1].split("FAILED")[0]
    assert all(n not in note for n in expected_primary(cfg)
               if n != _drifted)                    # only the drifted one
    # the note is a note: the failure here is the missing identity check
    assert rc == 1 and "NO IDENTITY CHECK" in out


def test_on_hold_mixtures_make_the_gate_refuse_not_pass():
    """A held mixture block must not quietly turn into "nothing expected".

    Returning {} would let `--stage mixtures` exit 0 having checked nothing,
    which reads exactly like a pass. The config is what carries the hold, so
    clearing it there is the only way back in -- the gate does not get a
    special case."""
    cfg = load_config(CFG)
    assert cfg["mixtures"].get("on_hold") is True, \
        "the cell view is on hold (老板 2026-08-30); if that changed, this test " \
        "should be removed along with the flag, not re-pointed"
    with pytest.raises(ValueError, match="on_hold"):
        expected_mixtures(cfg)
    for stage in ("mixtures", "all"):
        with pytest.raises(ValueError, match="on_hold"):
            check(cfg, ".", stage=stage)


def test_our_own_provenance_is_not_a_stray_but_a_foreign_json_still_is(cfg, tmp_path):
    """s06 writes provenance_s06_tag_<deliverable>.json beside each BAM, and the
    name contains '.bam.' -- so the stray rule flagged all twelve on a delivery
    that was entirely correct. Twelve false reds is the shape that teaches people
    to skim the section, which is worse than the rule catching nothing.

    The exemption is by the exact names this gate derives, not by extension: a
    json that is not one of ours is still a stray, and so is a provenance file
    naming a deliverable we do not expect."""
    d = _good_dir(tmp_path, cfg)
    _prov6_all(d, cfg)
    assert not any("STRAY" in p for p in _problems(cfg, d))
    _prov6(d, "sim_a10_F_illumina.bam")          # names a deliverable we do not expect
    (d / "leftover.bam.tmp").write_text("")
    problems = _problems(cfg, d)
    assert any("STRAY" in p and "illumina" in p for p in problems), problems
    assert any("STRAY" in p and "leftover" in p for p in problems), problems


def test_mixtures_are_not_asked_for_a_record_only_s06_writes(cfg, tmp_path):
    """Mixtures are S8 products; no s06 invocation writes a provenance for them.
    Asking for one would red every valid mixture the moment mixtures come off
    hold — a check that fires on correct work. Found before it could (Codex).

    Written against a config with the hold lifted precisely because the
    production config would hide it: the bug is unreachable while mixtures are
    out of scope, which is exactly how it would have survived to the day they
    come back."""
    from simulation.tools.check_deliverables import producer_counts
    unheld = dict(cfg, mixtures=dict(cfg["mixtures"], on_hold=False,
                                     arms=["full"]))
    names = set(expected_primary(unheld)) | set(expected_mixtures(unheld))
    d = tmp_path / "deliver"
    d.mkdir()
    asked = producer_counts(str(d), sorted(n for n in names
                                           if n.startswith("sim_")))
    assert asked and not any(n.startswith("mix_") for n in asked)


def test_a_reserved_provenance_name_held_by_something_else_is_still_a_stray(cfg, tmp_path):
    """The exemption reserves a NAME. A directory sitting on that name is not our
    provenance, and the comment says "our own", so the code has to check more
    than the spelling."""
    d = _good_dir(tmp_path, cfg)
    _prov6_all(d, cfg)
    p = d / "provenance_s06_tag_sim_a10_F_ont.bam.json"
    p.unlink()
    p.mkdir()
    problems = _problems(cfg, d)
    assert any("STRAY" in p_ and "sim_a10_F_ont" in p_ for p_ in problems), problems
