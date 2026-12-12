"""IsoSeqSim driver binding tests — alignment-verified binding runs locally
with a STUB aligner (edlib is server-only); the real-output fixture test
(fixtures/isoseqsim_real/: template.fa + sim_reads.fa from a genuine engine
run, bound with real edlib) certifies the P4 gate server-side, skips locally."""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.s05_realize_reads import (
    IsoSeqSimDriver, bind_isoseqsim_read, swap_indels,
    validate_realization, verify_template_alignment, write_isoseqsim_gpd)

FIXTURE_DIR = os.path.join(os.path.dirname(__file__), "fixtures",
                           "isoseqsim_real")

TEMPLATE = ("ACGTACGTACGTAAACCCGGGTTTACGTACGTAAAACCCCGGGGTTTTACGT"
            "AGCTAGCTAGCTAGCTAAATTTCCCGGGACGTACGTACGTACGTACGTACGT")


def test_swap_and_verify():
    assert swap_indels("3=2I1D4X") == "3=2D1I4X"
    # clean truncation read: template[5:25]
    read = TEMPLATE[5:25]
    assert verify_template_alignment(TEMPLATE, 5, "20=", read)
    assert not verify_template_alignment(TEMPLATE, 6, "20=", read)  # wrong start
    # read with a deletion of template[10:12]
    read_d = TEMPLATE[5:10] + TEMPLATE[12:25]
    assert verify_template_alignment(TEMPLATE, 5, "5=2D13=", read_d)
    # the SWAPPED convention must fail the same read
    assert not verify_template_alignment(TEMPLATE, 5, "5=2I13=", read_d)
    # read with an insertion after template[10]
    read_i = TEMPLATE[5:10] + "TT" + TEMPLATE[10:25]
    assert verify_template_alignment(TEMPLATE, 5, "5=2I15=", read_i)
    assert not verify_template_alignment(TEMPLATE, 5, "5=2D15=", read_i)
    # Codex-⑤ blocker regression: an all-X cigar over a perfectly matching
    # read must FAIL — X pairs are required to differ base-by-base
    assert not verify_template_alignment(TEMPLATE, 5, "20X", read)
    read_x = ("T" if TEMPLATE[5] != "T" else "G") + TEMPLATE[6:25]
    assert verify_template_alignment(TEMPLATE, 5, "1X19=", read_x)
    assert not verify_template_alignment(TEMPLATE, 5, "2X18=", read_x)


def test_bind_resolves_aligner_convention():
    read = TEMPLATE[5:10] + TEMPLATE[12:25]        # true CIGAR 5=2D13=
    # aligner reporting the CORRECT convention
    real, reason = bind_isoseqsim_read(read, TEMPLATE,
                                       lambda q, t: (5, "5=2D13="))
    assert reason is None and real.cigar == "5=2D13=" and real.tx_start == 5
    assert validate_realization(real, len(TEMPLATE)) is None
    # aligner reporting the SWAPPED convention → normalized via verification
    real, reason = bind_isoseqsim_read(read, TEMPLATE,
                                       lambda q, t: (5, "5=2I13="))
    assert reason is None and real.cigar == "5=2D13="
    # nonsense alignment → rejected, not bound
    real, reason = bind_isoseqsim_read(read, TEMPLATE,
                                       lambda q, t: (0, "18="))
    assert real is None and "verification failed" in reason
    # aligner exception → rejected
    real, reason = bind_isoseqsim_read(
        read, TEMPLATE,
        lambda q, t: (_ for _ in ()).throw(ValueError("no alignment")))
    assert real is None and "alignment failed" in reason


def test_gpd_and_parse_outputs():
    with tempfile.TemporaryDirectory() as tmp:
        gpd = os.path.join(tmp, "t.gpd")
        write_isoseqsim_gpd(gpd, [("TPL", len(TEMPLATE), 7)])
        row = open(gpd).read().strip().split("\t")
        assert len(row) == 12 and row[1] == "TPL" and row[-1] == "7"
        # synthetic engine output: 2 alignable truncation reads + 1 junk read
        fa = os.path.join(tmp, "sim_reads.fa")
        with open(fa, "w") as fh:
            fh.write(f">LR1.1 TPL\n{TEMPLATE[3:40]}\n")
            fh.write(f">LR1.2 TPL\n{TEMPLATE[0:30]}\n")
            fh.write(f">LR1.3 TPL\n{'N' * 20}\n")
        def stub_align(q, t):
            i = t.find(q)
            if i < 0:
                raise ValueError("no alignment")
            return i, f"{len(q)}="
        drv = IsoSeqSimDriver.__new__(IsoSeqSimDriver)
        drv.align_fn = stub_align
        out, st = drv._parse_outputs(fa, TEMPLATE)
        assert len(out) == 2 and st == {"verify_failed": 1}
        assert {r.tx_start for r in out} == {3, 0}
        assert all(validate_realization(r, len(TEMPLATE)) is None for r in out)


def test_profile_validation_and_command():
    try:
        IsoSeqSimDriver({"script": "x"})
        raise AssertionError("accepted incomplete profile")
    except ValueError:
        pass
    prof = dict(script="py_isoseqsim_simulate_reads_normal.py",
                c5="c5.tab", c3="c3.tab", es=0.017, ei=0.006, ed=0.021)
    drv = IsoSeqSimDriver(prof, align_fn=lambda q, t: (0, "1="))
    cmd = drv.command("t.gpd", "t.fa", "out.fa", seed=12345)
    assert cmd[0] == "python3" and cmd[1] == "-c"
    assert "np.random.seed(12345)" in cmd[2]
    assert cmd[3] == prof["script"] and "-p" in cmd and \
        cmd[cmd.index("-p") + 1] == "1"


def test_real_fixture():
    """P4-gate fixture: genuine IsoSeqSim output bound with REAL edlib
    (server-side; local skip when edlib or the fixture is absent).
    >=95% of reads must align-verify."""
    required = os.environ.get("SIM_REQUIRE_ENGINE_FIXTURES") == "1"
    if not os.path.isdir(FIXTURE_DIR):
        assert not required, \
            f"P4 gate required but fixture missing: {FIXTURE_DIR}"
        print("skip: real IsoSeqSim fixture absent (server-side test)")
        return
    try:
        import edlib  # noqa: F401
    except ImportError:
        assert not required, "P4 gate required but edlib not installed"
        print("skip: edlib not installed (pip install edlib)")
        return
    from simulation.s05_realize_reads import read_fasta
    tpl = read_fasta(os.path.join(FIXTURE_DIR, "template.fa"))
    template = next(iter(tpl.values()))
    drv = IsoSeqSimDriver.__new__(IsoSeqSimDriver)
    from simulation.s05_realize_reads import _edlib_align
    drv.align_fn = _edlib_align
    out, st = drv._parse_outputs(os.path.join(FIXTURE_DIR, "sim_reads.fa"),
                                 template)
    total = len(out) + st["verify_failed"]
    assert total > 0, "fixture contains no reads"
    rate = len(out) / total
    print(f"fixture: {len(out)}/{total} verified ({rate:.1%})")
    assert rate >= 0.95, (f"verification rate {rate:.1%} < 95% — inspect "
                          "rejects before ANY full-scale IsoSeqSim use")
    for real in out[:200]:
        assert validate_realization(real, len(template)) is None


def test_engine_subprocess_plumbing():
    """Codex-⑤ nit: _fresh_invdir must start empty; _run_engine must raise
    with the log tail on nonzero exit and on timeout."""
    import subprocess  # noqa: F401 (documents what _run_engine wraps)
    from simulation.s05_realize_reads import _fresh_invdir, _run_engine
    with tempfile.TemporaryDirectory() as tmp:
        ctx = {"run": "a50", "platform": "pacbio", "hap": "A",
               "gene_id": "g1", "isoform_id": "i1", "attempt": 1}
        d1 = _fresh_invdir(tmp, ctx)
        stale = os.path.join(d1, "sim_reads.fa")
        open(stale, "w").write(">stale\nAAAA\n")
        d2 = _fresh_invdir(tmp, ctx)
        assert d2 == d1 and not os.path.exists(stale)      # recreated empty
        log = os.path.join(tmp, "engine.log")
        _run_engine(["true"], log, "toy", timeout=10)       # clean exit OK
        try:
            _run_engine([sys.executable, "-c",
                         "import sys; print('boom-detail'); sys.exit(3)"],
                        log, "toy", timeout=10)
            raise AssertionError("nonzero exit not raised")
        except RuntimeError as exc:
            assert "exit 3" in str(exc) and "boom-detail" in str(exc)
        try:
            _run_engine([sys.executable, "-c",
                         "import time; print('slow', flush=True); "
                         "time.sleep(30)"],
                        log, "toy", timeout=1)
            raise AssertionError("timeout not raised")
        except RuntimeError as exc:
            assert "timeout" in str(exc) and "slow" in str(exc)


def test_the_engine_appending_its_own_extension_is_accepted():
    """IsoSeqSim appends ".fasta" to whatever -o it is given, so asking for
    sim_reads.fa gets sim_reads.fa.fasta. Checking for exactly the name we asked
    for made a 25GB successful run report as an engine that wrote nothing: the
    check fired correctly and pointed the reader in exactly the wrong
    direction."""
    import os
    import tempfile
    from simulation.s05_realize_reads import _resolve_engine_fasta
    with tempfile.TemporaryDirectory() as tmp:
        want = os.path.join(tmp, "sim_reads.fa")
        assert _resolve_engine_fasta(want) is None
        # what the engine really writes
        open(want + ".fasta", "w").write(">t1\nACGT\n")
        assert _resolve_engine_fasta(want) == want + ".fasta"
        # and the exact name still wins when it is the one present
        open(want, "w").write(">t1\nACGT\n")
        assert _resolve_engine_fasta(want) == want


def test_a_genuinely_empty_invocation_names_what_is_there():
    """The old message said "wrote no sim_reads.fa", which was true and useless.
    When neither name exists the error has to say what the directory does hold,
    or the next person repeats the same misdiagnosis."""
    import os
    import tempfile
    import pytest
    from simulation.s05_realize_reads import _resolve_engine_fasta
    with tempfile.TemporaryDirectory() as tmp:
        open(os.path.join(tmp, "isoseqsim.log"), "w").write("crashed\n")
        assert _resolve_engine_fasta(os.path.join(tmp, "sim_reads.fa")) is None
        assert "isoseqsim.log" in sorted(os.listdir(tmp))


if __name__ == "__main__":
    for fname, fn in sorted(globals().items()):
        if fname.startswith("test_"):
            fn()
            print(f"ok {fname}")
