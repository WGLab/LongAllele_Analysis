"""Resume-from-raw + streaming verify/emit tests (8-27 full-scale OOM
incident: 11M-read verify/emit blew 64G because the aligned fastq, the
error-profile dict, and the ledger rows were all fully materialized; and a
completed 2h NanoSim raw output could not be reused after the crash).

Covers: fastx generator equivalence, NanoSim bulk resume (engine skipped,
identical bindings, input byte-verification, mismatch refusal, fresh fallback
when raw absent), IsoSeqSim bulk resume."""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

import simulation.s05_realize_reads as s05
from simulation.s05_realize_reads import (
    IsoSeqSimDriver, NanoSimDriver, _count_fastx_records, _iter_fastx_records,
    _read_fastx_records, format_isoseqsim_gpd, read_fasta, reverse_complement)
from simulation.tests.test_s05_nanosim_driver import TEMPLATE


def test_fastx_generator_equivalence():
    with tempfile.TemporaryDirectory() as tmp:
        fq = os.path.join(tmp, "x.fastq")
        with open(fq, "w") as fh:
            fh.write("@r1 d1\nACGT\n+\nKKKK\n@r2\nGG\n+\nKK\n")
        fa = os.path.join(tmp, "x.fa")
        with open(fa, "w") as fh:
            fh.write(">r1 T5\nACGT\nGG\n>r2\nTTTT\n")
        for path in (fq, fa):
            assert _read_fastx_records(path) == list(_iter_fastx_records(path))
            assert _count_fastx_records(path) == len(_read_fastx_records(path))
        assert _read_fastx_records(fq) == [("r1", "ACGT", "KKKK", "d1"),
                                           ("r2", "GG", "KK", "")]
        assert _read_fastx_records(fa)[0] == ("r1", "ACGTGG", "", "T5")


def _fake_nanosim_engine(counter):
    """Stands in for _run_engine: writes clean aligned reads (one per
    requested count) shaped like NanoSim output for whatever templates the
    driver wrote into the invocation dir."""
    def fake(cmd, log_path, label, timeout):
        counter["calls"] += 1
        ref_fa = cmd[cmd.index("-rt") + 1]
        expr = cmd[cmd.index("-e") + 1]
        out_prefix = cmd[cmd.index("-o") + 1]
        counts = {}
        with open(expr) as fh:
            next(fh)
            for line in fh:
                tid, n, _tpm = line.split("\t")
                counts[tid] = int(float(n))
        tpls = read_fasta(ref_fa)
        with open(out_prefix + "_aligned_reads.fastq", "w") as fh:
            for tid, tpl in tpls.items():
                mid = tpl[:30]
                for i in range(counts[tid]):
                    fh.write(f"@{tid}_0_aligned_{i}_F_0_30_0\n"
                             f"{mid}\n+\n{'K' * 30}\n")
        with open(out_prefix + "_aligned_error_profile", "w") as fh:
            fh.write("Seq_name\tSeq_pos\terror_type\terror_length\t"
                     "ref_base\tseq_base\n")
    return fake


def _boom(cmd, log_path, label, timeout):
    raise AssertionError("engine must not run on resume")


def _nanosim_driver(tmp, resume_raw):
    profile = os.path.join(tmp, "profile")
    if not os.path.isdir(profile):
        os.makedirs(profile)
        with open(os.path.join(profile, "model.tsv"), "w") as fh:
            fh.write("model v1\n")
    return NanoSimDriver(profile, workdir=os.path.join(tmp, "work"),
                         oversample=1.0, resume_raw=resume_raw)


def _flat(out_map):
    return {k: [(r.seq, r.tx_start, r.cigar, r.qual) for r in v]
            for k, v in out_map.items()}


def test_nanosim_resume_from_raw():
    requests = {"k0": (TEMPLATE, 3), "k1": (reverse_complement(TEMPLATE), 2)}
    ctx = {"run": "dnull", "platform": "ont", "attempt": 1, "engine_seed": 7}
    counter = {"calls": 0}
    orig = s05._run_engine
    with tempfile.TemporaryDirectory() as tmp:
        try:
            # pass 1: fresh run through the fake engine writes the raw dir
            s05._run_engine = _fake_nanosim_engine(counter)
            out1, st1 = _nanosim_driver(tmp, False).realize_many(requests, ctx)
            assert counter["calls"] == 1
            assert st1["resumed_from_raw"] is False
            # driver-level counts carry the oversample margin
            # (m = n + 3*sqrt(n) + 5): k0 -> 13, k1 -> 11
            assert sum(len(v) for v in out1.values()) == 24

            # pass 2: resume — engine forbidden, bindings identical, full
            # verification basis (manifest + completion marker present)
            s05._run_engine = _boom
            out2, st2 = _nanosim_driver(tmp, True).realize_many(requests, ctx)
            assert st2["resumed_from_raw"] is True
            assert st2["resume_verification"] == {"manifest": "verified",
                                                  "engine_marker": "present"}
            assert _flat(out2) == _flat(out1)

            # pass 3: request drift (different count) -> loud refusal
            bad = {"k0": (TEMPLATE, 4), "k1": (reverse_complement(TEMPLATE), 2)}
            try:
                _nanosim_driver(tmp, True).realize_many(bad, ctx)
                raise AssertionError("mismatched request set was accepted")
            except RuntimeError as exc:
                assert "resume-raw" in str(exc)

            # pass 3b: seed drift with identical inputs -> manifest refusal
            try:
                _nanosim_driver(tmp, True).realize_many(
                    requests, dict(ctx, engine_seed=8))
                raise AssertionError("seed drift was accepted")
            except RuntimeError as exc:
                assert "drift" in str(exc)

            # pass 3d: profile CONTENT drift under the same path -> refusal
            invdir = s05._invdir_path(os.path.join(tmp, "work"), {
                "run": "dnull", "platform": "ont", "hap": "bulk",
                "gene_id": "all", "isoform_id": "all", "attempt": 1})
            profile_file = os.path.join(tmp, "profile", "model.tsv")
            with open(profile_file, "w") as fh:
                fh.write("model v2 — retrained\n")
            try:
                _nanosim_driver(tmp, True).realize_many(requests, ctx)
                raise AssertionError("profile content drift was accepted")
            except RuntimeError as exc:
                assert "drift" in str(exc)
            with open(profile_file, "w") as fh:
                fh.write("model v1\n")

            # pass 3e: manifest present but success marker missing ->
            # interrupted new-format invocation, hard refusal
            os.remove(os.path.join(invdir, s05._ENGINE_DONE))
            try:
                _nanosim_driver(tmp, True).realize_many(requests, ctx)
                raise AssertionError("marker-less new-format raw was accepted")
            except RuntimeError as exc:
                assert "interrupted" in str(exc)

            # pass 3f: marker without manifest -> inconsistent, hard refusal
            os.rename(os.path.join(invdir, s05._INV_MANIFEST),
                      os.path.join(invdir, "stash.json"))
            with open(os.path.join(invdir, s05._ENGINE_DONE), "w") as fh:
                fh.write("NanoSim-bulk\n")
            try:
                _nanosim_driver(tmp, True).realize_many(requests, ctx)
                raise AssertionError("manifest-less marker was accepted")
            except RuntimeError as exc:
                assert "inconsistent" in str(exc)

            # pass 3c: legacy raw (no manifest/marker, e.g. pre-8-27 dirs)
            # -> resume proceeds on input evidence, basis recorded as weaker
            os.remove(os.path.join(invdir, s05._ENGINE_DONE))
            os.remove(os.path.join(invdir, "stash.json"))
            out2b, st2b = _nanosim_driver(tmp, True).realize_many(requests, ctx)
            assert st2b["resumed_from_raw"] is True
            assert "legacy raw" in st2b["resume_verification"]["manifest"]
            assert "absent" in st2b["resume_verification"]["engine_marker"]
            assert _flat(out2b) == _flat(out1)

            # pass 3g: a duplicated aligned read name is rejected loudly,
            # not bound twice (raw fastq is not part of the input identity,
            # so appending to it does not trip the resume gate)
            aligned = os.path.join(invdir, "sim_aligned_reads.fastq")
            with open(aligned) as fh:
                first_rec = "".join(fh.readline() for _ in range(4))
            with open(aligned, "a") as fh:
                fh.write(first_rec)
            out2c, st2c = _nanosim_driver(tmp, True).realize_many(requests, ctx)
            assert st2c["duplicate_names"] == 1
            assert _flat(out2c) == _flat(out1)
            with open(aligned) as fh:
                text = fh.read()
            with open(aligned, "w") as fh:
                fh.write(text[:-len(first_rec)])

            # pass 4: resume flag set but raw absent (new attempt tag) ->
            # falls through to a fresh engine run
            s05._run_engine = _fake_nanosim_engine(counter)
            ctx2 = dict(ctx, attempt=2)
            out3, st3 = _nanosim_driver(tmp, True).realize_many(requests, ctx2)
            assert counter["calls"] == 2
            assert st3["resumed_from_raw"] is False
            assert _flat(out3) == _flat(out1)
        finally:
            s05._run_engine = orig


def test_isoseqsim_resume_from_raw():
    tpl = TEMPLATE
    requests = {"a": (tpl, 2)}
    ctx = {"run": "a30", "platform": "pacbio", "attempt": 1, "engine_seed": 3}

    def stub_align(q, t):
        i = t.find(q)
        if i < 0:
            raise ValueError("no alignment")
        return i, f"{len(q)}="

    def _driver(tmp, resume_raw):
        drv = IsoSeqSimDriver.__new__(IsoSeqSimDriver)
        drv.workdir = os.path.join(tmp, "work")
        drv.oversample = 1.0
        drv.keep_raw = True
        drv.align_fn = stub_align
        drv.threads = 1
        drv.bulk_timeout = 60
        drv.resume_raw = resume_raw
        drv.python = "python3"
        drv.profile = {"script": "sim.py", "c5": "c5.tsv", "c3": "c3.tsv",
                       "es": 0.01, "ei": 0.01, "ed": 0.01}
        drv.stats = {"invocations": 0, "returned": 0, "verify_failed": 0,
                     "bound": 0}
        return drv

    orig = s05._run_engine
    with tempfile.TemporaryDirectory() as tmp:
        # hand-build the raw invocation dir exactly as a completed run
        # would have left it (T0 <- key 'a'; oversample 1.0 -> m = 2+3)
        invdir = s05._invdir_path(os.path.join(tmp, "work"), {
            "run": "a30", "platform": "pacbio", "hap": "bulk",
            "gene_id": "all", "isoform_id": "all", "attempt": 1})
        os.makedirs(invdir)
        with open(os.path.join(invdir, "templates.fa"), "w") as fh:
            fh.write(f">T0\n{tpl}\n")
        with open(os.path.join(invdir, "templates.gpd"), "w") as fh:
            fh.write(format_isoseqsim_gpd([("T0", len(tpl), 5)]))
        with open(os.path.join(invdir, "sim_reads.fa"), "w") as fh:
            fh.write(f">LR1.1 T0\n{tpl[5:35]}\n>LR2.1 T0\n{tpl[0:30]}\n")
        try:
            s05._run_engine = _boom
            out, st = _driver(tmp, True).realize_many(requests, ctx)
            assert st["resumed_from_raw"] is True
            assert [r.tx_start for r in out["a"]] == [5, 0]
        finally:
            s05._run_engine = orig


if __name__ == "__main__":
    for fname, fn in sorted(globals().items()):
        if fname.startswith("test_"):
            fn()
