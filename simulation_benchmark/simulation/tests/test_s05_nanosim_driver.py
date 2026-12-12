"""NanoSim driver binding tests — the pure output-binding layer (name grammar,
error-profile reconstruction, per-read verification, orientation) runs locally
with SYNTHETIC engine outputs shaped exactly like NanoSim's (source-verified
2026-08-26). The real-output fixture test (P4 gate) runs wherever
simulation/tests/fixtures/nanosim_real/ exists (server) and certifies the
position-semantics assumption on genuine engine output; it skips locally."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.s05_realize_reads import (
    NanoSimDriver, bind_nanosim_read, covered_template_positions,
    parse_nanosim_error_profile, parse_nanosim_name, reconstruct_middle,
    reverse_complement, validate_realization)

FIXTURE_DIR = os.path.join(os.path.dirname(__file__), "fixtures", "nanosim_real")

TEMPLATE = ("ACGTACGTACGTAAACCCGGGTTTACGTACGTAAAACCCCGGGGTTTTACGT"
            "AGCTAGCTAGCTAGCTAAATTTCCCGGGACGTACGTACGTACGTACGTACGT")


def _name(start, idx, strand, head, mid, tail, tid="TPL", kind="aligned"):
    return f"{tid}_{start}_{kind}_{idx}_{strand}_{head}_{mid}_{tail}"


def test_name_grammar():
    m = parse_nanosim_name(_name(7, 3, "R", 2, 40, 5))
    assert (m["ref_start"], m["strand"], m["head"], m["middle_ref"],
            m["tail"]) == (7, "R", 2, 40, 5)
    for bad in ("TPL_7_aligned_3_R_2_40",                       # 7 fields
                "TPL_7_aligned_3_Q_2_40_5",                     # bad strand
                "TPL_7_weird_3_R_2_40_5",                       # bad kind
                "TPL_x_aligned_3_R_2_40_5",                     # non-int
                _name(7, 3, "R", 2, 40, 5, tid="A_B")):         # underscored tid
        try:
            parse_nanosim_name(bad)
            raise AssertionError(f"accepted {bad!r}")
        except ValueError:
            pass


def test_reconstruct_middle_ops():
    mid = TEMPLATE[10:40]                                       # 30bp
    # clean read
    cig, read = reconstruct_middle(mid, [])
    assert cig == "30=" and read == mid
    # mis at 5 (1bp), ins at 12 (2bp), del at 20 (3bp) — ref_base anchored
    ev = [(5, "mis", 1, mid[5], "T" if mid[5] != "T" else "G"),
          (12, "ins", 2, "-", "AA"), (20, "del", 3, mid[20:23], "-")]
    cig, read = reconstruct_middle(mid, ev)
    assert cig == "5=1X6=2I8=3D7="
    assert read == (mid[:5] + ev[0][4] + mid[6:12] + "AA" + mid[12:20]
                    + mid[23:])
    # overlap / overrun / ref_base-anchor violation all rejected
    wrong_ref = "C" if mid[5] != "C" else "G"
    for bad in ([(5, "mis", 1, mid[5], "A"), (5, "ins", 1, "-", "C")],
                [(29, "del", 5, mid[29:], "-")],
                [(5, "mis", 1, wrong_ref, "A")]):
        try:
            reconstruct_middle(mid, bad)
            raise AssertionError("accepted bad events")
        except ValueError:
            pass


def _synthesize(start, mid_len, head, tail, strand, events, mutate=None):
    """Build an emitted read exactly the way NanoSim assembles one."""
    mid = TEMPLATE[start:start + mid_len]
    _, mid_read = reconstruct_middle(mid, events)
    if mutate:
        mid_read = mutate(mid_read)
    full = "G" * head + mid_read + "C" * tail
    if strand == "R":
        full = reverse_complement(full)
    name = _name(start, 0, strand, head, mid_len, tail)
    return name, full, "K" * len(full)


def test_bind_forward_reverse_and_coverage():
    ev = [(4, "mis", 1, TEMPLATE[14], "T" if TEMPLATE[14] != "T" else "G"),
          (9, "del", 2, TEMPLATE[19:21], "-")]
    for strand in ("F", "R"):
        name, seq, qual = _synthesize(10, 25, 3, 4, strand, ev)
        real, reason = bind_nanosim_read(name, seq, qual, ev, TEMPLATE)
        assert reason is None, reason
        assert real.tx_start == 10 and real.cigar == "3I4=1X4=2D14=4I"
        assert validate_realization(real, len(TEMPLATE)) is None
        # template-oriented regardless of emitted strand
        assert real.seq[3:7] == TEMPLATE[10:14]
        # locus coverage: mis position covered, deleted positions lost,
        # middle spans template [10, 35) so 34 is covered and 35 is not
        cov = covered_template_positions(real.tx_start, real.cigar,
                                         [14, 19, 20, 34, 35])
        assert cov == [14, 34]


def test_strand_field_is_binding():
    """An R-labelled read emitted WITHOUT reverse complementation must be
    rejected — no orientation fallback (Codex-⑤)."""
    name, seq, qual = _synthesize(10, 30, 2, 2, "F", [])
    r_name = name.replace("_F_", "_R_")
    real, reason = bind_nanosim_read(r_name, seq, qual, [], TEMPLATE)
    assert real is None and "verification failed" in reason
    # and the properly RC'd emission binds
    real, reason = bind_nanosim_read(r_name, reverse_complement(seq),
                                     qual[::-1], [], TEMPLATE)
    assert reason is None and real.seq == seq


def test_bind_rejects_unverifiable():
    ev = [(6, "ins", 1, "-", "A")]
    # corrupt one middle base → per-read verification must reject, not bind
    name, seq, qual = _synthesize(
        0, 30, 2, 2, "F", ev,
        mutate=lambda m: m[:10] + ("A" if m[10] != "A" else "C") + m[11:])
    real, reason = bind_nanosim_read(name, seq, qual, ev, TEMPLATE)
    assert real is None and "verification failed" in reason
    # length inconsistency
    name2, seq2, qual2 = _synthesize(0, 30, 2, 2, "F", [])
    real, reason = bind_nanosim_read(name2, seq2 + "A", qual2 + "A", [],
                                     TEMPLATE)
    assert real is None and "length mismatch" in reason
    # unaligned and foreign-template reads are refused
    for nm in (_name(0, 0, "F", 2, 30, 2, kind="unaligned"),
               _name(0, 0, "F", 2, 30, 2, tid="OTHER")):
        real, _ = bind_nanosim_read(nm, seq2, qual2, [], TEMPLATE)
        assert real is None


def test_error_profile_parsing(tmp_dir="/tmp"):
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "sim_aligned_error_profile")
        with open(path, "w") as fh:
            fh.write("Seq_name\tSeq_pos\terror_type\terror_length\t"
                     "ref_base\tseq_base\n")
            fh.write("r1\t12\tmis\t1\tA\tG\n")
            fh.write("r1\t4\tdel\t2\tAC\t-\n")
            fh.write("r2\t0\tins\t3\t-\tTTT\n")
        ev = parse_nanosim_error_profile(path)
        assert ev["r1"] == [(4, "del", 2, "AC", "-"),
                            (12, "mis", 1, "A", "G")]             # sorted
        assert ev["r2"] == [(0, "ins", 3, "-", "TTT")]


def test_parse_outputs_dir():
    """Driver's file-level binding on a synthetic NanoSim output directory."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        prefix = os.path.join(tmp, "sim")
        ev = [(3, "mis", 1, TEMPLATE[23],
               "T" if TEMPLATE[23] != "T" else "G")]
        name, seq, qual = _synthesize(20, 30, 2, 3, "F", ev)
        bad_name, bad_seq, bad_qual = _synthesize(
            0, 20, 1, 1, "F", [],
            mutate=lambda m: m[:5] + ("A" if m[5] != "A" else "C") + m[6:])
        with open(prefix + "_aligned_reads.fastq", "w") as fh:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")
            fh.write(f"@{bad_name}\n{bad_seq}\n+\n{bad_qual}\n")
        with open(prefix + "_unaligned_reads.fastq", "w") as fh:
            fh.write(f"@{_name(0, 9, 'F', 0, 15, 0, kind='unaligned')}\n"
                     f"{'A' * 15}\n+\n{'K' * 15}\n")
        with open(prefix + "_aligned_error_profile", "w") as fh:
            fh.write("Seq_name\tSeq_pos\terror_type\terror_length\t"
                     "ref_base\tseq_base\n")
            fh.write(f"{name}\t3\tmis\t1\t{ev[0][3]}\t{ev[0][4]}\n")
        drv = NanoSimDriver.__new__(NanoSimDriver)     # binding layer only
        out, st = drv._parse_outputs(prefix, TEMPLATE)
        assert len(out) == 1 and st == {"unaligned": 1, "verify_failed": 1}
        assert out[0].tx_start == 20 and out[0].qual == qual
        assert validate_realization(out[0], len(TEMPLATE)) is None


def test_real_fixture():
    """P4-gate fixture: genuine NanoSim output (server-delivered). Requires
    template.fa + sim_aligned_* in the fixture dir; >=95% of aligned reads must
    verify-bind (certifying the template-relative position assumption)."""
    if not os.path.isdir(FIXTURE_DIR):
        # SIM_REQUIRE_ENGINE_FIXTURES=1 turns absence into FAILURE so a server
        # gate run can never report P4-passed without exercising it (Codex-⑤)
        assert os.environ.get("SIM_REQUIRE_ENGINE_FIXTURES") != "1", \
            f"P4 gate required but fixture missing: {FIXTURE_DIR}"
        print("skip: real NanoSim fixture absent (server-side test)")
        return
    from simulation.s05_realize_reads import read_fasta
    tpl = read_fasta(os.path.join(FIXTURE_DIR, "template.fa"))
    template = next(iter(tpl.values()))
    drv = NanoSimDriver.__new__(NanoSimDriver)
    out, st = drv._parse_outputs(os.path.join(FIXTURE_DIR, "sim"), template)
    total = len(out) + st["verify_failed"]
    assert total > 0, "fixture contains no aligned reads"
    rate = len(out) / total
    print(f"fixture: {len(out)}/{total} verified ({rate:.1%}), "
          f"{st['unaligned']} unaligned")
    assert rate >= 0.95, (f"verification rate {rate:.1%} < 95% — the "
                          "position-semantics assumption is wrong; inspect "
                          "rejects before ANY full-scale NanoSim use")
    for real in out[:200]:
        assert validate_realization(real, len(template)) is None


if __name__ == "__main__":
    for fname, fn in sorted(globals().items()):
        if fname.startswith("test_"):
            fn()
            print(f"ok {fname}")
