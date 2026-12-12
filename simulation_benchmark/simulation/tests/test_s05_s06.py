"""S5 realization adapter + S6 tag_bam tests (ROADMAP §5.5).

Reuses the synthetic diploid world from test_s02 (10bp deletion + 5bp insertion,
hand-written chain) end-to-end: s02 builds the hap transcriptome + exon map, then
S5 realizes molecules through controllable engines and S6 tags a hand-built BAM.

Covers: genomic→transcript SNV mapping (plus & minus strand), ledger emission +
snv_loci_covered under controlled truncation (covered vs cut), QNAME/D4 + UMI
uniqueness, determinism, three-way reconciliation incl. engine failure, tag_bam
tagging of primary/secondary/supplementary/unmapped + conservation hard errors.
"""

import json
import os
import sys
import tempfile

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.config import load_config
from simulation.s02_build_hap_transcriptome import main as s02_main
from simulation.s05_realize_reads import (build_snv_tx_map, realize_run,
                                          MockEngine, ReadRealization, make_umi,
                                          read_fasta)
from simulation.s06_align_and_tag import tag_bam
from simulation.tests.test_s02_synthetic import (CHAIN_TEXT, GTF_TEXT, write_fasta)

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")


class FixedTruncEngine:
    """Deterministic engine: every read keeps template[tx_start:], no errors."""

    name = "fixed"

    def __init__(self, tx_start=0, emit=None):
        self.tx_start = tx_start
        self.emit = emit          # None = all requested; int = cap (failure path)

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        n = n_reads if self.emit is None else min(self.emit, n_reads)
        seq = template_seq[self.tx_start:]
        return [ReadRealization(seq, self.tx_start, f"{len(seq)}=")
                for _ in range(n)]


def _build_world(tmp):
    import random
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(1000))
    hap = ref[:100] + ref[110:210] + "GGGGG" + ref[210:]
    hap_fa = os.path.join(tmp, "G_A.fa")
    write_fasta(hap_fa, "chr1", hap)
    chain = os.path.join(tmp, "ref_to_hapA.chain")
    with open(chain, "w") as fh:
        fh.write(CHAIN_TEXT)
    gtf = os.path.join(tmp, "anno.gtf")
    with open(gtf, "w") as fh:
        fh.write(GTF_TEXT)
    s02_main(["--config", CFG_PATH, "--gtf", gtf, "--hap-fasta", hap_fa,
              "--chain", chain, "--hap", "A", "--out-dir", tmp])
    return ref


def _truth_snv():
    # hap positions per the chain world: ref<100 → same; ref in [110,210) → -10
    return pd.DataFrame([
        dict(snv_id="s_plus", chrom="chr1", pos_hapA=60, pos_hapA_status="mapped"),
        dict(snv_id="s_minus", chrom="chr1", pos_hapA=70, pos_hapA_status="mapped"),
        dict(snv_id="s_anchor", chrom="chr1", pos_hapA=155, pos_hapA_status="mapped"),
    ])


def test_build_snv_tx_map_strands():
    with tempfile.TemporaryDirectory() as tmp:
        _build_world(tmp)
        exon_map = pd.read_csv(os.path.join(tmp, "transcript_exon_map_A.csv"))
        tx_map = build_snv_tx_map(_truth_snv(), exon_map, "A")
    # tx_plus (+): exons hap [50,100)+[140,245) — all three SNVs land in it
    # (overlapping genes share loci): hap60→tx10, hap70→tx20, hap155→tx 50+15=65
    assert tx_map["tx_plus"] == [("s_plus", 10), ("s_minus", 20), ("s_anchor", 65)]
    # tx_minus (−): exon hap [60,90); hap70 → plus offset 10 → tx 30-1-10 = 19;
    # hap60 → offset 0 → tx 29 (the same locus seen from the antisense gene)
    assert tx_map["tx_minus"] == [("s_minus", 19), ("s_plus", 29)]
    # tx_anchor (+): exons hap [150,205)+[205,255); hap155 → tx 5
    assert tx_map["tx_anchor"] == [("s_anchor", 5)]


def _mini_setup(tmp):
    _build_world(tmp)
    cfg = load_config(CFG_PATH)
    tseqs = {"A": read_fasta(os.path.join(tmp, "transcripts_A.fa")), "B": {}}
    exon_map = pd.read_csv(os.path.join(tmp, "transcript_exon_map_A.csv"))
    tx_maps = {"A": build_snv_tx_map(_truth_snv(), exon_map, "A"), "B": {}}
    mols = pd.DataFrame([
        dict(molecule_id="m0", run="a30", cell_barcode="AAAACCCCGGGGTTTT",
             hap="A", gene_id="G1", isoform_id="tx_plus", panel="F"),
        dict(molecule_id="m1", run="a30", cell_barcode="AAAACCCCGGGGTTTT",
             hap="A", gene_id="G2", isoform_id="tx_minus", panel="F"),
        dict(molecule_id="m2", run="a30", cell_barcode="CCCCGGGGTTTTAAAA",
             hap="A", gene_id="G4", isoform_id="tx_anchor", panel="P"),
    ])
    iso_ord = {("G1", "tx_plus"): 0, ("G2", "tx_minus"): 0, ("G4", "tx_anchor"): 0}
    return cfg, tseqs, tx_maps, mols, iso_ord


def test_realize_run_ledger_and_coverage():
    with tempfile.TemporaryDirectory() as tmp:
        cfg, tseqs, tx_maps, mols, iso_ord = _mini_setup(tmp)
        out = os.path.join(tmp, "s5")
        # no truncation: every SNV locus covered
        r = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps, iso_ord,
                        FixedTruncEngine(tx_start=0), out)
        assert r["requested"] == 3 and r["emitted"] == 3 and r["failed"] == 0
        from simulation.common.io import read_table
        led = read_table(os.path.join(out, "read_realization_a30_ont.parquet"))
        by_mol = led.set_index("molecule_id")
        assert by_mol.loc["m0", "snv_loci_covered"] == "s_plus,s_minus,s_anchor"
        assert by_mol.loc["m1", "snv_loci_covered"] == "s_minus,s_plus"
        assert by_mol.loc["m2", "snv_loci_covered"] == "s_anchor"
        # D4 QNAME: run:cell:hap:iso_ordinal:serial (no '/', no trailing _digits issue)
        assert by_mol.loc["m0", "read_id"] == "a30:AAAACCCCGGGGTTTT:A:0:0"
        assert led["umi"].is_unique
        assert make_umi("ont", 5) != make_umi("pacbio", 5)   # platform-disjoint UMIs
        # fastq exists with 3 records
        fq = open(os.path.join(out, "reads_a30_ont.fastq")).read().splitlines()
        assert len(fq) == 12 and all(fq[i].startswith("@a30:") for i in (0, 4, 8))
        # determinism: rerun → identical ledger
        out2 = os.path.join(tmp, "s5b")
        realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps, iso_ord,
                    FixedTruncEngine(tx_start=0), out2)
        led2 = read_table(os.path.join(out2, "read_realization_a30_ont.parquet"))
        assert led.equals(led2)


def test_truncation_cuts_snv_and_failure_path():
    with tempfile.TemporaryDirectory() as tmp:
        cfg, tseqs, tx_maps, mols, iso_ord = _mini_setup(tmp)
        # truncate template[15:]: m0 loses tx10 (s_plus), keeps tx20/tx65;
        # m1 keeps tx19+tx29; m2 loses tx5 (s_anchor) entirely
        r = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps, iso_ord,
                        FixedTruncEngine(tx_start=15), os.path.join(tmp, "cut"))
        from simulation.common.io import read_table
        led = read_table(os.path.join(tmp, "cut", "read_realization_a30_ont.parquet"))
        led["snv_loci_covered"] = led["snv_loci_covered"].fillna("")  # csv.gz roundtrip
        by_mol = led.set_index("molecule_id")
        assert by_mol.loc["m0", "snv_loci_covered"] == "s_minus,s_anchor"  # s_plus cut
        assert by_mol.loc["m1", "snv_loci_covered"] == "s_minus,s_plus"
        assert by_mol.loc["m2", "snv_loci_covered"] == ""      # cut
        # failure path: engine emits nothing → all failed, reconciliation holds
        r2 = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps, iso_ord,
                         FixedTruncEngine(emit=0), os.path.join(tmp, "fail"))
        assert r2["failed"] == 3 and r2["emitted"] == 0
        # MockEngine end-to-end smoke (random truncation, still reconciles)
        r3 = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps, iso_ord,
                         MockEngine(), os.path.join(tmp, "mock"))
        assert r3["emitted"] == 3


def test_tag_bam_all_record_classes_and_conservation():
    import pysam
    with tempfile.TemporaryDirectory() as tmp:
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        qn = ["a30:AAAACCCCGGGGTTTT:A:0:0", "a30:CCCCGGGGTTTTAAAA:A:0:2"]
        in_bam = os.path.join(tmp, "in.bam")
        with pysam.AlignmentFile(in_bam, "wb", header=header) as bam:
            def rec(qname, flag, pos):
                a = pysam.AlignedSegment(bam.header)
                a.query_name = qname
                a.flag = flag
                a.reference_id = -1 if flag & 4 else 0
                a.reference_start = -1 if flag & 4 else pos
                if not flag & 4:
                    a.cigarstring = "10M"
                    a.mapping_quality = 60
                a.query_sequence = "ACGTACGTAC" if not flag & 0x100 else None
                return a
            bam.write(rec(qn[0], 0, 100))          # primary
            bam.write(rec(qn[0], 0x100, 200))      # secondary
            bam.write(rec(qn[0], 0x800, 300))      # supplementary
            bam.write(rec(qn[1], 4, -1))           # unmapped

        ledger = pd.DataFrame([
            dict(read_id=qn[0], molecule_id="m0", run="a30", platform="ont",
                 cell_barcode="AAAACCCCGGGGTTTT", umi=make_umi("ont", 0),
                 tx_edit_map="{}", strand_flip=0, snv_loci_covered="",
                 engine_status="ok"),
            dict(read_id=qn[1], molecule_id="m2", run="a30", platform="ont",
                 cell_barcode="CCCCGGGGTTTTAAAA", umi=make_umi("ont", 2),
                 tx_edit_map="{}", strand_flip=0, snv_loci_covered="",
                 engine_status="ok"),
        ])
        out_bam = os.path.join(tmp, "out.bam")
        audit = tag_bam(in_bam, out_bam, ledger)
        assert audit["record_counts"] == {"primary": 1, "secondary": 1,
                                          "supplementary": 1, "unmapped": 1}
        with pysam.AlignmentFile(out_bam, "rb") as bam:
            for rec_ in bam.fetch(until_eof=True):
                assert rec_.get_tag("CB") == rec_.query_name.split(":")[1]
                assert rec_.get_tag("UB")
        # foreign read → hard error
        with pysam.AlignmentFile(os.path.join(tmp, "f.bam"), "wb", header=header) as bam:
            a = pysam.AlignedSegment(bam.header)
            a.query_name = "not:in:ledger:0:99"
            a.flag = 4
            a.query_sequence = "ACGT"
            bam.write(a)
        try:
            tag_bam(os.path.join(tmp, "f.bam"), os.path.join(tmp, "f2.bam"), ledger)
            raise AssertionError("foreign read must raise")
        except ValueError:
            pass
        # missing emitted read → hard error
        with pysam.AlignmentFile(os.path.join(tmp, "m.bam"), "wb", header=header) as bam:
            bam.write(rec(qn[0], 0, 100))
        try:
            tag_bam(os.path.join(tmp, "m.bam"), os.path.join(tmp, "m2.bam"), ledger)
            raise AssertionError("missing emitted read must raise")
        except ValueError:
            pass




class SteppedEngine:
    """Emits a fixed number of reads per call (Codex-③ B3 per-slot retry test)."""

    name = "stepped"

    def __init__(self, per_call, tx_start=0):
        self.per_call = list(per_call)
        self.tx_start = tx_start

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        n = min(self.per_call.pop(0) if self.per_call else 0, n_reads)
        seq = template_seq[self.tx_start:]
        return [ReadRealization(seq, self.tx_start, f"{len(seq)}=")
                for _ in range(n)]


class MalformedFirstEngine:
    """First output of the first call is malformed (bad CIGAR consumption);
    later calls emit valid reads — exercises validate_realization + retry."""

    name = "malformed"

    def __init__(self):
        self.calls = 0

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        self.calls += 1
        seq = template_seq
        good = ReadRealization(seq, 0, f"{len(seq)}=")
        if self.calls == 1:
            bad = ReadRealization(seq, 0, f"{len(seq) + 5}=")  # cigar ≠ len(seq)
            return [bad] + [good] * (n_reads - 1)
        return [good] * n_reads


def test_per_slot_retry_and_malformed(  ):
    from simulation.common.io import read_table
    with tempfile.TemporaryDirectory() as tmp:
        cfg, tseqs, tx_maps, mols, iso_ord = _mini_setup(tmp)
        # SteppedEngine: 3 batches (one per (hap,gene,iso) group of 1 molecule) —
        # use a single-group manifest to test intra-batch retry labeling instead
        mols3 = pd.DataFrame([dict(molecule_id=f"m{i}", run="a30",
                                   cell_barcode="AAAACCCCGGGGTTTT", hap="A",
                                   gene_id="G1", isoform_id="tx_plus", panel="F")
                              for i in range(3)])
        r = realize_run(cfg, "a30", "ont", mols3, tseqs, tx_maps, iso_ord,
                        SteppedEngine([2, 1]), os.path.join(tmp, "step"))
        led = read_table(os.path.join(tmp, "step",
                                      "read_realization_a30_ont.parquet"))
        stat = led.set_index("molecule_id")["engine_status"]
        # first-attempt successes stay 'ok'; only the slot filled on attempt 2 is
        # 'retried' (Codex-③ B3 — no batch-level mislabeling)
        assert list(stat.loc[["m0", "m1", "m2"]]) == ["ok", "ok", "retried"]
        assert r["emitted"] == 3 and r["failed"] == 0

        # malformed first output: rejected by validate_realization, slot refilled
        # on retry; malformed counter records it; nothing failed leaks to FASTQ
        r2 = realize_run(cfg, "a30", "ont", mols3, tseqs, tx_maps, iso_ord,
                         MalformedFirstEngine(), os.path.join(tmp, "mal"))
        assert r2["malformed_engine_outputs"] == 1
        assert r2["emitted"] == 3 and r2["failed"] == 0
        fq = open(os.path.join(tmp, "mal", "reads_a30_ont.fastq")).read()
        assert fq.count("@a30:") == 3          # failed/malformed never in FASTQ


def test_umi_bounds_and_qname_grammar():
    from simulation.s05_realize_reads import parse_qname
    try:
        make_umi("ont", 2**30)
        raise AssertionError("serial overflow must raise")
    except ValueError:
        pass
    f = parse_qname("a30:AAAACCCCGGGGTTTT:A:0:7")
    assert f == {"run": "a30", "cell_barcode": "AAAACCCCGGGGTTTT", "hap": "A",
                 "iso_ordinal": 0, "serial": 7}
    for bad in ("a30:x:A:0", "a30:x:C:0:1", "a30:x:A:z:1"):
        try:
            parse_qname(bad)
            raise AssertionError(f"{bad!r} must raise")
        except ValueError:
            pass


def test_tag_bam_identity_cross_check():
    """QNAME/ledger disagreement (cell or serial) is a hard error (Codex-③ SF6)."""
    import pysam
    with tempfile.TemporaryDirectory() as tmp:
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        qname = "a30:AAAACCCCGGGGTTTT:A:0:0"
        in_bam = os.path.join(tmp, "in.bam")
        with pysam.AlignmentFile(in_bam, "wb", header=header) as bam:
            a = pysam.AlignedSegment(bam.header)
            a.query_name = qname
            a.flag = 4
            a.query_sequence = "ACGT"
            bam.write(a)
        ledger = pd.DataFrame([dict(
            read_id=qname, molecule_id="m0", run="a30", platform="ont",
            cell_barcode="TTTTTTTTTTTTTTTT",           # disagrees with QNAME
            umi=make_umi("ont", 0), tx_edit_map="{}", strand_flip=0,
            snv_loci_covered="", engine_status="ok")])
        out = os.path.join(tmp, "out.bam")
        try:
            tag_bam(in_bam, out, ledger)
            raise AssertionError("identity mismatch must raise")
        except ValueError:
            pass
        assert not os.path.exists(out) and not os.path.exists(out + ".tmp.bam")




def test_snv_tx_map_contig_isolation():
    """Codex-③R2 B1: identical numeric coordinates on a DIFFERENT contig must
    never leak into a transcript's SNV map."""
    exon_map = pd.DataFrame([
        dict(hap="A", transcript_id="T1", gene_id="G", chrom="chr1", strand="+",
             exon_ordinal=0, hap_start=50, hap_end=100)])
    snvs = pd.DataFrame([
        dict(snv_id="on_chr1", chrom="chr1", pos_hapA=60, pos_hapA_status="mapped"),
        dict(snv_id="on_chr2", chrom="chr2", pos_hapA=60, pos_hapA_status="mapped")])
    tx_map = build_snv_tx_map(snvs, exon_map, "A")
    assert tx_map == {"T1": [("on_chr1", 10)]}


def test_cigar_rejects_zero_length_ops():
    from simulation.s05_realize_reads import cigar_consumption, validate_realization
    try:
        cigar_consumption("1=0D1=")
        raise AssertionError("zero-length op must raise")
    except ValueError:
        pass
    bad = ReadRealization("ACGT", 0, "2=0I2=")
    assert validate_realization(bad, 10) is not None


def test_minus_strand_multiexon_against_emitted_sequence():
    """Codex-③R2 SF4: multi-exon minus-strand tx positions verified against the
    ACTUAL S2-emitted sequence (not just the mirror formula), with one exon in
    the indel-shifted region (unequal exon lengths)."""
    with tempfile.TemporaryDirectory() as tmp:
        _build_world(tmp)   # world's GTF includes tx_minus2 (see test_s02 GTF)
        exon_map = pd.read_csv(os.path.join(tmp, "transcript_exon_map_A.csv"))
        seqs = read_fasta(os.path.join(tmp, "transcripts_A.fa"))
        hap_fa = read_fasta(os.path.join(tmp, "G_A.fa"))["chr1"]
        key = next(k for k in seqs if k.startswith("tx_minus2|"))
        emitted = seqs[key]
        # SNVs in the first and last genomic exons of tx_minus2
        snvs = pd.DataFrame([
            dict(snv_id="m2_first", chrom="chr1", pos_hapA=220, pos_hapA_status="mapped"),
            dict(snv_id="m2_last", chrom="chr1", pos_hapA=290, pos_hapA_status="mapped")])
        tx_map = build_snv_tx_map(snvs, exon_map, "A")
        comp = dict(zip("ACGT", "TGCA"))
        for sid, tx_pos in tx_map["tx_minus2"]:
            hap_pos = int(snvs.set_index("snv_id").loc[sid, "pos_hapA"])
            # minus strand: emitted base at tx_pos == complement of hap base
            assert emitted[tx_pos] == comp[hap_fa[hap_pos]], (sid, tx_pos)




def _write_stub(bin_dir, name, body):
    p = os.path.join(bin_dir, name)
    with open(p, "w") as fh:
        fh.write(body)
    os.chmod(p, 0o755)


def test_run_alignment_executor_with_stubs():
    """Codex-③R3 B1/SF2/SF4: executor tested with stub tools — stderr flood
    (2MB) must not deadlock; spaced paths survive as single argv elements;
    minimap2/sort failures are attributed correctly."""
    from simulation.s06_align_and_tag import run_alignment, alignment_commands
    cfg = load_config(CFG_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        bin_dir = os.path.join(tmp, "bin")
        os.makedirs(bin_dir)
        ref = os.path.join(tmp, "my ref.fa")
        fq = os.path.join(tmp, "reads with space.fastq")
        for f in (ref, fq):
            with open(f, "w") as fh:
                fh.write("x\n")
        out_bam = os.path.join(tmp, "out dir", "o.bam")
        os.makedirs(os.path.dirname(out_bam))

        cmds = alignment_commands(cfg, ref, fq, out_bam)
        assert ref in cmds["minimap2"] and fq in cmds["minimap2"]   # SF2: intact
        assert "splice" in cmds["minimap2"][2]
        cmds_pb = alignment_commands(cfg, ref, fq, out_bam, platform="pacbio")
        assert "splice:hq" in cmds_pb["minimap2"]                    # 第十五轮

        ok_mm2 = ('#!/bin/sh\nhead -c 2000000 /dev/zero | tr "\\0" e >&2\n'
                  'echo SAMDATA\nexit 0\n')                          # 2MB stderr
        ok_sam = ('#!/bin/sh\ncase "$1" in\n'
                  'sort) out=""; prev=""; for a in "$@"; do '
                  '[ "$prev" = "-o" ] && out="$a"; prev="$a"; done; cat > "$out";;\n'
                  'index) : > "$2.bai";;\nesac\nexit 0\n')
        _write_stub(bin_dir, "minimap2", ok_mm2)
        _write_stub(bin_dir, "samtools", ok_sam)

        old_path = os.environ["PATH"]
        os.environ["PATH"] = bin_dir + ":" + old_path
        try:
            run_alignment(cfg, ref, fq, out_bam)                     # B1: no deadlock
            assert os.path.exists(out_bam) and os.path.exists(out_bam + ".bai")

            _write_stub(bin_dir, "minimap2", '#!/bin/sh\necho boom >&2\nexit 1\n')
            try:
                run_alignment(cfg, ref, fq, out_bam)
                raise AssertionError("minimap2 failure must raise")
            except RuntimeError as exc:
                assert "minimap2 failed" in str(exc) and "boom" in str(exc)

            _write_stub(bin_dir, "minimap2", ok_mm2)
            _write_stub(bin_dir, "samtools",
                        '#!/bin/sh\n[ "$1" = "sort" ] && { echo sorterr >&2; exit 3; }\n'
                        ': > "$2.bai"\nexit 0\n')
            try:
                run_alignment(cfg, ref, fq, out_bam)
                raise AssertionError("sort failure must raise")
            except RuntimeError as exc:                              # root cause = sort
                assert "samtools sort failed" in str(exc) and "sorterr" in str(exc)
        finally:
            os.environ["PATH"] = old_path




def test_publish_pair_transaction():
    """Codex-③R4 B1/SF2: pair publish rolls back completely from every prior
    state — old BAM+BAI / BAM only / BAI only / nothing — and a stash failure
    restores what was already stashed."""
    from simulation.s06_align_and_tag import publish_pair
    import simulation.s06_align_and_tag as s06mod

    def setup(tmp, old_bam, old_bai, with_tmp_bai=True):
        out = os.path.join(tmp, "o.bam")
        tmpb = os.path.join(tmp, "o.bam.tmp.bam")
        with open(tmpb, "w") as fh:
            fh.write("NEW")
        if with_tmp_bai:
            with open(tmpb + ".bai", "w") as fh:
                fh.write("NEWIDX")
        if old_bam:
            with open(out, "w") as fh:
                fh.write("OLD")
        if old_bai:
            with open(out + ".bai", "w") as fh:
                fh.write("OLDIDX")
        return tmpb, out

    # success path: old pair replaced, backups gone
    with tempfile.TemporaryDirectory() as tmp:
        tmpb, out = setup(tmp, True, True)
        publish_pair(tmpb, out)
        assert open(out).read() == "NEW" and open(out + ".bai").read() == "NEWIDX"
        assert not [f for f in os.listdir(tmp) if ".prev." in f]

    # publish failure (tmp BAI missing) from each prior state → full restore
    for old_bam, old_bai in ((True, True), (True, False), (False, True),
                             (False, False)):
        with tempfile.TemporaryDirectory() as tmp:
            tmpb, out = setup(tmp, old_bam, old_bai, with_tmp_bai=False)
            try:
                publish_pair(tmpb, out)
                raise AssertionError("missing tmp BAI must raise")
            except FileNotFoundError:
                pass
            assert os.path.exists(out) == old_bam
            if old_bam:
                assert open(out).read() == "OLD"
            assert os.path.exists(out + ".bai") == old_bai
            if old_bai:
                assert open(out + ".bai").read() == "OLDIDX"
            assert open(tmpb).read() == "NEW"        # un-published back to tmp
            assert not [f for f in os.listdir(tmp) if ".prev." in f]

    # stash failure on the SECOND stash (BAI) → first stash (BAM) restored
    with tempfile.TemporaryDirectory() as tmp:
        tmpb, out = setup(tmp, True, True)
        real_replace = s06mod.os.replace
        calls = {"n": 0}

        def failing_replace(src, dst):
            calls["n"] += 1
            if calls["n"] == 2:                       # the BAI stash
                raise OSError("injected stash failure")
            return real_replace(src, dst)

        s06mod.os.replace = failing_replace
        try:
            publish_pair(tmpb, out)
            raise AssertionError("injected stash failure must raise")
        except OSError:
            pass
        finally:
            s06mod.os.replace = real_replace
        assert open(out).read() == "OLD" and open(out + ".bai").read() == "OLDIDX"
        assert not [f for f in os.listdir(tmp) if ".prev." in f]


def test_alignment_attribution_and_missing_tool():
    """Codex-③R4 SF3/SF4: genuine minimap2 failure is primary even when sort
    also fails; a missing sort executable raises cleanly (minimap2 reaped)."""
    from simulation.s06_align_and_tag import run_alignment
    cfg = load_config(CFG_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        bin_dir = os.path.join(tmp, "bin")
        os.makedirs(bin_dir)
        ref, fq = os.path.join(tmp, "r.fa"), os.path.join(tmp, "x.fastq")
        for f in (ref, fq):
            open(f, "w").write("x\n")
        out_bam = os.path.join(tmp, "o.bam")
        _write_stub(bin_dir, "minimap2", '#!/bin/sh\necho mmboom >&2\nexit 7\n')
        _write_stub(bin_dir, "samtools",
                    '#!/bin/sh\n[ "$1" = "sort" ] && { cat > /dev/null; exit 2; }\nexit 0\n')
        old_path = os.environ["PATH"]
        os.environ["PATH"] = bin_dir + ":" + old_path
        try:
            try:
                run_alignment(cfg, ref, fq, out_bam)
                raise AssertionError("dual failure must raise")
            except RuntimeError as exc:                # minimap2 = primary cause
                assert "minimap2 failed (7" in str(exc)
            # missing sort tool: PATH with no samtools at all
            os.environ["PATH"] = bin_dir
            os.unlink(os.path.join(bin_dir, "samtools"))
            _write_stub(bin_dir, "minimap2", '#!/bin/sh\necho SAM\nexit 0\n')
            try:
                run_alignment(cfg, ref, fq, out_bam)
                raise AssertionError("missing samtools must raise")
            except FileNotFoundError:
                pass
        finally:
            os.environ["PATH"] = old_path


def test_one_panel_per_run_and_the_forbidden_combination_is_refused():
    """老板 2026-08-30: one panel per simulation run, no merge-then-split.

    The platform x panel matrix still governs WHICH combinations exist (PacBio
    carries Panel-F only), but it now decides whether an invocation is legal
    rather than how much a shared run keeps. The PacBio/Panel-P request is the
    case worth pinning: it used to be reachable and produced an empty BAM under
    a name the spec forbids; it is now refused before any work happens."""
    from simulation.s05_realize_reads import filter_to_panel
    cfg = load_config(os.path.join(os.path.dirname(__file__), "..",
                                   "sim_config.yaml"))
    # PacBio is shelved in production, so the platform x panel matrix is built
    # here: what is under test is that the matrix GOVERNS, not what it holds.
    cfg = dict(cfg, platforms={"ont": {"panels": ["F"]},
                               "pacbio": {"panels": ["F"]}})
    mols = pd.DataFrame({"panel": ["F", "P", "F", "P", "P"],
                         "gene_id": [f"g{i}" for i in range(5)]})

    kept, audit = filter_to_panel(cfg, "ont", "F", mols)
    assert set(kept["panel"]) == {"F"} and len(kept) == 2
    assert audit == {"panel": "F", "platform_panels_enabled": ["F"],
                     "molecules_before_panel_filter": 5,
                     "molecules_dropped_by_panel": 3}
    kept, audit = filter_to_panel(cfg, "pacbio", "F", mols)
    assert len(kept) == 2 and audit["platform_panels_enabled"] == ["F"]

    # Panel-P is refused on BOTH platforms since 老板 cut the P arm 2026-08-30.
    # The refusal is the same one that used to protect PacBio alone, and it is
    # what stops a P run being launched out of habit and quietly delivered.
    for plat in ("ont", "pacbio"):
        try:
            filter_to_panel(cfg, plat, "P", mols)
            raise AssertionError(f"{plat} Panel-P must be refused, not run empty")
        except ValueError as exc:
            assert "does not carry panel" in str(exc)
    # a config that still carries both keeps working -- the cut is a config
    # decision, not something the code hardcodes
    two = dict(cfg, platforms={"ont": {"panels": ["F", "P"]}})
    assert len(filter_to_panel(two, "ont", "P", mols)[0]) == 3
    try:
        filter_to_panel(cfg, "ont", "F", mols[mols["panel"] == "P"])
        raise AssertionError("empty result must raise, not run silently")
    except ValueError:
        pass
    bad = dict(cfg, platforms={"pacbio": {"panels": ["F", "Q"]}})
    try:
        filter_to_panel(bad, "pacbio", "F", mols)
        raise AssertionError("invalid panel letter must raise")
    except ValueError:
        pass



def _legacy_b32_umi(platform, serial, length=12):
    """The retired encoding, kept here only so the change can be shown to be an
    alphabet swap and nothing else."""
    b32 = "ABCDEFGHIJKLMNOPQRSTUVWXYZ234567"
    v = {"ont": 1, "pacbio": 2}[platform] * 10**12 + serial
    out = []
    for _ in range(length):
        out.append(b32[v % 32])
        v //= 32
    return "".join(reversed(out))


def test_the_umi_change_swapped_the_alphabet_and_nothing_else():
    """Both encodings are injective over (platform, serial). The point of the
    change is that the new one is nucleotides -- tools downstream read a UMI as
    a sequence, and SCOTCH's detect_poly runs reverse_complement on it -- while
    the identity a UMI stands for is untouched."""
    from simulation.s05_realize_reads import make_umi, decode_umi
    cases = [(p, s) for p in ("ont", "pacbio")
             for s in (0, 1, 42, 8_000_000, 2**30 - 1)]
    new = [make_umi(p, s) for p, s in cases]
    old = [_legacy_b32_umi(p, s) for p, s in cases]
    # same partition of molecules: two molecules collide under one iff under the
    # other -- which for injective maps means never
    assert len(set(new)) == len(cases) and len(set(old)) == len(cases)
    # and the new one carries the identity back out, which the old one also did
    # but which nothing downstream could rely on because the tags got rewritten
    assert [decode_umi(u) for u in new] == cases
    # the actual difference, stated as a test rather than a comment
    assert all(set(u) <= set("ACGT") for u in new)
    assert not all(set(u) <= set("ACGT") for u in old)


def test_a_umi_that_does_not_belong_to_its_molecule_is_caught():
    """The uniqueness check S6 had could not fail: S5 builds UMIs injectively,
    so they are distinct on any ledger it wrote. A tag that no longer matches
    the molecule beside it -- rewritten, merged, column-shifted -- is invisible
    to uniqueness and is the failure worth checking for."""
    import pandas as pd
    import pytest
    from simulation.s05_realize_reads import make_umi
    from simulation.s06_align_and_tag import _check_ledger
    rows = [dict(read_id=f"a50:CB{i}:A:0:{i}", molecule_id=f"m{i}", run="a50",
                 platform="ont", cell_barcode=f"CB{i}", umi=make_umi("ont", i),
                 tx_edit_map="{}", strand_flip=0, snv_loci_covered="",
                 engine_status="ok") for i in range(3)]
    assert len(_check_ledger(pd.DataFrame(rows))) == 3
    swapped = [dict(r) for r in rows]
    swapped[0]["umi"], swapped[1]["umi"] = swapped[1]["umi"], swapped[0]["umi"]
    with pytest.raises(ValueError, match="does not belong to this molecule"):
        _check_ledger(pd.DataFrame(swapped))


def test_the_encoding_contract_refuses_what_it_cannot_encode():
    """The ordinals are half the encoding and nothing used to check them. A
    duplicate makes two platforms emit identical UMIs -- an alias, which is the
    one thing an injective encoding exists to rule out -- and a negative one
    slips past `v >= 4**length` and yields a perfectly plausible 16-base string
    built from the low bits of a negative integer."""
    import pytest
    import simulation.s05_realize_reads as m
    original = dict(m.PLATFORM_ORDINAL)
    try:
        m.PLATFORM_ORDINAL["third"] = 1
        with pytest.raises(ValueError, match="duplicate ordinals"):
            m._check_platform_ordinals()
        m.PLATFORM_ORDINAL.pop("third")
        m.PLATFORM_ORDINAL["neg"] = -1
        with pytest.raises(ValueError, match="negative"):
            m.make_umi("neg", 0)
        with pytest.raises(ValueError, match=r"\[0, 3\]"):
            m._check_platform_ordinals()
    finally:
        m.PLATFORM_ORDINAL.clear()
        m.PLATFORM_ORDINAL.update(original)
    # and a width decode_umi could not read back is refused at the source
    with pytest.raises(ValueError, match="length must be 16"):
        m.make_umi("ont", 0, length=17)


def test_the_retired_retagger_refuses_current_output():
    """Marking it retired in a docstring is not a guard: a 16-base ACGT UMI is
    ALSO a valid base-32 string, so pointing it at new output would decode a
    correct tag under the wrong alphabet and rewrite it into a meaningless one,
    with nothing raising."""
    import importlib.util
    import os
    import pytest
    from simulation.s05_realize_reads import make_umi
    path = os.path.join(os.path.dirname(__file__), "..", "..", "research",
                        "scripts", "hg005_benchmark", "sim_retag_umi_acgt.py")
    spec = importlib.util.spec_from_file_location("_retag", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    current = make_umi("ont", 8_000_000)
    assert set(current) <= set("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")   # the trap
    with pytest.raises(SystemExit, match="already a 16-base ACGT UMI"):
        mod.refuse_if_already_acgt(current)
    mod.refuse_if_already_acgt("AAAA5DKRN3T6")                       # legacy: fine


def test_the_vectorized_umi_check_keeps_its_detection_power():
    """Rewritten for speed (the per-row version was ~256M interpreted character
    steps on a full ONT ledger). Speed is only worth having if the check still
    catches what it caught."""
    import pandas as pd
    import pytest
    from simulation.s05_realize_reads import make_umi
    from simulation.s06_align_and_tag import (
        _check_umis_belong_to_their_molecules as check)
    df = pd.DataFrame(dict(umi=[make_umi("ont", i) for i in range(50)],
                           platform="ont",
                           molecule_id=[f"m{i}" for i in range(50)]))
    check(df)
    for bad in (make_umi("ont", 999_999), make_umi("pacbio", 3),
                "ACGTACGTACGTACGN"):
        broken = df.copy()
        broken.loc[3, "umi"] = bad
        with pytest.raises(ValueError):
            check(broken)


def test_every_tag_we_write_is_within_the_alphabet_downstream_accepts():
    """F9.5 contract 1, as an assertion rather than a sentence in a document.

    It is a set question, answerable without running the pipeline: what we emit
    has to be a subset of what the reader accepts. UMIs failed it for months --
    base-32 carries letters and digits that are not bases -- and nothing said
    so, because nothing was asking. Barcodes always passed, which is exactly why
    the missing check went unnoticed: half the pair was fine.
    """
    from simulation.s04_generate_truth_manifest import make_barcodes
    from simulation.s05_realize_reads import make_umi
    bases = set("ACGT")
    umis = {make_umi(p, s) for p in ("ont", "pacbio")
            for s in (0, 1, 999, 8_000_000, 2**30 - 1)}
    assert set("".join(umis)) <= bases
    barcodes = {b for r in range(4) for b in make_barcodes(r, 200, 16)}
    assert set("".join(barcodes)) <= bases


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")


def test_the_two_panels_do_not_share_a_random_stream():
    """Two separate runs draw independently -- the ordinary default, no more.

    The seed path is keyed by (run, platform, panel, hap, gene, isoform). Without
    the panel component, F and P would share a stream for a gene they both carry.

    Read the scope right: this is NOT a correctness fix. Results are reported per
    panel and the two are never compared to each other, so a shared stream would
    bias nothing (老板 2026-08-30: 「我们从来没有两个panel比较」). The test is
    here because the seed path is easy to change by accident, not because a
    collision would have broken a result.
    """
    import numpy as np
    from simulation.common.rng import child_rng, engine_seed
    same = dict(master=42, run="a30", plat="ont", hap="A", gene="G1", iso="I1")
    f = child_rng(same["master"], "s5", same["run"], same["plat"], "F", "batch",
                  same["hap"], same["gene"], same["iso"])
    p = child_rng(same["master"], "s5", same["run"], same["plat"], "P", "batch",
                  same["hap"], same["gene"], same["iso"])
    assert not np.array_equal(f.random(64), p.random(64))
    # and the engine seeds handed to NanoSim/IsoSeqSim differ likewise
    ef = engine_seed(42, "s5", "a30", "ont", "F", "bulk", 1)
    ep = engine_seed(42, "s5", "a30", "ont", "P", "bulk", 1)
    assert ef != ep
    # while the same panel still reproduces exactly (the point of seeding)
    again = child_rng(same["master"], "s5", same["run"], same["plat"], "F",
                      "batch", same["hap"], same["gene"], same["iso"])
    assert np.array_equal(
        child_rng(same["master"], "s5", same["run"], same["plat"], "F", "batch",
                  same["hap"], same["gene"], same["iso"]).random(64),
        again.random(64))


def test_the_panel_arguments_refuse_the_ways_they_can_be_misused():
    """Three refusals Codex asked for, each with a concrete misuse behind it."""
    import pandas as _pd
    import pytest
    from simulation.s05_realize_reads import filter_to_panel
    cfg = load_config(os.path.join(os.path.dirname(__file__), "..",
                                   "sim_config.yaml"))
    mols = _pd.DataFrame({"panel": ["F", "P"], "gene_id": ["g1", "g2"]})

    # a platform the config does not declare must not default to both panels --
    # that path let the forbidden PacBio/P combination through a typo
    with pytest.raises(ValueError, match="not in the config"):
        filter_to_panel(cfg, "onnt", "P", mols)
    # a scalar reads as a one-element set through set(), so it must be rejected
    # explicitly or a malformed config is silently accepted as correct
    with pytest.raises(ValueError, match="must be a list"):
        filter_to_panel(dict(cfg, platforms={"ont": {"panels": "F"}}),
                        "ont", "F", mols)
