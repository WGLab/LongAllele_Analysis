"""Bulk realization tests (8-27: per-invocation overhead ~50min forced the
amortized realize_many path). Covers: adapter _fill_bulk semantics (shortfall
retry, malformed rejection, surplus trim, reconciliation), NanoSim
realize_many multi-template binding, IsoSeqSim realize_many desc-routing,
and the 4-tuple fastx reader."""

import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.config import load_config
from simulation.s05_realize_reads import (
    IsoSeqSimDriver, NanoSimDriver, ReadRealization, _read_fastx_records,
    parse_nanosim_error_profile, realize_run, reverse_complement)
from simulation.tests.test_s05_nanosim_driver import (_synthesize, TEMPLATE,
                                                      _name)

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")


class StubBulkEngine:
    """realize_many stub: per key returns good realizations, optionally short
    on the first attempt and complete on the second, plus one malformed item
    and one surplus item for accounting checks."""

    name = "stub-bulk"

    def __init__(self, short_on_first=(), malformed_for=(), surplus_for=()):
        self.short_on_first = set(short_on_first)
        self.malformed_for = set(malformed_for)
        self.surplus_for = set(surplus_for)
        self.calls = []

    def realize_many(self, requests, ctx=None):
        attempt = (ctx or {}).get("attempt", 1)
        self.calls.append({k: n for k, (_t, n) in requests.items()})
        out = {}
        for key, (template, n) in requests.items():
            n_give = n
            if attempt == 1 and key in self.short_on_first:
                n_give = max(0, n - 2)              # shortfall -> retry
            reals = [ReadRealization(template[:30], 0, "30=")
                     for _ in range(n_give)]
            if attempt == 1 and key in self.malformed_for and reals:
                reals[0] = ReadRealization("", 0, "30=")     # invalid
            if key in self.surplus_for:
                reals.append(ReadRealization(template[:30], 0, "30="))
            out[key] = reals
        return out, {"stub": True}


def _world(tmp, n_mols=6):
    """Minimal molecules_df + supporting structures for realize_run."""
    genes = [("A", "G1", "iso1"), ("B", "G1", "iso1"), ("A", "G2", "iso2")]
    rows = []
    serial = 0
    for hap, gene, iso in genes:
        for _ in range(n_mols):
            rows.append(dict(molecule_id=f"m{serial}", run="a30",
                             cell_barcode="ACGT" * 4, hap=hap, gene_id=gene,
                             isoform_id=iso, panel="F"))
            serial += 1
    mols = pd.DataFrame(rows)
    tseqs = {h: {f"{iso}|x": TEMPLATE for _, _, iso in genes}
             for h in ("A", "B")}
    tx_maps = {"A": {}, "B": {}}
    iso_ordinals = {("G1", "iso1"): 0, ("G2", "iso2"): 0}
    return mols, tseqs, tx_maps, iso_ordinals


def test_fill_bulk_adapter_semantics():
    cfg = load_config(CFG_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        mols, tseqs, tx_maps, iso_ordinals = _world(tmp)
        eng = StubBulkEngine(short_on_first={0}, malformed_for={1},
                             surplus_for={2})
        out = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps,
                          iso_ordinals, eng, tmp)
        # everything eventually emitted (shortfall + malformed retried)
        assert out["requested"] == 18 and out["emitted"] == 18
        assert out["failed"] == 0
        assert out["malformed_engine_outputs"] == 1
        assert out["surplus_engine_outputs"] >= 1
        # attempt 2 requested ONLY the open remainder (amortized retry)
        assert len(eng.calls) == 2
        assert sum(eng.calls[1].values()) == 3       # 2 short + 1 malformed
        # ledger statuses: retried rows exist, none failed
        led = pd.read_parquet(os.path.join(tmp, "read_realization_a30_ont.parquet")) \
            if os.path.exists(os.path.join(tmp, "read_realization_a30_ont.parquet")) \
            else pd.read_csv(os.path.join(tmp, "read_realization_a30_ont.csv.gz"))
        assert (led["engine_status"] != "failed").all()
        assert (led["engine_status"] == "retried").sum() == 3
        # bulk invocation audit shape
        invs = out["engine_invocations"]
        assert all(i.get("bulk") for i in invs) and len(invs) == 2


def test_fill_bulk_exhaustion_fails_slots():
    cfg = load_config(CFG_PATH)

    class NeverEnough(StubBulkEngine):
        def realize_many(self, requests, ctx=None):
            out, st = super().realize_many(requests, ctx)
            for key in out:                       # always 1 short per group
                if out[key]:
                    out[key] = out[key][:-1]
            return out, st

    with tempfile.TemporaryDirectory() as tmp:
        mols, tseqs, tx_maps, iso_ordinals = _world(tmp, n_mols=3)
        out = realize_run(cfg, "a30", "ont", mols, tseqs, tx_maps,
                          iso_ordinals, NeverEnough(), tmp)
        assert out["failed"] == 3                 # one per group, ledgered
        assert out["requested"] == out["emitted"] + out["failed"]


def test_nanosim_realize_many_parse_and_routing():
    """Multi-template outputs route by the read-name tid and verify against
    the RIGHT template; foreign tids counted, never bound."""
    with tempfile.TemporaryDirectory() as tmp:
        drv = NanoSimDriver.__new__(NanoSimDriver)
        tpl0, tpl1 = TEMPLATE, reverse_complement(TEMPLATE)
        prefix = os.path.join(tmp, "sim")
        recs = []
        for i, (tid, tpl) in enumerate((("T0", tpl0), ("T1", tpl1))):
            start = 10 + i
            mid = tpl[start:start + 30]           # clean middle from OWN template
            seq = "G" * 2 + mid + "C" * 2
            name = f"{tid}_{start}_aligned_0_F_2_30_2"
            recs.append((name, seq, "K" * len(seq)))
        with open(prefix + "_aligned_reads.fastq", "w") as fh:
            for name, seq, qual in recs:
                fh.write(f"@{name}\n{seq}\n+\n{qual}\n")
            fh.write(f"@{_name(0, 9, 'F', 1, 20, 1, tid='T9')}\n"
                     f"{'A' * 22}\n+\n{'K' * 22}\n")          # foreign tid
        open(prefix + "_aligned_error_profile", "w").write(
            "Seq_name\tSeq_pos\terror_type\terror_length\tref_base\tseq_base\n")
        # exercise only the parsing/binding half of realize_many
        templates = {"T0": tpl0, "T1": tpl1}
        tid_of = {"T0": "k0", "T1": "k1"}
        out_map = {"k0": [], "k1": []}
        n_fail = n_foreign = 0
        events = parse_nanosim_error_profile(prefix + "_aligned_error_profile")
        from simulation.s05_realize_reads import bind_nanosim_read
        for name, seq, qual, _d in _read_fastx_records(
                prefix + "_aligned_reads.fastq"):
            tid = name.split("_", 1)[0]
            tpl = templates.get(tid)
            if tpl is None:
                n_foreign += 1
                continue
            real, _ = bind_nanosim_read(name, seq, qual,
                                        events.get(name, []), tpl,
                                        expected_tid=tid)
            (out_map[tid_of[tid]].append(real) if real else None)
        assert len(out_map["k0"]) == 1 and len(out_map["k1"]) == 1
        assert n_foreign == 1
        assert out_map["k0"][0].tx_start == 10
        assert out_map["k1"][0].tx_start == 11
        assert out_map["k1"][0].seq[2:5] == tpl1[11:14]   # bound to OWN template


def test_isoseqsim_realize_many_desc_routing_and_gpd():
    with tempfile.TemporaryDirectory() as tmp:
        from simulation.s05_realize_reads import write_isoseqsim_gpd
        gpd = os.path.join(tmp, "t.gpd")
        write_isoseqsim_gpd(gpd, [("T0", 100, 5), ("T1", 80, 7)])
        lines = [l.split("\t") for l in open(gpd).read().strip().split("\n")]
        assert [l[1] for l in lines] == ["T0", "T1"]
        assert [l[-1] for l in lines] == ["5", "7"]
        # desc routing through the parse half of realize_many
        tpl0, tpl1 = TEMPLATE, reverse_complement(TEMPLATE)
        fa = os.path.join(tmp, "sim_reads.fa")
        with open(fa, "w") as fh:
            fh.write(f">LR1.1 T0\n{tpl0[5:35]}\n")
            fh.write(f">LR2.1 T1\n{tpl1[8:40]}\n")
            fh.write(f">LR3.1 T7\n{'A' * 20}\n")             # foreign
        def stub_align(q, t):
            i = t.find(q)
            if i < 0:
                raise ValueError("no alignment")
            return i, f"{len(q)}="
        drv = IsoSeqSimDriver.__new__(IsoSeqSimDriver)
        drv.align_fn = stub_align
        templates = {"T0": tpl0, "T1": tpl1}
        tid_of = {"T0": "a", "T1": "b"}
        out_map = {"a": [], "b": []}
        n_foreign = 0
        from simulation.s05_realize_reads import bind_isoseqsim_read
        for _n, seq, _q, desc in _read_fastx_records(fa):
            tid = desc.split()[0] if desc else ""
            tpl = templates.get(tid)
            if tpl is None:
                n_foreign += 1
                continue
            real, _ = bind_isoseqsim_read(seq, tpl, drv.align_fn)
            out_map[tid_of[tid]].append(real)
        assert len(out_map["a"]) == 1 and out_map["a"][0].tx_start == 5
        assert len(out_map["b"]) == 1 and out_map["b"][0].tx_start == 8
        assert n_foreign == 1


def test_fastx_reader_desc():
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, "x.fa")
        open(fa, "w").write(">r1 T5 extra\nACGT\n>r2\nGGGG\n")
        recs = _read_fastx_records(fa)
        assert recs == [("r1", "ACGT", "", "T5 extra"), ("r2", "GGGG", "", "")]
        fq = os.path.join(tmp, "x.fq")
        open(fq, "w").write("@q1 T2\nAC\n+\nII\n")
        assert _read_fastx_records(fq) == [("q1", "AC", "II", "T2")]


if __name__ == "__main__":
    for fname, fn in sorted(globals().items()):
        if fname.startswith("test_"):
            fn()
            print(f"ok {fname}")
