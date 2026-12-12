"""S6 — align (server) + tag every BAM record with CB/UB (ROADMAP S6).

Alignment: a structured minimap2 → samtools sort → index pipeline built from
config (`alignment_commands`, Codex-③ SF10) — NO -uf; the exact strings are
recorded verbatim in provenance (R3 #6). Runs on the server; this module builds
and records the commands.

Tagging (local-testable): every alignment record sharing a QNAME gets CB + UB —
primary, secondary AND supplementary records alike (D1 / Codex-R SF11; SCOTCH
silently drops untagged records, annotation.py:41-42). Identity is cross-checked,
not trusted (Codex-③ SF6): the ledger is schema-validated, the QNAME is parsed
under the strict D4 grammar, and its run / cell / serial fields must match the
ledger row (CB comes from the LEDGER's cell_barcode, the QNAME merely confirms
it). Output is written atomically (Codex-③ SF7): temp file, all conservation
checks, then rename — a failed run leaves no plausible-looking artifact."""

import argparse
import os
import sys

import pandas as pd

from simulation.common.config import load_config, config_hash
from simulation.common.io import read_table
from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.s05_realize_reads import parse_qname


def alignment_commands(cfg, ref_fasta, fastq, out_bam, platform="ont", threads=8):
    """Structured pipeline (Codex-③R2 SF6 + R3 SF2): argv arrays, path values
    shell-quoted BEFORE splitting the config template so whitespace in paths
    survives as single argv elements. Template is PER PLATFORM (design 第十五轮:
    ont = -ax splice, pacbio = -ax splice:hq, both no -uf). `display` strings go
    to provenance."""
    import shlex
    tmpl = cfg["alignment"]["minimap2_cmd"][platform]
    mm2 = shlex.split(tmpl.format(
        threads=threads, ref=shlex.quote(ref_fasta), reads=shlex.quote(fastq)))
    sort = ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"]
    index = ["samtools", "index", out_bam]
    return {"minimap2": mm2, "sort": sort, "index": index,
            "display": [shlex.join(mm2) + " | " + shlex.join(sort),
                        shlex.join(index)]}


def run_alignment(cfg, ref_fasta, fastq, out_bam, platform="ont", threads=8):
    """Execute minimap2 | samtools sort → index, deadlock-free (Codex-③R3 B1):
    each stderr goes to its own LOG FILE (never an undrained pipe — minimap2's
    diagnostics on a full-scale run can fill a pipe and stall the whole chain);
    BOTH return codes checked, bounded log excerpts raised on failure. Sorting
    and indexing target a TEMP path; the (BAM, BAI) pair is published atomically
    only after every step succeeds (Codex-③R5 N2), so a failed run leaves no
    plausible-looking artifact."""
    import subprocess
    tmp_bam = out_bam + ".aligning.bam"
    cmds = alignment_commands(cfg, ref_fasta, fastq, tmp_bam, platform, threads)
    log_dir = os.path.dirname(os.path.abspath(out_bam))
    mm2_log = os.path.join(log_dir, os.path.basename(out_bam) + ".minimap2.log")
    sort_log = os.path.join(log_dir, os.path.basename(out_bam) + ".sort.log")
    with open(mm2_log, "wb") as e1, open(sort_log, "wb") as e2:
        p1 = subprocess.Popen(cmds["minimap2"], stdout=subprocess.PIPE, stderr=e1)
        try:
            p2 = subprocess.Popen(cmds["sort"], stdin=p1.stdout, stderr=e2)
        except BaseException:
            p1.stdout.close()                # startup failure: reap minimap2 (SF4)
            p1.kill()
            p1.wait()
            raise
        p1.stdout.close()
        p2.wait()
        p1.wait()

    def _tail(path, n=2000):
        with open(path, "rb") as fh:
            data = fh.read()
        return data[-n:].decode(errors="replace")

    # attribution (Codex-③R4 SF3): sort is the root cause ONLY when minimap2
    # died of SIGPIPE (sort closed the pipe); any other nonzero minimap2 rc is
    # the primary failure (a broken minimap2 commonly cascades into sort)
    import signal
    if p1.returncode != 0 or p2.returncode != 0:
        for f in (tmp_bam, tmp_bam + ".bai"):
            if os.path.exists(f):
                os.unlink(f)                    # no partial artifacts (R5 N2)
    if p2.returncode != 0 and p1.returncode in (0, -signal.SIGPIPE):
        raise RuntimeError(f"samtools sort failed ({p2.returncode}; minimap2 rc "
                           f"{p1.returncode}):\n{_tail(sort_log)}")
    if p1.returncode != 0:
        raise RuntimeError(f"minimap2 failed ({p1.returncode}; samtools sort rc "
                           f"{p2.returncode}):\n{_tail(mm2_log)}")
    try:
        res = subprocess.run(cmds["index"], capture_output=True)
        if res.returncode != 0:
            raise RuntimeError(f"samtools index failed ({res.returncode}):\n"
                               f"{res.stderr.decode(errors='replace')[:2000]}")
        publish_pair(tmp_bam, out_bam)
    except BaseException:
        for f in (tmp_bam, tmp_bam + ".bai"):
            if os.path.exists(f):
                os.unlink(f)
        raise
    return cmds["display"]


def publish_pair(tmp_bam, out_bam):
    """Transactional publish of (BAM, BAI) (Codex-③R4 B1/SF2): every completed
    move is recorded and reversed in strict reverse order on ANY failure —
    including failures during stashing and asymmetric pre-existing states (old
    BAM only / old BAI only). Backup names are unique per run."""
    import uuid
    out_bai = out_bam + ".bai"
    token = uuid.uuid4().hex[:8]
    done = []          # ("stash", orig, backup) | ("publish", src, dest)
    try:
        for f in (out_bam, out_bai):
            if os.path.exists(f):
                backup = f + f".prev.{token}"
                os.replace(f, backup)
                done.append(("stash", f, backup))
        for src, dest in ((tmp_bam, out_bam), (tmp_bam + ".bai", out_bai)):
            os.replace(src, dest)
            done.append(("publish", src, dest))
    except BaseException:
        for op in reversed(done):
            if op[0] == "publish":
                _, src, dest = op
                if os.path.exists(dest):
                    os.replace(dest, src)      # un-publish back to tmp
            else:
                _, orig, backup = op
                os.replace(backup, orig)       # restore predecessor
        raise
    for op in done:
        if op[0] == "stash":
            try:
                os.unlink(op[2])
            except OSError as exc:            # publication already committed (R5 N1)
                print(f"[publish_pair] WARNING: orphaned backup {op[2]}: {exc}",
                      file=sys.stderr)
    return out_bam


def _check_ledger(ledger_df):
    """Codex-③ SF5: schema + identity uniqueness before any lookup dicts."""
    from simulation.common.schemas import validate_columns
    validate_columns(ledger_df, "read_realization")
    emitted = ledger_df[ledger_df["engine_status"] != "failed"].copy()
    emitted["snv_loci_covered"] = emitted["snv_loci_covered"].fillna("")
    if emitted["read_id"].duplicated().any():
        raise ValueError("ledger has duplicate emitted read_ids")
    if emitted["umi"].isna().any() or (emitted["umi"] == "").any() \
            or emitted["umi"].duplicated().any():
        raise ValueError("ledger emitted UMIs must be non-null and unique")
    # Uniqueness alone cannot fail here: S5 builds UMIs injectively, so they are
    # distinct by construction and this check passes on any ledger S5 wrote.
    # What CAN go wrong is a UMI that no longer belongs to its row -- a rewritten
    # tag, two ledgers merged, a column shifted -- and that is invisible to a
    # uniqueness test. Decoding each one back and comparing it against the
    # molecule it sits next to is a check with something to catch.
    _check_umis_belong_to_their_molecules(emitted)
    if emitted[["run", "platform"]].drop_duplicates().shape[0] > 1:
        raise ValueError("tag_bam expects a single (run, platform) ledger")
    return emitted


def _check_umis_belong_to_their_molecules(emitted):
    """Vectorized; the per-row Python version was ~256M interpreted character
    steps on a full ONT ledger (16M rows x 16 bases), minutes of pure overhead
    ahead of a stage that has real work to do. Same detection power: the whole
    UMI is decoded and compared against the identity it sits next to.
    """
    import numpy as np
    from simulation.s05_realize_reads import (PLATFORM_ORDINAL, _ACGT,
                                              _SERIAL_BITS, _UMI_LEN, decode_umi)
    umis = emitted["umi"].to_numpy(dtype=object)
    if umis.size == 0:
        return
    arr = np.frombuffer("".join(umis).encode("ascii"), dtype="S1")
    if arr.size != umis.size * _UMI_LEN:
        # a wrong-width UMI: fall back so the message names the offender
        for row in emitted.itertuples(index=False):
            decode_umi(row.umi)
        raise ValueError("UMI widths are inconsistent")
    digits = np.full(arr.shape, -1, dtype=np.int64)
    for i, base in enumerate(_ACGT):
        digits[arr == base.encode()] = i
    if (digits < 0).any():
        bad = umis[np.unique(np.nonzero(digits < 0)[0] // _UMI_LEN)][:3]
        raise ValueError(f"UMIs contain non-ACGT characters, e.g. {list(bad)}")
    v = np.zeros(umis.size, dtype=np.int64)
    for col in digits.reshape(umis.size, _UMI_LEN).T:
        v = (v << 2) | col
    ordinals = v >> _SERIAL_BITS
    serials = v & ((1 << _SERIAL_BITS) - 1)
    want_ord = emitted["platform"].map(PLATFORM_ORDINAL).to_numpy()
    if np.isnan(np.asarray(want_ord, dtype=float)).any():
        raise ValueError("ledger names a platform with no UMI ordinal")
    want_serial = emitted["molecule_id"].str.slice(1).astype("int64").to_numpy()
    bad = (ordinals != want_ord.astype(np.int64)) | (serials != want_serial)
    if bad.any():
        i = int(np.nonzero(bad)[0][0])
        r = emitted.iloc[i]
        raise ValueError(
            f"UMI {r['umi']} decodes to (ordinal {ordinals[i]}, m{serials[i]}) "
            f"but sits on ({r['platform']}, {r['molecule_id']}) — the tag does "
            f"not belong to this molecule")


def tag_bam(in_bam, out_bam, ledger_df, cell_tag="CB", umi_tag="UB"):
    """Tag all records; audit conservation; atomic output. Returns the audit dict.

    Hard errors: BAM QNAME absent from the ledger (foreign read — tagging would
    fabricate identity); QNAME failing the D4 grammar or disagreeing with its
    ledger row (run / cell / serial); an emitted ledger read entirely absent from
    the BAM (silent read loss)."""
    import pysam

    emitted = _check_ledger(ledger_df)
    by_read = emitted.set_index("read_id")

    tmp_bam = out_bam + ".tmp.bam"
    counts = {"primary": 0, "secondary": 0, "supplementary": 0, "unmapped": 0}
    seen = set()
    try:
        with pysam.AlignmentFile(in_bam, "rb") as bam_in:
            with pysam.AlignmentFile(tmp_bam, "wb", template=bam_in) as bam_out:
                for rec in bam_in.fetch(until_eof=True):
                    qname = rec.query_name
                    if qname not in by_read.index:
                        raise ValueError(f"BAM read {qname!r} not in realization "
                                         "ledger — refusing to tag a foreign read")
                    row = by_read.loc[qname]
                    fields = parse_qname(qname)          # strict D4 (SF6)
                    if (fields["run"] != row["run"]
                            or fields["cell_barcode"] != row["cell_barcode"]
                            or f"m{fields['serial']}" != row["molecule_id"]):
                        raise ValueError(f"QNAME {qname!r} disagrees with its "
                                         "ledger row (run/cell/serial) — identity "
                                         "corruption")
                    rec.set_tag(cell_tag, row["cell_barcode"], "Z")
                    rec.set_tag(umi_tag, row["umi"], "Z")
                    if rec.is_unmapped:
                        counts["unmapped"] += 1
                    elif rec.is_supplementary:
                        counts["supplementary"] += 1
                    elif rec.is_secondary:
                        counts["secondary"] += 1
                    else:
                        counts["primary"] += 1
                    seen.add(qname)
                    bam_out.write(rec)

        missing = set(by_read.index) - seen
        if missing:
            raise ValueError(f"conservation broken: {len(missing)} emitted reads "
                             f"absent from BAM (first 5: {sorted(missing)[:5]})")
        pysam.index(tmp_bam)                             # index BEFORE publish (N8)
        publish_pair(tmp_bam, out_bam)                   # transactional (R4 B1)
    except BaseException:
        for f in (tmp_bam, tmp_bam + ".bai"):
            if os.path.exists(f):
                os.unlink(f)
        raise

    return {"record_counts": counts, "unique_qnames_in_bam": len(seen),
            "ledger_emitted_reads": len(by_read),
            "ledger_reads_missing_from_bam": 0}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--in-bam", required=True, help="sorted BAM from minimap2")
    p.add_argument("--ledger", required=True, help="read_realization_{run}_{plat}.parquet")
    p.add_argument("--out-bam", required=True)
    p.add_argument("--align-cmd", default=None,
                   help="the exact alignment command(s) that produced --in-bam "
                        "(recorded verbatim in provenance — Codex-③ SF8)")
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    ledger = read_table(args.ledger)
    audit = tag_bam(args.in_bam, args.out_bam, ledger,
                    cell_tag=cfg["tags"]["cell_tag"], umi_tag=cfg["tags"]["umi_tag"])
    out_dir = os.path.dirname(os.path.abspath(args.out_bam))
    write_provenance(out_dir, f"s06_tag_{os.path.basename(args.out_bam)}",
                     config_hash(cfg),
                     commands=[args.align_cmd] if args.align_cmd else [],
                     extra={"audit": audit,
                            "inputs": {"in_bam": file_fingerprint(args.in_bam),
                                        "ledger": file_fingerprint(args.ledger)
                                        if os.path.exists(args.ledger) else None}})
    print(f"[s06 tag] {audit}")


if __name__ == "__main__":
    sys.exit(main())
