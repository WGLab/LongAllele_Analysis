"""S5 — realize molecules into reads via the REALIZATION ADAPTER (ROADMAP S5).

For each platform, every molecule of the platform-independent manifest (D13) is
realized once through an engine. The adapter — not the engine — owns identity:
engine outputs are bound one-to-one to requested molecule slots, QNAMEs are
rewritten deterministically to the D4 scheme, failures/retries are tracked PER
SLOT, and nothing is ever substituted across (hap, isoform) (Codex-R SF10).

The emitted REALIZATION LEDGER (`read_realization_{run}_{plat}.parquet`) is the
source of truth phasability (Codex-R B2): per read it records `tx_start` + a
transcript-oriented CIGAR (`=XDI` ops — per-base provenance, Codex-③ B2), from
which `snv_loci_covered` is computed. FROZEN definition = locus coverage: a
template locus consumed by `=` or `X` (match/substitution) is covered; one
consumed by `D` (engine deletion) is not; base-call errors at the SNV are realism,
never phasability loss.

DRIVER RESULT CONTRACT (Codex-③ B1, frozen — every engine driver MUST):
  1. be invoked with a recorded deterministic seed;
  2. return, per emitted read, a `ReadRealization` with the read sequence,
     `tx_start` (template coordinate), and a template-oriented CIGAR whose
     read-consumption equals len(seq) and whose template span stays inside the
     template — validated per item by `validate_realization` before binding;
     malformed/failed items are NEVER bound and count as retryable failures;
  3. produce those coordinates either from the engine's own truth metadata (e.g.
     NanoSim read-name fields) or by aligning each output back to its exact batch
     template — never by guessing;
  4. report surplus outputs (adapter trims + counts them).
Real-engine integration (NanoSim/IsoSeqSim) additionally requires a real output
fixture test before full-scale use — gated in ROADMAP P4.

Read names (D4): {run}:{cell}:{hap}:{iso_ordinal}:{serial}. UMI = base-4 ACGT of
(platform ordinal, molecule serial) with explicit range asserts (Codex-③ SF4).
"""

import argparse
import json
import os
import re
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd

from simulation.common.config import (ACTV_ARM_RUNS, ASE_ARM_RUNS,
                                      ASE_SCAN_RUNS,
                                      ASTU_ARM_RUNS,
                                      config_hash, load_config)
from simulation.common.io import read_table, write_table
from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.common.rng import child_rng, engine_seed
from simulation.common.schemas import validate_columns

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
# UMIs are DNA. Base-32 was collision-free and range-asserted, but its alphabet
# includes letters and digits that are not bases, and tools downstream read a UMI
# as a sequence: SCOTCH's detect_poly does Seq(umi).reverse_complement() and
# Biopython raises "Mixed RNA/DNA found". That was patched once by rewriting the
# tags after the fact, which fixes the symptom on one path and leaves every other
# path — including this pipeline — producing the same unusable UMIs.
#
# Base 4 over ACGT is the same idea in an alphabet that is actually nucleotides:
# still injective, so still collision-free BY CONSTRUCTION rather than by a
# birthday argument, and now reversible (see decode_umi), so a UB tag in a BAM
# identifies the molecule that produced it.
_ACGT = "ACGT"
PLATFORM_ORDINAL = {"ont": 1, "pacbio": 2}


def _check_platform_ordinals():
    """The ordinals are half the encoding, and until now nothing checked them.

    A duplicate ordinal makes two platforms produce byte-identical UMIs for the
    same serial -- an alias, which is precisely what an injective encoding was
    chosen to rule out -- and make_umi would not notice, because the value it
    range-checks is the same either way. S6 would usually catch it afterwards
    when the UMI decodes to whichever platform the dict happens to list first,
    but by then the engine has run and the reads are written.
    """
    vals = list(PLATFORM_ORDINAL.values())
    if len(set(vals)) != len(vals):
        raise ValueError(f"PLATFORM_ORDINAL has duplicate ordinals {vals}: two "
                         f"platforms would emit identical UMIs")
    for name, v in PLATFORM_ORDINAL.items():
        if not isinstance(v, int) or isinstance(v, bool) or not 0 <= v <= 3:
            raise ValueError(f"platform {name!r} ordinal {v!r} is not an int in "
                             f"[0, 3]; the top two bases hold it")


_check_platform_ordinals()
# 16 bases hold 32 bits. The platform ordinal takes the top two, leaving 30 bits
# of serial (~1.07e9). Serials are handed out CONTINUOUSLY across runs within a
# platform (generate_all_runs starts at 0 and carries), so the figure that has
# to fit is the total, not the per-run count:
#   5000 cells x 267 reads/cell x 2 panels x 4 runs = 1.07e7 molecules
# — 100x headroom, and the assert below keeps a serial that outgrew it from
# silently wrapping into another platform's range.
# (2026-08-30: 267 reads/cell replaced 450, and 5000 cells replaced 2000. The
# previous note said "roughly 2e6 per run — nearly three orders of headroom";
# the count is now 2.7e6 per run and the headroom was two orders then as well.
# Corrected rather than re-scaled: it was comparing a per-run count against a
# budget the runs share.)
_SERIAL_BITS = 30
_SERIAL_SPACE = 1 << _SERIAL_BITS
_UMI_LEN = 16
_CIGAR_RE = re.compile(r"(\d+)([=XDI])")


def reverse_complement(seq):
    return seq.translate(_RC)[::-1]


def make_umi(platform, serial, length=_UMI_LEN):
    """Collision-free ACGT UMI: base-4 of (platform ordinal, molecule serial).

    Range-asserted (Codex-③ SF4): silent high-bit loss is impossible. Injective,
    so two molecules cannot share a UMI — which matters because SCOTCH collapses
    on (CB, UMI) at annotation.py:216, and a hash-based scheme's 0.094% collision
    rate would silently merge that fraction of molecules.
    """
    if platform not in PLATFORM_ORDINAL:
        raise ValueError(f"unknown platform {platform!r}")
    if not 0 <= serial < _SERIAL_SPACE:
        raise ValueError(f"molecule serial {serial} outside [0, {_SERIAL_SPACE})")
    v = (PLATFORM_ORDINAL[platform] << _SERIAL_BITS) | serial
    # `v >= 4**length` is false for a negative v, and the loop below would then
    # emit a perfectly plausible 16-base string built from the low bits of a
    # negative integer. Bound it on both sides.
    if v < 0:
        raise ValueError(f"UMI value {v} is negative")
    if length != _UMI_LEN:
        raise ValueError(f"length must be {_UMI_LEN}: decode_umi is the inverse "
                         f"of this function and accepts only that width")
    if v >= 4**length:
        raise ValueError(f"UMI space exhausted: {v} >= 4^{length}")
    chars = []
    for _ in range(length):
        chars.append(_ACGT[v & 3])
        v >>= 2
    return "".join(reversed(chars))


def decode_umi(umi):
    """(platform, serial) for a UMI this module produced.

    The inverse exists on purpose: it turns the uniqueness of a UMI from a
    property someone asserts into one that can be checked against the identity
    it claims. A UMI that cannot be decoded is an error rather than a stranger
    passed through, because passing it through is how a rewritten tag would go
    unnoticed.
    """
    if not isinstance(umi, str) or len(umi) != _UMI_LEN:
        raise ValueError(f"UMI {umi!r} is not {_UMI_LEN} characters")
    v = 0
    for ch in umi:
        i = _ACGT.find(ch)
        if i < 0:
            raise ValueError(f"UMI {umi!r} contains {ch!r}, not a base")
        v = (v << 2) | i
    ordinal, serial = v >> _SERIAL_BITS, v & (_SERIAL_SPACE - 1)
    for plat, ordv in PLATFORM_ORDINAL.items():
        if ordv == ordinal:
            return plat, serial
    raise ValueError(f"UMI {umi!r} decodes to platform ordinal {ordinal}, "
                     f"which no platform claims")


def make_qname(run, cell_barcode, hap, iso_ordinal, serial):
    """D4 scheme; colon-separated, QNAME-safe, canonicalize-safe."""
    return f"{run}:{cell_barcode}:{hap}:{iso_ordinal}:{serial}"


def parse_qname(qname):
    """Strict D4 grammar (Codex-③ SF6): exactly five fields → dict, or ValueError.

    THE one definition of the D4 QNAME grammar. `s06_align_and_tag` and
    `tools/check_deliverables` both read names through here, so changing this
    grammar changes the chain: the gate checks the run field against the file
    name and resolves each read's panel through the molecule manifest. It does
    not report a grammar change as a grammar change -- it starts calling every
    read malformed instead. Change this and those, together (zhanggui
    2026-08-29). (`s06c_split_by_panel` was the third consumer until it was
    deleted 2026-08-30; panels are simulated separately now.)
    """
    parts = qname.split(":")
    if len(parts) != 5:
        raise ValueError(f"QNAME {qname!r} violates the D4 five-field grammar")
    run, cell, hap, iso_ordinal, serial = parts
    if hap not in ("A", "B") or not iso_ordinal.isdigit() or not serial.isdigit():
        raise ValueError(f"QNAME {qname!r} has malformed D4 fields")
    return {"run": run, "cell_barcode": cell, "hap": hap,
            "iso_ordinal": int(iso_ordinal), "serial": int(serial)}


# ---------------------------------------------------------------------------
# Transcript-oriented CIGAR (=XDI) — the per-base edit map (Codex-③ B2)
# ---------------------------------------------------------------------------

def cigar_consumption(cigar):
    """(template_consumed, read_consumed) for a =XDI CIGAR; ValueError on junk."""
    t = r = 0
    span = 0
    for m in _CIGAR_RE.finditer(cigar):
        n, op = int(m.group(1)), m.group(2)
        if n == 0:
            raise ValueError(f"zero-length CIGAR op in {cigar!r}")
        span += m.end() - m.start()
        if op in "=X":
            t += n
            r += n
        elif op == "D":
            t += n
        else:                      # I
            r += n
    if span != len(cigar) or (t == 0 and r == 0):
        raise ValueError(f"malformed transcript CIGAR: {cigar!r}")
    return t, r


def covered_template_positions(tx_start, cigar, positions):
    """Subset of template `positions` covered by =/X ops (locus coverage —
    D-consumed loci are lost; substitution keeps coverage by frozen definition)."""
    segs = []
    t = tx_start
    for m in _CIGAR_RE.finditer(cigar):
        n, op = int(m.group(1)), m.group(2)
        if op in "=X":
            segs.append((t, t + n))
            t += n
        elif op == "D":
            t += n
    return [p for p in positions if any(s <= p < e for s, e in segs)]


# ---------------------------------------------------------------------------
# Genomic → transcript SNV coordinates (feeds snv_loci_covered)
# ---------------------------------------------------------------------------

def build_snv_tx_map(truth_snv_df, exon_map_df, hap):
    """{transcript_id: [(snv_id, tx_pos), ...]} for one hap.

    A truth SNV lands in a transcript iff it is on the transcript's CONTIG
    (Codex-③R2 B1 — hap coordinates are contig-local, never compared across
    chromosomes) and its hap-position falls inside one of the transcript's hap
    exons. Lookup uses a per-contig position-sorted index + searchsorted
    (Codex-③R2 B2 — no per-exon full-table scans). tx offsets: plus strand =
    cumulative exon lengths + in-exon offset; minus strand = mirrored (s02
    concatenates genomic-order exons then reverse-complements the whole).
    PolyA lives after realized_len and carries no SNVs by construction."""
    pos_col, status_col = f"pos_hap{hap}", f"pos_hap{hap}_status"
    snvs = truth_snv_df[truth_snv_df[status_col] == "mapped"]
    # per-contig sorted index
    index = {}
    for chrom, sub in snvs.groupby("chrom"):
        pos = sub[pos_col].astype(int).to_numpy()
        order = np.argsort(pos, kind="stable")
        index[chrom] = (pos[order], sub["snv_id"].to_numpy()[order])
    out = {}
    for tid, sub in exon_map_df[exon_map_df["hap"] == hap].groupby("transcript_id"):
        sub = sub.sort_values("exon_ordinal")
        strand = sub["strand"].iloc[0]
        chrom = sub["chrom"].iloc[0]
        exons = list(zip(sub["hap_start"].astype(int), sub["hap_end"].astype(int)))
        total = sum(e - s for s, e in exons)
        if chrom not in index:
            continue
        pos_arr, id_arr = index[chrom]
        entries = []
        offset = 0
        for s, e in exons:
            lo = int(np.searchsorted(pos_arr, s, side="left"))
            hi = int(np.searchsorted(pos_arr, e, side="left"))
            for p, sid in zip(pos_arr[lo:hi], id_arr[lo:hi]):
                plus_pos = offset + (int(p) - s)
                tx_pos = plus_pos if strand == "+" else total - 1 - plus_pos
                entries.append((sid, tx_pos))
            offset += e - s
        if entries:
            out[tid] = sorted(entries, key=lambda x: x[1])
    return out


# ---------------------------------------------------------------------------
# Engine drivers — one batch API + the frozen result contract
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ReadRealization:
    """One emitted read: sequence + template provenance (driver contract §above).
    cigar is transcript-oriented =XDI, starting at template position tx_start.
    qual (optional) carries the engine's per-base quality string in the same
    orientation as seq; empty = engine has none (adapter writes constant Q40)."""
    seq: str
    tx_start: int
    cigar: str
    status: str = "ok"          # ok | failed (engine-declared)
    qual: str = ""


def validate_realization(real, template_len):
    """Per-item admission of engine output (Codex-③ SF9): coordinates inside the
    template, CIGAR/sequence consistency. Returns None if valid, else a reason."""
    if real.status != "ok":
        return f"engine-declared status {real.status!r}"
    if not real.seq:
        return "empty sequence"
    try:
        t_cons, r_cons = cigar_consumption(real.cigar)
    except ValueError as exc:
        return str(exc)
    if not 0 <= real.tx_start <= template_len:
        return f"tx_start {real.tx_start} outside template"
    if real.tx_start + t_cons > template_len:
        return "CIGAR template span exceeds template"
    if r_cons != len(real.seq):
        return f"CIGAR read-consumption {r_cons} != len(seq) {len(real.seq)}"
    if real.qual and len(real.qual) != len(real.seq):
        return f"quality length {len(real.qual)} != len(seq) {len(real.seq)}"
    return None


class MockEngine:
    """Deterministic stand-in engine: 5' truncation (uniform keep fraction in
    [min_keep, 1]) + substitutions at unique positions (Codex-③ N12). Emits the
    full =XDI CIGAR (X runs at substituted bases); no indels.

    ⚠️ Mock chains validate PLUMBING only (yuyu ③ advisory #1): quality strings
    are constant Q40 and the error model is unrealistic — calling/benchmark
    metrics computed on mock-realized reads must NOT be interpreted."""

    name = "mock"

    def __init__(self, min_keep=0.5, sub_rate=0.02):
        self.min_keep = float(min_keep)
        self.sub_rate = float(sub_rate)

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        out = []
        L = len(template_seq)
        for _ in range(n_reads):
            keep = self.min_keep + (1.0 - self.min_keep) * rng.random()
            tx_start = min(max(int(round(L * (1.0 - keep))), 0), L - 1)
            seq = list(template_seq[tx_start:])
            n_sub = int(rng.binomial(len(seq), self.sub_rate))
            subs = sorted(rng.choice(len(seq), size=min(n_sub, len(seq)),
                                     replace=False)) if n_sub else []
            for i in subs:
                if seq[i] in "ACGT":
                    seq[i] = "ACGT"[("ACGT".find(seq[i]) + 1) % 4]
            ops, prev = [], 0
            for i in subs:
                if i > prev:
                    ops.append(f"{i - prev}=")
                ops.append("1X")
                prev = i + 1
            if len(seq) > prev:
                ops.append(f"{len(seq) - prev}=")
            out.append(ReadRealization("".join(seq), tx_start,
                                       "".join(ops) or f"{len(seq)}="))
        return out


# --- Engine subprocess plumbing shared by both real drivers -----------------

def _fresh_invdir(workdir, ctx):
    """Per-invocation directory, guaranteed EMPTY (Codex-⑤ should-fix: a
    pre-existing directory could let a failed engine run bind a stale output
    file). A rerun of the same (batch, attempt) legitimately regenerates —
    the repro anchor is whichever run produced the shipped fastq."""
    import shutil
    tag = "_".join(str(ctx.get(k, "x")) for k in
                   ("run", "platform", "hap", "gene_id", "isoform_id",
                    "attempt"))
    invdir = os.path.join(workdir, tag)
    if os.path.isdir(invdir):
        shutil.rmtree(invdir)
    os.makedirs(invdir)
    return invdir


def _resolve_engine_fasta(out_fa):
    """The reads file the engine actually wrote, or None.

    We pass `-o sim_reads.fa` and IsoSeqSim writes `sim_reads.fa.fasta`: it
    appends its own extension. Both names are accepted rather than renaming the
    engine's output, because that output is the basis a resume verifies against
    and moving it would edit the thing being verified.
    """
    for cand in (out_fa, out_fa + ".fasta"):
        if os.path.isfile(cand):
            return cand
    return None


def _invdir_path(workdir, ctx):
    """The (deterministic) invocation-dir path _fresh_invdir would use,
    WITHOUT touching the filesystem — resume probes it first."""
    tag = "_".join(str(ctx.get(k, "x")) for k in
                   ("run", "platform", "hap", "gene_id", "isoform_id",
                    "attempt"))
    return os.path.join(workdir, tag)


_INV_MANIFEST = "invocation.json"       # engine-affecting identity, pre-launch
_ENGINE_DONE = "engine_success.marker"  # written only after _run_engine returns


def _full_file_fingerprint(path):
    """FULL-content sha256 (+ size). Resume identity needs the strong form:
    the provenance helper file_fingerprint hashes only the first 1MB and
    leans on size+mtime, which a model edit past 1MB (or a copy with a new
    mtime) defeats. Profile/model/executable files are small enough to hash
    completely; mtime is deliberately excluded so identical content on a
    different node still matches."""
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return {"path": os.path.abspath(path), "size": os.path.getsize(path),
            "sha256": h.hexdigest()}


def _profile_fingerprint(path):
    """Content identity of an engine profile (Codex-⑫ R2 blocker: the
    command line records the profile PATH — swapping the model files under
    the same path would otherwise pass the manifest check). A file → its
    full-content fingerprint; a directory → every file under it, sorted;
    a non-path → recorded as unresolved (stable across runs)."""
    if path is None or not os.path.exists(str(path)):
        return {"path": str(path), "status": "unresolved"}
    if os.path.isfile(path):
        return _full_file_fingerprint(path)
    out = {}
    for root, dirs, files in os.walk(path):
        dirs.sort()
        for f in sorted(files):
            fp = os.path.join(root, f)
            out[os.path.relpath(fp, path)] = _full_file_fingerprint(fp)
    return {"path": os.path.abspath(path), "files": out}


def _executable_fingerprint(name):
    """Identity of an engine executable/script: resolve a bare name through
    PATH (Codex-⑫ R3: replacing the resolved simulator/python binary would
    otherwise go undetected) and fingerprint the resolved file fully."""
    import shutil
    name = str(name)
    resolved = name if os.path.isfile(name) else shutil.which(name)
    if resolved is None:
        return {"configured": name, "status": "unresolved"}
    return {"configured": name, **_full_file_fingerprint(resolved)}


def _invocation_manifest(cmd, engine_seed, extra):
    """Canonical serialization of everything that affects the engine output
    beyond the input files: full command line (captures simulator/profile
    paths, flags, thread count) + the seed + driver config. Resume compares
    this byte-for-byte (Codex-⑫ blocker: without it, a master_seed or
    profile change would silently accept the stale raw while provenance
    records the new value)."""
    return json.dumps({"cmd": list(cmd), "engine_seed": engine_seed,
                       **extra}, sort_keys=True) + "\n"


def _verify_resume_inputs(invdir, expected, manifest):
    """Resume-from-raw safety gate. Two tiers:

    - Input files (templates/expression/gpd): must exist byte-identical to
      what the current request set would write — hard error otherwise (the
      raw belongs to a DIFFERENT request set and binding it would be silent
      divergence).
    - Invocation manifest + engine-success marker: raw dirs written by this
      code version carry both, and a present manifest must match (hard
      error on drift). A LEGACY raw dir (pre-manifest code, e.g. the 8-27
      OOM survivors) has neither — resume proceeds on input-file evidence
      alone, loudly, and the weaker basis is recorded in the returned dict
      (→ engine stats → provenance).

    Returns {"manifest": ..., "engine_marker": ...} describing the
    verification basis."""
    for fname, content in expected.items():
        path = os.path.join(invdir, fname)
        if not os.path.isfile(path):
            raise RuntimeError(
                f"--resume-raw: {path} missing — raw dir incomplete; "
                "delete the invocation dir to regenerate from scratch")
        with open(path) as fh:
            if fh.read() != content:
                raise RuntimeError(
                    f"--resume-raw: {path} does not match the current request "
                    "set (config/manifest drift since the raw run?) — refusing "
                    "to bind foreign raw output. Delete the invocation dir to "
                    "regenerate from scratch")
    man_path = os.path.join(invdir, _INV_MANIFEST)
    marker = os.path.join(invdir, _ENGINE_DONE)
    has_manifest, has_marker = os.path.isfile(man_path), os.path.isfile(marker)
    if has_manifest:
        with open(man_path) as fh:
            if fh.read() != manifest:
                raise RuntimeError(
                    f"--resume-raw: {man_path} does not match the current "
                    "engine invocation (seed/profile/config drift) — the raw "
                    "output was produced under different engine settings. "
                    "Delete the invocation dir to regenerate from scratch")
        if not has_marker:
            # new-format invocation that never proved successful completion
            raise RuntimeError(
                f"--resume-raw: {man_path} present but {marker} missing — the "
                "engine run was interrupted or failed; its output cannot be "
                "trusted as complete. Delete the invocation dir to regenerate")
        return {"manifest": "verified", "engine_marker": "present"}
    if has_marker:
        raise RuntimeError(
            f"--resume-raw: {marker} present without {man_path} — "
            "inconsistent raw dir. Delete the invocation dir to regenerate")
    # neither: a legacy raw dir written by pre-manifest code (e.g. the 8-27
    # OOM survivors) — proceed on input-file evidence alone, loudly
    print(f"[resume-raw] WARNING: {man_path} missing — legacy raw dir; "
          "engine seed/profile identity verified by input files only; "
          "completion not provable (truncated output degrades to shortfall "
          "retry through a fresh engine invocation)")
    return {"manifest": "absent (legacy raw: inputs-only verification)",
            "engine_marker": "absent (legacy raw: completion not provable; "
                             "truncated output degrades to shortfall retry)"}


def _run_engine(cmd, log_path, label, timeout):
    """Run one engine subprocess: stdout+stderr → log file, hard timeout
    (Codex-⑤ nit), RuntimeError with the log tail on failure."""
    import subprocess

    def _tail():
        with open(log_path) as fh:
            return "".join(fh.readlines()[-25:])

    with open(log_path, "w") as log:
        try:
            proc = subprocess.run(cmd, stdout=log, stderr=log, timeout=timeout)
        except subprocess.TimeoutExpired:
            raise RuntimeError(f"{label} exceeded {timeout}s timeout "
                               f"(cmd: {' '.join(cmd[:6])}...); "
                               f"log tail:\n{_tail()}")
    if proc.returncode != 0:
        raise RuntimeError(f"{label} failed (exit {proc.returncode}); "
                           f"log tail:\n{_tail()}")


# --- NanoSim output binding: pure helpers (unit-testable without the engine) --

_NANOSIM_TEMPLATE_ID = "TPL"    # dot/underscore-free: survives NanoSim's
                                # expression-file dot-stripping and keeps the
                                # read-name underscore grammar unambiguous


def parse_nanosim_name(name):
    """Strict parse of a NanoSim transcriptome-mode aligned read name
    (source-verified 2026-08-26, bcgsc/NanoSim master simulator.py):
      {tid}_{ref_start}_aligned_{idx}_{strand}_{head}_{middle_ref}_{tail}
    where head/tail are junk flank lengths (tail includes modelled polyA),
    middle_ref is TEMPLATE bases consumed by the aligned region, and strand is
    F/R. We control tid (= TPL, no underscores) and pass --no_model_ir, so the
    grammar is exactly 8 fields; anything else (RetainedIntron tokens,
    underscored tids) is a hard error, never guessed around.

    On --no_model_ir: the real reason is NOT that IR read names would break
    this parser (they would — IR names carry two extra fields, 10 in total,
    simulator.py:1186-1190). It is that IR reads are rebuilt from the reference
    GENOME, losing our injected alleles — see NanoSimDriver.command."""
    parts = name.split("_")
    if len(parts) != 8:
        raise ValueError(f"NanoSim name {name!r}: expected 8 '_'-fields, "
                         f"got {len(parts)}")
    tid, start, kind, idx, strand, head, middle, tail = parts
    if kind not in ("aligned", "unaligned"):
        raise ValueError(f"NanoSim name {name!r}: field 3 is {kind!r}")
    if strand not in ("F", "R"):
        raise ValueError(f"NanoSim name {name!r}: strand {strand!r}")
    for label, v in (("ref_start", start), ("idx", idx), ("head", head),
                     ("middle_ref", middle), ("tail", tail)):
        if not v.isdigit():
            raise ValueError(f"NanoSim name {name!r}: {label} {v!r} not integer")
    return {"tid": tid, "ref_start": int(start), "kind": kind, "idx": int(idx),
            "strand": strand, "head": int(head), "middle_ref": int(middle),
            "tail": int(tail)}


def parse_nanosim_error_profile(path):
    """{read_name: [(pos, type, length, ref_base, seq_base), ...]} sorted by
    pos. Columns (source-verified): Seq_name, Seq_pos, error_type(mis/ins/del),
    error_length, ref_base, seq_base. ref_base is KEPT (Codex-⑤ blocker):
    it anchors each event to the template during reconstruction."""
    events = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("Seq_name"):
                continue
            f = line.split("\t")
            if len(f) < 6:
                raise ValueError(f"error-profile line has {len(f)} fields: {line!r}")
            name, pos, etype, length = f[0], int(f[1]), f[2], int(f[3])
            if etype not in ("mis", "ins", "del"):
                raise ValueError(f"unknown NanoSim error type {etype!r}")
            events.setdefault(name, []).append((pos, etype, length, f[4], f[5]))
    for name in events:
        events[name].sort()
    return events


def reconstruct_middle(template_mid, events):
    """(cigar, read_seq) of the aligned middle from NanoSim's error events.

    ASSUMED: event positions are offsets into the error-free middle template
    (source-verified: NanoSim draws error sites on the clean read and applies
    them in descending order, so recorded positions are template-relative).
    The assumption is checked TWICE, never trusted:
      1. per event, here: for mis/del the recorded ref_base must equal the
         template slice at the claimed position (Codex-⑤ blocker — a
         read-relative position shifted by an upstream indel fails this);
      2. per read, by the caller: the returned read_seq must equal the
         actually emitted middle base-by-base.
    On either failure the read is rejected as unverifiable (retryable).
    Residual (declared) limit: an indel placement shifted WITHIN a homopolymer
    run passes both checks with loci displaced by at most that run's length —
    the fixture-audited verify rate plus NanoSim's descending-application
    semantics bound this; substitution X positions are always exact."""
    ops, chunks, cur = [], [], 0
    for pos, etype, length, ref_base, seq_base in events:
        if pos < cur:
            raise ValueError(f"overlapping error events at {pos} (cursor {cur})")
        if pos > len(template_mid):
            raise ValueError(f"event at {pos} beyond middle ({len(template_mid)})")
        if pos > cur:
            ops.append(f"{pos - cur}=")
            chunks.append(template_mid[cur:pos])
            cur = pos
        if etype in ("mis", "del"):
            anchor = template_mid[pos:pos + length]
            if _is_bases(ref_base) and anchor.upper() != ref_base.upper():
                raise ValueError(
                    f"{etype} at {pos}: recorded ref_base {ref_base!r} != "
                    f"template {anchor!r} — position convention violated")
        if etype == "mis":
            if len(seq_base) != length:
                raise ValueError(f"mis length {length} != bases {seq_base!r}")
            ops.append(f"{length}X")
            chunks.append(seq_base)
            cur += length
        elif etype == "ins":
            if len(seq_base) != length:
                raise ValueError(f"ins length {length} != bases {seq_base!r}")
            ops.append(f"{length}I")
            chunks.append(seq_base)
        else:                                   # del
            ops.append(f"{length}D")
            cur += length
        if cur > len(template_mid):
            raise ValueError("error events overrun the middle template")
    if cur < len(template_mid):
        ops.append(f"{len(template_mid) - cur}=")
        chunks.append(template_mid[cur:])
    return "".join(ops), "".join(chunks)


def _is_bases(s):
    """True for a literal ACGTN string (NanoSim may write '-'/placeholders)."""
    return bool(s) and all(c in "ACGTNacgtn" for c in s)


def bind_nanosim_read(name, seq, qual, events, template,
                      expected_tid=_NANOSIM_TEMPLATE_ID):
    """One aligned NanoSim read → validated ReadRealization or (None, reason).

    Orientation: the driver returns TEMPLATE-oriented reads (the adapter owns
    strand via strand_flip). F reads are emitted template-oriented; R reads are
    RC of the whole assembled read, so RC(emitted) restores head+middle+tail in
    template orientation. Exactly ONE orientation is admitted per the name's
    strand field (Codex-⑤: no fallback — in self-complementary regions a
    fallback could bind an orientation contradicting engine truth with quals
    mis-oriented); the extracted middle must match the error-profile
    reconstruction base-by-base or the read is rejected."""
    meta = parse_nanosim_name(name)
    if meta["kind"] != "aligned":
        return None, "unaligned read"
    if meta["tid"] != expected_tid:
        return None, f"foreign template id {meta['tid']!r}"
    start, mid_len = meta["ref_start"], meta["middle_ref"]
    if start + mid_len > len(template):
        return None, "middle span exceeds template"
    try:
        mid_cigar, mid_read = reconstruct_middle(
            template[start:start + mid_len], events)
    except ValueError as exc:
        return None, f"error-profile reconstruction failed: {exc}"
    head, tail = meta["head"], meta["tail"]
    if len(seq) != head + len(mid_read) + tail:
        return None, (f"length mismatch: read {len(seq)} != head {head} + "
                      f"middle {len(mid_read)} + tail {tail}")
    if meta["strand"] == "F":
        oriented, oqual = seq, qual
    else:
        oriented, oqual = reverse_complement(seq), qual[::-1] if qual else qual
    if oriented[head:head + len(mid_read)] != mid_read:
        return None, "middle verification failed (emitted != reconstructed)"
    cigar = ((f"{head}I" if head else "") + mid_cigar
             + (f"{tail}I" if tail else ""))
    return ReadRealization(oriented, start, cigar, qual=oqual), None


def _iter_fastx_records(path):
    """Yield (name, seq, qual, desc) from fasta (qual='') or fastq, format by
    content. desc = header remainder after the first whitespace ('' if none) —
    IsoSeqSim writes the template id there ('>LRk.i <iso_id>').

    Generator on purpose (8-27 full-scale OOM): materializing an 11M-read
    aligned fastq as a list was the largest single contributor to the 64G
    peak — stream it and keep only what the caller retains."""

    def _split_header(h):
        parts = h.split(None, 1)
        return parts[0], (parts[1] if len(parts) > 1 else "")

    with open(path) as fh:
        first = fh.read(1)
        fh.seek(0)
        if first == ">":
            name, desc, chunks = None, "", []
        # fasta
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        yield (name, "".join(chunks), "", desc)
                    name, desc = _split_header(line[1:])
                    chunks = []
                elif name is not None:
                    chunks.append(line)
            if name is not None:
                yield (name, "".join(chunks), "", desc)
        elif first == "@":
            while True:
                h = fh.readline()
                if not h:
                    break
                seq = fh.readline().strip()
                fh.readline()
                qual = fh.readline().strip()
                name, desc = _split_header(h.strip()[1:])
                yield (name, seq, qual, desc)
        elif first:
            raise ValueError(f"{path}: neither fasta nor fastq")


def _read_fastx_records(path):
    """List form of _iter_fastx_records — small files only."""
    return list(_iter_fastx_records(path))


def _count_fastx_records(path):
    """Record count without materializing the file."""
    return sum(1 for _ in _iter_fastx_records(path))


class NanoSimDriver:
    """ONT engine: invokes NanoSim `simulator.py transcriptome` per batch and
    binds outputs via error-profile reconstruction with PER-READ verification
    (driver contract §above — coordinates from engine truth metadata, checked
    base-by-base against the emitted sequence, never guessed).

    Determinism caveat (source-checked): NanoSim parses --seed but transcriptome
    mode does not reliably apply it (worker threads reseed from OS entropy), so
    the recorded engine_seed is passed but NOT trusted for reproducibility — the
    raw engine output directory is kept (keep_raw) as the reproducibility anchor
    (ROADMAP §6 provision, same as IsoSeqSim). Full-scale use remains gated on
    the real-output fixture test (ROADMAP P4)."""

    name = "nanosim"

    def __init__(self, profile_dir, simulator="simulator.py", workdir=None,
                 oversample=1.25, keep_raw=True, timeout=3600, threads=1,
                 bulk_timeout=172800, resume_raw=False):
        if not profile_dir:
            raise ValueError("NanoSim retrained profile not configured "
                             "(engines.ont.profile) — hg005 nanosim_model_sub")
        self.profile_dir = profile_dir
        self.simulator = simulator
        self.workdir = workdir or "nanosim_work"
        self.oversample = float(oversample)
        self.keep_raw = keep_raw
        self.timeout = timeout
        self.threads = int(threads)
        self.bulk_timeout = bulk_timeout
        self.resume_raw = resume_raw
        self.stats = {"invocations": 0, "aligned": 0, "unaligned": 0,
                      "verify_failed": 0, "bound": 0}

    def command(self, template_fa, expr_tsv, n_reads, seed, out_prefix):
        return [self.simulator, "transcriptome", "-rt", template_fa,
                "-e", expr_tsv, "-c", self.profile_dir, "-n", str(n_reads),
                "--seed", str(seed), "-o", out_prefix, "--no_model_ir",
                "-t", str(self.threads), "--fastq"]
        # --no_model_ir is NOT a convenience flag. NanoSim cannot add introns to
        # a transcript sequence (those bases are absent from it); with IR on it
        # rebuilds the WHOLE read from the reference GENOME by annotation
        # coordinates (simulator.py:1158-1166, source-read 2026-09-22), so our
        # injected alleles would not appear in the read at all, and within one
        # invocation reads would come from two sources (IR reads from the
        # genome, the rest from our template). It also only draws transcripts
        # present in the profile's training annotation (:1093-1098) — our TPL
        # templates are not, so it would spin forever without erroring. Boss
        # 2026-09-22: 「sim不重做。回复reviewer的时候address一下limitation就好
        # 了。这个是simulator的活」— the shortfall (11.69% intronic reads in
        # real ONT cDNA vs 0.18% here) is addressed in the response as a
        # simulator limitation, not fixed here.

    def _parse_outputs(self, out_prefix, template):
        """Bind one invocation's outputs → ([ReadRealization], stats dict)."""
        aligned = None
        for ext in ("_aligned_reads.fastq", "_aligned_reads.fasta"):
            if os.path.isfile(out_prefix + ext):
                aligned = out_prefix + ext
                break
        if aligned is None:
            raise RuntimeError(f"NanoSim produced no aligned-reads file at "
                               f"{out_prefix}_aligned_reads.*")
        err_path = out_prefix + "_aligned_error_profile"
        events = (parse_nanosim_error_profile(err_path)
                  if os.path.isfile(err_path) else {})
        n_unaligned = 0
        for ext in ("_unaligned_reads.fastq", "_unaligned_reads.fasta"):
            if os.path.isfile(out_prefix + ext):
                n_unaligned = _count_fastx_records(out_prefix + ext)
                break
        out, n_fail = [], 0
        for name, seq, qual, _desc in _iter_fastx_records(aligned):
            real, reason = bind_nanosim_read(name, seq, qual,
                                             events.pop(name, []), template)
            if real is None:
                n_fail += 1
            else:
                out.append(real)
        return out, {"unaligned": n_unaligned, "verify_failed": n_fail}

    def realize_many(self, requests, ctx=None):
        """BULK path (8-27 pilot finding: per-invocation overhead ~50min
        regardless of read count — per-(hap,gene,isoform) invocation is
        unusable at scale). ONE NanoSim invocation realizes MANY templates:
        multi-record ref fasta (ids T0..Tk, underscore-free so the read-name
        grammar stays 8 fields) + expression file with per-template requested
        counts; NanoSim distributes -n across templates ~ TPM, so per-template
        yield is stochastic — the request adds a sqrt margin and the adapter's
        per-slot retry covers residual shortfall (a 2nd bulk invocation is
        still amortized).

        requests: {key: (template_seq, n_needed)} → ({key: [ReadRealization]},
        stats). Binding identical to the single path: per-read error-profile
        reconstruction + base-by-base verification per template."""
        import math
        ctx = ctx or {}
        invdir_ctx = {
            "run": ctx.get("run", "x"), "platform": ctx.get("platform", "x"),
            "hap": "bulk", "gene_id": "all", "isoform_id": "all",
            "attempt": ctx.get("attempt", 0)}
        templates, tid_of = {}, {}
        fa_lines, ex_lines = [], ["target_id\test_counts\ttpm\n"]
        n_total = 0
        for idx, (key, (tpl, n_need)) in enumerate(sorted(
                requests.items(), key=lambda kv: str(kv[0]))):
            tid = f"T{idx}"
            templates[tid] = tpl
            tid_of[tid] = key
            m = max(n_need, int(math.ceil(n_need * self.oversample))
                    + int(3 * math.sqrt(n_need)) + 5)
            fa_lines.append(f">{tid}\n{tpl}\n")
            ex_lines.append(f"{tid}\t{m}\t{float(m)}\n")
            n_total += m
        # resume-from-raw (8-27 OOM incident): a completed NanoSim raw
        # output can be re-bound without re-burning the ~2h engine run —
        # gated on the engine inputs on disk matching this request set
        # byte-for-byte. A truncated raw fastq is not fatal: shortfall
        # slots go to the next bulk attempt, which runs the engine fresh.
        resumed, resume_basis = False, None
        invdir = _invdir_path(self.workdir, invdir_ctx)
        out_prefix = os.path.join(invdir, "sim")
        cmd = self.command(os.path.join(invdir, "templates.fa"),
                           os.path.join(invdir, "expression.tsv"),
                           n_total, ctx.get("engine_seed", 0), out_prefix)
        manifest = _invocation_manifest(
            cmd, ctx.get("engine_seed", 0),
            {"engine": self.name,
             "profile_fingerprint": _profile_fingerprint(self.profile_dir),
             "simulator_fingerprint": _executable_fingerprint(self.simulator),
             "threads": self.threads, "oversample": self.oversample})
        if self.resume_raw and any(
                os.path.isfile(out_prefix + ext)
                for ext in ("_aligned_reads.fastq", "_aligned_reads.fasta")):
            resume_basis = _verify_resume_inputs(invdir, {
                "templates.fa": "".join(fa_lines),
                "expression.tsv": "".join(ex_lines)}, manifest)
            resumed = True
        else:
            invdir = _fresh_invdir(self.workdir, invdir_ctx)
            out_prefix = os.path.join(invdir, "sim")
            with open(os.path.join(invdir, "templates.fa"), "w") as fa:
                fa.writelines(fa_lines)
            with open(os.path.join(invdir, "expression.tsv"), "w") as ex:
                ex.writelines(ex_lines)
            with open(os.path.join(invdir, _INV_MANIFEST), "w") as mh:
                mh.write(manifest)
            _run_engine(cmd, os.path.join(invdir, "nanosim.log"),
                        "NanoSim-bulk", self.bulk_timeout)
            with open(os.path.join(invdir, _ENGINE_DONE), "w") as mk:
                mk.write("NanoSim-bulk\n")
        aligned = None
        for ext in ("_aligned_reads.fastq", "_aligned_reads.fasta"):
            if os.path.isfile(out_prefix + ext):
                aligned = out_prefix + ext
                break
        if aligned is None:
            raise RuntimeError(f"NanoSim-bulk produced no aligned-reads file "
                               f"at {out_prefix}_aligned_reads.*")
        err_path = out_prefix + "_aligned_error_profile"
        events = (parse_nanosim_error_profile(err_path)
                  if os.path.isfile(err_path) else {})
        n_unaligned = 0
        for ext in ("_unaligned_reads.fastq", "_unaligned_reads.fasta"):
            if os.path.isfile(out_prefix + ext):
                n_unaligned = _count_fastx_records(out_prefix + ext)
                break
        out_map = {key: [] for key in requests}
        n_fail = n_foreign = n_dup = 0
        # duplicate detection via per-template idx bitsets, not a name set:
        # a set of 11M name strings would cost >1GB, a bitset ~n_reads/8
        # bytes (Codex-⑫ R3). A name whose idx field the bitset cannot read
        # falls through to bind_nanosim_read, whose strict grammar makes
        # malformed names a hard error (pre-existing contract).
        seen_bits = {}
        # any legitimate idx is bounded by the invocation's total request;
        # an enormous all-digit idx would otherwise grow the bitset itself
        # into an OOM (Codex-⑫ R4) — such a name is engine corruption
        max_idx = n_total * 4 + 65536

        def _is_duplicate(tid, name):
            parts = name.split("_")
            if len(parts) != 8 or not parts[3].isdigit():
                return False                # let the strict parser error out
            idx = int(parts[3])
            if idx > max_idx:
                raise ValueError(
                    f"NanoSim read name {name!r}: idx {idx} exceeds the "
                    f"plausible bound {max_idx} for this invocation "
                    "(corrupt engine output)")
            ba = seen_bits.setdefault(tid, bytearray(64))
            byte, bit = idx >> 3, 1 << (idx & 7)
            if byte >= len(ba):
                ba.extend(b"\x00" * (byte + 1 - len(ba)))
            if ba[byte] & bit:
                return True
            ba[byte] |= bit
            return False

        # streamed (not materialized) + events.pop: the events dict shrinks
        # as bound realizations accumulate, so the peak is the larger of the
        # two, not their sum. Names must be unique (per-template idx field) —
        # a duplicate is engine corruption and is rejected loudly rather
        # than bound twice (a clean duplicate WOULD otherwise re-bind)
        for name, seq, qual, _desc in _iter_fastx_records(aligned):
            tid = name.split("_", 1)[0]
            tpl = templates.get(tid)
            if tpl is None:
                n_foreign += 1
                continue
            if _is_duplicate(tid, name):
                n_dup += 1
                continue
            real, _reason = bind_nanosim_read(name, seq, qual,
                                              events.pop(name, []), tpl,
                                              expected_tid=tid)
            if real is None:
                n_fail += 1
            else:
                out_map[tid_of[tid]].append(real)
        st = {"unaligned": n_unaligned, "verify_failed": n_fail,
              "foreign_tid": n_foreign, "duplicate_names": n_dup,
              "templates": len(requests),
              "requested_total": n_total, "resumed_from_raw": resumed}
        if resume_basis is not None:
            st["resume_verification"] = resume_basis
        self.stats["invocations"] += 1
        self.stats["aligned"] += (sum(len(v) for v in out_map.values())
                                  + n_fail + n_foreign + n_dup)
        self.stats["unaligned"] += n_unaligned
        self.stats["verify_failed"] += n_fail
        self.stats["bound"] += sum(len(v) for v in out_map.values())
        if not self.keep_raw:
            import shutil
            shutil.rmtree(invdir, ignore_errors=True)
        return out_map, st

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        import math
        ctx = ctx or {}
        invdir = _fresh_invdir(self.workdir, ctx)
        template_fa = os.path.join(invdir, "template.fa")
        with open(template_fa, "w") as fh:
            fh.write(f">{_NANOSIM_TEMPLATE_ID}\n{template_seq}\n")
        expr_tsv = os.path.join(invdir, "expression.tsv")
        with open(expr_tsv, "w") as fh:
            # NanoSim reads id from parts[0] and TPM from parts[2] (0-indexed
            # third column) after a header line — source-verified
            fh.write("target_id\test_counts\ttpm\n")
            fh.write(f"{_NANOSIM_TEMPLATE_ID}\t{n_reads}\t1000000.0\n")
        n_req = max(n_reads, int(math.ceil(n_reads * self.oversample)))
        out_prefix = os.path.join(invdir, "sim")
        cmd = self.command(template_fa, expr_tsv, n_req,
                           ctx.get("engine_seed", 0), out_prefix)
        _run_engine(cmd, os.path.join(invdir, "nanosim.log"), "NanoSim",
                    self.timeout)
        out, st = self._parse_outputs(out_prefix, template_seq)
        self.stats["invocations"] += 1
        self.stats["aligned"] += len(out) + st["verify_failed"]
        self.stats["unaligned"] += st["unaligned"]
        self.stats["verify_failed"] += st["verify_failed"]
        self.stats["bound"] += len(out)
        if not self.keep_raw:
            import shutil
            shutil.rmtree(invdir, ignore_errors=True)
        return out


# --- IsoSeqSim output binding: pure helpers (unit-testable without engine) ---

def swap_indels(cigar):
    """I<->D swap — resolves aligner I/D convention ambiguity by verification,
    never by assumption."""
    return cigar.translate(str.maketrans("ID", "DI"))


def verify_template_alignment(template, tx_start, cigar, read):
    """True iff the =XDI CIGAR is a per-base-consistent alignment of read onto
    template at tx_start: every '=' base pair must MATCH and every 'X' base
    pair must DIFFER (Codex-⑤ blocker: without the differ check a spurious
    all-X cigar over matching sequence would pass). A swapped I/D convention
    cannot pass the '=' checks."""
    t, r = tx_start, 0
    for m in _CIGAR_RE.finditer(cigar):
        n, op = int(m.group(1)), m.group(2)
        if op == "=":
            if r + n > len(read) or template[t:t + n] != read[r:r + n]:
                return False
            t += n
            r += n
        elif op == "X":
            if t + n > len(template) or r + n > len(read):
                return False
            if any(template[t + i] == read[r + i] for i in range(n)):
                return False
            t += n
            r += n
        elif op == "D":
            t += n
        else:
            r += n
    return t <= len(template) and r == len(read)


def bind_isoseqsim_read(seq, template, align_fn):
    """One IsoSeqSim read → validated ReadRealization or (None, reason).

    IsoSeqSim records NO truth metadata (no offsets, no error positions —
    source-verified 2026-08-26), so per the driver contract the read is aligned
    back to its exact batch template: align_fn(query, target) must return
    (tx_start, extended_=XDI_cigar) (edlib mode=HW task=path on the server).
    The alignment is then verified base-by-base; both I/D conventions are tried
    so an aligner's convention can never silently invert indels."""
    try:
        tx_start, cigar = align_fn(seq, template)
    except Exception as exc:                     # aligner failure = reject
        return None, f"alignment failed: {exc}"
    for cand in (cigar, swap_indels(cigar)):
        if verify_template_alignment(template, tx_start, cand, seq):
            return ReadRealization(seq, tx_start, cand), None
    return None, "alignment verification failed (neither I/D convention)"


def _edlib_align(seq, template):
    import edlib
    res = edlib.align(seq, template, mode="HW", task="path")
    if res["editDistance"] < 0 or not res["locations"]:
        raise ValueError("edlib found no alignment")
    return res["locations"][0][0], res["cigar"]


def write_isoseqsim_gpd(path, entries):
    """Minimal 12-column GPD consumed by py_isoseqsim_simulate_reads_normal
    (source-verified: it uses only the isoform-id column — matched against the
    transcriptome fasta header — and the last read_count column; coordinates
    are dummies here because the transcriptome fasta is supplied directly).
    entries: [(iso_id, template_len, n_reads)] — one row per template (the
    engine natively iterates transcripts, so the bulk path is free)."""
    with open(path, "w") as fh:
        fh.write(format_isoseqsim_gpd(entries))


def format_isoseqsim_gpd(entries):
    """GPD content as a string (split out so resume-from-raw can byte-compare
    against the on-disk file without touching it)."""
    lines = []
    for iso_id, template_len, n_reads in entries:
        row = [iso_id, iso_id, iso_id, "+", "0", str(template_len), "0",
               str(template_len), "1", "0,", f"{template_len},",
               str(n_reads)]
        lines.append("\t".join(row) + "\n")
    return "".join(lines)


class IsoSeqSimDriver:
    """PacBio engine: invokes IsoSeqSim's core read simulator
    (utilities/py_isoseqsim_simulate_reads_normal.py) per batch on a
    single-transcript transcriptome fasta + minimal GPD, then binds outputs by
    ALIGNING each read back to its exact batch template (edlib HW/path) with
    per-base verification — the engine records no truth metadata at all.

    Engine facts (鱼鱼小工源码核验 + 小熊 source recheck 2026-08-26):
    - reads = template[del5 : L-del3] (5'/3' completeness tables) + per-base
      np.random errors; NO polyA appended; NO strand flip (adapter owns strand);
      NO offsets/error positions recorded → alignment-based binding;
    - NO random seed anywhere → determinism is THIS driver's job: the engine is
      launched through a wrapper that seeds np.random with ctx["engine_seed"]
      before running the script, with -p 1 (single worker inherits the seeded
      global state); raw output kept (keep_raw) as the fallback repro anchor;
    - error rates: three FIXED HG005 Iso-Seq-measured rates (-s/-i/-d, 师兄
      交付) — factory defaults NOT used; completeness tables regenerated for
      Revio chemistry (factory P6-C4 stale);
    - --nbn/--nbp expression sampling bypassed: our GPD carries the exact
      per-batch read count. Output fasta has no qualities (adapter emits
      constant Q40 — declared limitation for the PacBio arm).
    Full-scale use gated on the real-output fixture test (ROADMAP P4)."""

    name = "isoseqsim"

    REQUIRED_PROFILE_KEYS = ("script", "c5", "c3", "es", "ei", "ed")

    def __init__(self, profile, workdir=None, oversample=1.1, keep_raw=True,
                 python="python3", align_fn=None, timeout=3600, threads=1,
                 bulk_timeout=172800, resume_raw=False):
        if not isinstance(profile, dict) or \
                any(k not in profile for k in self.REQUIRED_PROFILE_KEYS):
            raise ValueError(
                "IsoSeqSim profile must be a dict with keys "
                f"{self.REQUIRED_PROFILE_KEYS} (engines.pacbio.profile — "
                "script path, Revio completeness tables, HG005 error rates)")
        self.profile = profile
        self.workdir = workdir or "isoseqsim_work"
        self.oversample = float(oversample)
        self.keep_raw = keep_raw
        self.python = python
        self.align_fn = align_fn or _edlib_align
        self.timeout = timeout
        self.threads = int(threads)
        self.bulk_timeout = bulk_timeout
        self.resume_raw = resume_raw
        self.stats = {"invocations": 0, "returned": 0, "verify_failed": 0,
                      "bound": 0}

    def command(self, gpd, template_fa, out_fa, seed, threads=1):
        p = self.profile
        args = [p["script"], "-g", gpd, "-t", template_fa,
                "-5", p["c5"], "-3", p["c3"], "-o", out_fa,
                "-s", str(p["es"]), "-i", str(p["ei"]), "-d", str(p["ed"]),
                "-p", str(threads)]
        # seed np.random BEFORE the (seed-less) engine script runs; with
        # threads=1 the single Pool worker inherits the seeded global state
        # (threads>1 = bulk mode: determinism ceded to the raw-output anchor,
        # same policy as NanoSim)
        wrapper = ("import numpy as np, runpy, sys; "
                   f"np.random.seed({int(seed) % (2**32)}); "
                   "sys.argv = sys.argv[1:]; "
                   "runpy.run_path(sys.argv[0], run_name='__main__')")
        return [self.python, "-c", wrapper] + args

    def _parse_outputs(self, out_fa, template):
        out, n_fail = [], 0
        for _name, seq, _qual, _desc in _iter_fastx_records(out_fa):
            real, reason = bind_isoseqsim_read(seq, template, self.align_fn)
            if real is None:
                n_fail += 1
            else:
                out.append(real)
        return out, {"verify_failed": n_fail}

    def realize_many(self, requests, ctx=None):
        """BULK path — one engine invocation for MANY templates. IsoSeqSim
        natively iterates the GPD's transcripts with EXACT per-row read
        counts (no multinomial noise), so the margin is only for verify
        rejects. Reads are routed to templates via the fasta description
        ('>LRk.i <iso_id>'), then align-verified against that template.

        requests: {key: (template_seq, n_needed)} → ({key: [ReadRealization]},
        stats)."""
        import math
        ctx = ctx or {}
        invdir_ctx = {
            "run": ctx.get("run", "x"), "platform": ctx.get("platform", "x"),
            "hap": "bulk", "gene_id": "all", "isoform_id": "all",
            "attempt": ctx.get("attempt", 0)}
        templates, tid_of, entries, fa_lines = {}, {}, [], []
        for idx, (key, (tpl, n_need)) in enumerate(sorted(
                requests.items(), key=lambda kv: str(kv[0]))):
            tid = f"T{idx}"
            templates[tid] = tpl
            tid_of[tid] = key
            m = max(n_need, int(math.ceil(n_need * self.oversample)) + 3)
            fa_lines.append(f">{tid}\n{tpl}\n")
            entries.append((tid, len(tpl), m))
        # resume-from-raw: same contract as the NanoSim bulk path — reuse a
        # completed raw output only when the on-disk engine inputs match this
        # request set byte-for-byte; shortfall goes to the next bulk attempt
        resumed, resume_basis = False, None
        invdir = _invdir_path(self.workdir, invdir_ctx)
        out_fa = os.path.join(invdir, "sim_reads.fa")
        # IsoSeqSim's script appends ".fasta" to whatever -o it is given, so the
        # file it actually writes is sim_reads.fa.fasta. Asking for one name and
        # checking for exactly that name made a 25GB successful run look like an
        # engine that produced nothing -- the check fired correctly and pointed
        # the reader in exactly the wrong direction. Resolve what is on disk
        # instead of asserting what we asked for. (The NanoSim path has always
        # accepted several extensions; this one did not, and PacBio is the first
        # platform to exercise it.)
        cmd = self.command(os.path.join(invdir, "templates.gpd"),
                           os.path.join(invdir, "templates.fa"),
                           out_fa, ctx.get("engine_seed", 0),
                           threads=self.threads)
        manifest = _invocation_manifest(
            cmd, ctx.get("engine_seed", 0),
            {"engine": self.name, "profile": self.profile,
             "profile_fingerprint": {
                 k: _profile_fingerprint(self.profile.get(k))
                 for k in ("script", "c5", "c3")},
             "python_fingerprint": _executable_fingerprint(self.python),
             "threads": self.threads,
             "oversample": self.oversample})
        existing = _resolve_engine_fasta(out_fa)
        if self.resume_raw and existing:
            resume_basis = _verify_resume_inputs(invdir, {
                "templates.fa": "".join(fa_lines),
                "templates.gpd": format_isoseqsim_gpd(entries)}, manifest)
            out_fa = existing
            resumed = True
        else:
            invdir = _fresh_invdir(self.workdir, invdir_ctx)
            out_fa = os.path.join(invdir, "sim_reads.fa")
            ref_fa = os.path.join(invdir, "templates.fa")
            with open(ref_fa, "w") as fa:
                fa.writelines(fa_lines)
            gpd = os.path.join(invdir, "templates.gpd")
            write_isoseqsim_gpd(gpd, entries)
            with open(os.path.join(invdir, _INV_MANIFEST), "w") as mh:
                mh.write(manifest)
            _run_engine(cmd, os.path.join(invdir, "isoseqsim.log"),
                        "IsoSeqSim-bulk", self.bulk_timeout)
            # The marker records that THE ENGINE finished, so it is written the
            # moment the engine returns -- before any checking of ours. It sat
            # after the output-name check instead, so when that check raised on
            # a name only we had got wrong, three 25GB successful runs were left
            # looking to --resume-raw like interrupted ones: our own bug made
            # the engine's work unrecoverable. The NanoSim path above has always
            # written it here; this one did not.
            with open(os.path.join(invdir, _ENGINE_DONE), "w") as mk:
                mk.write("IsoSeqSim-bulk\n")
            produced = _resolve_engine_fasta(out_fa)
            if produced is None:
                # name what IS there: "wrote no sim_reads.fa" was true and
                # useless when 25GB of sim_reads.fa.fasta sat beside it
                try:
                    found = sorted(os.listdir(invdir))
                except OSError:
                    found = ["<invocation dir unreadable>"]
                raise RuntimeError(
                    f"IsoSeqSim-bulk exited 0 but produced neither {out_fa} nor "
                    f"{out_fa}.fasta; the invocation directory holds {found}")
            out_fa = produced
        out_map = {key: [] for key in requests}
        n_fail = n_foreign = 0
        for _name, seq, _qual, desc in _iter_fastx_records(out_fa):
            tid = desc.split()[0] if desc else ""
            tpl = templates.get(tid)
            if tpl is None:
                n_foreign += 1
                continue
            real, _reason = bind_isoseqsim_read(seq, tpl, self.align_fn)
            if real is None:
                n_fail += 1
            else:
                out_map[tid_of[tid]].append(real)
        st = {"verify_failed": n_fail, "foreign_tid": n_foreign,
              "templates": len(requests), "resumed_from_raw": resumed}
        if resume_basis is not None:
            st["resume_verification"] = resume_basis
        self.stats["invocations"] += 1
        self.stats["returned"] += (sum(len(v) for v in out_map.values())
                                   + n_fail + n_foreign)
        self.stats["verify_failed"] += n_fail
        self.stats["bound"] += sum(len(v) for v in out_map.values())
        if not self.keep_raw:
            import shutil
            shutil.rmtree(invdir, ignore_errors=True)
        return out_map, st

    def realize_batch(self, template_seq, n_reads, rng, ctx=None):
        import math
        ctx = ctx or {}
        invdir = _fresh_invdir(self.workdir, ctx)
        template_fa = os.path.join(invdir, "template.fa")
        with open(template_fa, "w") as fh:
            fh.write(f">{_NANOSIM_TEMPLATE_ID}\n{template_seq}\n")
        gpd = os.path.join(invdir, "template.gpd")
        n_req = max(n_reads, int(math.ceil(n_reads * self.oversample)))
        write_isoseqsim_gpd(gpd, [(_NANOSIM_TEMPLATE_ID, len(template_seq),
                                   n_req)])
        out_fa = os.path.join(invdir, "sim_reads.fa")
        cmd = self.command(gpd, template_fa, out_fa, ctx.get("engine_seed", 0))
        _run_engine(cmd, os.path.join(invdir, "isoseqsim.log"), "IsoSeqSim",
                    self.timeout)
        if not os.path.isfile(out_fa):
            raise RuntimeError(f"IsoSeqSim exited 0 but wrote no {out_fa}")
        out, st = self._parse_outputs(out_fa, template_seq)
        self.stats["invocations"] += 1
        self.stats["returned"] += len(out) + st["verify_failed"]
        self.stats["verify_failed"] += st["verify_failed"]
        self.stats["bound"] += len(out)
        if not self.keep_raw:
            import shutil
            shutil.rmtree(invdir, ignore_errors=True)
        return out


# ---------------------------------------------------------------------------
# The realization adapter
# ---------------------------------------------------------------------------

def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def filter_to_panel(cfg, platform, panel, molecules_df):
    """Keep only the molecules of ONE panel, and refuse a panel this platform
    does not carry (config `platforms.<plat>.panels`; PacBio = Panel-F only).

    Until 2026-08-30 this kept every panel the platform allowed, and a later
    stage split the merged BAM back apart. 老板: 「我建议，分开 panel sim。为什么
    要合并再拆开啊」「多提交几个 job 不是一样的吗？还更快。」The design had said
    the same thing all along -- two versions of one gene are two independent
    simulations, because a gene cannot hold two expression vectors in one run --
    and it was the implementation that had merged them.

    What this buys is not speed. A run that only ever saw one panel's molecules
    CANNOT put a read in the wrong file, so panel identity stops being a property
    we verify afterwards and becomes one the construction cannot violate. Every
    check we wrote for the splitter existed to cover a risk that merging created.
    """
    plats = cfg.get("platforms") or {}
    if platform not in plats:
        # Defaulting to both panels here meant a misspelt or missing platform
        # section sailed past the one check that is supposed to refuse an
        # impossible combination, and failed later somewhere less obvious
        # (Codex 2026-08-30).
        raise ValueError(
            f"platforms.{platform} is not in the config (declares "
            f"{sorted(plats)}). This function refuses rather than assuming both "
            f"panels: assuming is how the forbidden combination gets through.")
    panels = plats[platform].get("panels", ["F", "P"])
    if not isinstance(panels, (list, tuple)):
        # "F" and ["F"] both become {"F"} through set(), so a malformed scalar
        # would be silently accepted as the right thing. A tuple is allowed and
        # the message says so: an error that describes a stricter rule than the
        # code enforces sends the reader looking for the wrong problem.
        raise ValueError(f"platforms.{platform}.panels must be a list or tuple, "
                         f"got {panels!r}")
    allowed = set(panels)
    bad = allowed - {"F", "P", "R"}
    if not allowed or bad:
        raise ValueError(f"platforms.{platform}.panels invalid: {sorted(bad)}")
    if panel not in allowed:
        raise ValueError(
            f"platform {platform!r} does not carry panel {panel!r} (config "
            f"allows {sorted(allowed)}). This is the spec-forbidden combination "
            f"-- an empty PacBio Panel-P deliverable -- caught before any work "
            f"is done rather than as a zero-record BAM at the end.")
    kept = molecules_df[molecules_df["panel"] == panel]
    audit = {"panel": panel,
             "platform_panels_enabled": sorted(allowed),
             "molecules_before_panel_filter": int(len(molecules_df)),
             "molecules_dropped_by_panel": int(len(molecules_df) - len(kept))}
    if kept.empty:
        raise ValueError(f"no molecules left for platform {platform!r} panel "
                         f"{panel!r} -- the manifest carries none")
    return kept, audit


def _fill_pergroup(engine, groups, seed, run, platform, max_retries, panel):
    """Legacy fill: one engine invocation per (hap, gene, isoform) group per
    attempt (Codex-③ B3 per-slot retry semantics)."""
    invocations = []
    n_malformed = n_surplus = 0
    for g in groups:
        template = g["template"]
        attempt = 0
        while attempt <= max_retries and any(b is None for b in g["bound"]):
            attempt += 1
            need = [i for i, b in enumerate(g["bound"]) if b is None]
            ctx = {"run": run, "platform": platform, "hap": g["hap"],
                   "gene_id": g["gene_id"], "isoform_id": g["iso_id"],
                   "attempt": attempt,
                   "engine_seed": engine_seed(seed, "s5", run, platform,
                                              panel, g["hap"], g["gene_id"],
                                              g["iso_id"], attempt)}
            invocations.append({**{k: ctx[k] for k in
                                   ("hap", "gene_id", "isoform_id", "attempt",
                                    "engine_seed")},
                                "requested": len(need), "returned": 0,
                                "accepted": 0, "malformed": 0, "surplus": 0})
            got = engine.realize_batch(template, len(need), g["rng"], ctx)
            inv = invocations[-1]
            inv["returned"] = len(got)
            if len(got) > len(need):
                inv["surplus"] = len(got) - len(need)
                n_surplus += inv["surplus"]
                got = got[:len(need)]
            acc = mal = 0
            for slot_i, real in zip(need, got):
                reason = validate_realization(real, len(template))
                if reason is not None:
                    mal += 1
                    continue                  # slot stays open → retried
                g["bound"][slot_i] = (real, attempt)
                acc += 1
            inv["accepted"], inv["malformed"] = acc, mal
            n_malformed += mal
    return invocations, n_malformed, n_surplus


def _fill_bulk(engine, groups, seed, run, platform, max_retries, panel):
    """Amortized fill: ONE engine invocation per attempt covers every group
    still holding open slots (engine.realize_many). Per-slot retry semantics
    preserved at group granularity: a group's shortfall/rejects leave its
    remaining slots open for the next bulk attempt; a 2nd/3rd bulk invocation
    is still amortized across all shortfall groups."""
    invocations = []
    n_malformed = n_surplus = 0
    for attempt in range(1, max_retries + 2):
        requests = {}
        for gi, g in enumerate(groups):
            n_open = sum(1 for b in g["bound"] if b is None)
            if n_open:
                requests[gi] = (g["template"], n_open)
        if not requests:
            break
        ctx = {"run": run, "platform": platform, "attempt": attempt,
               "engine_seed": engine_seed(seed, "s5", run, platform,
                                          panel, "bulk", attempt)}
        got_map, engine_stats = engine.realize_many(requests, ctx)
        inv = {"bulk": True, "attempt": attempt,
               "engine_seed": ctx["engine_seed"],
               "groups_requested": len(requests),
               "requested": sum(n for _, n in requests.values()),
               "returned": 0, "accepted": 0, "malformed": 0, "surplus": 0,
               "engine_stats": engine_stats}
        for gi, (template, _n_open) in requests.items():
            g = groups[gi]
            got = list(got_map.get(gi, []))
            inv["returned"] += len(got)
            need = [i for i, b in enumerate(g["bound"]) if b is None]
            if len(got) > len(need):
                inv["surplus"] += len(got) - len(need)
                n_surplus += len(got) - len(need)
                got = got[:len(need)]
            for slot_i, real in zip(need, got):
                reason = validate_realization(real, len(template))
                if reason is not None:
                    inv["malformed"] += 1
                    n_malformed += 1
                    continue              # slot stays open → next bulk attempt
                g["bound"][slot_i] = (real, attempt)
                inv["accepted"] += 1
        invocations.append(inv)
    return invocations, n_malformed, n_surplus


def realize_run(cfg, run, platform, molecules_df, transcript_seqs, snv_tx_maps,
                iso_ordinals, engine, out_dir, max_retries=2, panel=None):
    """Realize every molecule of one (run, platform, panel) → fastq + ledger.

    `panel` names the outputs only; the molecules were already filtered to it by
    the caller. It defaults to None so the outputs keep their old names when the
    panel is not stated -- but the CLI always states it, because two panels of
    the same (run, platform) would otherwise write identically named files, and
    only their directory would tell them apart. A name that needs its directory
    to be unambiguous stops being unambiguous the moment anything is copied.

    Per-slot retry semantics (Codex-③ B3): each molecule slot keeps the attempt
    number that produced its accepted realization — only outputs from attempt >1
    are `retried`; slots never filled become `failed` and are NEVER written to
    the FASTQ. Malformed engine outputs (validate_realization) are rejected and
    retried, counted separately. Returns the reconciliation/audit dict."""
    seed = cfg["meta"]["master_seed"]
    fwd_prob = float(cfg["reads"]["strand_forward_prob"])
    rows, ledger_chunks = [], []
    # Chunking removes the list-of-dicts representation (the ~1-2KB/row hog);
    # the chunk DataFrames + final concat stay resident (~2x a few GB at 11M
    # rows) — accepted: small next to the read payload, and write_table needs
    # one frame. Revisit with an incremental parquet writer if it ever binds.
    _LEDGER_CHUNK = 500_000

    def _flush_rows(force=False):
        if rows and (force or len(rows) >= _LEDGER_CHUNK):
            ledger_chunks.append(pd.DataFrame(rows))
            rows.clear()

    if panel is not None and "panel" in molecules_df.columns:
        # The docstring says the caller already filtered. Checking costs one
        # comparison and catches the misuse it invites: a Python caller passing
        # a mixed frame with panel="F" writes reads_*_F.fastq, seeds every
        # molecule on the F path, and puts P molecules in the F deliverable --
        # self-consistent and wrong (Codex 2026-08-30). The CLI cannot reach
        # this; the function is what is reusable, so the function checks.
        other = set(molecules_df["panel"].unique()) - {panel}
        if other:
            raise ValueError(
                f"realize_run(panel={panel!r}) was handed molecules from "
                f"{sorted(other)} as well -- filter_to_panel first. Outputs "
                f"would be named and seeded for {panel!r} while containing "
                f"molecules that are not.")
    sfx = f"{run}_{platform}" + (f"_{panel}" if panel else "")
    fq_path = os.path.join(out_dir, f"reads_{sfx}.fastq")
    n_emitted = n_failed = 0
    os.makedirs(out_dir, exist_ok=True)

    # --- gather: one record per (hap, gene, isoform) group -----------------
    groups = []
    for (hap, gene_id, iso_id), grp in molecules_df.groupby(
            ["hap", "gene_id", "isoform_id"], sort=True):
        key = next((c for c in transcript_seqs[hap]
                    if c.startswith(f"{iso_id}|")), None)
        if key is None:
            raise ValueError(f"template {iso_id} hap{hap} missing from "
                             "transcriptome — S2/S3 isoform sets disagree")
        groups.append({
            "hap": hap, "gene_id": gene_id, "iso_id": iso_id,
            "template": transcript_seqs[hap][key],
            "snv_positions": snv_tx_maps[hap].get(iso_id, []),
            # panel is in the seed path so the two runs draw independently.
            # It costs nothing and it is the ordinary default for two separate
            # runs; that is the whole justification.
            #
            # It is NOT a correctness fix, and an earlier version of this
            # comment claimed it was -- that the shared stream would correlate
            # "the two arms the paired design compares". 老板 2026-08-30:
            # 「两个panel的isoform都不一样，能有多相关。我们从来没有两个panel
            #   比较，你们管这么多干嘛」. She is right: results are reported per
            # panel, F and P are never compared to each other, so correlated
            # error draws between them bias nothing. The claim was reasoning
            # about an analysis we do not run.
            "rng": child_rng(seed, "s5", run, platform, panel, "batch",
                             hap, gene_id, iso_id),
            "slots": list(grp.itertuples(index=False)),
        })
        groups[-1]["bound"] = [None] * len(groups[-1]["slots"])

    # --- fill: bulk (amortized single engine invocation, 8-27 pilot finding:
    # ~50min per-invocation overhead regardless of read count) when the
    # engine supports realize_many; otherwise the per-group legacy path -----
    if hasattr(engine, "realize_many"):
        invocations, n_malformed, n_surplus = _fill_bulk(
            engine, groups, seed, run, platform, max_retries, panel)
    else:
        invocations, n_malformed, n_surplus = _fill_pergroup(
            engine, groups, seed, run, platform, max_retries, panel)

    # --- emit: fastq + ledger rows (identical semantics to the original) ---
    with open(fq_path, "w") as fq:
        for g in groups:
            hap, gene_id, iso_id = g["hap"], g["gene_id"], g["iso_id"]
            snv_positions, rng = g["snv_positions"], g["rng"]
            for mol, res in zip(g["slots"], g["bound"]):
                serial = int(mol.molecule_id[1:])       # 'm<serial>' (S4 scheme)
                if res is None:
                    rows.append(dict(read_id=f"FAILED:{mol.molecule_id}",
                                     molecule_id=mol.molecule_id, run=run,
                                     platform=platform, cell_barcode=mol.cell_barcode,
                                     umi="", tx_edit_map="", strand_flip=0,
                                     snv_loci_covered="", engine_status="failed"))
                    n_failed += 1
                    continue
                real, att = res
                qname = make_qname(run, mol.cell_barcode, hap,
                                   iso_ordinals[(gene_id, iso_id)], serial)
                umi = make_umi(platform, serial)
                flip = int(rng.random() >= fwd_prob)
                seq = reverse_complement(real.seq) if flip else real.seq
                qual = real.qual or "I" * len(real.seq)
                if flip:
                    qual = qual[::-1]
                covered = covered_template_positions(
                    real.tx_start, real.cigar, [p for _, p in snv_positions])
                covered_ids = [sid for sid, p in snv_positions if p in set(covered)]
                rows.append(dict(read_id=qname, molecule_id=mol.molecule_id, run=run,
                                 platform=platform, cell_barcode=mol.cell_barcode,
                                 umi=umi,
                                 tx_edit_map=json.dumps(
                                     {"tx_start": real.tx_start, "cigar": real.cigar}),
                                 strand_flip=flip,
                                 snv_loci_covered=",".join(covered_ids),
                                 engine_status="ok" if att == 1 else "retried"))
                fq.write(f"@{qname}\n{seq}\n+\n{qual}\n")
                n_emitted += 1
            _flush_rows()

    _flush_rows(force=True)
    ledger = (pd.concat(ledger_chunks, ignore_index=True)
              if ledger_chunks else pd.DataFrame(rows))
    validate_columns(ledger, "read_realization")
    ledger_path = write_table(ledger, os.path.join(
        out_dir, f"read_realization_{sfx}.parquet"))
    recon = {"requested": len(molecules_df), "emitted": n_emitted,
             "failed": n_failed, "malformed_engine_outputs": n_malformed,
             "surplus_engine_outputs": n_surplus}
    if recon["requested"] != recon["emitted"] + recon["failed"]:
        raise RuntimeError(f"three-way reconciliation broken: {recon}")
    return {"fastq": fq_path, "ledger": ledger_path,
            "engine_invocations": invocations, **recon}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    # ⇒ Invariant I15, structural half: the run list comes from the ONE home in
    # config.py, so the ASTU runs enter S5 through THIS argparse, THIS main and
    # THIS realize_run — the word "astu" deliberately never appears in this
    # file, and a test pins that. An astu-specific branch anywhere in S5 would
    # mean the two arms stopped sharing a step-5, which I11 cannot see (it only
    # pins the ASE arm's own products).
    # the legal-run whitelist comes from the ONE registry (config.py) — the
    # ACTV launch stalled here 2026-09-06 because the arm was registered but
    # this list wasn't reading it fully; 展堂 correctly refused to widen a
    # what-is-a-legal-simulation judgement himself
    p.add_argument("--run", required=True,
                   choices=(list(ASE_ARM_RUNS) + list(ASE_SCAN_RUNS)
                            + list(ASTU_ARM_RUNS) + list(ACTV_ARM_RUNS)))
    p.add_argument("--platform", required=True, choices=["ont", "pacbio"])
    p.add_argument("--panel", required=True, choices=["F", "P", "R"],
                   help="simulate ONE panel per invocation (老板 2026-08-30). "
                        "The run never sees the other panel's molecules, so a "
                        "read cannot land in the wrong deliverable.")
    p.add_argument("--molecules", required=True, help="molecule_manifest_{run}.parquet")
    p.add_argument("--transcriptome-dir", required=True,
                   help="dir with transcripts_{A,B}.fa + transcript_exon_map_{A,B}.csv")
    p.add_argument("--truth-snv", required=True)
    p.add_argument("--gene-map", required=True, help="gene_manifest_final.csv")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--engine", default="mock", choices=["mock", "nanosim", "isoseqsim"],
                   help="mock = local/pilot; real engines pending server pre-work")
    p.add_argument("--resume-raw", action="store_true",
                   help="reuse a completed raw engine output (engine_work_*/ "
                        "bulk invocation dirs) instead of re-running the "
                        "engine: verify/emit only. The on-disk engine inputs "
                        "must byte-match the current request set (hard error "
                        "otherwise); a truncated raw fastq degrades gracefully "
                        "— shortfall slots trigger a fresh engine run on the "
                        "next bulk attempt")
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    mols_all = read_table(args.molecules)
    validate_columns(mols_all, "molecule_manifest")            # SF5
    mols = mols_all[mols_all["run"] == args.run]
    if mols.empty:
        raise ValueError(f"no molecules for run {args.run!r} in {args.molecules}")
    mols, panel_audit = filter_to_panel(cfg, args.platform, args.panel, mols)
    truth_snv = pd.read_csv(args.truth_snv)
    need_cols = {"snv_id", "chrom", "pos_hapA", "pos_hapA_status",
                 "pos_hapB", "pos_hapB_status"}
    if not need_cols <= set(truth_snv.columns):
        raise ValueError(f"truth_snv missing {sorted(need_cols - set(truth_snv.columns))}")
    tseqs, tx_maps, tx_inputs = {}, {}, {}
    for hap in ("A", "B"):
        fa = os.path.join(args.transcriptome_dir, f"transcripts_{hap}.fa")
        em = os.path.join(args.transcriptome_dir, f"transcript_exon_map_{hap}.csv")
        tseqs[hap] = read_fasta(fa)
        em_df = pd.read_csv(em)
        validate_columns(em_df, "transcript_exon_map")          # SF5
        if set(em_df["hap"]) != {hap}:
            raise ValueError(f"{em} contains hap rows other than {hap!r}")
        tx_maps[hap] = build_snv_tx_map(truth_snv, em_df, hap)
        tx_inputs[f"transcripts_{hap}"] = file_fingerprint(fa)
        tx_inputs[f"exon_map_{hap}"] = file_fingerprint(em)
    gm = pd.read_csv(args.gene_map)
    validate_columns(gm, "gene_manifest")                        # SF5
    iso_ordinals = {}
    for _, r in gm.iterrows():
        for k, item in enumerate(json.loads(r["isoform_set"])):
            iso_ordinals[(r["gene_id"], item["id"])] = k
    missing = {(g, i) for g, i in zip(mols["gene_id"], mols["isoform_id"])
               if (g, i) not in iso_ordinals}
    if missing:
        raise ValueError(f"molecules reference (gene, isoform) pairs absent from "
                         f"the gene map: {sorted(missing)[:5]}")

    if args.engine == "mock":
        engine = MockEngine()
    elif args.engine == "nanosim":
        ont = cfg["engines"]["ont"]
        engine = NanoSimDriver(
            ont["profile"], simulator=ont.get("simulator", "simulator.py"),
            workdir=os.path.join(args.out_dir,
                                 f"engine_work_{args.run}_{args.platform}_"
                                 f"{args.panel}"),
            oversample=ont.get("oversample", 1.25),
            threads=ont.get("threads", 1),
            bulk_timeout=ont.get("bulk_timeout", 172800),
            resume_raw=args.resume_raw)
    else:
        pb = cfg["engines"]["pacbio"]
        engine = IsoSeqSimDriver(
            pb["profile"],
            workdir=os.path.join(args.out_dir,
                                 f"engine_work_{args.run}_{args.platform}_"
                                 f"{args.panel}"),
            oversample=pb.get("oversample", 1.1),
            python=pb.get("python", "python3"),
            threads=pb.get("threads", 1),
            bulk_timeout=pb.get("bulk_timeout", 172800),
            resume_raw=args.resume_raw)

    summary = realize_run(cfg, args.run, args.platform, mols, tseqs, tx_maps,
                          iso_ordinals, engine, args.out_dir, panel=args.panel)
    write_provenance(args.out_dir, f"s05_{args.run}_{args.platform}_{args.panel}",
                     config_hash(cfg),
                     seeds={"scheme": "s5/<run>/<platform>/<panel>/batch/"
                                      "<hap>/<gene>/<iso>",
                            "engine_seed": engine_seed(cfg["meta"]["master_seed"],
                                                       "s5", args.run,
                                                       args.platform, args.panel)},
                     extra={"engine": engine.name,
                            "resume_raw": args.resume_raw,
                            "panel_filter": panel_audit,
                            "engine_profile": getattr(engine, "profile_dir",
                                                      getattr(engine, "profile", None)),
                            "reconciliation": {k: v for k, v in summary.items()
                                                if k != "engine_invocations"},
                            "engine_invocations": summary["engine_invocations"],
                            "inputs": {**tx_inputs,
                                        "molecules": file_fingerprint(args.molecules)
                                        if os.path.exists(args.molecules) else None,
                                        "truth_snv": file_fingerprint(args.truth_snv),
                                        "gene_map": file_fingerprint(args.gene_map)}})
    print(f"[s05 {args.run}/{args.platform}] {summary}")


if __name__ == "__main__":
    sys.exit(main())
