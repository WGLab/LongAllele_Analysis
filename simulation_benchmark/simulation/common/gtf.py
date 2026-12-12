"""Shared GTF parsing (Codex-CR SF7): one attribute parser + one transcript model
builder with consistency validation, used by s01 and s02 (no per-stage copies).

Validation per transcript: single contig, single gene_id, single valid strand
(+/-), no duplicate exon intervals. Violations are hard errors — a malformed
annotation must never silently pick "whichever value appeared first".
"""

import re
from collections import OrderedDict

from simulation.common.coords import gtf_interval_to_internal

# GTF attribute: key "value"; tolerant of arbitrary spacing and attribute order
_ATTR_RE = re.compile(r'(\w+)\s+"([^"]*)"')


def parse_attributes(attr_field):
    """{key: value} for a GTF attribute column (first occurrence wins per key)."""
    out = {}
    for key, value in _ATTR_RE.findall(attr_field):
        out.setdefault(key, value)
    return out


def parse_exons(gtf_path):
    """Yield (chrom, start, end, strand, gene_id, transcript_id) per exon row,
    coordinates already converted to 0-based half-open."""
    with open(gtf_path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            attrs = parse_attributes(f[8])
            gid, tid = attrs.get("gene_id"), attrs.get("transcript_id")
            if not gid or not tid:
                raise ValueError(f"GTF exon without gene_id/transcript_id: {line.rstrip()!r}")
            start, end = gtf_interval_to_internal(f[3], f[4])
            yield f[0], start, end, f[6], gid, tid


def parse_transcripts(gtf_path):
    """{transcript_id: {gene_id, chrom, strand, exons=[(start,end)] genomic-sorted}}
    with full consistency validation (SF7)."""
    tx = OrderedDict()
    for chrom, start, end, strand, gid, tid in parse_exons(gtf_path):
        if strand not in ("+", "-"):
            raise ValueError(f"transcript {tid}: invalid strand {strand!r}")
        entry = tx.setdefault(tid, {"gene_id": gid, "chrom": chrom,
                                    "strand": strand, "exons": []})
        if entry["chrom"] != chrom:
            raise ValueError(f"transcript {tid} spans contigs ({entry['chrom']} vs {chrom})")
        if entry["gene_id"] != gid:
            raise ValueError(f"transcript {tid} has conflicting gene_ids "
                             f"({entry['gene_id']} vs {gid})")
        if entry["strand"] != strand:
            raise ValueError(f"transcript {tid} has conflicting strands")
        entry["exons"].append((start, end))
    for tid, entry in tx.items():
        exons = sorted(entry["exons"])
        if len(set(exons)) != len(exons):
            raise ValueError(f"transcript {tid} has duplicate exon intervals")
        entry["exons"] = exons
    return tx
