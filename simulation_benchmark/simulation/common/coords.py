"""Coordinate & chain contract (ROADMAP §0b) — the single liftover authority.

Contract (frozen in P0):
- All in-memory coordinates and all pipeline artifacts are 0-based half-open
  [start, end). VCF/GTF 1-based closed conversion happens ONLY in parsers.
- Chain direction: `bcftools consensus --chain` emits blocks mapping the REFERENCE
  (target) to the consensus HAPLOTYPE (query). LiftMap loads that as ref->hap; the
  inverse (hap->ref) is derived explicitly here — never by ad-hoc reuse.
  Because chain-tool conventions vary, S1 additionally runs an empirical
  direction/content self-check against the built FASTAs (s01, --self-check).
- Indel anchoring: a ref base deleted on a hap has NO hap coordinate; an inserted
  hap base has NO ref coordinate. Lifts return an explicit status, never clamp
  silently.
- Strand: all genomic intervals are stored on the + strand; reverse-complementing
  is a sequence-extraction concern (s02), never a coordinate concern.
"""

import bisect
from dataclasses import dataclass
from enum import Enum


class LiftStatus(str, Enum):
    MAPPED = "mapped"              # position exists on the other side
    DELETED = "deleted"            # falls in a gap on the other side (no coordinate)
    UNKNOWN_CONTIG = "unknown_contig"
    OUT_OF_BOUNDS = "out_of_bounds"


class IntervalLift(str, Enum):
    EXACT = "exact"                # both ends mapped, length preserved
    TRUNCATED = "truncated"        # >=1 end fell in a gap; interval shrunk to mapped core
    SHIFTED_LEN = "shifted_len"    # ends mapped but an indel changed the length
    LOST = "lost"                  # nothing to lift — see IntervalLiftResult.cause


@dataclass(frozen=True)
class IntervalLiftResult:
    """Structured interval-lift outcome (never collapses failure causes — Codex-CR SF4).

    kind=LOST carries `cause`: DELETED (interval fully inside a deletion),
    UNKNOWN_CONTIG (contig not in the chain — caller decides hard-error vs alias),
    or OUT_OF_BOUNDS. Successful lifts have cause=None.
    """
    start: int = None
    end: int = None
    kind: IntervalLift = IntervalLift.LOST
    cause: LiftStatus = None


@dataclass(frozen=True)
class _Block:
    """One colinear alignment block: ref [t_start, t_end) <-> hap [q_start, ...)."""
    t_start: int
    t_end: int
    q_start: int

    @property
    def size(self):
        return self.t_end - self.t_start

    @property
    def q_end(self):
        return self.q_start + self.size


def parse_chain_file(path):
    """Parse a UCSC-format chain file into {target_contig: [_Block, ...]} (sorted).

    Header: chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
    Body:   size [dt dq]  (last line of a chain: size only)
    Only +/+ strand chains are accepted (bcftools consensus emits colinear +/+).
    Multiple chains per contig are merged and must not overlap on the target.
    """
    blocks = {}
    with open(path) as fh:
        header = None
        t_cursor = q_cursor = 0
        t_end_decl = q_end_decl = None
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("chain"):
                if header is not None:
                    raise ValueError("new chain header before previous chain terminated")
                f = line.split()
                if len(f) < 12:
                    raise ValueError(f"malformed chain header: {line!r}")
                t_name, t_size, t_strand = f[2], int(f[3]), f[4]
                t_start, t_end_decl = int(f[5]), int(f[6])
                q_name, q_size, q_strand = f[7], int(f[8]), f[9]
                q_start, q_end_decl = int(f[10]), int(f[11])
                if t_strand != "+" or q_strand != "+":
                    raise ValueError(
                        f"non-forward chain strands unsupported ({t_strand}/{q_strand}) "
                        "— bcftools consensus chains are +/+ (ROADMAP §0b)")
                if not (0 <= t_start <= t_end_decl <= t_size) or \
                        not (0 <= q_start <= q_end_decl <= q_size):
                    raise ValueError(f"chain header coordinates out of range: {line!r}")
                header = (t_name, q_name)
                t_cursor, q_cursor = t_start, q_start
                blocks.setdefault(t_name, [])
                continue
            if header is None:
                raise ValueError("chain body before any chain header")
            f = line.split()
            size = int(f[0])
            if size < 0:
                raise ValueError(f"negative block size: {line!r}")
            if size > 0:
                blocks[header[0]].append(_Block(t_cursor, t_cursor + size, q_cursor))
            if len(f) == 3:
                dt, dq = int(f[1]), int(f[2])
                if dt < 0 or dq < 0:
                    raise ValueError(f"negative chain gap: {line!r}")
                t_cursor += size + dt          # dt = gap on target (deletion in query)
                q_cursor += size + dq          # dq = gap on query (insertion in query)
            elif len(f) == 1:
                # chain terminated: final cursors must land on the declared ends
                if t_cursor + size != t_end_decl or q_cursor + size != q_end_decl:
                    raise ValueError(
                        f"chain block accounting mismatch on {header[0]}: cursors "
                        f"({t_cursor + size},{q_cursor + size}) != declared ends "
                        f"({t_end_decl},{q_end_decl})")
                header = None
            else:
                raise ValueError(f"malformed chain block line: {line!r}")
        if header is not None:
            raise ValueError("chain file ended inside an unterminated chain")
    for contig, blist in blocks.items():
        blist.sort(key=lambda b: b.t_start)
        for a, b in zip(blist, blist[1:]):
            if b.t_start < a.t_end:
                raise ValueError(f"overlapping chain blocks on {contig}")
    return blocks


class LiftMap:
    """ref<->hap position/interval lifting for ONE haplotype's chain.

    Forward = ref->hap (the chain's stored direction). The inverse map is derived
    by swapping block coordinates explicitly (§0b: never "use the chain backwards").
    """

    def __init__(self, blocks_by_contig):
        self._fwd = blocks_by_contig
        self._fwd_starts = {c: [b.t_start for b in bl] for c, bl in blocks_by_contig.items()}
        # explicit inverse: swap target/query roles; hap blocks are sorted & disjoint
        self._rev = {}
        for contig, blist in blocks_by_contig.items():
            inv = [_Block(b.q_start, b.q_end, b.t_start) for b in blist]
            inv.sort(key=lambda b: b.t_start)
            for a, b in zip(inv, inv[1:]):
                if b.t_start < a.t_end:
                    raise ValueError(f"overlapping hap-side blocks on {contig}")
            self._rev[contig] = inv
        self._rev_starts = {c: [b.t_start for b in bl] for c, bl in self._rev.items()}

    @classmethod
    def from_chain_file(cls, path):
        return cls(parse_chain_file(path))

    # -- position lifts ------------------------------------------------------

    @staticmethod
    def _lift_pos(blocks, starts, pos):
        i = bisect.bisect_right(starts, pos) - 1
        if i < 0:
            first = blocks[0]
            return (None, LiftStatus.OUT_OF_BOUNDS) if pos < first.t_start else (None, LiftStatus.DELETED)
        b = blocks[i]
        if pos < b.t_end:
            return b.q_start + (pos - b.t_start), LiftStatus.MAPPED
        # in the gap after block i (deleted on the other side), or beyond the last block
        if i == len(blocks) - 1:
            return None, LiftStatus.OUT_OF_BOUNDS
        return None, LiftStatus.DELETED

    def ref_to_hap(self, contig, pos):
        if contig not in self._fwd:
            return None, LiftStatus.UNKNOWN_CONTIG
        return self._lift_pos(self._fwd[contig], self._fwd_starts[contig], pos)

    def hap_to_ref(self, contig, pos):
        if contig not in self._rev:
            return None, LiftStatus.UNKNOWN_CONTIG
        return self._lift_pos(self._rev[contig], self._rev_starts[contig], pos)

    # -- interval lift (ref->hap) -------------------------------------------

    def ref_interval_to_hap(self, contig, start, end):
        """Lift 0-based half-open [start, end) ref->hap → IntervalLiftResult.

        TRUNCATED shrinks to the mapped core when an end falls in a deletion; LOST
        carries an explicit cause (DELETED / UNKNOWN_CONTIG / OUT_OF_BOUNDS —
        Codex-CR SF4). Never clamps silently.

        **VCF-anchor insertion ownership (Codex-CR B2)**: a query-side gap
        (insertion) is INCLUDED in the lifted interval iff its anchor base — the
        last target base of the block preceding the gap — lies inside [start, end).
        So an insertion anchored at an exon's final base belongs to that exon; an
        insertion anchored at the base before the exon's first base does not.
        """
        if end <= start:
            raise ValueError(f"empty/invalid interval [{start}, {end})")
        if contig not in self._fwd:
            return IntervalLiftResult(cause=LiftStatus.UNKNOWN_CONTIG)
        blocks, starts = self._fwd[contig], self._fwd_starts[contig]
        if start >= blocks[-1].t_end or end <= blocks[0].t_start:
            return IntervalLiftResult(cause=LiftStatus.OUT_OF_BOUNDS)

        s_pos, s_stat = self._lift_pos(blocks, starts, start)
        e_pos, e_stat = self._lift_pos(blocks, starts, end - 1)

        truncated = False
        if s_stat is not LiftStatus.MAPPED:
            # advance start to the first mapped base inside the interval
            i = bisect.bisect_right(starts, start)
            if i >= len(blocks) or blocks[i].t_start >= end:
                return IntervalLiftResult(cause=LiftStatus.DELETED)
            s_pos = blocks[i].q_start
            truncated = True
        j = bisect.bisect_right(starts, end - 1) - 1   # block holding the last mapped base
        if e_stat is not LiftStatus.MAPPED:
            # retreat end to the last mapped base inside the interval
            if j < 0 or blocks[j].t_end <= start:
                return IntervalLiftResult(cause=LiftStatus.DELETED)
            e_pos = blocks[j].q_start + (min(end, blocks[j].t_end) - blocks[j].t_start) - 1
            truncated = True
        if e_pos < s_pos:
            return IntervalLiftResult(cause=LiftStatus.DELETED)
        hap_end = e_pos + 1

        # insertion anchored at the interval's last mapped base (anchor-ownership rule):
        # last mapped base is its block's final target base AND a query gap follows.
        last_t = min(end, blocks[j].t_end) - 1
        if last_t == blocks[j].t_end - 1 and j + 1 < len(blocks):
            gap_ins = blocks[j + 1].q_start - blocks[j].q_end
            if gap_ins > 0:
                hap_end = blocks[j].q_end + gap_ins   # == blocks[j+1].q_start

        hap_start = s_pos
        if truncated:
            return IntervalLiftResult(hap_start, hap_end, IntervalLift.TRUNCATED)
        if (hap_end - hap_start) != (end - start):
            return IntervalLiftResult(hap_start, hap_end, IntervalLift.SHIFTED_LEN)
        return IntervalLiftResult(hap_start, hap_end, IntervalLift.EXACT)

    def contigs(self):
        return sorted(self._fwd)


# -- parser-boundary conversions (the ONLY place 1-based enters/leaves) --------

def vcf_pos_to_internal(pos_1based):
    return int(pos_1based) - 1


def gtf_interval_to_internal(start_1based, end_1based):
    s, e = int(start_1based), int(end_1based)
    if s < 1 or e < s:
        raise ValueError(f"malformed GTF interval ({start_1based}, {end_1based})")
    return s - 1, e
