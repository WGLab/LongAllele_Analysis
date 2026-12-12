"""Lightweight upstream provider (--task light_prep / light_merge).

LongAllele's steps 1-4 consume exactly two upstream artifacts (both normally
produced by SCOTCH):

  1. ``reference/geneStructureInformation.pkl`` —
     ``{geneID: (geneInfo, exonInfo, isoformInfo)}`` where steps 1-4 use only
     geneInfo['geneChr'/'geneStart'/'geneEnd'] (0-based INCLUSIVE end, matching
     SCOTCH — the pileup fetches ``geneEnd + 1``) and exonInfo as a list of
     0-based half-open (start, end) exon-union intervals (total exonic length
     heuristic). isoformInfo is never touched before step 5.
  2. ``auxillary/all_read_isoform_exon_mapping.tsv`` — per-read gene assignment
     with columns Read / geneName / geneID / geneChr / Isoform / Cell / Umi /
     Keep; only ``Keep == 1`` rows are consumed.

This module fabricates BOTH from a BAM + GTF directly — no SCOTCH, no
IsoQuant. The produced directory is passed as ``--scotch_target`` and the
unmodified pipeline runs variant calling + EM phasing + per-cell counts
(steps 1-4). Isoform-level analyses (ASTU / step 5) are out of scope by
design: the Isoform column carries a single per-gene placeholder
(``{geneName}_lightweight``), so isoform tables degenerate to gene level.
Step 5 on a lightweight directory is unsupported; attach a real SCOTCH /
IsoQuant run later (QNAME-join upgrade path) for isoform work.

Read→gene adjudication (the ruling SCOTCH normally makes for us):
  - primary alignments only (secondary / supplementary / unmapped skipped),
    MAPQ >= min_mapq, both barcode tags present;
  - candidate genes = genes on the read's contig whose span overlaps the
    alignment span; score = exonic overlap bp (aligned blocks ∩ exon union);
  - assign to the best-scoring gene iff score >= min_exonic_bp AND
    score >= ambiguity_ratio × second-best score; otherwise the read is not
    written but IS accounted in the stats ledger (no_candidate /
    below_min_exonic / ambiguous) — nothing is silently dropped.

Coordinates: GTF is 1-based inclusive; geneStart = start-1 and geneEnd =
end-1 (0-based inclusive, SCOTCH convention), exon tuples (start-1, end)
(0-based half-open).

Array parallelism: ``light_prep`` with --n_jobs/--job_index splits contigs
across jobs, each writing ``..._mapping_part{job}.tsv``; ``light_merge``
concatenates the parts, writes the final TSV + the reference pickle + a
provenance json stamped ``upstream: gtf_direct`` (so lightweight outputs are
never mistaken for full-SCOTCH runs).
"""

import json
import os
import pickle
import re
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam

LIGHT_DIR_NAME = 'light_upstream'
MAPPING_BASENAME = 'all_read_isoform_exon_mapping.tsv'
MAPPING_COLUMNS = ['Read', 'geneName', 'geneID', 'geneChr', 'Isoform',
                   'Cell', 'Umi', 'Keep']
_GTF_ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


def _parse_gtf_attributes(field):
    return dict(_GTF_ATTR_RE.findall(field))


def build_gene_structures(gtf_path, logger=None, transcripts=False):
    """GTF → {geneID: (geneInfo, exonInfo, isoformInfo)} in the exact shape
    steps 1-4 read from SCOTCH's pickle.

    Gene span is taken from `gene` rows when present, else derived as the
    envelope of the gene's exons.

    transcripts=False (default, every pre-2026-10-12 run): exonInfo is the
    merged union of all exon intervals and isoformInfo is empty ({}) —
    nothing before step 5 reads it, and lightweight does not model isoforms.

    transcripts=True (--light_assign_by scotch): exonInfo is SCOTCH's first
    layer of transcript structure — the gene's exons from every transcript cut
    into NON-OVERLAPPING segments at every exon boundary (what SCOTCH's
    reference.py does with `bedops -p`), and isoformInfo maps each
    transcript_id to the segment indices it uses (annotation.process_gene).
    The union of the segments equals the merged union, so exonic overlap
    lengths are unchanged; only the resolution of exonInfo differs. The
    BAM-driven second layer (SCOTCH annotation_bam: boundary refinement and
    novel exons from coverage) is deliberately NOT reproduced (老板
    2026-10-12: 「就第一层吧」)."""
    spans = {}                       # geneID -> [chrom, strand, start0, end0incl, name]
    exons = defaultdict(list)        # geneID -> [(start0, end_halfopen)]
    tx_exons = defaultdict(lambda: defaultdict(list))   # geneID -> txID -> [(s0, e)]
    with open(gtf_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] not in ('gene', 'exon'):
                continue
            attrs = _parse_gtf_attributes(f[8])
            gene_id = attrs.get('gene_id')
            if not gene_id:
                raise ValueError(f'GTF row without gene_id: {line[:120]!r}')
            start1, end1 = int(f[3]), int(f[4])
            if start1 > end1:
                raise ValueError(f'GTF start > end for {gene_id}: {line[:120]!r}')
            name = attrs.get('gene_name', gene_id)
            if gene_id in spans and (spans[gene_id][0] != f[0]
                                     or spans[gene_id][1] != f[6]):
                # merging exons across loci would fabricate a chimeric gene
                # (Codex-⑥ #6) — GENCODE keeps PAR duplicates ID-distinct
                raise ValueError(
                    f'gene_id {gene_id} reused on a different contig/strand '
                    f'({spans[gene_id][0]}{spans[gene_id][1]} vs {f[0]}{f[6]})')
            if f[2] == 'gene':
                if gene_id in spans:
                    spans[gene_id][2] = min(spans[gene_id][2], start1 - 1)
                    spans[gene_id][3] = max(spans[gene_id][3], end1 - 1)
                    spans[gene_id][4] = name
                else:
                    spans[gene_id] = [f[0], f[6], start1 - 1, end1 - 1, name]
            else:
                exons[gene_id].append((start1 - 1, end1))
                if transcripts:
                    tx_exons[gene_id][attrs.get('transcript_id') or gene_id].append(
                        (start1 - 1, end1))
                if gene_id not in spans:
                    spans[gene_id] = [f[0], f[6], start1 - 1, end1 - 1, name]
                else:
                    spans[gene_id][2] = min(spans[gene_id][2], start1 - 1)
                    spans[gene_id][3] = max(spans[gene_id][3], end1 - 1)
    gsi = {}
    n_exonless = 0
    for gene_id, (chrom, strand, s0, e0, name) in spans.items():
        ivs = sorted(exons.get(gene_id, []))
        if not ivs:                  # gene row with no exon rows: whole span
            n_exonless += 1
            ivs = [(s0, e0 + 1)]
        merged = [list(ivs[0])]
        for a, b in ivs[1:]:
            if a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        gene_info = {'geneID': gene_id, 'geneName': name, 'geneChr': chrom,
                     'geneStrand': strand, 'geneStart': s0, 'geneEnd': e0,
                     'numofExons': len(merged)}
        if not transcripts:
            gsi[gene_id] = (gene_info, [tuple(iv) for iv in merged], {})
            continue
        segments, iso_info = _partition_transcripts(
            tx_exons.get(gene_id) or {gene_id: ivs})
        gene_info['numofExons'] = len(segments)
        gene_info['isoformNames'] = list(iso_info.keys())
        gene_info['numofIsoforms'] = len(iso_info)
        gsi[gene_id] = (gene_info, segments, iso_info)
    if not gsi:
        raise ValueError(f'no gene/exon rows parsed from {gtf_path}')
    if logger:
        logger.info(f'light_upstream: parsed {len(gsi)} genes from GTF '
                    f'({n_exonless} without exon rows -> whole-span exonInfo)')
    return gsi


def _partition_transcripts(tx_exons):
    """SCOTCH's exon partition for one gene (reference.py `bedops -p` +
    annotation.process_gene), from {transcript_id: [(start0, end_halfopen)]}.

    Every distinct exon boundary of every transcript cuts the gene's exonic
    territory into non-overlapping segments, ordered by coordinate; a segment
    belongs to a transcript iff one of that transcript's exons covers it.
    Returns (segments, {transcript_id: [segment indices]}); transcripts in
    first-seen order (GTF order), as SCOTCH keeps them."""
    all_ivs = sorted({iv for ivs in tx_exons.values() for iv in ivs})
    bounds = sorted({x for a, b in all_ivs for x in (a, b)})
    starts = np.array([a for a, _ in all_ivs], dtype=np.int64)
    maxend = np.maximum.accumulate(np.array([b for _, b in all_ivs], dtype=np.int64))
    segments = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        k = int(np.searchsorted(starts, a, side='right'))   # exons starting <= a
        if k and maxend[k - 1] >= b:                        # one of them reaches b
            segments.append((a, b))
    iso_info = {}
    for tx, ivs in tx_exons.items():
        ivs = sorted(set(ivs))
        s_arr = np.array([a for a, _ in ivs], dtype=np.int64)
        e_arr = np.maximum.accumulate(np.array([b for _, b in ivs], dtype=np.int64))
        members = []
        for i, (a, b) in enumerate(segments):
            k = int(np.searchsorted(s_arr, a, side='right')) - 1
            if k >= 0 and e_arr[k] >= b:
                members.append(i)
        iso_info[tx] = members
    return segments, iso_info


# --- SCOTCH's read->transcript matching thresholds (first layer) -------------
# Values are SCOTCH's command-line defaults (SCOTCH src/main_preprocessing.py:
# --match_low 0.1, --match_high 0.6, --truncation_match 0.4,
# --small_exon_threshold 0, --small_exon_threshold_high 80), so a read is
# judged exactly as SCOTCH judges it by default. 老板 2026-10-12: 「我们light
# mode对于read-gene assignment。感觉可以参考scotch？你看看能不能加一个mode？」
SCOTCH_MATCH_LOW = 0.1          # segment covered <= this fraction -> skipped (-1)
SCOTCH_MATCH_HIGH = 0.6         # segment covered >= this fraction -> used (+1)
SCOTCH_TRUNCATION_MATCH = 0.4   # a terminal segment covered >= this (or >100 bp) counts as used
SCOTCH_SMALL_EXON = 0           # segments shorter than this are ignored when matching
SCOTCH_SMALL_EXON_HIGH = 80     # ceiling for the automatic raise of that threshold


def _scotch_truncation_vector(pct, match_low, match_high):
    """SCOTCH generate_read_exon_map_vector (no polyA information): +1 used,
    -1 skipped, 0 undecided; everything outside the first..last used segment
    is set to 0 (a read may be truncated at either end)."""
    vec = [(1 if p >= match_high else 0) + (-1 if p <= match_low else 0) for p in pct]
    if 1 not in vec:
        return [0] * len(vec)
    first, last = vec.index(1), len(vec) - 1 - vec[::-1].index(1)
    return [v if first <= i <= last else 0 for i, v in enumerate(vec)]


def _scotch_known_isoform_vector(onehot, read_vec, pct, match_high, match_low):
    """SCOTCH map_read_to_isoform_known: an isoform is compatible iff no
    segment is used by the read but absent from the isoform, or skipped by
    the read but present in it; several compatible -> the one closest to the
    read's coverage profile. Returns a 0/1 list over isoforms with <= one 1."""
    iso = np.asarray(onehot, dtype=np.int64)
    rv = np.asarray([read_vec], dtype=np.int64)
    iso_ones = (iso == 1).astype(np.int64)
    conflict = (iso_ones @ (rv == -1).astype(np.int64).T
                + (iso == -1).astype(np.int64) @ (rv == 1).astype(np.int64).T)
    compat = (conflict == 0).astype(np.int64).T          # (1, n_iso)
    if compat.sum() > 1:
        rp = np.asarray(pct, dtype=float)
        transformed = np.where(rp > match_high, 1.0,
                               np.where(rp < match_low, 0.0,
                                        (rp - match_low) / (match_high - match_low)))
        distances = np.abs(iso_ones - transformed).sum(axis=1)
        ones = np.where(compat == 1)[1]
        best = ones[np.argmin(distances[ones])]
        compat[:] = 0
        compat[0, best] = 1
    return compat[0].tolist()


def scotch_read_type(exon_info, isoform_info, blocks,
                     match_low=SCOTCH_MATCH_LOW, match_high=SCOTCH_MATCH_HIGH,
                     truncation_match=SCOTCH_TRUNCATION_MATCH,
                     small_exon=SCOTCH_SMALL_EXON,
                     small_exon_high=SCOTCH_SMALL_EXON_HIGH):
    """How SCOTCH would classify one read against one gene's transcripts
    (preprocessing.map_read_to_gene, polyA-free branch): returns
    ('known', vector) when the read's splice pattern is compatible with an
    annotated transcript (vector marks which one), ('novel', zeros) when it
    touches exons but matches no transcript, ('none', None) when it touches
    no exonic segment at all (intronic).

    exon_info: the gene's non-overlapping segments; isoform_info:
    {transcript: [segment indices]}; blocks: the alignment's reference
    blocks. Per-segment coverage fractions come from aligned bases, which is
    what SCOTCH counts with get_reference_positions."""
    n = len(exon_info)
    exon_len = [b - a for a, b in exon_info]
    base = [0] * n
    for b_start, b_end in blocks:
        for i, (a, b) in enumerate(exon_info):
            ov = min(b, b_end) - max(a, b_start)
            if ov > 0:
                base[i] += ov
    if not any(base):
        return 'none', None
    pct = [round(x / exon_len[i], 2) if x else 0 for i, x in enumerate(base)]
    # terminal-segment truncation, judged from both ends; the end with more
    # aligned bases wins (SCOTCH: the right side records the length AFTER
    # setting the fraction to 1, the left side before -- reproduced as is)
    left, map_left = pct.copy(), 0
    for i, p in enumerate(left):
        if p > 0 and (p >= truncation_match or exon_len[i] * p > 100):
            map_left = p * exon_len[i]
            left[i] = 1
            break
        elif p > 0:
            break
    right, map_right = pct.copy(), 0
    for i in range(n - 1, -1, -1):
        p = right[i]
        if p > 0 and (p >= truncation_match or exon_len[i] * p > 100):
            right[i] = 1
            map_right = right[i] * exon_len[i]
            break
        elif p > 0:
            break
    pct = left if map_left >= map_right else right
    vec = _scotch_truncation_vector(pct, match_low, match_high)
    if all(v == 0 for v in vec):
        # touches exons but clears no threshold (typically mono-exonic): the
        # best-covered segment counts as used
        pct[pct.index(max(pct))] = 1
        vec = _scotch_truncation_vector(pct, match_low, match_high)
    names = sorted(isoform_info, key=lambda k: len(isoform_info[k]), reverse=True)
    onehot = [[1 if i in set(isoform_info[k]) else -1 for i in range(n)] for k in names]

    def compat_at(threshold):
        read_vec = [v if exon_len[i] >= threshold else 0 for i, v in enumerate(vec)]
        return _scotch_known_isoform_vector(onehot, read_vec, pct, match_high, match_low)

    compat = compat_at(small_exon)
    if sum(compat) == 0:
        # no transcript fits: retry while ignoring progressively larger small
        # segments, up to min(small_exon_high, mean segment length)
        ceiling = max(small_exon, min(small_exon_high, float(np.mean(exon_len))))
        for new_t in range(small_exon + 10, int(ceiling) + 1, 10):
            c2 = compat_at(new_t)
            if sum(c2) > 0:
                compat = c2
                break
    return ('known' if sum(compat) > 0 else 'novel'), compat


class GeneOverlapIndex:
    """Per-contig interval lookup: candidate genes overlapping [start, end),
    then exonic-overlap scoring against each candidate's exon union."""

    def __init__(self, gsi):
        per_chrom = defaultdict(list)
        self.exons = {}
        self.meta = {}
        self.exon_info = {}      # gene -> segment list as built (scotch mode needs the pieces)
        self.isoforms = {}       # gene -> {transcript: [segment indices]} ({} unless transcripts)
        for gene_id, (info, exon_info, iso) in gsi.items():
            per_chrom[info['geneChr']].append(
                (info['geneStart'], info['geneEnd'] + 1, gene_id))
            starts = np.array([a for a, _ in exon_info], dtype=np.int64)
            ends = np.array([b for _, b in exon_info], dtype=np.int64)
            self.exons[gene_id] = (starts, ends)
            self.exon_info[gene_id] = [tuple(iv) for iv in exon_info]
            self.isoforms[gene_id] = dict(iso) if iso else {}
            self.meta[gene_id] = info
        self.index = {}
        for chrom, items in per_chrom.items():
            items.sort()
            starts = np.array([s for s, _, _ in items], dtype=np.int64)
            ends = np.array([e for _, e, _ in items], dtype=np.int64)
            ids = np.array([g for _, _, g in items], dtype=object)
            # max-end prefix makes the left cut safe for nested/long genes
            maxend = np.maximum.accumulate(ends)
            self.index[chrom] = (starts, ends, ids, maxend)

    def candidates(self, chrom, start, end):
        entry = self.index.get(chrom)
        if entry is None:
            return []
        starts, ends, ids, maxend = entry
        hi = int(np.searchsorted(starts, end, side='left'))
        lo = int(np.searchsorted(maxend[:hi], start, side='right'))
        return [ids[i] for i in range(lo, hi)
                if starts[i] < end and ends[i] > start]

    def genic_overlap_bp(self, gene_id, blocks):
        """Overlap with the gene's whole SPAN, introns included.

        This is longcallR's rule (longcallR-ase.py assigns by argmax overlap
        with no minimum at all), and it is the only scoring under which a read
        lying entirely in an intron can be assigned. Under exonic scoring such
        a read scores 0 and is discarded whatever the threshold -- measured on
        isoseq 2026-09-02: 98.8% of the reads the >=30bp gate discarded had
        ZERO exonic overlap, which is why lowering 30 to 1 bought +0.21%.
        """
        info = self.meta[gene_id]
        g_start, g_end = int(info['geneStart']), int(info['geneEnd']) + 1
        total = 0
        for b_start, b_end in blocks:
            lo, hi = max(b_start, g_start), min(b_end, g_end)
            if hi > lo:
                total += hi - lo
        return total

    def exonic_overlap_bp(self, gene_id, blocks):
        starts, ends = self.exons[gene_id]
        total = 0
        for b_start, b_end in blocks:
            lo = int(np.searchsorted(ends, b_start, side='right'))
            hi = int(np.searchsorted(starts, b_end, side='left'))
            for i in range(lo, hi):
                total += min(ends[i], b_end) - max(starts[i], b_start)
        return total


def adjudicate(index, chrom, blocks, min_exonic_bp, ambiguity_ratio,
               assign_by='exonic', stats=None):
    """(gene_id or None, reason) for one alignment's reference blocks.
    reason ∈ assigned / no_candidate / below_min_exonic / ambiguous."""
    if not blocks:
        return None, 'no_candidate'
    span_start, span_end = blocks[0][0], blocks[-1][1]
    cands = index.candidates(chrom, span_start, span_end)
    if not cands:
        return None, 'no_candidate'
    if assign_by == 'scotch':
        if stats is not None and len(cands) >= 2:
            stats['reads_with_2plus_candidates'] += 1
        return _adjudicate_scotch(index, cands, blocks, stats)
    # ⚠️ Counted, because gene_range moves the risk rather than removing it.
    # Under genic scoring many more reads fall inside two gene spans at once
    # (overlapping and nested genes), and with ambiguity_ratio at 1.0 the
    # ambiguity test never fires -- so nothing is discarded for ambiguity, and
    # every one of those reads is handed to whichever gene argmax picks. A read
    # gained is not a read assigned CORRECTLY: the endpoint metric decides that,
    # ⛔ not the assigned-read count (白展堂 2026-09-02).
    if stats is not None and len(cands) >= 2:
        stats['reads_with_2plus_candidates'] += 1
    # assign_by: 'exonic' (the shipped rule) scores overlap with the exon
    # union; 'gene_range' scores overlap with the whole gene span, which is
    # longcallR's rule and the only one under which a purely intronic read can
    # be assigned at all. 老板 2026-09-02, on trying it: 「发车啊，出了结果再看。
    # 结果不变的话我们就不需要改。」-- so this is a mode to be judged on the
    # endpoint metric, ⛔ not a new default.
    score = (index.genic_overlap_bp if assign_by == 'gene_range'
             else index.exonic_overlap_bp)
    scored = [(score(g, blocks), g) for g in cands]
    scored.sort(key=lambda t: (-t[0], t[1]))
    best_bp, best_gene = scored[0]
    if best_bp < min_exonic_bp:
        return None, 'below_min_exonic'
    second_bp = scored[1][0] if len(scored) > 1 else 0
    # ratio 1.0 (老板 8-28, now the preset default) = "most exonic overlap
    # wins", the standard assignment rule, and at that value this test NEVER
    # fires: `scored` is sorted descending so best_bp >= second_bp always, and
    # the comparison is strict. A genuine tie is therefore ASSIGNED (to the
    # first gene_id), not discarded -- an earlier version of this comment said
    # the opposite and it was wrong (小鱼 2026-09-02 read the code and asked).
    # Say it in Methods as the assignment rule it is -- reads go to the gene
    # with the greatest exonic overlap, ties broken by gene id -- and NOT as an
    # ambiguity filter that happens to be set to 1.0. A higher ratio
    # demands the winner beat the runner-up by that factor and DISCARDS THE
    # WHOLE READ otherwise — at 2.0 that silently emptied overlapping and
    # nested genes, whose reads then fell under the gene guard.
    if second_bp > 0 and best_bp < ambiguity_ratio * second_bp:
        return None, 'ambiguous'
    if stats is not None and second_bp > 0:
        _record_margin(stats, index, best_gene, best_bp, second_bp, blocks,
                       assign_by)
    return best_gene, 'assigned'


def _adjudicate_scotch(index, cands, blocks, stats=None):
    """SCOTCH's gene choice among the genes a read overlaps
    (preprocessing.choose_gene_from_meta), on GTF transcript structure only.

    Ranking, in order: (1) reads whose splice pattern fits one of the gene's
    annotated transcripts beat reads that would be a novel transcript of it;
    (2) more aligned bases on the gene's exons; (3) more aligned bases inside
    the gene span; (4) the longer gene; (5) gene id. A read touching no exon
    of any candidate goes to the gene it shares the most span with (SCOTCH
    assigns intronic reads too). Nothing is discarded for ambiguity.

    One deliberate departure, a tie-break only: SCOTCH's 'readCoverage' is
    the length of the read-plus-gene envelope rather than the overlap (a
    quirk of its code); we use the overlap. Like SCOTCH, transcripts are
    consulted only when the candidates' exonic bases sum to >= 2."""
    rows = []
    for g in cands:
        info = index.meta[g]
        rows.append((g, index.exonic_overlap_bp(g, blocks),
                     index.genic_overlap_bp(g, blocks),
                     int(info['geneEnd']) - int(info['geneStart'])))
    exon_rows = [r for r in rows if r[1] > 0]
    if not exon_rows:
        rows.sort(key=lambda r: (-r[2], -r[3], r[0]))
        if stats is not None:
            stats['scotch_intronic'] += 1
        return rows[0][0], 'assigned'
    if sum(r[1] for r in exon_rows) >= 2:
        ranked = []
        for g, ebp, sbp, glen in exon_rows:
            if not index.isoforms.get(g):
                raise ValueError('--light_assign_by scotch needs transcript structure; '
                                 'this index was built without transcripts=True')
            kind, _ = scotch_read_type(index.exon_info[g], index.isoforms[g], blocks)
            ranked.append((0 if kind == 'known' else 1 if kind == 'novel' else 2,
                           -ebp, -sbp, -glen, g))
        ranked.sort()
        if stats is not None:
            stats['scotch_known_isoform' if ranked[0][0] == 0
                  else 'scotch_novel_isoform'] += 1
        return ranked[0][4], 'assigned'
    exon_rows.sort(key=lambda r: (-r[1], -r[2], -r[3], r[0]))
    if stats is not None:
        stats['scotch_novel_isoform'] += 1
    return exon_rows[0][0], 'assigned'


# How decisively the winner won, for reads where a second gene competed.
# 老板 2026-09-02 asked the right question about the "30% of reads had >=2
# candidates" figure: 「我们的判别不是说两个基因，那个被 cover exon 多就给谁吗」
# -- yes. Every one of those reads IS assigned, by argmax, deterministically.
# So the count of contested reads is not a count of unresolved ones, and
# reporting it as a risk was wrong of me.
#
# What genuinely changed under gene_range is that the ruler got blunter. Exonic
# overlap discriminates sharply (a read's blocks match one gene's exons and
# usually score 0 against the other); span overlap does not, and two nested or
# overlapping genes can be separated by a few percent. And it bites hardest on
# exactly the reads gene_range exists to admit -- purely intronic ones, which
# score 0 exonic against EVERY candidate, so span overlap is the only thing
# deciding where they go.
#
# ⇒ So measure the MARGIN, not the contest count: second/best, binned. A read
# won 5000 vs 4900 was a coin flip; one won 5000 vs 100 was not.
MARGIN_BINS = ((0.5, 'margin_lt50'), (0.8, 'margin_50_80'),
               (0.95, 'margin_80_95'), (1.0, 'margin_95_100'))


def _record_margin(stats, index, best_gene, best_bp, second_bp, blocks,
                   assign_by):
    if best_bp <= 0:
        return
    r = second_bp / best_bp
    key = 'margin_tie' if r >= 1.0 else next(
        k for edge, k in MARGIN_BINS if r < edge)
    stats[key] += 1
    if assign_by != 'gene_range':
        return
    # The subgroup that only exists under gene_range: the winner does not touch
    # a single exon of the gene it was given to. These are the reads the mode
    # admits, and the ones with the least evidence behind their assignment.
    if index.exonic_overlap_bp(best_gene, blocks) == 0:
        stats['assigned_zero_exonic'] += 1
        stats['zeroexon_' + key] += 1


# --- read-balanced work units (Codex/实测 2026-08-27: whole-contig sharding
# left 16-way at ~2 effective cores — chrM/chr1-scale contigs are long poles) --

def build_work_units(bam_path, gene_contigs, target_units=None, n_jobs=1,
                     min_window_bp=50_000, logger=None):
    """[(contig, start, end, mod_m, mod_k, est_reads)] — est-AWARE sharding
    (8-27 v3, 老板拍): the uniform-density assumption let point-dense loci
    (one hyper-expressed position) become unsplittable long poles at any
    window granularity, because window ownership follows reference_start.

    Three stages, all deterministic given the BAM index:
      1. idxstats contig weighting + equal windows (as before) — first cut;
      2. every window over budget gets a TRUE read count via bam.count()
         (C speed) and is recursively bisected while it stays over budget
         and wider than min_window_bp;
      3. a narrow window still over budget = point-dense locus → HASH
         SLICES: (contig, start, end, m, k) where a read belongs to slice
         k iff crc32(read_name) % m == k — the only split that divides
         reads stacked on one coordinate. Exact partition; adjudication
         (the expensive part) is divided m ways, iteration (cheap) repeats.
    """
    import math
    if target_units is None:
        target_units = max(64, n_jobs * 8)
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        counts = {s.contig: s.mapped for s in bam.get_index_statistics()}
        lengths = {c: bam.get_reference_length(c) for c in gene_contigs
                   if c in set(bam.references)}
        total = sum(counts.get(c, 0) for c in lengths)
        budget = max(1, total // target_units)
        units = []
        n_counted = n_sliced = 0
        for c in sorted(lengths):
            n = counts.get(c, 0)
            k = max(1, math.ceil(n / budget))
            clen = lengths[c]
            step = math.ceil(clen / k)
            queue = []
            for w in range(k):
                s, e = w * step, min((w + 1) * step, clen)
                if s >= e:
                    continue
                if k == 1:                       # whole contig within budget
                    units.append((c, s, e, 1, 0, float(n)))
                    continue
                queue.append((s, e, None))       # None = true count unknown
            while queue:
                s, e, n_true = queue.pop()
                if n_true is None:
                    n_true = bam.count(c, s, e)
                    n_counted += 1
                if n_true <= budget or e - s <= 1:
                    if n_true > budget:          # 1bp column still over budget
                        m = math.ceil(n_true / budget)
                        n_sliced += 1
                        for kk in range(m):
                            units.append((c, s, e, m, kk, n_true / m))
                    else:
                        units.append((c, s, e, 1, 0, float(n_true)))
                elif e - s > min_window_bp:
                    mid = (s + e) // 2
                    queue.append((s, mid, None))
                    queue.append((mid, e, None))
                else:                            # narrow but dense → hash
                    m = math.ceil(n_true / budget)
                    n_sliced += 1
                    for kk in range(m):
                        units.append((c, s, e, m, kk, n_true / m))
    if logger:
        logger.info(f'build_work_units: {len(units)} units '
                    f'({n_counted} true-counted windows, '
                    f'{n_sliced} point-dense loci hash-sliced)')
    return units


def assign_units(units, n_jobs):
    """Deterministic LPT over est_reads → per-job unit lists (each unit a
    [contig, start, end, mod_m, mod_k] 5-tuple). Ties broken by position."""
    order = sorted(units, key=lambda u: (-u[5], u[0], u[1], u[3], u[4]))
    loads = [0.0] * n_jobs
    jobs = [[] for _ in range(n_jobs)]
    for c, s, e, m, kk, est in order:
        j = loads.index(min(loads))
        jobs[j].append([c, s, e, m, kk])
        loads[j] += est
    return [sorted(job) for job in jobs]


def collect_assignments(bam_path, index, units, cell_tag='CB', umi_tag='UB',
                        min_mapq=20, min_exonic_bp=30, ambiguity_ratio=2.0,
                        assign_by='exonic',
                        row_sink=None, bulk=False):
    """One BAM pass over `units` (each (contig, start, end) window) →
    (n_rows_written, stats dict). `row_sink(row_list)` receives batches of
    MAPPING_COLUMNS rows.

    Window ownership: an alignment belongs to the window containing its
    reference_start — fetch() returns boundary-spanning reads to BOTH
    windows, so reads starting before the window are skipped (counted in
    window_dedup_skips), making the partition exact. Units may carry a hash
    dimension (contig, start, end, m, k): the read additionally belongs to
    the unit iff crc32(query_name) % m == k (point-dense loci, 8-27 v3) —
    still an exact partition.

    bulk=True (SCOTCH --bulk semantics): barcode tags are not read — every
    read gets Cell='bulk' and Umi=query_name (QNAMEs are unique per read, so
    nothing ever dedups away); per-cell counts degrade to per-sample."""
    stats = {k: 0 for k in ('alignments_seen', 'skipped_secondary_or_unmapped',
                            'skipped_low_mapq', 'skipped_missing_tags',
                            'assigned', 'no_candidate', 'below_min_exonic',
                            'ambiguous', 'window_dedup_skips',
                            'windows_fetched',
                            # how many reads had a second gene competing for
                            # them at all. ⚠️ NOT a count of unresolved reads:
                            # argmax assigns every one of them. What matters is
                            # the MARGIN below, not this count.
                            'reads_with_2plus_candidates',
                            # runner-up / winner, binned, for contested reads;
                            # and the same restricted to reads whose winning
                            # gene they do not touch a single exon of
                            'assigned_zero_exonic',
                            'margin_tie', 'margin_lt50', 'margin_50_80',
                            'margin_80_95', 'margin_95_100',
                            'zeroexon_margin_tie', 'zeroexon_margin_lt50',
                            'zeroexon_margin_50_80', 'zeroexon_margin_80_95',
                            'zeroexon_margin_95_100',
                            # scotch mode: how each assigned read was decided
                            'scotch_known_isoform', 'scotch_novel_isoform',
                            'scotch_intronic')}
    n_rows = 0
    batch = []
    import zlib
    # Codex-⑩: slices of ONE physical window held by this job are grouped so
    # the window is fetched/scanned ONCE — ownership then checks membership
    # in the job's k-set instead of re-scanning per slice (a dense window
    # split m ways must not cost m scans).
    grouped = {}
    for unit in units:
        c, s, e = unit[0], int(unit[1]), int(unit[2])
        m = int(unit[3]) if len(unit) > 3 else 1
        k = int(unit[4]) if len(unit) > 4 else 0
        grouped.setdefault((c, s, e, m), set()).add(k)
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        bam_contigs = set(bam.references)
        for (contig, w_start, w_end, mod_m), my_ks in sorted(
                grouped.items()):
            if contig not in bam_contigs:
                continue
            stats['windows_fetched'] += 1
            for aln in bam.fetch(contig, w_start, w_end):
                if not (w_start <= aln.reference_start < w_end):
                    stats['window_dedup_skips'] += 1
                    continue
                if mod_m > 1 and \
                        zlib.crc32(aln.query_name.encode()) % mod_m \
                        not in my_ks:
                    stats['window_dedup_skips'] += 1
                    continue
                stats['alignments_seen'] += 1
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    stats['skipped_secondary_or_unmapped'] += 1
                    continue
                if aln.mapping_quality < min_mapq:
                    stats['skipped_low_mapq'] += 1
                    continue
                if bulk:
                    cell, umi = 'bulk', aln.query_name
                else:
                    try:
                        cell = aln.get_tag(cell_tag)
                        umi = aln.get_tag(umi_tag)
                    except KeyError:
                        stats['skipped_missing_tags'] += 1
                        continue
                blocks = aln.get_blocks()
                gene_id, reason = adjudicate(index, contig, blocks,
                                             min_exonic_bp, ambiguity_ratio,
                                             assign_by=assign_by, stats=stats)
                stats[reason] += 1
                if gene_id is None:
                    continue
                info = index.meta[gene_id]
                batch.append([aln.query_name, info['geneName'], gene_id,
                              info['geneChr'],
                              f"{info['geneName']}_lightweight",
                              cell, umi, 1])
                n_rows += 1
                if len(batch) >= 100000 and row_sink is not None:
                    row_sink(batch)
                    batch = []
    if batch and row_sink is not None:
        row_sink(batch)
    return n_rows, stats


def _light_dir(output_folder):
    return os.path.join(output_folder, LIGHT_DIR_NAME)


def _part_path(output_folder, job_index):
    return os.path.join(_light_dir(output_folder), 'auxillary',
                        f'mapping_part{job_index}.tsv')


def _validate_light_params(n_jobs, job_index, min_mapq, min_exonic_bp, assign_by,
                           ambiguity_ratio):
    if not isinstance(n_jobs, int) or n_jobs < 1:
        raise ValueError(f'n_jobs must be a positive integer, got {n_jobs}')
    if not 0 <= job_index < n_jobs:
        raise ValueError(f'job_index {job_index} outside [0, {n_jobs})')
    if min_mapq < 0 or min_exonic_bp < 0:
        raise ValueError('min_mapq / min_exonic_bp must be non-negative')
    if assign_by not in ('exonic', 'gene_range', 'scotch'):
        raise ValueError(f"--light_assign_by must be 'exonic', 'gene_range' or 'scotch', "
                         f"got {assign_by!r}")
    if assign_by == 'scotch' and min_exonic_bp:
        # like gene_range: SCOTCH assigns intronic reads, so an exonic floor
        # would silently contradict the mode (see the gene_range rule below)
        raise ValueError(
            '--light_assign_by scotch assigns intronic reads by gene-span overlap '
            f'(as SCOTCH does), so --light_min_exonic_bp {min_exonic_bp} would '
            'discard them. Pass --light_min_exonic_bp 0 with scotch.')
    if assign_by == 'gene_range' and min_exonic_bp:
        # The whole point of gene_range is that a read need not touch an exon.
        # Leaving a >0 exonic floor on the command line would silently discard
        # exactly the reads the mode exists to admit, while the flag sat there
        # reading like it was in force. ⛔ Refuse rather than ignore: a parameter
        # that cannot take effect must not be accepted as if it had.
        raise ValueError(
            '--light_assign_by gene_range scores overlap with the whole gene '
            f'span, so --light_min_exonic_bp {min_exonic_bp} would discard the '
            'purely intronic reads this mode exists to keep. Pass '
            '--light_min_exonic_bp 0 with gene_range.')
    if assign_by == 'exonic' and min_exonic_bp < 1:
        # The mirror of the rule above, live since gene_range became the
        # default (老板 2026-09-03 FINAL) and 0 became the bare floor: someone
        # passing --light_assign_by exonic alone would inherit floor 0, under
        # which a read touching NO exon of any candidate is no longer
        # discarded -- best_bp 0 is not < 0 -- and gets ASSIGNED, ties broken
        # by gene id. That is exactly the coin-flip failure the margin probe
        # measured (70-95% ties among zero-overlap reads) and the reason
        # exonic scoring always ran with a floor (30 historically, 1 decided
        # 2026-09-02). ⛔ Refuse the combination rather than pick a floor:
        # every historical exonic run stated its floor explicitly.
        raise ValueError(
            "--light_assign_by exonic needs an explicit --light_min_exonic_bp "
            ">= 1: at floor 0 a read with ZERO exonic overlap everywhere is "
            "assigned by gene-id tiebreak instead of being discarded. Use 30 "
            "to reproduce FINAL-era runs, 1 for the 2026-09-02 decided value.")
    if ambiguity_ratio < 1.0:
        raise ValueError(f'ambiguity_ratio must be >= 1, got {ambiguity_ratio}')


def _sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _run_fingerprint(bam_path, gtf_path, n_jobs, params):
    """Identity of one light_prep run configuration (Codex-⑥ blocker: parts
    from a different configuration must never merge). GTF gets a content
    hash (annotation is the ground truth of assignment); the BAM is
    identified by path+size+mtime (hashing 65GB per array job is not
    reasonable — a swapped-in-place identical-size BAM is out of scope)."""
    st = os.stat(bam_path)
    return {'gtf_sha256': _sha256_file(gtf_path),
            'bam': {'path': os.path.abspath(bam_path),
                    'size': st.st_size, 'mtime': int(st.st_mtime)},
            'n_jobs': n_jobs, 'params': params}


def run_light_prep(bam_path, gtf_path, output_folder, n_jobs=1, job_index=0,
                   cell_tag='CB', umi_tag='UB', min_mapq=20, min_exonic_bp=30,
                   assign_by='exonic',
                   ambiguity_ratio=2.0, bulk=False, target_units=None,
                   logger=None):
    """One array job: assign this job's contigs → mapping_part{job}.tsv +
    stats json (carrying the run fingerprint the merge step verifies).
    Requires an indexed BAM (bam.fetch per contig).

    target_units (8-27, cDNA long-pole race): window granularity for the
    read-balanced sharding — None = max(64, 8*n_jobs); raise it (e.g. 512)
    when a single dense window still dominates a shard. Part of the run
    fingerprint: parts built at different granularities never merge."""
    _validate_light_params(n_jobs, job_index, min_mapq, min_exonic_bp,
                           assign_by, ambiguity_ratio)
    if target_units is not None and (not isinstance(target_units, int)
                                     or target_units < 1):
        raise ValueError(f'target_units must be a positive integer or None, '
                         f'got {target_units}')
    params = {'assign_by': assign_by,
              'cell_tag': cell_tag, 'umi_tag': umi_tag, 'min_mapq': min_mapq,
              'min_exonic_bp': min_exonic_bp,
              'ambiguity_ratio': ambiguity_ratio, 'bulk': bool(bulk),
              'target_units': target_units}
    fingerprint = _run_fingerprint(bam_path, gtf_path, n_jobs, params)
    gsi = build_gene_structures(gtf_path, logger, transcripts=(assign_by == 'scotch'))
    index = GeneOverlapIndex(gsi)
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        gene_contigs = sorted({info['geneChr'] for info in index.meta.values()})
        contigs = [c for c in gene_contigs if c in set(bam.references)]
        absent = sorted(set(gene_contigs) - set(contigs))
    if absent and logger:
        logger.info(f'light_prep: {len(absent)} GTF contigs absent from BAM '
                    f'(skipped): {absent[:5]}...')
    all_units = build_work_units(bam_path, contigs, target_units=target_units,
                                 n_jobs=n_jobs, logger=logger)
    my_units = assign_units(all_units, n_jobs)[job_index]
    if logger:
        est = {tuple(u[:5]): u[5] for u in all_units}
        logger.info(f'light_prep job {job_index}: {len(my_units)} work units, '
                    f'~{sum(est.get(tuple(u), 0) for u in my_units):,.0f} '
                    f'reads (est-aware LPT over {len(all_units)} units)')
    part = _part_path(output_folder, job_index)
    os.makedirs(os.path.dirname(part), exist_ok=True)
    tmp = part + '.tmp'
    with open(tmp, 'w') as fh:
        fh.write('\t'.join(MAPPING_COLUMNS) + '\n')

        def sink(rows):
            fh.write('\n'.join('\t'.join(map(str, r)) for r in rows) + '\n')

        n_rows, stats = collect_assignments(
            bam_path, index, my_units, cell_tag=cell_tag, umi_tag=umi_tag,
            min_mapq=min_mapq, min_exonic_bp=min_exonic_bp,
            assign_by=assign_by,
            ambiguity_ratio=ambiguity_ratio, row_sink=sink, bulk=bulk)
    stats_path = part.replace('.tsv', '_stats.json')
    # the stats json is the part's completion marker: retract any previous
    # generation's stats BEFORE publishing the new TSV, and stamp the TSV's
    # content hash so merge can never pair a new TSV with old stats (Codex-⑥
    # round-2: cross-generation part window)
    if os.path.isfile(stats_path):
        os.remove(stats_path)
    os.replace(tmp, part)
    stats_tmp = stats_path + '.tmp'
    with open(stats_tmp, 'w') as fh:
        json.dump({'job_index': job_index,
                   'all_units': [list(u) for u in all_units],
                   'units': my_units, 'rows': n_rows,
                   'tsv_sha256': _sha256_file(part),
                   'fingerprint': fingerprint, 'counters': stats}, fh, indent=1)
    os.replace(stats_tmp, stats_path)
    if logger:
        logger.info(f'light_prep job {job_index}/{n_jobs}: {n_rows} assigned '
                    f'rows over {len(my_units)} units '
                    f'({len({u[0] for u in my_units})} contigs); stats: {stats}')
    return part, stats


def run_light_merge(gtf_path, output_folder, n_jobs=1, logger=None):
    """Single job after all light_prep parts: verify every part belongs to
    ONE consistent run (fingerprint + contig-allocation check — Codex-⑥
    blocker: a stale part from a different n_jobs/BAM/params silently
    duplicating or dropping contigs must be impossible), then concatenate →
    the final SCOTCH-shaped TSV + reference pickle + provenance. All three
    artifacts are staged and renamed with the provenance LAST, so a
    light_provenance.json is the completeness marker for the directory."""
    if not isinstance(n_jobs, int) or n_jobs < 1:
        raise ValueError(f'n_jobs must be a positive integer, got {n_jobs}')
    light = _light_dir(output_folder)
    aux = os.path.join(light, 'auxillary')
    parts = [_part_path(output_folder, j) for j in range(n_jobs)]
    stats_paths = [p.replace('.tsv', '_stats.json') for p in parts]
    missing = [p for pair in zip(parts, stats_paths) for p in pair
               if not os.path.isfile(p)]
    if missing:
        raise FileNotFoundError(
            f'light_merge: {len(missing)} part/stats files missing '
            f'(first: {missing[0]}) — rerun light_prep for those job indexes')

    # --- consistency gate over the part set --------------------------------
    part_meta = []
    for j, sp in enumerate(stats_paths):
        with open(sp) as fh:
            meta = json.load(fh)
        for key in ('job_index', 'all_units', 'units', 'fingerprint',
                    'counters', 'rows', 'tsv_sha256'):
            if key not in meta:
                raise ValueError(f'{sp}: missing {key!r} — part written by an '
                                 'older light_prep; rerun light_prep')
        if meta['job_index'] != j:
            raise ValueError(f'{sp}: job_index {meta["job_index"]} != {j}')
        part_meta.append(meta)
    fp0 = part_meta[0]['fingerprint']
    all_units = part_meta[0]['all_units']
    expected_assign = assign_units([tuple(u) for u in all_units], n_jobs)
    for j, meta in enumerate(part_meta):
        if meta['fingerprint'] != fp0:
            raise ValueError(
                f'light_merge: part {j} was produced by a DIFFERENT run '
                f'configuration (BAM/GTF/params/n_jobs mismatch) — rerun '
                f'light_prep for all {n_jobs} jobs of one configuration')
        if meta['all_units'] != all_units:
            raise ValueError(f'light_merge: part {j} disagrees on the work-'
                             'unit universe — mixed-run parts')
        if meta['units'] != expected_assign[j]:
            raise ValueError(f'light_merge: part {j} covers {meta["units"]} '
                             f'but the {n_jobs}-way LPT expects '
                             f'{expected_assign[j]}')
    if fp0['n_jobs'] != n_jobs:
        raise ValueError(f'light_merge: parts were produced with n_jobs='
                         f'{fp0["n_jobs"]}, merge called with {n_jobs}')
    if _sha256_file(gtf_path) != fp0['gtf_sha256']:
        raise ValueError('light_merge: the GTF on disk differs from the one '
                         'the parts were assigned against')

    # --- stage all artifacts, publish provenance last ----------------------
    final_tsv = os.path.join(aux, MAPPING_BASENAME)
    tmp_body = final_tsv + '.body.tmp'
    tmp_tsv = final_tsv + '.tmp'
    n_rows = 0
    import hashlib
    with open(tmp_body, 'wb') as out:
        for p, meta in zip(parts, part_meta):
            # hash WHILE copying on one file descriptor (Codex-⑥ round-3
            # TOCTOU): the digest is over the exact bytes merged, so a part
            # swapped between validation and copy can never publish
            h = hashlib.sha256()
            with open(p, 'rb') as fh:
                first = fh.readline()
                h.update(first)
                if first.decode().rstrip('\n') != '\t'.join(MAPPING_COLUMNS):
                    raise ValueError(f'{p}: unexpected header {first!r}')
                for chunk in iter(lambda: fh.read(1 << 20), b''):
                    h.update(chunk)
                    out.write(chunk)
                    n_rows += chunk.count(b'\n')
            if h.hexdigest() != meta['tsv_sha256']:
                raise ValueError(
                    f'light_merge: {p} does not hash to its stats record — '
                    'part TSV and stats are from different generations; rerun '
                    f'light_prep job {meta["job_index"]}')
    # gene-contiguous re-sort (external unix sort, byte-order C locale, temp
    # files beside the output) → unlocks step1's .geneidx.tsv seek fast path:
    # each array job then reads only its genes' byte blocks instead of the
    # whole mapping (the 16-way full-load memory blowup)
    import subprocess
    with open(tmp_tsv, 'wb') as out:
        out.write(('\t'.join(MAPPING_COLUMNS) + '\n').encode())
        out.flush()
        gene_col = MAPPING_COLUMNS.index('geneID') + 1
        env = dict(os.environ, LC_ALL='C')
        proc = subprocess.run(
            ['sort', '-t', '\t', f'-k{gene_col},{gene_col}', '-T', aux,
             tmp_body], stdout=out, env=env)
    if proc.returncode != 0:
        raise RuntimeError(f'light_merge: sort by geneID failed '
                           f'(exit {proc.returncode})')
    os.remove(tmp_body)
    # byte-offset sidecar over the sorted body
    tmp_idx = final_tsv + '.geneidx.tmp'
    with open(tmp_tsv, 'rb') as fh, open(tmp_idx, 'w') as idx_out:
        offset = len(fh.readline())              # header excluded from blocks
        cur_gene, block_start, block_reads = None, offset, 0
        for line in fh:
            gid = line.split(b'\t')[gene_col - 1].decode()
            if gid != cur_gene:
                if cur_gene is not None:
                    idx_out.write(f'{cur_gene}\t{block_start}\t'
                                  f'{offset - block_start}\t{block_reads}\n')
                cur_gene, block_start, block_reads = gid, offset, 0
            block_reads += 1
            offset += len(line)
        if cur_gene is not None:
            idx_out.write(f'{cur_gene}\t{block_start}\t'
                          f'{offset - block_start}\t{block_reads}\n')
    ref_dir = os.path.join(light, 'reference')
    os.makedirs(ref_dir, exist_ok=True)
    # the parts' fingerprint carries the assignment mode, so the pickle is
    # built with the same transcript resolution the reads were assigned under
    with_tx = fp0.get('params', {}).get('assign_by') == 'scotch'
    gsi = build_gene_structures(gtf_path, logger, transcripts=with_tx)
    pkl_path = os.path.join(ref_dir, 'geneStructureInformation.pkl')
    tmp_pkl = pkl_path + '.tmp'
    with open(tmp_pkl, 'wb') as fh:
        pickle.dump(gsi, fh)

    merged_stats = defaultdict(int)
    for meta in part_meta:
        merged_stats['rows'] += int(meta['rows'])
        for k, v in meta['counters'].items():
            merged_stats[k] += int(v)
    provenance = {
        'upstream': 'gtf_direct',
        'mode': 'lightweight (variant call + phasing; no isoform analysis)',
        'gtf': os.path.abspath(gtf_path),
        'n_genes': len(gsi),
        'mapping_rows_keep1': n_rows,
        'geneidx_sidecar': True,
        'isoform_structure': ('gtf_transcripts (SCOTCH first layer: exon '
                              'partition + transcript membership)' if with_tx
                              else 'none'),
        'assignment_stats': dict(merged_stats),
        'fingerprint': fp0,
        'note': ('step5 / ASTU unsupported on this directory; attach a real '
                 'SCOTCH or IsoQuant run (QNAME join) for isoform analyses'),
    }
    prov_path = os.path.join(light, 'light_provenance.json')
    tmp_prov = prov_path + '.tmp'
    with open(tmp_prov, 'w') as fh:
        json.dump(provenance, fh, indent=1)
    # provenance is the completeness marker: retract the previous
    # generation's marker FIRST (Codex-⑥ round-2: a rerun must never show
    # old provenance next to a partially-replaced artifact set), then
    # publish artifacts, then the new marker last
    if os.path.isfile(prov_path):
        os.remove(prov_path)
    os.replace(tmp_pkl, pkl_path)
    os.replace(tmp_tsv, final_tsv)
    os.replace(tmp_idx, final_tsv + '.geneidx.tsv')
    os.replace(tmp_prov, prov_path)          # completeness marker, last
    if logger:
        logger.info(f'light_merge: {n_rows} Keep=1 rows -> {final_tsv}; '
                    f'{len(gsi)} genes -> {pkl_path}')
        logger.info(f'light_merge: pass --scotch_target {light} to steps 1-4')
    return light
