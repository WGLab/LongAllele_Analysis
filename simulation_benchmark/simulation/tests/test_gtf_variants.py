"""Shared GTF parser (Codex-CR SF7) + variant classification (B3) tests."""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.gtf import parse_attributes, parse_transcripts
from simulation.s01_build_diploid_genome import classify_variant, _phased_het


def _write(text):
    fh = tempfile.NamedTemporaryFile("w", suffix=".gtf", delete=False)
    fh.write(text)
    fh.close()
    return fh.name


def test_attribute_parser_robust():
    # reordered attributes, extra whitespace, extra keys
    a = parse_attributes('transcript_id "T1";   gene_id "G1" ; foo "bar";')
    assert a["gene_id"] == "G1" and a["transcript_id"] == "T1" and a["foo"] == "bar"


def test_transcript_validation():
    ok = _write('chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
                'chr1\tx\texon\t200\t300\t.\t+\t.\ttranscript_id "T"; gene_id "G";\n')
    tx = parse_transcripts(ok)
    os.unlink(ok)
    assert tx["T"]["exons"] == [(0, 100), (199, 300)]

    for text, why in [
        ('chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
         'chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G"; transcript_id "T";\n',
         "duplicate exon"),
        ('chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
         'chr1\tx\texon\t200\t300\t.\t-\t.\tgene_id "G"; transcript_id "T";\n',
         "conflicting strand"),
        ('chr1\tx\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T";\n'
         'chr1\tx\texon\t200\t300\t.\t+\t.\tgene_id "G2"; transcript_id "T";\n',
         "conflicting gene"),
        ('chr1\tx\texon\t1\t100\t.\t.\t.\tgene_id "G"; transcript_id "T";\n',
         "invalid strand"),
    ]:
        path = _write(text)
        try:
            parse_transcripts(path)
            raise AssertionError(f"must raise: {why}")
        except ValueError:
            pass
        finally:
            os.unlink(path)


def test_classify_variant():
    assert classify_variant("A", "G") == "snv"
    assert classify_variant("A", "AT") == "indel"
    assert classify_variant("ATG", "A") == "indel"
    assert classify_variant("AT", "GC") == "mnp"          # excluded from truth
    assert classify_variant("A", "N") == "ambiguous_base"  # Codex-CR2 SF6
    assert classify_variant("AN", "A") == "ambiguous_base"
    assert classify_variant("A", "*") == "symbolic"        # spanning deletion
    assert classify_variant("A", "<NON_REF>") == "symbolic"
    assert classify_variant("A", "G]chr3:123]") == "symbolic"   # breakend


def test_phased_het():
    assert _phased_het((0, 1)) == (True, "B")
    assert _phased_het((1, 0)) == (True, "A")
    for gt in ((0, 0), (1, 1), (None, 1), (1,), None, (1, 2)):
        assert _phased_het(gt) == (False, None)




def test_indel_annotation_sweep_matches_bruteforce():
    """Codex-CR2 B2: the sweep-line indel×exon annotation must agree with the
    naive brute force on random data (guards the O(N²)→sweep refactor)."""
    import random
    import pandas as pd
    from simulation.s01_build_diploid_genome import annotate_indels_vs_gtf

    rng = random.Random(11)
    lines = []
    for i in range(300):
        chrom = f"chr{rng.randint(1, 3)}"
        s = rng.randint(1, 5000)
        e = s + rng.randint(10, 400)
        lines.append(f'{chrom}\tx\texon\t{s}\t{e}\t.\t+\t.\t'
                     f'gene_id "G{i % 40}"; transcript_id "T{i}";')
    gtf = _write("\n".join(lines) + "\n")

    indels = pd.DataFrame([
        dict(indel_id=f"i{n}", chrom=f"chr{rng.randint(1, 3)}",
             pos_ref=rng.randint(0, 5200), ref="A" * rng.randint(1, 60), alt="A")
        for n in range(150)])
    got = annotate_indels_vs_gtf(indels.copy(), gtf)

    # brute force reference
    from simulation.common.gtf import parse_exons
    exons = list(parse_exons(gtf))
    for _, r in got.iterrows():
        i_start, i_end = r["pos_ref"], r["pos_ref"] + len(r["ref"])
        hits = [(s, e, g, t) for c, s, e, _, g, t in exons
                if c == r["chrom"] and s < i_end and e > i_start]
        assert r["overlaps_exon"] == int(bool(hits)), r["indel_id"]
        if hits:
            assert r["gene_ids"] == ",".join(sorted({h[2] for h in hits}))
            if any(i_start <= h[0] and i_end >= h[1] for h in hits):
                expect = "covers_exon"
            elif any(i_start < h[0] or i_end > h[1] for h in hits):
                expect = "boundary"
            else:
                expect = "interior"
            assert r["boundary_class"] == expect, r["indel_id"]
    os.unlink(gtf)


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
