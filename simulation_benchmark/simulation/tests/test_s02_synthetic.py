"""S2 end-to-end on a synthetic diploid world (ROADMAP §5.2 spot-checks).

Same coordinate world as test_coords (ref 1000 bp; hap: 10 bp deletion of ref
[100,110), 5 bp insertion between ref 209|210). We build the hap FASTA by literally
applying those edits to a random ref sequence, hand-write the matching chain, and
verify s02 extracts exactly the sequences manual biology predicts:

  tx_plus  (+): exons [50,100) + [150,250)  → ref[50:100] + ref[150:210] + INS + ref[210:250]
  tx_minus (−): exon  [60,90)               → revcomp(ref[60:90])
  tx_del   (+): exons [100,110) + [300,350) → first exon entirely deleted (n_lost=1),
                sequence = ref[300:350]
All + polyA tail (config reads.polya_length).
"""

import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.config import load_config
from simulation.s02_build_hap_transcriptome import main as s02_main, reverse_complement

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")

CHAIN_TEXT = """chain 1000 chr1 1000 + 0 1000 chr1 995 + 0 995 1
100 10 0
100 0 5
790
"""

GTF_TEXT = "\n".join([
    'chr1\ttest\texon\t51\t100\t.\t+\t.\tgene_id "G1"; transcript_id "tx_plus";',
    'chr1\ttest\texon\t151\t250\t.\t+\t.\tgene_id "G1"; transcript_id "tx_plus";',
    'chr1\ttest\texon\t61\t90\t.\t-\t.\tgene_id "G2"; transcript_id "tx_minus";',
    'chr1\ttest\texon\t101\t110\t.\t+\t.\tgene_id "G3"; transcript_id "tx_del";',
    'chr1\ttest\texon\t301\t350\t.\t+\t.\tgene_id "G3"; transcript_id "tx_del";',
    # Codex-CR B2: exon ending exactly at the insertion anchor (ref 209) must own
    # the inserted bases; the adjacent next exon must not double-count them
    'chr1\ttest\texon\t161\t210\t.\t+\t.\tgene_id "G4"; transcript_id "tx_anchor";',
    'chr1\ttest\texon\t211\t260\t.\t+\t.\tgene_id "G4"; transcript_id "tx_anchor";',
    # minus-strand multi-exon, unequal lengths, both exons in the indel-shifted
    # region (ref>=210 → hap = ref-5): ref [215,260) + [280,320)
    'chr1\ttest\texon\t216\t260\t.\t-\t.\tgene_id "G5"; transcript_id "tx_minus2";',
    'chr1\ttest\texon\t281\t320\t.\t-\t.\tgene_id "G5"; transcript_id "tx_minus2";',
]) + "\n"


def write_fasta(path, name, seq):
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def test_s02_synthetic_world():
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(1000))
    ins = "GGGGG"
    hap = ref[:100] + ref[110:210] + ins + ref[210:]          # del [100,110) + ins @209|210
    assert len(hap) == 995

    polya = "A" * int(load_config(CFG_PATH)["reads"]["polya_length"])
    expected = {
        "tx_plus|G1|hapA": ref[50:100] + ref[150:210] + ins + ref[210:250] + polya,
        "tx_minus|G2|hapA": reverse_complement(ref[60:90]) + polya,
        "tx_del|G3|hapA": ref[300:350] + polya,
        # anchor-ownership: exon1 [160,210) owns INS; exon2 [210,260) doesn't repeat it
        "tx_anchor|G4|hapA": ref[160:210] + ins + ref[210:260] + polya,
        # minus multi-exon: genomic concat then whole-transcript revcomp
        "tx_minus2|G5|hapA": reverse_complement(ref[215:260] + ref[280:320]) + polya,
    }

    with tempfile.TemporaryDirectory() as tmp:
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

        got = read_fasta(os.path.join(tmp, "transcripts_A.fa"))
        assert set(got) == set(expected), f"transcript set mismatch: {sorted(got)}"
        for name, seq in expected.items():
            assert got[name] == seq, f"{name}: sequence mismatch"

        import pandas as pd
        log = pd.read_csv(os.path.join(tmp, "transcriptome_build_log_A.csv"))
        row = log.set_index("transcript_id")
        assert row.loc["tx_plus", "n_shifted_len"] == 1     # ins inside exon2
        assert row.loc["tx_plus", "n_exact"] == 1
        assert row.loc["tx_plus", "realized_len"] == 155     # 50 + 100 + 5
        assert row.loc["tx_minus", "n_exact"] == 1
        assert row.loc["tx_del", "n_lost"] == 1              # exon inside deletion
        assert row.loc["tx_del", "realized_len"] == 50
        assert row.loc["tx_anchor", "n_shifted_len"] == 1    # anchor-owned insertion
        assert row.loc["tx_anchor", "n_exact"] == 1
        assert row.loc["tx_anchor", "realized_len"] == 105   # 50 + 5(ins) + 50

        # unknown contig = hard error, never "biologically lost" (Codex-CR SF4)
        bad_gtf = os.path.join(tmp, "bad.gtf")
        with open(bad_gtf, "w") as fh:
            fh.write('chrX\ttest\texon\t10\t50\t.\t+\t.\t'
                     'gene_id "GX"; transcript_id "tx_x";\n')
        try:
            s02_main(["--config", CFG_PATH, "--gtf", bad_gtf, "--hap-fasta", hap_fa,
                      "--chain", chain, "--hap", "A", "--out-dir", tmp])
            raise AssertionError("unknown contig must raise")
        except ValueError as exc:
            assert "unknown_contig" in str(exc)


if __name__ == "__main__":
    test_s02_synthetic_world()
    print("ok test_s02_synthetic_world")
