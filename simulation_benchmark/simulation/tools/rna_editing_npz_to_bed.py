"""Dump src/rna_editing_hg38.npz (per-chrom sorted uint32 arrays, 0-based) to a
BED for the error-rate masking recompute (yuyu 判决 ①: mask truth variants + RNA
editing sites so real variation never counts as sequencing error).

Usage: python -m simulation.tools.rna_editing_npz_to_bed src/rna_editing_hg38.npz > editing.bed
"""

import sys

import numpy as np


def main():
    npz = np.load(sys.argv[1])
    for chrom in npz.files:
        for pos in npz[chrom]:
            sys.stdout.write(f"{chrom}\t{pos}\t{pos + 1}\n")


if __name__ == "__main__":
    main()
