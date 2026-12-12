#!/usr/bin/env bash
set -euo pipefail
# Public HG005 ONT cDNA input used by the existing training workflow.
DEST=${1:-data}
mkdir -p "$DEST"
URL=https://s3.amazonaws.com/gtl-public-data/giab/bams/cDNA/05_09_23_R941_GIAB_cDNA_PCS111_NA24631_Guppy_6.4.6_sup.pass.fastq.gz.hg38.bam
curl --fail --location --continue-at - "$URL" -o "$DEST/hg005_ont_cdna_pcs111.hg38.bam"
