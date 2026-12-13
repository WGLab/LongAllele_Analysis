# SNV classifier training

LongAllele uses a separate XGBoost classifier for each sequencing platform, trained on HG002. The classifier filters candidate SNVs before EM inference.

## Model

`train_classifier.py` extracts 17 features, assigns GIAB HG002 labels, performs chromosome-grouped five-fold cross-validation, and fits the final model on all training candidates.

- **XGBoost:** 300 trees, maximum depth 6, learning rate 0.1, binary logistic objective, random seed 42. Positive-class weight is the negative/positive candidate ratio.
- **Training candidates:** depth ≥20, alternative count ≥2, alternative fraction ≥0.05, and heterozygosity probability ≥0.99. The latter uses per-read base qualities, a Beta(2,2) allele-fraction prior, and a base-quality cap of 30.
- **Labels:** positive candidates match the position of a GIAB HG002 v4.2.1 heterozygous SNV within its high-confidence BED; other candidates are negative.
- **Features:** depth, alternative count, heterozygosity probability, mean mapping quality, mean alternative/reference base qualities, number of alternative bases supported by ≥2 reads, mean/SD of alternative positions within reads, strand odds ratio, deletion fraction, local GC content, homopolymer length, homopolymer ≥5 indicator, alternative base matching a flanking trinucleotide base, A/T flanks, and transition indicator.

## Usage

Dependencies: `numpy pandas scipy pysam joblib scikit-learn xgboost`.

Inputs are the platform-specific HG002 candidate CSVs and read caches produced by LongAllele `step1` (`variants_by_gene/`), the reference FASTA, and GIAB truth VCF/BED. Use `--het_beta 2,2` when generating the candidates. Run separately for each platform:

```bash
python train_classifier.py \
  --pkl_dir variants_by_gene \
  --truth_vcf HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --truth_bed HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  --ref genome.fa \
  --out classifier.joblib
```

The script writes the trained model and a JSON file of training settings. Pretrained platform-specific models are provided in [LongAllele](https://github.com/WGLab/LongAllele/tree/main/src/models).
