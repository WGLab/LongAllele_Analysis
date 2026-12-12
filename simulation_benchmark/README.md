# Reproduce the simulation benchmark

Run the following steps from `simulation_benchmark/`.

## 1. Set up the environment

```bash
conda env create -f environment.yml
conda activate longallele-reproduce
```

Trans-NanoSim, longcallR, Clair3-RNA, HAPCUT2 and isoLASER must also be installed. Set their commands or conda environments under `executables` in `settings.json`.

## 2. Download the HG005 data and set reference paths

```bash
bash download_cdna.sh data
```

In `settings.json`, set the paths to your HG005 GIAB v4.2.1 VCF and confident-region BED, GRCh38 2020-A reference and GTF, and GENCODE39 reference and GTF. Then check the inputs:

```bash
python run.py check
```

## 3. Train the NanoSim model

```bash
python run.py train
```

## 4. Build haplotype genomes and transcripts

```bash
python run.py base
```

## 5. Generate simulation truth and reads

```bash
python run.py truth --arm ase
python run.py reads --arm ase
```

## 6. Align reads and generate transcript assignments

```bash
python run.py align --arm ase
python run.py assignments --arm ase
```

## 7. Run LongAllele

```bash
python run.py longallele --arm ase
```

## 8. Run the competing methods

```bash
python run.py longcallr --arm ase
python run.py clair3rna --arm ase
python run.py hapcut2 --arm ase
python run.py isolaser --arm ase
```

Results are in `work/ase/results/<run>/`. See [output fields](docs/output_schema.md) for LongAllele results.

For additional simulation settings, see [other runs](OTHER_RUNS.md).

Validation: the relocated package passed 30 simulation tests. Full-scale end-to-end reproduction has not yet been verified; cell-type-specific evaluation and figure/table regeneration are not included in this entry point.
