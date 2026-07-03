rbm23_hap_bams_2026-05-29.zip
==============================
Build date: 2026-05-30
Commission: yuyu → baizhantang request.md [baizhantang] (commit 4397fed, 2026-05-29 NY)
老板 5-29 standing directive: "want all donors, no need to ask him" — fired all 24 donor
  (Discovery 12 + ENCODE 12), not the 17-donor curated list in yuyu's spec.

Purpose
=======
Per-haplotype BAM coverage for **RBM23 sQTL method-demonstration case study**.
RBM23 (RNA-binding motif protein 23, splicing factor, ENSG00000100461, chr14) —
common cis-sQTL demo: same cassette-exon allelic splicing event reproducible across
Discovery + ENCODE PacBio + ENCODE ONT platforms. Honest framing: NOT AD-differential.

Pipeline state (Conclusion Timestamp 三件套)
============================================
- Code: post-Knob D (`--read_sj_min 1`, commit 9e85b10), post-Option II (commit 9bd6238),
  post-obs_* CIGAR columns (commit 3ec8ea3)
- Data: per-donor `snv_hap_hard05_clfinit_hafobs/read_hap_map.csv` from v3 chain rerun
- Wrapper: research/scripts/hap_split_efna1_ubc.py (commit e8f711a; RBM23 added)
- SLURM: research/scripts/hap_split_rbm23.sh (commit e8f711a)
  Job 10095646 array 0-23, all 24 task COMPLETED 0:0.
  Pre-sbatch wrapper commit (5-29 no-stash lesson applied — no race incident this run).

Output bundle
=============
rbm23_hap_bams/RBM23/<donor>_RBM23_hap{A,B}.bam + .bai

Region
======
chr14:22,888,000-22,924,000 (RBM23 gene body chr14:22,893,203-22,919,178 + ±5 kb pad per yuyu spec)
gene_id ENSG00000100461 — filter by geneID (paralog-safe)

Hap-split rule (mirror src/generate_gene_hap_bam.py:207-238)
=============================================================
1. Load read_hap_map.csv → filter `geneID == ENSG00000100461`
2. Filter `reads_phasable == 1`
3. Assign `hat_I > 0.5 → hapA`, else `hapB`
4. Iterate BAM region; for each read whose query_name in table, write to hapA/hapB BAM
5. samtools sort + index

Donor mapping
=============
Discovery (12, ONT cDNA, hg38):
  AD1=SRR25723935  AD2=SRR25723936  AD3=SRR25723937  AD4=SRR25723938  AD5=SRR25723943  AD6=SRR25723944
  C1 =SRR25723939  C2 =SRR25723940  C3 =SRR25723941  C4 =SRR25723942  C5 =SRR25723945  C6 =SRR25723946

ENCODE PacBio (8, AD=5 / control=3):
  ENCSR462COR (AD) = ENCFF565SOM     ENCSR257YUB (AD) = ENCFF646VGI
  ENCSR690QHM (AD) = ENCFF070TEQ     ENCSR316ZTD (AD) = ENCFF983ETQ
  ENCSR697ASE (AD) = ENCFF963DJZ
  ENCSR169YNI (C)  = ENCFF753EDC     ENCSR094NFM (C)  = ENCFF568SDQ
  ENCSR463IDK (C)  = ENCFF512RTX

ENCODE ONT (4, AD=2 / control=2):
  ENCSR872GND (AD) = ENCFF810VMU     ENCSR543NWW (AD) = ENCFF767LYL
  ENCSR111GJE (C)  = ENCFF041KSY     ENCSR697CSS (C)  = ENCFF043YFO

Empty donors (0 phasable RBM23 reads — both hapA + hapB removed)
=================================================================
Discovery: C5
ENCODE PacBio AD: ENCSR316ZTD (CTSH sig but RBM23 silent — different locus filter chain outcome)
ENCODE PacBio Control: ENCSR094NFM (sparse cohort caveat ✓)
ENCODE ONT AD: ENCSR872GND, ENCSR543NWW (both ONT AD donors silent at RBM23)
ENCODE ONT Control: ENCSR697CSS

18/24 donors have phasable RBM23 signal.

⚠️ ENCSR697ASE caught by 老板 all-24-donor override
====================================================
yuyu's 5-29 spec listed `ENCSR697ASE` under ENC C bucket (likely typo with ENCSR697CSS).
老板 5-29 directive "want all donors" → ENCSR697ASE was actually fired as **ENC AD**
(its true bucket per file system) with 160 phasable RBM23 reads → 74 hapA + 87 hapB.
yuyu can choose to include / exclude in figure post-hoc.

Per-donor counts (phasable / fetched / hapA / hapB / skipped_no_hap)
====================================================================
DONOR           phasable  fetched     hapA     hapB  skipped
AD1                  251     2100      115      143     1842
AD2                  107     1711       49       61     1601
AD3                   70     1577       33       37     1507
AD4                   38     1823       32        8     1783    ⚠️ low + skewed
AD5                  335     2198        4      338     1856    ⚠️ extreme hapA loss
AD6                  276     2998      165      123     2710
C1                    12      911        8        4      899    ⚠️ very low
C2                    18     1089       19        6     1064    ⚠️ low + skewed
C3                   106     1786       59       58     1669
C4                   318     2438      137      201     2100
C5                     0      921        0        0      921    [empty]
C6                   329     2983      173      163     2647
ENCSR462COR           97      210       43       54      113
ENCSR257YUB          151      341       71       81      189
ENCSR690QHM           95      241       40       56      145
ENCSR316ZTD            0      340        0        0      340    [empty]
ENCSR697ASE          160      351       74       87      190    (all-24 override catch)
ENCSR169YNI           79      176       39       40       97
ENCSR094NFM            0       45        0        0       45    [empty, sparse caveat]
ENCSR463IDK          110      252       57       53      142
ENCSR872GND            0      303        0        0      303    [empty]
ENCSR543NWW            0      339        0        0      339    [empty]
ENCSR111GJE           87      394       44       43      307
ENCSR697CSS            0      207        0        0      207    [empty]

Notable anomalies (figure design heads-up)
==========================================
- **AD5**: 4 hapA vs 338 hapB — extreme skew (99% hapB). Real biology or low hapA coverage at this locus.
- **AD4**: 32 vs 8 hapB (80% hapA major, but only 40 total reads — high noise).
- **C1, C2**: very low total phasable (<20). Hap fractions unreliable.

Cross-platform demo donors per yuyu spec
=========================================
Spec method-demo claim: same cassette-exon allelic splicing visible across:
- Discovery (ONT cDNA): AD1-6, C1-4, C6 → 11 donors with phasable signal
- ENCODE PacBio: ENCSR462COR, ENCSR257YUB, ENCSR690QHM, ENCSR697ASE, ENCSR169YNI, ENCSR463IDK → 6 donors
- ENCODE ONT: ENCSR111GJE → 1 donor (other 3 ONT donors silent)

Platform reproducibility: 3-platform coverage maintained on positive set.

Build provenance
================
Script: research/scripts/hap_split_efna1_ubc.py (commit e8f711a)
SLURM:  research/scripts/hap_split_rbm23.sh (commit e8f711a)
SLURM JID: 10095646 array 0-23 all COMPLETED 0:0
Build:  2026-05-30 baizhantang (server-side)
