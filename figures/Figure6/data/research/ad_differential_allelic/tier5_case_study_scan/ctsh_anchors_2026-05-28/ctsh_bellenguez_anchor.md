# CTSH AD GWAS Anchor — Bellenguez 2022

**Source**: `research/external_anchors/ad_gwas_xqtl_coloc/bellenguez_2022_natgenet_MOESM4_supp_tables.xlsx` (Bellenguez C et al. 2022 *Nature Genetics* 54:412-436, PMID 35379992)

## Locus identity

- **Locus name**: CTSH Locus (29)
- **Gene**: CTSH (Cathepsin H)
- **ENSG**: ENSG00000103811
- **Chromosome**: 15q25.1
- **Tier**: **Tier 1 AD prioritization gene** (Bellenguez Supplementary Table 20)
- **Score**: 36.5 (gene prioritization score)
- **Annotations contributing**: Variant Annotation Score 2, eQTL-GWAS Integration Score 17.5, sQTL-GWAS Integration Score 11.5, pQTL-GWAS Integration Score 5.5

## Lead variant (Bellenguez Supplementary Table 23, eQTL lookup)

| Field | Value |
|---|---|
| **rsID** | **rs12592898** |
| **Position** | chr15:78,936,857 |
| **Ref/Alt** | A/G |
| **Effect allele** | G |
| **eQTL panel** | ROSMAP DLPFC |
| **β (G allele)** | +0.467 |
| **SE** | 0.0915 |
| **p-value** | 4.49e-7 |

**Direction interpretation**: ALT G allele **increases** CTSH expression in brain (ROSMAP DLPFC eQTL). NIAGADS LD-bridge confirms (same SNV chr15:78936857:A>G, β +0.28 to +0.68 ALT G).

## eQTL coloc evidence (Bellenguez Supplementary Table 24)

CTSH AD GWAS signal colocalizes with brain eQTL across 5 panels:

| Panel | PP.H4 (coloc) |
|---|---|
| MayoRNAseq TCX eQTL | **0.971** |
| ROSMAP DLPFC eQTL | **0.965** |
| MSBB BA10 eQTL | **0.976** |
| MSBB BA22 eQTL | **0.951** |
| MSBB BA36 eQTL | 0.570 |

→ 4/5 panels show **PP.H4 ≥ 0.95** = very strong coloc. AD GWAS signal at CTSH locus IS the eQTL signal.

## sQTL coloc (Bellenguez Supplementary Table 25)

| Junction | Panel | PP.H4 |
|---|---|---|
| chr15:78937423-78937686 | MayoRNAseq TCX sQTL | 0.922 |

→ Splicing also colocalizes (but our LongAllele sQTL scan didn't find CTSH significant — likely sample size / coverage limitation).

## For figure panel h (5-28 commission)

| Anchor type | SNV | rsID | Symbol | Reasoning |
|---|---|---|---|---|
| **eQTL index (LongAllele)** | chr15:78921873:C>T | rs3129 | red ⬥ | Index SNV used by LongAllele in 4/4 AD sig donors with consistent C-on-major direction; matches ROSMAP DLPFC eQTL β=−0.18 (T decreases expression) |
| **AD GWAS lead (Bellenguez)** | chr15:78936857:A>G | **rs12592898** | red ★ | Bellenguez 2022 Tier 1 lead variant; ROSMAP DLPFC eQTL β=+0.47 (G increases expression); 14,984 bp from LongAllele index |
| **LD-linked pool** | 176 unique SNVs | various | blue | NIAGADS L1 + LD-bridge eQTL SNVs (any-context, any-study significant) — see `ctsh_niagads_unique_snvs.csv` |
| **Non-anchor** | per-donor het SNVs not in pool above | — | grey | from per-donor snv_hap_map_haf.csv filter geneID=CTSH |

**Region scale**: NIAGADS LD-bridge spans chr15:78,782,693 - 78,970,799 (~190kb), centered on CTSH gene body (chr15:78,921,057-78,949,501). Recommend figure region chr15:78,750,000 - 79,000,000 (~250kb) to comfortably show all anchors + flanking context.

## Citation Conclusion Timestamp 三件套

- Commit: pending (`<待 reply commit>`)
- Date: 2026-05-28
- Source: `research/external_anchors/ad_gwas_xqtl_coloc/bellenguez_2022_natgenet_MOESM4_supp_tables.xlsx` Tables 20, 23, 24, 25
