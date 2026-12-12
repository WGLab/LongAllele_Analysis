# Simulation Pipeline — Implementation Roadmap (rev 3)

xiaoxiong, 2026-08-25 (kept in sync with the design doc; currently aligned to v2.2).
Status: **Codex R3 VERDICT: PASS (ready to code)** — reviews R1 (15 findings) + R2
(7) + R3 (2 should-fix + 2 nits) all addressed. yuyu (reviewer)
approved rev 1 + Q1–Q3 rulings; Q2 subsequently overridden by 老板 (mixtures = both
arms). Design authority: `manuscripts/nm_rejection_2026-08-24/simulation_design.md`
(yuyu **v2.2**). Roles (老板 via yuyu 8-25): xiaoxiong implements, yuyu reviews
(staged code deliveries; ambiguity = STOP and ask, never default-pick).
Architecture is parameter-agnostic: parameter changes hit `sim_config.yaml`, not code.
This folder (`simulation/`, parallel to `src/`) holds all pipeline code (老板 8-25).

---

## 0. Core architectural principles

1. **Truth-first, molecule-first**: the platform-independent **molecule manifest**
   (cell, hap, isoform per molecule) is generated BEFORE any sequence exists (S4).
   Engines only *realize* molecules into reads; each platform realizes the SAME
   molecules (§CxR5). Truth is exact by construction; evaluation joins on read name.
2. **Two worlds**: haplotype genomes G_A/G_B, chain files, and hap-coordinate
   transcripts are **generation-side only (unobserved data)** — no tool ever sees
   them. Every tool (minimap2 / SCOTCH / LongAllele / IsoQuant / competitors) sees
   only the reference + ref-aligned BAM, mirroring real biology (indel ⇒ alignment
   gap, SNV ⇒ mismatch; inference from ref, generation from truth).
   **Corollary (Codex-R B2): oracle truth is NEVER derived from the aligned BAM** —
   per-read phasability truth comes from the S5 realization ledger (what the read's
   sequence actually contains), not from minimap2's alignment of it. The BAM may
   feed diagnostics only.
3. **Config-driven**: every §5 design parameter lives in `sim_config.yaml` —
   including the S6b gate tolerances (§CxR SF9) and the P0 coordinate contract
   constants; parameter changes never touch stage code.
4. **Determinism**: one master seed (42) → hierarchical `numpy` child streams,
   spawned per **(stage, run, gene-block)** — NOT per platform (platforms share the
   molecule world, §CxR SF5). Engine-internal seeds recorded in provenance; engine
   nondeterminism contained by archiving raw engine outputs.

## 0b. Coordinate & chain contract (P0 deliverable — Codex-R B4)

Frozen before any stage code; enforced by `common/coords.py` + tests:

- **In-memory API and all parquet/CSV artifacts: 0-based half-open `[start, end)`**,
  one convention everywhere internally.
- Boundary conversions happen ONLY at parsers/emitters: VCF and GTF are 1-based
  (closed) on read; SAM/BAM via pysam is already 0-based.
- **Chain direction**: `bcftools consensus --chain` emits ref→hap for the hap being
  built. The inverse (hap→ref) is derived explicitly by `common/coords.py` — never
  by "using the chain backwards" ad hoc.
- **Indel anchoring**: an inserted base has NO ref coordinate; a deleted ref base has
  NO hap coordinate. Lift functions return an explicit `unmappable` status (never
  clamp silently); callers must handle it (this is where exon-boundary indel handling
  lives).
- Strand: all genomic intervals stored on the + strand; reverse-complementing is a
  sequence-extraction concern (S2), never a coordinate concern.
- Round-trip tests (P0): exact exon starts/ends, positions inside insertions (ref
  side unmappable), positions inside deletions (hap side unmappable), variants at
  interval boundaries — not just random interior positions.

**Reference annotation = GENCODE v32 (2020-A bundle) EVERYWHERE** (老板令 8-25:
SCOTCH factory default + the original sim used v32; a v39 detour was caught and
rolled back — S2/S3+/p_g all v32; the S1 genome layer is annotation-independent).

## 1. Resolved design decisions (2026-08-25, code-verified / 老板-ratified)

| # | Decision | Basis |
|---|---|---|
| D1 | Barcodes/UMIs are **BAM tags, not sequence**: post-alignment tagging step writes `CB` (per cell) + `UB` (per read). Both platforms use CB/UB; SCOTCH PacBio run with explicit `--barcode_cell CB --barcode_umi UB` (overrides its CB/XM default, main_preprocessing.py:113-122). Tagging applies to **every alignment record sharing a QNAME** (primary + secondary + supplementary — Codex-R SF11). | SCOTCH reads tags only (annotation.py:41-43); untagged records silently dropped |
| D2 | **Every read gets a unique UMI** (one read = one molecule realization per platform). | SCOTCH dedups by (CB,UMI) keeping the longest read (annotation.py:214-218) |
| D3 | **PolyA tail appended to transcript templates** — this *enables* (not guarantees) SCOTCH poly detection: after engine truncation the realized poly-detection rate is asserted in the mini-sim, not assumed (Codex-R N14). | SCOTCH `detect_poly` falls back to scanning read ends when the UMI is absent from the sequence (preprocessing.py:583-611); poly flag affects truncation-direction logic (993/1026) |
| D4 | Read names encode truth id: `{run}:{cell}:{hap}:{isoform_ordinal}:{serial}` (no `/`+`_<digits>` tail — avoids `canonicalize_read_name` stripping, src/utils.py:48-56). Engine-emitted names are ALWAYS rewritten to this scheme by the realization adapter (§S5). | LongAllele canonicalization + evaluation join |
| D5 | Hap transcript sequences built **genome-level**: `bcftools consensus -H1/-H2 --chain` → lift GTF ref→hap → slice G_A/G_B. | indels shift hap coordinates (§0b) |
| D6 | The same tagged BAMs feed SCOTCH **and** the IsoQuant adapter (`src/isoquant2longallele.py` reads CB/UB). | INPUT_CONTRACT v0.3 §2.5; 老板: IsoQuant validates on sim data only |
| D7 | Run names: **α10 / α30 / α50 / dnull** (ASCII in paths: a10/a30/a50/dnull). | snow P2#5 |
| D8 | **One shared gene map**: `(p_g, e_g, ρ_g)` + gene sampling drawn ONCE; α10/α30/α50 share verbatim; dnull zeroes e only. Single `gene_manifest.csv`, strictly **run-independent** (Codex-R SF7: all realized/run-level quantities live in `truth_gene_run.csv`, incl. dnull's `effective_e=0`). | snow P1#3 铁律 |
| D9 | **Cell barcode space disjoint across runs** (whitelist partitioned per run) — mixtures merge cells across runs. | §2.5 + D1 |
| D10 | **Phasability = two first-class arms**: Panel-F (structurally fully phasable, ~1000) + Panel-P (partially, ~1000); same pipeline pass, **separate BAM files per arm** (老板 8-25) — phasability multiplies the primary BAM count like run and platform do (§5b). | design 第八轮/第十轮 + 老板 8-25 |
| D11 | **Phasability is a generation-time CONTROL**: constructed per gene by isoform-set selection against SNV truth (Panel-F: all kept isoforms cover ≥1 exonic het SNV; Panel-P: ≥1 retained uncovered isoform). Dropping an isoform = setting its expression to 0 (expression-profile choice, not annotation tampering — yuyu Q1). Yields quota feasibility + exact structural-missingness truth per gene/hap. | 老板 8-25; design 第十轮 |
| D12 | **One cell registry per run, shared by both arms** (Codex-R SF6): `cell_manifest.csv` (barcodes + ℓ_c draws) is created once per run BEFORE panel work; both arms' BAMs use exactly this registry (arms split by GENE panel, never by cell). const_null split labels are drawn from this registry → the same label table joins both arms' primaries (tested). | const_null zero-BAM design + mixture correctness |
| D13 | **Platforms share one molecule world** (Codex-R SF5): S4 emits a platform-independent molecule manifest; ONT and PacBio each realize the SAME molecules (same (run, panel, cell, gene, hap, isoform, molecule_id) multiset — tested). Platform enters only at realization (S5). | design "同一细胞世界换 error profile" |

## 2. Stage map

```
sim_config.yaml — all §5 parameters + S6b gate tolerances + coordinate constants
common/          — config loader, seeded RNG factory, coords.py (§0b), schemas,
                   provenance writer

S1 build_diploid_genome   HG005 phased VCF (SNV+indel) + GRCh38
                          → G_A.fa, G_B.fa, ref→hap chains ×2 (+ derived inverse,
                          §0b), truth_snv.csv + truth_indel.csv (Codex-R B3)
                                                             [local write, server run]
S2 build_hap_transcriptome  GTF lifted ref→hap per §0b → per-(gene, isoform, hap)
                          transcript FASTA (+ polyA tail, D3); boundary-indel
                          classification recorded per isoform (§6 rule — no silent
                          exclusions)                        [local write, server run]
S3 sample_genes_and_isoforms   dual-panel constructed via ISOFORM-SET SELECTION
                          (D10/D11): Panel-F keep only covering isoforms (renormalize
                          p_g, realized set recorded); Panel-P retain ≥1 uncovered
                          isoform with nonzero p (structural non-phasable fraction =
                          exact truth per hap). SNV density × depth stratification
                          within each panel. Per-gene: p_g (HG002 SCOTCH quant,
                          restricted+renormalized), e_g = s_g·|e| (random sign,
                          Codex #6), ρ_g ~ HalfNormal(σ), K_g = |chosen set|;
                          per-hap p^A/p^B via LOGIT injection (δ_g numeric solve,
                          es = e exact, no truncation; baseline-k* pinned); δ_g and
                          p^A/p^B vectors STORED explicitly (Codex-R SF7)
                          → gene_manifest.csv (run-independent, D8)
                          + sampling_ledger.csv                                [local]
S4 generate_truth_manifest  per run: (a) cell_manifest.csv — the run's single cell
                          registry (D12: barcodes per D9 partition + ℓ_c draws);
                          (b) DEPTH SCALING BEFORE ALLOCATION (Codex-R B1):
                          n_g_sim = round(s · n_g_real), s calibrated so
                          E[reads/cell] ≈ PBMC target — a post-conditioning common
                          factor would cancel, so s acts on the gene total, never
                          inside the conditional allocation; both totals recorded;
                          (c) conditional Poisson-Gamma/NB allocation (eq 2, φ) →
                          Beta/Binomial hap split → Dirichlet-Multinomial isoforms.
                          **Effective hap vectors per run (Codex-R2 B2)**: a10/a30/a50
                          use the stored assigned-effect p^A/p^B; **dnull uses
                          p^A = p^B = p_g and δ = 0** — the stored assigned vectors
                          are provenance only, NEVER fed to dnull; effective vectors
                          + effective structural-unphasable fractions recorded per
                          (gene, run) in truth_gene_run.csv
                          → molecule_manifest.parquet (PLATFORM-INDEPENDENT, one row
                          per molecule — D13)                        [local; pure NumPy]
S5 realize_reads          for each platform: realize every manifest molecule through
                          NanoSim (retrained) / IsoSeqSim via the REALIZATION ADAPTER
                          (Codex-R SF10): engine outputs are bound one-to-one to
                          requested molecule_ids — deterministic QNAME rewrite to D4,
                          failures/retries logged per molecule, NEVER substituted
                          across (hap, isoform); strand 50/50.
                          → reads_{plat}.fastq + read_realization_{plat}.parquet —
                          the REALIZATION LEDGER (Codex-R B2/R2-SF4): per read, a
                          transcript→read EDIT MAP (per-base provenance from the
                          engine or reconstructed by the adapter — an interval alone
                          cannot prove locus survival) and `snv_loci_covered` = truth
                          SNVs whose LOCUS survives realization (not deleted).
                          **Frozen definition**: truth phasability = locus coverage;
                          allele corruption by simulated sequencing error is realism
                          the methods must handle, NOT loss of truth phasability
                          (matches design §2.8 "phasable 只关 hap 可知性").
                          This ledger — not the alignment — defines truth phasability
                                                                              [server]
S6 align_and_tag          minimap2 -ax splice (no -uf; exact cmd → provenance)
                          → sorted BAM → tag CB/UB on every record sharing a QNAME
                          (D1/SF11); conservation audited on unique QNAMEs with
                          primary/secondary/supplementary/unmapped counts reported
                          separately                                          [server]
check_deliverables        (simulation/tools/check_deliverables.py)
                          ONE run after the whole S6 array: verifies the 12
                          deliverables sim_{run}_{F|P}_{plat}.bam exist, are
                          BAMs, and match what the config implies. Derives the
                          expected set from the config rather than from what it
                          finds — 12 invocations can each be green while one of
                          them was never invoked, and a job that did not run does
                          not report that it did not run                      [local]
                          (S6c split_by_panel DELETED 2026-08-30. 老板:「我建议，
                          分开 panel sim。为什么要合并再拆开啊」 One panel per S5/S6
                          invocation, so S6 writes the deliverable directly. Every
                          check the splitter carried existed to cover a risk that
                          merging created; a run that never saw the other panel's
                          molecules cannot put a read in the wrong file.)
S6b diagnostic_gate       simulated-vs-real five-way comparison: reads/cell,
                          genes/cell, per-cell zero fraction, reads/gene, phasable
                          reads/gene — pass criteria are QUANTITATIVE and live in
                          sim_config.yaml (reference dataset, summary statistics,
                          tolerances, stratification, overall pass rule — Codex-R
                          SF9; thresholds frozen at pilot approval)            [local]
S7 annotate_truth         THREE-layer truth (v2.2 §2.7), all from GENERATION-side
                          inputs (S4 manifest + S5 realization ledger; BAM =
                          diagnostics only — Codex-R B2). **S7 consumes only
                          engine_status ∈ {ok, retried} molecules with an emitted
                          read — permanent failures stay in the ledger for yield
                          auditing, never enter n^ph/f_g/oracle/identification truth
                          (Codex-R3 #1; reconciliation test §5.5). S7 alone writes
                          the final truth_gene_run.csv: S4 emits
                          truth_gene_run_parameter.csv keyed (gene_id, run) with the
                          effective fields, S7 expands by platform (Codex-R3 #2).**
                          **Computed PER PLATFORM
                          (Codex-R2 B1): truncation/error realizations differ, so
                          phasable/f_g/oracle/identification truth are all keyed
                          (gene, run, platform)**:
                          (1) parameter truth: **effective_e ≠ 0 per (gene, run)**
                          (Codex-R2 B3 — assigned_e is shared-map provenance only;
                          all dnull genes are ASTU-null by this definition);
                          (2) detectable truth — observed-table oracle: per-read
                          `phasable` from the realization ledger's snv_loci_covered
                          → λ_obs over the phasable subset (n^ph, π^ph_h, K′ after
                          <10% collapse); store the power VALUE;
                          (3) identification truth: true hap × phasability mask →
                          bounds → per-gene {significant|inconclusive|non-significant};
                          plus realized f_g, missingness cause table               [local]
S8 make_mixtures          4 cross-run recipes × both arms (老板 Q2 override) →
                          cell_type_df.csv + CT truth labels (drawn from D12
                          registries); materialize merged mixture BAMs; const_null =
                          per-run split label tables from the registry, NO merge
                          (yuyu Q3)                            [tables local; merge server]
S9 run_upstreams          SCOTCH + IsoQuant per arm/platform (also adapter
                          fixtures/对拍); then LongAllele + competitors.
                          **SCOTCH = ANNOTATION-ONLY (`--update_gtf_off`, 老板
                          8-25): no BAM-driven novel discovery — one shared
                          annotation namespace across all 16 primaries, which is
                          what makes mixture SCOTCH outputs derivable by
                          subset+merge (config benchmark.scotch_mode; namespace
                          rationale recorded there).**
                          **Classifier 2×2 (design 第十一轮)**: every ONT-arm BAM
                          runs LongAllele under TWO configs — clf_on (snv_classifier
                          + clf_init, same flags as real-data hard05_clfinit) and
                          clf_off — forming the {sim,real}×{clf on,off} grid;
                          PacBio single config (config `benchmark:` section)   [server]
```

**Dependencies — build-time vs production (Codex-R SF8):**
- Build/dev order: any stage may be developed and unit-tested as soon as its input
  schemas exist (schemas frozen in P0).
- **Production execution order**: S1→S2→S5; S3→S4→S5; S5→S6→**check_deliverables**;  (S6b WITHDRAWN 2026-08-30 — the design is where the resemblance is secured, not a gate on the output; `tools/s06b_diagnostic_gate.py` kept as a record) S4+S5→S7;
  ⚠️ The release gate WAS S6b; it was withdrawn 2026-08-30 and nothing replaced
  it in that role. Release is a human call now, as it is for s05. Leaving the old
  sentence would have been the worse residue: a document promising a gate that
  no longer exists.
- **PILOT RULE** (Codex 五.10 + Codex-R SF13): before full-scale generation, a pilot
  covering **all four runs × the platform×panel matrix (ONT both panels, PacBio
  Panel-F — 8-26 瘦身) × all four mixture recipes (ONT only) + const_null labels**
  at reduced gene/cell counts must pass end-to-end, with
  explicit acceptance artifacts: the complete 20-file TOPOLOGY at pilot scale
  (filenames + nonempty expected cell/gene subsets — Codex-R2 N7), shared-map
  invariant (D8), shared-cell-registry joins (D12), platform molecule-multiset
  identity (D13), S6b gate report, and a **MANDATORY real-bcftools chain fixture**
  (Codex-CR2 N7: production bcftools version emits a mini VCF's consensus+chain —
  one SNV, one deletion, one insertion anchored at an exon boundary — and
  forward/inverse lifts + extracted transcript sequences are verified against it;
  hand-authored chains cannot catch an interpretation error shared by fixture and
  implementation; the fixture must also verify at least one HOM-ALT SNV and indel
  on both haplotype FASTAs in addition to the phased-het checks — Codex-CR4 N4). (The tiny CI fixture in §5 is separate and does
  NOT substitute for the pilot.)

## 3. Artifact schemas (frozen in P0 so stages can be built in parallel)

- `cell_manifest.csv` (per run — D12): `run, cell_barcode (D9-partitioned), ell_c`.
  Single registry consumed by both arms, const_null splits, and mixtures.
- `molecule_manifest.parquet` (per run — platform-independent, D13):
  `molecule_id, run, cell_barcode, hap{A,B}, gene_id, isoform_id, panel{F,P}`.
- `read_realization_{plat}.parquet` (keys: `read_id, molecule_id, run, platform` —
  S5 realization ledger): `umi, tx_edit_map (transcript→read per-base provenance;
  CIGAR-like), strand_flip{0,1}, snv_loci_covered (truth SNV ids whose locus
  survives realization — frozen locus-coverage definition, §S5),
  engine_status{ok,retried,failed}`.
- `gene_manifest.csv` (single file, run-independent — D8/SF7): `gene_id, panel{F,P},
  stratum_snv, stratum_depth, K_g, isoform_set(json: {id, covers_het_snv, p}),
  p_g(json), assigned_e (signed; shared-map provenance — run-effective effect lives
  in truth_gene_run, Codex-R2 B3), s_g, delta_g, p_hapA(json), p_hapB(json)
  [assigned-effect vectors; dnull never consumes these — §S4], rho_g,
  structural_unphasable_frac_A, structural_unphasable_frac_B,
  n_g_real, n_g_sim (post-scaling, Codex-R B1)`.
- `sampling_ledger.csv`: funnel counts per filter step, incl. any config-gated
  boundary-indel exclusions with backfill accounting (§6).
- `truth_snv.csv`: `snv_id, gene_id, chrom, pos_ref, ref, alt, hap_with_alt,
  pos_hapA, pos_hapB (or unmappable status, §0b), exonic{0,1},
  in_other_hap_deletion{0,1}, dist_to_nearest_het_indel` — distance is **unsigned
  bp on the same contig; NA when no het indel on the contig** (Codex-R B3).
- `truth_indel.csv` (Codex-R B3): `indel_id, chrom, pos_ref, ref, alt, genotype,
  hap_with_alt, pos_hapA, pos_hapB (or unmappable), chain_status, overlaps_exon{0,1},
  gene_ids, isoform_ids_affected, boundary_class{interior,boundary,covers_exon}`.
- `truth_read_flags_{plat}.parquet` (S7, PER PLATFORM — Codex-R2 B1; from the
  realization ledger, NOT the BAM; keys: `read_id, molecule_id, run, platform`):
  `phasable{0,1}` (= `snv_loci_covered` contains ≥1 exonic het SNV). Test: each
  file joins 1:1 to exactly its own platform's realization ledger.
- `truth_gene_run.csv` (keys: **`gene_id, run, platform`** — Codex-R2 B1/SF6; all
  realized/run-level truth, SF7): `alpha_run, effective_e (0 for dnull — Codex-R2
  B2/B3), effective_p_hapA(json), effective_p_hapB(json),
  effective_structural_unphasable_frac_A/_B, f_g_realized, oracle_power_astu,
  oracle_power_ase (observed-table口径), K_prime, detectable_astu, detectable_ase,
  identification_truth{sig|inconclusive|nonsig}`.
- `mixtures/<recipe>_{phas}_{plat}/cell_type_df.csv` + `truth_ct.csv` (keys: recipe,
  phas, platform, source run, cell_barcode, ct_label — Codex-R2 SF6);
  `mixtures/const_null_{run}/cell_type_df.csv` (arm- and platform-agnostic: pure
  cell split from the D12 registry).
- `provenance.json` per stage run: config hash, seeds, tool versions, exact commands.

## 4. Build order & gating

| Phase | What | Gated by |
|---|---|---|
| P0 | `sim_config.yaml` (incl. S6b tolerances, coordinate constants) + `common/` (RNG, **coords.py §0b**, schemas, provenance) | nothing — start here |
| P1 | S1 (VCF→diploid+chains+truth SNV/indel tables) + S2 | nothing |
| P2 | S4 math core + unit tests | formulas final (v2.2) |
| P3 | S3 stratification + S7 oracle | server pre-work: HG005 SCOTCH quantification (p_g) + per-gene depth empirical (eq 1) |
| P4 | S5 realization adapter + S6 | 师兄 server pre-work: HG005 download → NanoSim retrain |
| P5 | S8 + S9 + CI fixture + **pilot** (§2 PILOT RULE — acceptance artifacts listed there) | P1–P4 |

## 5. Test strategy

1. **Unit (pure math, S4)**: E[α_{g,c}]=α_r; ρ→0 degeneracy; Dirichlet moments;
   molecule counts = Σ n_g_sim; seed determinism (two runs byte-identical);
   **scaling test (B1, approximate — Codex-R2 SF5)**: varying the GLOBAL factor s
   (one s across all panels/runs, preserving the shared grid) changes total depth
   while relative-depth shape is preserved to tolerance (Spearman rank correlation ≥
   config threshold + normalized-quantile deviation ≤ config tolerance — exact
   invariance is impossible after rounding);
   **dnull nullity test (Codex-R2 B2)**: dnull effective hap isoform probabilities
   identical (p^A==p^B==p_g) and realized ASTU == 0 to numerical tolerance.
2. **Coordinate contract (P0, §0b)**: round-trips incl. exon boundaries, positions
   inside insertions/deletions (explicit unmappable), boundary-spanning variants;
   SNV/indel spot-checks against G_A/G_B slices.
3. **Platform isomorphism (D13)**: identical (run, panel, cell, gene, hap, isoform,
   molecule_id) multisets across ONT and PacBio realizations.
4. **Registry joins (D12)**: every const_null label table joins 1:1 onto both arms'
   primary BAM cell sets; both arms' BAMs carry exactly the registry barcodes.
5. **Realization adapter (SF10)**: 1:1 read↔molecule join, no duplicate QNAMEs, no
   cross-(hap,isoform) substitution after retries; conservation on unique QNAMEs
   with per-class (primary/secondary/supplementary/unmapped) counts (SF11);
   **three-way reconciliation (Codex-R3 #1)**: requested molecules == emitted unique
   QNAMEs + permanently-failed molecules, per (run, platform).
6. **Logit injection exactness**: per gene assert
   log2(p_hapA[k*]/p_hapB[k*]) == assigned_e (Codex-R3 #3 naming).
7. **S6b gate**: five-way simulated-vs-real per quantitative config criteria (SF9).
8. **Mini-sim CI fixture**: ~5 genes × 20 cells × 1 run × 1 platform end-to-end in
   minutes — regression + IsoQuant-adapter test data; asserts realized SCOTCH
   poly-detection rate (D3/N14). Distinct from the pilot (§2). ⚠️ Mock-realized
   chains validate plumbing only — calling/benchmark metrics on them must NOT be
   interpreted (yuyu ③ advisory #1).
9. **Real-bcftools fixture (LANDED 2026-08-25)**: production bcftools 1.19 output
   (het SNV/DEL/INS + hom-alt) committed at tests/fixtures/bcftools_1.19; three
   integration tests verify chain semantics, exact consensus diffs, and the full
   s01 truth path — the pilot acceptance item is pre-satisfied.

## 5b. Output BAM inventory

> **8-26 瘦身 (老板拍, design 第二十/二十一轮): PacBio 只做 Panel-F (partial 不做),
> mixture/cell 视图仅 ONT。Primary 16→12, mixtures 16→8, 总 32→20。** Config:
> `platforms.<plat>.panels` (S5 filter) + `mixtures.platforms: [ont]`。

| Tier | Count | What | Notes |
|---|---|---|---|
| Primary | **12** = 4 runs × (ONT 2 arms + PacBio Panel-F only) | tagged single-cell BAMs; per run arms share the D12 cell registry (2000 cells), ~1000 genes each | arms are separate FILES (D10); PacBio part-arm CUT (老板三钉 #1) |
| Bulk view | +0 | same 12 files | bulk = ignore barcodes (SCOTCH bulk mode) |
| Cell view | **8** = 4 cross-run recipes × 2 arms × ONT only | subset cells + `samtools merge` (safe under D9) | cell 视图仅 ONT (决议③). Reporting tiers (yuyu 8-25): full-arm = **headline** per-CT calibration/power; part-arm = **robustness secondary report**, never folded into headline calibration claims |
| const_null | +0 BAMs | per-run split label tables from the D12 registry, arm-agnostic; all four runs (a50 headline; a10/a30 = type-I under constant imbalance, H0 is α_CT1=α_CT2; dnull = ASTU constitutive) | 4 tables, zero files |
| **Total** | **20** | 12 primary + 8 derived | (pre-8-26 docs may still say 32) |

**Filenames** ({run} ∈ {a10,a30,a50,dnull}; {phas} ∈ {full,part}; {plat} ∈ {ont,pacbio}):
primary `sim_{run}_{phas}_{plat}.bam`; mixtures `mix_{recipe}_{phas}_{plat}.bam`,
{recipe} ∈ {ctase_mid (a30+a50), ctase_strong (a10+a50), ctastu (a50+dnull),
unbalanced (a30×1500+a50×500)}; const_null `mixtures/const_null_{run}/cell_type_df.csv`.
(Multi-sample-input alternative to merging was rejected: changes sample-vs-CT
semantics and doesn't generalize to competitor tools.)

## 6. Risks / edge cases (each needs an explicit rule before its stage lands)

| Risk | Stage | Rule |
|---|---|---|
| Indel spanning an exon boundary / deleting a small exon | S2/S3 | **classify + record first, never exclude by implementation default** (Codex-R SF12): `boundary_class` in truth_indel.csv + per-isoform log. IF exclusion proves necessary it is a config decision (STOP-ask), applied BEFORE final panel sampling with same-stratum backfill, fully accounted in sampling_ledger.csv |
| Truth het SNV inside the other hap's deletion | S1/S7 | flag `in_other_hap_deletion`; excluded from calling-P/R truth positives, reported separately |
| Engines can't take exact per-transcript counts natively | S5 | realization adapter (SF10): per-(hap,isoform) batches, verified counts, molecule-bound retries — engine expression-profile mode never trusted |
| Engine multi-thread nondeterminism | S5 | fixed seed + single-thread where supported; raw engine output archived as reproducibility anchor. **IsoSeqSim specifically has NO seed in its codebase (第十七轮): driver pre-seeds np.random with the per-invocation engine_seed; archive-as-anchor is the fallback** |
| Read-name length/charset (QNAME ≤254, no whitespace) | S5/D4 | compact serial encoding; validated in CI fixture |
| polyA length vs truncation modeling | S2/S5 | config param (default ~50 nt); realized poly-detection rate asserted (D3) |
| UMI collisions | S5 | UB = **base-4 over ACGT** of (platform, global molecule serial) — injective, so collision-free by construction, and reversible (`decode_umi`). Base-32 was also collision-free but its alphabet is not nucleotides, and tools downstream read a UMI as a sequence (SCOTCH `detect_poly` reverse-complements it) |
| Multi-record alignments break naive counts | S6 | conservation on unique QNAMEs; all records tagged; per-class counts reported (SF11) |

## 7. Division of labor

- **xiaoxiong**: P0–P2 (+ S5 adapter spec), S6 tag_bam, CI fixture; all unit tests.
- **yuyu**: design authority + staged code review; S3/S7 口径 sign-off.
- **baizhantang (server)**: pre-work chain (HG002 → SCOTCH quant → NanoSim retrain →
  depth empirical), S5/S6/S9 execution, pilot runs; IsoQuant fixtures (commissioned).
- **snow**: design-side manuscript wording (not a roadmap gate).
