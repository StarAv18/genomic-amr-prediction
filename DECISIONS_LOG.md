# Decisions Log (Architecture & Scientific Protocol)

All irreversible or scientifically consequential design decisions are logged here prior to downstream execution.

---

## ADR-001: Target Bacterial Species Selection
- **Date:** 2026-12-05
- **Status:** Accepted (M0)
- **Decision:** Select *Klebsiella pneumoniae* (NCBI Taxon ID `573`) as the target pathogen.
- **Rationale:**
  1. High clinical burden (WHO critical-priority ESKAPE pathogen).
  2. Rich laboratory-measured AST corpus in BV-BRC (`9,218` unique genomes across the 4-drug panel; `97.96%` `biosample_accession` coverage; `98.77%` `mlst` coverage).
  3. Pronounced clonal population structure (e.g., ST258, ST307, ST11, ST15, ST147, ST512), making it an ideal testbed for quantifying random-split inflation vs. lineage-grouped generalization.
- **Consequences:** M1 will explicitly filter out the `7` `Deprecated` assemblies and enforce CheckM quality thresholds.

---

## ADR-002: Candidate Antimicrobial Panel
- **Date:** 2026-12-05
- **Status:** Accepted (M0)
- **Decision:** Audit and target four clinically distinct antimicrobial agents: `ciprofloxacin` (fluoroquinolone), `meropenem` (carbapenem), `ceftriaxone` (3rd-generation cephalosporin), and `gentamicin` (aminoglycoside).
- **Rationale:** Covers diverse genetic resistance mechanisms—chromosomal point mutations (*gyrA*/*parC*), plasmid-borne carbapenemases and porin loss (*blaKPC*/*blaNDM*/*ompK35/36*), ESBLs (*blaCTX-M*), and aminoglycoside-modifying enzymes—allowing M4 explainability audits to test mechanism-specific feature recovery.
- **M0 Verification:** All 4 drugs passed M0 acceptance thresholds (`4,304` to `6,568` clean binary `R+S` isolates; minority-class support `962` to `2,755`).

---

## ADR-003: Strict Provenance Filter & Predeclared Policy for `Intermediate` (`I`) and Uninterpreted MICs
- **Date:** 2026-12-05
- **Status:** Accepted (M0)
- **Decision:**
  1. **Measured AST Only:** Retain only `genome_amr` records with `evidence == "Laboratory Method"`, non-computational `laboratory_typing_method`, and empty `computational_method`. Computational predictions (`251,017` rows in raw audit) and missing-evidence records (`4,551` rows) are strictly excluded from labels.
  2. **Predeclared `Intermediate` (`I`) Policy:** Exclude `Intermediate` (plus `Nonsusceptible` / `Susceptible-Dose Dependent`) from primary binary `R` vs. `S` modeling (`R=1`, `S=0`). Never silently merge `I` into `R` or `S`. Retain `I` counts in cohort tables (`161` ciprofloxacin, `223` meropenem, `72` ceftriaxone, `212` gentamicin) for secondary sensitivity/ordinal analyses in M3+.
  3. **Discordant Isolate Replicates (`Conflict`):** When multiple records for the same `(isolate_key, antibiotic)` disagree on `R`/`S`/`I` (`1` meropenem, `2` gentamicin), mark as `CONFLICT` and exclude from clean binary labels.
  4. **Uninterpreted MICs (`OTHER_OR_MISSING`):** M0 revealed `292`–`2,269` laboratory-method isolates per drug with `OTHER_OR_MISSING` interpreted `resistant_phenotype` (likely quantitative MIC-only entries or non-standard strings). Primary binary modeling in M1–M3 will use explicitly interpreted `R`/`S` labels (and M1 will inspect `OTHER_OR_MISSING` raw values before deciding whether breakpoint-standardized MIC re-interpretation is warranted as a sensitivity track).

---

## ADR-004: Dual Environment Specification (`environment.yml` + `requirements.txt`)
- **Date:** 2026-12-05
- **Status:** Accepted (M0)
- **Decision:** Maintain `requirements.txt` pinned to the local Windows Python `3.12.10` runtime for Python/ML audit scripts and `pytest`, alongside `environment.yml` pinning Linux/WSL2 bioinformatics tools (`ncbi-datasets-cli`, `ncbi-amrfinderplus`, `mash`, `mlst`) for M1–M2 sequence clustering and AMR determinant calling.
- **Rationale:** `conda` is not installed on native Windows `PATH`, whereas `wsl.exe` is present and Bioconda binaries (`amrfinder`, `mash`) target Linux.

---

## ADR-005: Genome Assembly Retrieval Path for M1
- **Date:** 2026-12-05
- **Status:** Proposed for M1 (Observed in M0)
- **Context:** In the M0 audit, only `28.52%` of the `9,218` measured-AST genomes carry an NCBI `assembly_accession` in BV-BRC metadata, whereas `100%` have BV-BRC `genome_id`s.
- **Decision:** In M1, plan assembly retrieval via BV-BRC FTP / BV-BRC sequence endpoints keyed by `genome_id` (or cross-matched BioSample -> NCBI Assembly where available), rather than relying solely on BV-BRC's populated `assembly_accession` column.
- **M1 Empirical Update (2026-12-05):** Live probing showed BV-BRC FTPS passive data ports fail behind local NAT/firewall (`425 Unable to build data connection`) and newer genomes (e.g., `573.105456`, `573.105565`) are absent from FTPS (`550 No such file or directory`). Consequently, `src/m1_fetch_assemblies.py` retrieves multi-contig FASTAs via the BV-BRC Data API `genome_sequence` endpoint (`Accept: application/dna+fasta`) and compresses them on disk as `.fna.gz`.

---

## ADR-006: Exclusion of Uninterpreted MIC-Only Rows (`OTHER_OR_MISSING`) Without Breakpoint Inference
- **Date:** 2026-12-05
- **Status:** Accepted (M1)
- **Context:** Inspecting the `8,737` `Laboratory Method` records flagged as `OTHER_OR_MISSING` in M0 revealed that **100%** (`8,737 / 8,737`, spanning `4,163` genomes) carry a quantitative MIC `measurement` (`4,838` empty string + `3,899` `NaN/None` in `resistant_phenotype`), and `2,914` of them lack a `testing_standard` (`5,823` have both MIC and standard).
- **Decision:** Do NOT computationally infer `S`/`I`/`R` categories from raw MIC values, because clinical breakpoints vary by testing standard (`CLSI` vs. `EUCAST`), edition year, and automated system dilution ranges. Preserve all `8,737` records in `data/interim/m1_other_missing_phenotypes.parquet` with raw `measurement`, `measurement_unit`, and `testing_standard`, and exclude them from primary binary modeling.

---

## ADR-007: Genome Metadata QC, Representative Isolate Selection, and Post-Download Sequence QC
- **Date:** 2026-12-05
- **Status:** Accepted (M1)
- **Decision:**
  1. **Filter Before Download:** Apply BV-BRC metadata QC to candidate genomes carrying >= 1 explicit `R`/`S`/`I` phenotype *before* fetching FASTAs (`genome_status != 'Deprecated'`, `checkm_completeness >= 95.0%`, `checkm_contamination <= 5.0%`, `1 <= contigs <= 500`, `4.5 Mb <= genome_length <= 6.8 Mb`). This reduced `6,912` candidate genomes to `6,816` (`96` failed).
  2. **Deterministic Representative Genome per BioSample:** Collapse multi-genome BioSamples (`8` collapsed, yielding `6,808` unique isolates) by preferring `Complete` > `WGS`, lowest `checkm_contamination`, highest `checkm_completeness`, fewest `contigs`, and lexicographically smallest `genome_id`.
  3. **Discordant Isolate Replicates (`CONFLICT`):** Exclude `(isolate_key, antibiotic)` pairs with disagreeing `R`/`S`/`I` calls (`3` total: `2` gentamicin, `1` meropenem) into `data/interim/m1_conflict_phenotypes.parquet`.
  4. **Biopython Sequence QC:** Validate downloaded `.fna.gz` files directly with `Bio.SeqIO` (`min_n50 >= 20,000`, `ambiguous_N_frac <= 0.02`, `54.0% <= GC% <= 60.0%`, `1 <= contigs <= 500`, `4.5–6.8 Mb`).

---

## ADR-008: Native Windows Architecture Decision (No Ubuntu/WSL2)
- **Date:** 2026-12-05
- **Status:** Accepted (M1)
- **Context:** `wsl -l -v` confirmed WSL2/Ubuntu is not installed on this Windows host.
- **Decision:** Execute the entire Project 01 pipeline **100% natively on Windows** (`Python 3.12.10`) without installing Ubuntu/WSL2.
  - **M2 Feature Extraction:** Use versioned CARD databases + native Windows BLAST+ / Python sequence feature extraction (known AMR genes/variants + sequence k-mers/unitigs) instead of Linux-only `ncbi-amrfinderplus`.
  - **M3 Clustering & Splitting:** Use 7-gene MLST + native Python k-mer/ANI similarity clustering instead of Linux-only `mash`/`PopPUNK` binaries.
- **Consequences:** All scripts remain cross-platform Python or native Windows executables; `environment.yml` is retained only as an optional Linux reference spec while `requirements.txt` governs the active Windows runtime.

---

## ADR-009: Deterministic Lineage-Stratified 2,000-Genome Cohort Cap in M1
- **Date:** 2026-12-05
- **Status:** Accepted (M1)
- **Context:** Full-cohort phenotype curation retained `6,808` QC-passing representative genomes (`22,719` clean binary R/S isolate-drug pairs). Because BV-BRC `genome_sequence` streams uncompressed ~5.5 MB FASTAs over HTTP (~1.25 MB/s) and FTPS data ports are blocked, downloading all `6,808` genomes requires ~8.5 hours.
- **Decision:** Preserve the full `6,808`-genome phenotype curation and attrition audit (`data/interim/m1_phenotype_attrition.json` and `data/interim/m1_phenotypes_full_pre_cap.parquet`), and apply a deterministic proportional **lineage-stratified subsampling cap** (`max_genomes: 2000`, `stratify_by: ["mlst"]`, `random_seed: 42`) using Hamilton largest-remainder allocation prior to assembly download and Biopython sequence QC.
- **Rationale:** Preserves population-structure proportions across `K. pneumoniae` sequence types (`ST258`, `ST307`, `ST15`, `ST11`, `ST147`, and rare STs) without `genome_id` submission-order bias while keeping ~1,200–1,800 clean isolates per drug (well above M0 acceptance thresholds of `>= 500` total and `>= 100` minority class).


---

## ADR-010: Pinned CARD Reference Database & Native Windows NCBI BLAST+ Versions
- **Date:** 2026-12-06
- **Status:** Accepted (M2)
- **Decision:** Pin **CARD `4.0.2`** (`https://card.mcmaster.ca/latest/data`, `card-data.tar.bz2`, `sha256:94b89501fc26daafbe65e4151c17a8b007dc1272c4f8201737e44e44cdd4c065`) and native Windows **NCBI BLAST+ `2.17.0+`** (`ncbi-blast-2.17.0+-x64-win64.tar.gz`, `sha256:ccde8788641e8f4137536aaadedfeac2f3599dbbc6166e701b5d89d19fa79038`) in `configs/m2_features.yaml`. Exclude `tools/` and `data/external/` from Git via `.gitignore`.
- **Note:** On Windows, `makeblastdb.exe` requires unsandboxed execution (`BypassSandbox: true`) due to NCBI C++ directory ACL checks, whereas `blastn.exe` runs cleanly inside the standard sandbox.

---

## ADR-011: Separation of Acquired Genes (`protein_homolog_model`) vs. Mutation-Verified Variants (`protein_variant_model`)
- **Date:** 2026-12-06
- **Status:** Accepted (M2)
- **Rationale:** Chromosomal targets in `protein_variant_model` (e.g., *gyrA*, *parC*, *ramR*, *acrR*) are present in virtually all *K. pneumoniae* isolates regardless of susceptibility; raw `>=90%` `blastn` homology alone cannot separate wild-type (susceptible) alleles from resistant point mutants.
- **Decision:**
  1. Build primary acquired-gene binary features (`168` `homolog__*` columns) from CARD `protein_homolog_model` (`pident >= 90%`, `subject_cov >= 80%`, `evalue <= 1e-10`, `bitscore >= 100`, non-overlapping contig locus resolution with 50% overlap threshold).
  2. Query `protein_variant_model` separately (`pident >= 85%`, `subject_cov >= 80%`) and **emit `variant__*` features ONLY when codon-level translation of the BLAST alignment confirms both the wild-type reference amino acid and the exact resistance-conferring mutant amino acid** from CARD `snps.txt` (`9` verified SNP features retained at prevalence `>= 5`, including `Sent_gyrA_FLO` `D87N`/`S83F`/`D87Y` and `Kpne_ramR` `A19V`).
  3. Apply an unsupervised prevalence filter (`>= 5` of `2,000` genomes) without inspecting phenotype labels.

---

## ADR-012: Canonical DNA `k=6` Relative-Frequency Representation
- **Date:** 2026-12-06
- **Status:** Accepted (M2)
- **Decision:** Extract canonical (reverse-complement-collapsed) `k=6` DNA k-mer relative frequencies (`2,080` features, `float32`, skipping ambiguous `N` windows and crossing no contig boundaries) in native Python/NumPy with document-frequency bounds `[0.01, 1.00]`, retaining all `2,080` features aligned 1-to-1 to `curated_genomes_qc.parquet`.
- **Rationale:** Canonical 6-mers avoid strand orientation artifacts, capture genome-wide compositional and core/accessory sequence variation cleanly on native Windows without external C++ k-mer counters, and keep dimensionality compact (`2,000 x 2,080`) for M3 linear/tree modeling and SHAP attribution.


---

## ADR-013: Native Python `k=21` MinHash Average-Linkage Clustering & `D <= 0.001` Calibration
- **Date:** 2026-12-06
- **Status:** Accepted (M3)
- **Context:**
  1. Pre-flight diagnostics on `features_kmers.parquet` (`k=6`) showed nearest-neighbor cosine similarity saturated between `0.999915` and `1.000000`, unsuitable for separating clonal complexes.
  2. Initial single-linkage connected components (`task-388`) on `k=21` MinHash distances (`D in [0.002, 0.010]`) triggered the `25%` (`500`-genome) giant-component guardrail across every threshold (`30.55%` at `D=0.002` up to `97.0%` at `D=0.010`) because single-linkage chains distinct clonal complexes across sparse recombinant bridge genomes.
- **Decision:** Compute `k=21`, `sketch_size=1000` canonical MinHash sketches natively via SplitMix64 (`src/m3_sketch_worker.py`), cluster using **average-linkage hierarchical clustering** (`scipy.cluster.hierarchy.linkage(..., method="average")`) on the `2,000 x 2,000` pairwise Mash distance matrix, and unite shared non-missing `mlst_st` labels with sequence clusters via Union-Find.
- **Calibration Outcome:** Sweeping `D in [0.001, 0.002, 0.003, 0.004, 0.005]` identified `D <= 0.001` as the threshold satisfying the `<=25%` giant-component guardrail (`1,158` sequence clusters, `389` lineage groups, largest group `LG_0072 = 341` genomes = `17.05%`, `ST258`–`ST512` united, `5/23` missing-MLST genomes merged into multi-genome lineages).

---

## ADR-014: Pre-Registered `lineage_grouped` vs. `random_baseline_split` Partitions
- **Date:** 2026-12-06
- **Status:** Accepted (M3)
- **Decision:** Freeze deterministic `80/20` outer splits + 5-fold inner CV (`random_state=42`) in `data/processed/dataset_splits.parquet` for all 4 drugs:
  - **`lineage_grouped` (Primary):** `StratifiedGroupKFold` grouped by `lineage_group_id`, selecting the outer fold balancing 20% size and overall resistance prevalence, plus 5-fold `StratifiedGroupKFold` inside `train_cv`. Audited to `0` shared `genome_id`, `isolate_key`, `biosample_accession`, `mlst_st`, `sequence_cluster_id`, and `lineage_group_id` (`0.0%` test isolates in seen MLSTs; `0` CV fold group overlaps).
  - **`random_baseline_split` (Comparison):** `StratifiedShuffleSplit` + 5-fold `StratifiedKFold`, retained strictly to quantify clonal-leakage inflation (`80.5%`–`86.7%` of test isolates belong to MLSTs already present in training).

---

## ADR-015: Baseline Evaluation Protocol & Held-Out Test Integrity
- **Date:** 2026-12-06
- **Status:** Accepted (M3)
- **Decision:** Evaluate `DummyClassifier(most_frequent)` and L2-regularized `LogisticRegression` (`C in [0.01, 0.1, 1.0, 10.0]`, `class_weight in [None, "balanced"]`) on `features_amr_genes.parquet` (`177` features), selecting hyperparameters strictly via inner CV `roc_auc` on `train_cv` without touching `test`. Report Macro-F1, Balanced Accuracy, MCC, AUROC, AUPRC, Brier Score, per-class Precision/Recall, and confusion matrices.


---

## ADR-016: Leakage-Free Inner-Fold Scaling & Equal 8-Candidate Model Tuning Budget
- **Date:** 2026-12-07
- **Status:** Accepted (M4)
- **Decision:**
  1. Fit `StandardScaler` on continuous `kmer_*` columns strictly inside each inner `StratifiedGroupKFold` training fold (via `sklearn.compose.ColumnTransformer` + `Pipeline`), leaving binary `0/1` `amr_genes` columns unscaled (`remainder="passthrough"`). Tree models (`RandomForestClassifier`, `XGBClassifier`) receive raw scale-invariant features so M5 `TreeExplainer` attributions remain directly interpretable in biological units.
  2. Enforce an equal **8-candidate hyperparameter tuning budget** per model family (`logreg_l2`, `random_forest`, `xgboost`) optimized strictly on inner-CV `roc_auc` across `train_cv` (`xgboost` class-balance ratio `scale_pos_weight = n_neg / n_pos` computed per inner fold).

---

## ADR-017: XGBoost `3.4.1` Selection & Persisted `.joblib` Pipelines for M5 Explainability
- **Date:** 2026-12-07
- **Status:** Accepted (M4)
- **Decision:** Install and pin `xgboost==3.4.1` and `joblib==1.6.0` in `requirements.txt`, persist all `36` fitted `lineage_grouped` pipelines to `models/m4/` (gitignored via `.gitignore`), and use `xgboost` alongside `logreg_l2` and `random_forest` in M4.
- **Key M4 Empirical Finding:** Curated `amr_genes` (`177` features) achieved the highest inner-CV AUROC on all 4 antibiotics (`ceftriaxone`: `random_forest` `0.9713` CV / `0.9972` test AUROC; `ciprofloxacin`: `logreg_l2` `0.9222` CV / `0.9849` test AUROC; `gentamicin`: `random_forest` `0.9006` CV / `0.8976` test AUROC; `meropenem`: `xgboost` `0.9391` CV / `0.9427` test AUROC), whereas tree models on `kmers_6` and `combined` suffered severe cross-lineage MCC collapse (`-0.18` to `-0.29` MCC on `combined` XGBoost under `lineage_grouped` vs. `random_baseline_split`), demonstrating clonal-background memorization by high-dimensional tree splits.


---

## ADR-018: Held-Out SHAP Explainability & Feature-Order Integrity
- **Date:** 2026-12-07
- **Status:** Accepted (M5)
- **Decision:** Pin `shap==0.54.1` in `requirements.txt` and compute held-out test attributions via `shap.TreeExplainer` (for `RandomForestClassifier` / `XGBClassifier`) and `shap.LinearExplainer` (for `LogisticRegression`, explicitly applying inverse column permutation `inv_perm` when `ColumnTransformer` reorders scaled `kmer_*` features ahead of `remainder="passthrough"`).
- **Validation:** Verified SHAP shape and exact additivity (`base_value + sum(shap) == logit / predict_proba`) across all 3 model families in `tests/test_m5_interpretation.py`.

---

## ADR-019: Stratified Bootstrap Uncertainty, Calibration & Error-Analysis Protocol
- **Date:** 2026-12-07
- **Status:** Accepted (M5)
- **Decision:** Quantify held-out test uncertainty with `1,000` class-stratified bootstrap resamples (`random_state=42`) for MCC, AUROC, AUPRC, Macro-F1, Balanced Accuracy, and Brier Score; evaluate calibration with 10-bin reliability diagrams and ECE; diagnose errors across `lineage_group_id`, `testing_standard_std`, and assembly contigs/N50; and score strictly unseen-lineage `Intermediate` (`I`) isolates (`n=18` total) descriptively without altering binary classifiers.
