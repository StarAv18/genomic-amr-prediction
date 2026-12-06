# Project 01 Research Report: Lineage-Aware and Explainable Machine Learning for Genomic Prediction of Antimicrobial Resistance in *Klebsiella pneumoniae*

**Status:** Complete (Milestones M0–M5 Passed)  
**Target Pathogen:** *Klebsiella pneumoniae* (NCBI Taxon ID `573`)  
**Antimicrobial Panel:** Ceftriaxone, Ciprofloxacin, Gentamicin, Meropenem  
**Execution Platform:** 100% Native Windows (`Python 3.12.10`, `CARD 4.0.2`, `NCBI BLAST+ 2.17.0+`)

---

## Executive Summary
Across `288,191` raw BV-BRC `genome_amr` records for *Klebsiella pneumoniae*, strict provenance auditing revealed that **`87.10%` (`251,017`) were computational predictions** rather than wet-lab measurements. Filtering strictly to `Laboratory Method` records (`32,623`), excluding `8,737` uninterpreted MIC-only entries without breakpoint inference, enforcing CheckM/Biopython assembly QC, and applying deterministic BioSample deduplication + MLST-stratified sampling yielded **`2,000` QC-verified genomes** (`6,678` binary `R`/`S` isolate-drug pairs across 4 drugs).

Using native Python `k=21` MinHash average-linkage clustering (`D <= 0.001`) united with MLST (`389` lineage groups; largest `17.05% <= 25%`), we enforced zero-leakage `lineage_grouped` splits (`0.0%` test isolates from seen MLSTs vs. `80.5%–86.7%` under `random_baseline_split`) and benchmarked `3` feature representations × `3` model families (`48` experiments). Curated **CARD `amr_genes` (`177` features)** outperformed both `kmers_6` (`2,080`) and `combined` (`2,257`) across all 4 drugs (`ceftriaxone` AUROC `0.9972`, MCC `0.9133`; `ciprofloxacin` AUROC `0.9849`, MCC `0.9283`; `meropenem` AUROC `0.9427`, MCC `0.7766`; `gentamicin` AUROC `0.8976`, MCC `0.6292`). Held-out SHAP audits confirmed that clean `amr_genes` models recovered canonical resistance mechanisms (`blaCTX-M-15`, `gyrA D87N`, `AAC(3)-IIe`, `blaKPC-2`/`blaKPC-3`/`blaNDM-1`/`blaOXA-48`), whereas `combined | xgboost` placed **`89.09%`** of attribution mass on anonymous `6`-mers and collapsed by `-0.2944` MCC on unseen ciprofloxacin lineages.

---

## 1. Research Questions & Study Protocol
1. **RQ1 (Out-of-Lineage Generalization Gap):** How severely do random isolate splits inflate genomic AMR prediction metrics compared with zero-leakage lineage-grouped evaluations?
2. **RQ2 (Feature Representation & Model Family Trade-offs):** Do curated mechanistic determinants (`CARD` homologs + codon-verified SNPs) generalize better across unseen lineages than genome-wide canonical `6`-mers or combined representations?
3. **RQ3 (Explainability & Failure Diagnosis):** Under unseen-lineage testing, do SHAP attributions recover established resistance mechanisms or exploit clonal-background proxies, and what biological/testing-standard factors explain remaining prediction errors?

- **Ground-Truth Label Rule:** Strictly `evidence == "Laboratory Method"` with explicit categorical `R`/`S` interpretations (`Intermediate` excluded from primary binary training and preserved separately; `CONFLICT` replicates excluded).

---

## 2. Milestone 0 & 1: Data Feasibility, Provenance Curation & Assembly QC
- **Raw vs. Measured Provenance (`M0`):** Of `288,191` raw `genome_amr` records, `251,017` (`87.10%`) were `Computational Method` predictions and `4,551` lacked evidence tags; `32,623` (`11.32%`) were `Laboratory Method` measurements across `9,218` genomes (`97.96%` `biosample_accession` coverage).
- **Curation Attrition Funnel (`M1`):**
  - `32,623` `Laboratory Method` -> `23,886` explicit `R`/`S`/`I` (`8,737` `OTHER_OR_MISSING` rows—100% quantitative MICs lacking categorical labels—excluded without breakpoint inference per `ADR-006`).
  - `6,912` candidate genomes -> `6,816` passing metadata QC (`96` failed: `1` `Deprecated`, `22` CheckM completeness `<95%`, `53` contamination `>5%`, `64` contigs `>500`, `27` out-of-range length) -> `6,808` BioSample-deduplicated isolates (`22,719` binary pairs, `662` `I` pairs, `3` conflicts).
  - Deterministic proportional MLST-stratified cap (`max_genomes=2000`, `seed=42`; `388/805` MLST strata) -> `2,000/2,000` `.fna.gz` downloads succeeded and `2,000/2,000` passed Biopython sequence QC (median length `5.55 Mb`, median contigs `91`, median N50 `229 kb`, median GC `57.19%`), yielding **`6,678` binary pairs**:
    - `ceftriaxone`: `1,238` (`79.48% R`; `25 I` separate)
    - `ciprofloxacin`: `1,772` (`71.67% R`; `52 I` separate)
    - `gentamicin`: `1,898` (`40.67% R`; `69 I` separate)
    - `meropenem`: `1,770` (`46.21% R`; `65 I` separate)
- *Full reports:* [m0_feasibility_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m0_feasibility_report.md), [m1_curation_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m1_curation_report.md).

---

## 3. Milestone 2: Genomic Feature Engineering (`CARD 4.0.2` + `BLAST+ 2.17.0+` + Canonical `6`-mers)
- **`features_amr_genes.parquet` (`2,000 x 177` features; `88.02%` sparsity; `0` NaNs):**
  - Acquired genes (`168` `homolog__*` features from CARD `protein_homolog_model`; `pident >= 90%`, `subject_cov >= 80%`, `evalue <= 1e-10`, greedy locus deduplication).
  - Point mutations (`9` `variant__*` features from `protein_variant_model` verified at the codon level against CARD `snps.txt`, recovering *gyrA* `D87N` [`17.6%`], `S83F` [`10.3%`], `D87Y` [`0.8%`], `Kpne_ramR` `A19V` [`6.2%`], and `Kpne_acrR` variants).
- **`features_kmers.parquet` (`2,000 x 2,080` features; `float32`; `0` NaNs):**
  - Reverse-complement-collapsed canonical DNA `6`-mer relative frequencies (`df` in `[0.01, 1.00]`).
- *Full report:* [m2_features_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m2_features_report.md).

---

## 4. Milestone 3: Lineage Clustering, Zero-Leakage Splits & Baselines
- **Sequence Clustering:** `k=6` cosine similarity saturated at `0.999915–1.000000`, and single-linkage `k=21` MinHash merged `30.55%–97.0%` of genomes via recombinant bridges. Switching to **average-linkage hierarchical clustering** on `k=21`, `s=1000` MinHash Mash distances at `D <= 0.001` united with shared `mlst_st` yielded `1,158` sequence clusters and `389` lineage groups (largest `LG_0072 = 341` = `17.05% <= 25%`, uniting `ST258`–`ST512`).
- **Leakage Audit:** All 4 `lineage_grouped` splits passed with `0` shared `genome_id`, `isolate_key`, `biosample_accession`, `mlst_st`, `sequence_cluster_id`, and `lineage_group_id` (`0.0%` seen MLSTs in test vs. `80.5%–86.7%` under `random_baseline_split`).
- *Full report:* [m3_baselines_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m3_baselines_report.md).

---

## 5. Milestone 4: Multi-Representation & Model Family Comparison
Across `36` `lineage_grouped` + `12` `random_baseline_split` experiments (`8`-candidate inner `StratifiedGroupKFold` CV tuning budget, `StandardScaler` fit inside folds only):

| Antibiotic | CV-Selected Best (`lineage_grouped`) | CV AUROC | MCC (95% Bootstrap CI) | AUROC (95% CI) | AUPRC (95% CI) | Brier | ECE |
| --- | --- | ---: | --- | --- | --- | ---: | ---: |
| `ceftriaxone` | `amr_genes / random_forest` | 0.9713 | **0.9133** (0.8488–0.9638) | 0.9972 (0.9926–0.9996) | 0.9993 (0.9983–0.9999) | 0.0210 | 0.0502 |
| `ciprofloxacin` | `amr_genes / logreg_l2` | 0.9222 | **0.9283** (0.8845–0.9714) | 0.9849 (0.9664–0.9974) | 0.9918 (0.9810–0.9989) | 0.0478 | 0.1389 |
| `gentamicin` | `amr_genes / random_forest` | 0.9006 | **0.6292** (0.5498–0.7167) | 0.8976 (0.8646–0.9297) | 0.8159 (0.7540–0.8783) | 0.1315 | 0.0922 |
| `meropenem` | `amr_genes / xgboost` | 0.9391 | **0.7766** (0.7135–0.8373) | 0.9427 (0.9151–0.9667) | 0.9261 (0.8798–0.9642) | 0.0882 | 0.0687 |

- Note: On `ceftriaxone` and `gentamicin`, `amr_genes / xgboost` achieved slightly higher held-out MCC (`0.9632` and `0.6486`, respectively), while `random_forest` was selected strictly via inner-CV AUROC to preserve held-out test integrity.
- **Clonal Confounding in Tree Models:** Adding `2,080` 6-mers (`combined | xgboost`) caused severe out-of-lineage degradation relative to `random_baseline_split`: `-0.2944` MCC on ciprofloxacin (`0.8488 -> 0.5544`), `-0.2149` on gentamicin (`0.8086 -> 0.5937`), and `-0.1813` on meropenem (`0.8638 -> 0.6825`).
- *Full report & figures:* [m4_model_comparison_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m4_model_comparison_report.md), [m4_mcc_auprc_comparison.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_mcc_auprc_comparison.png), [m4_lineage_vs_random_gap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_lineage_vs_random_gap.png).

---

## 6. Milestone 5: SHAP Explainability, Calibration & Error Analysis
1. **Causal Mechanism Recovery (`m5_shap_top_features.png`):**
   - **Ceftriaxone:** `#1 CTX-M-15` (`29.62%` of SHAP mass), `#4 KPC-2` (`5.19%`).
   - **Ciprofloxacin:** `#1 Sent_gyrA_FLO__D87N` (`10.10%` of SHAP mass), `#2 AAC(6')-Ib10` (`6.89%`, *aac(6')-Ib-cr* family), `#9 QnrB17` (`3.0%`).
   - **Gentamicin:** `#1 AAC(3)-IIe` (`17.66%`), `#4 AAC(3)-IId` (`5.13%`), `#6 aadA` (`4.56%`).
   - **Meropenem:** `#1 KPC-2` (`17.77%`), `#2 KPC-3` (`10.46%`), `#3 NDM-1` (`9.18%`), `#5 OXA-232` (`5.23%`), `#7 OXA-48` (`4.88%`).
   - *Association vs. Causation Note:* Co-localized multidrug-resistance plasmid markers (`dfrA14`, `sul1`, `aadA2`) also receive positive SHAP attribution because they travel on the same conjugative plasmids as ESBLs/carbapenemases, and `FosA6` carries a negative (`Susceptible`) SHAP correlation on meropenem due to lineage-level chromosomal co-variation.
2. **Clonal Confounding Proof (`m5_kmer_confounding_shap.png`):**
   - On `ciprofloxacin`, `amr_genes | logreg_l2` placed `100%` attribution on CARD determinants (`MCC = 0.9283`), whereas `combined | xgboost` placed **`89.09%`** of mean |SHAP| mass on anonymous `6`-mers (`8/12` top drivers) and collapsed to `MCC = 0.5544`.
3. **Lineage, Standard & Assembly-QC Error Diagnosis:**
   - **Meropenem (`11.40%` error; `33 FN / 7 FP`):** `30/40` errors concentrated in unseen test lineage `LG_0006` (`ST147`, `25 FN / 5 FP`), where median N50 of `FN` assemblies (`345.2 kb`) exceeded `Correct` assemblies (`254.1 kb`)—ruling out fragmentation and pointing to unmodeled *ompK35*/*ompK36* porin disruptions and gene-expression mechanisms. Missing-standard isolates had `16.00%` error vs. `6.25%` (`EUCAST`) and `11.73%` (`CLSI`).
   - **Gentamicin (`17.96%` error; `34 FP / 33 FN`):** `57/67` errors occurred in `LG_0006` (`ST147`, `27.40%` error), reflecting substrate-specificity differences among aminoglycoside-modifying enzymes (*AAC(6')-Ib* vs. *AAC(3)-II*) near clinical MIC breakpoints.
4. **Calibration & `Intermediate` Scoring (`m5_calibration_curves.png`, `m5_intermediate_probabilities.png`):**
   - `ceftriaxone` (`ECE=0.0502`), `meropenem` (`ECE=0.0687`), and `gentamicin` (`ECE=0.0922`) were reasonably calibrated, whereas balanced-weighted `ciprofloxacin` (`ECE=0.1389`) showed S-shaped under-confidence in middle bins.
   - Across strictly unseen-lineage `Intermediate` (`I`) isolates (`n=18` total), median predicted $P(R)$ lay between `S` and `R` (e.g., `meropenem`: `S=0.082` [`n=190`], `I=0.567` [`n=8`], `R=0.847` [`n=161`]), though small `I` counts preclude statistical inference.
- *Full report:* [m5_interpretation_report.md](file:///C:/Users/amank/Downloads/Project1/reports/m5_interpretation_report.md).

---

## 7. Clinical Limitations & Future Work
1. **Binary S/R Simplification & Breakpoint Heterogeneity:** Combining `CLSI` and `EUCAST` labels across multi-year BV-BRC submissions and excluding `8,737` uninterpreted MIC-only rows limits direct clinical deployment; future work should model quantitative MICs directly (ordinal/interval regression).
2. **Short-Read Draft Contig Breaks & Porin/Regulatory Loss:** `blastn` on `protein_homolog_model` misses plasmid copy number, promoter strength, and loss-of-function porin frameshifts (*ompK35/36* in `ST147` meropenem FN cases). Integrating structural variant / protein-truncation callers and plasmid replicon typing is a high-value extension.
3. **Retrospective Public-Repository Sampling Bias:** Public BV-BRC *K. pneumoniae* cohorts over-represent resistant hospital outbreaks (`79.5%` ceftriaxone resistance); prospective clinical deployment requires site-specific probability recalibration and decision-curve evaluation.
