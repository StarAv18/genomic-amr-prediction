# Presentation Outline (5–10 Minute Research Talk)

**Title:** Lineage-Aware and Explainable Machine Learning for Genomic Prediction of Antimicrobial Resistance in *Klebsiella pneumoniae*  
**Duration:** ~8 minutes (7 slides)

---

### Slide 1 — Motivation & The Two Traps in Genomic AMR ML (1 min)
- **Clinical Stakes:** *Klebsiella pneumoniae* (WHO critical-priority pathogen) exhibits multidrug resistance across beta-lactams, fluoroquinolones, and aminoglycosides.
- **Two Silent Failures in Naive ML:**
  1. **Label Circularity:** In BV-BRC, **`87.10%` (`251,017 / 288,191`)** of raw `genome_amr` rows are `Computational Method` predictions rather than wet-lab ASTs.
  2. **Clonal Leakage:** Under random isolate splits, **`80.5%–86.7%`** of test isolates belong to MLST sequence types already seen in training—rewarding lineage memorization over causal resistance genetics.

### Slide 2 — Rigorous Provenance Curation & QC Funnel (1 min)
- **Visual:** Attrition funnel from `m1_curation_report.md`.
- **Key Numbers:** `288,191` raw -> `32,623` `Laboratory Method` -> excluded `8,737` MIC-only `OTHER_OR_MISSING` rows without breakpoint guessing -> `6,808` QC-passed BioSample-deduplicated isolates -> deterministic proportional MLST-stratified **`2,000` genomes** (`2,000/2,000` Biopython sequence QC pass; `6,678` binary `R/S` pairs across 4 drugs).

### Slide 3 — Mechanistic vs. Agnostic Feature Representations (1 min)
- **Setup (Native Windows, Zero Label Leakage):**
  - **`amr_genes` (`177` features):** `CARD 4.0.2` + `BLAST+ 2.17.0+` separating `168` acquired `protein_homolog_model` genes from **`9` codon-verified chromosomal SNPs** (`gyrA` `D87N` [17.6%], `S83F` [10.3%], `ramR` `A19V` [6.2%]).
  - **`kmers_6` (`2,080` features):** Reverse-complement-collapsed canonical DNA 6-mer frequencies.

### Slide 4 — Lineage Clustering & Leakage Audit (1.5 min)
- **Engineering Lesson:** `k=6` cosine similarity saturated (`0.9999+`), and single-linkage `k=21` MinHash chained `30.5%–97.0%` of genomes via recombinant bridges.
- **Solution:** Average-linkage hierarchical clustering on `k=21` (`s=1000`) MinHash Mash distances (`D <= 0.001`) + MLST Union-Find -> **`389` lineage groups** (largest `LG_0072 = 341` = `17.05% <= 25%`, uniting `ST258`–`ST512`).
- **Audit Result:** **`0`** shared BioSamples, MLSTs, sequence clusters, or lineage groups across all 4 `lineage_grouped` splits (`0.0%` seen MLSTs in test).

### Slide 5 — Multi-Representation & Model Family Results (1.5 min)
- **Visuals:** [m4_mcc_auprc_comparison.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_mcc_auprc_comparison.png) & [m4_lineage_vs_random_gap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_lineage_vs_random_gap.png).
- **Headline Finding:** Curated `amr_genes` won on all 4 drugs under `lineage_grouped` splits:
  - `ceftriaxone`: AUROC `0.9972`, MCC `0.9133` (`xgboost` `0.9632` MCC)
  - `ciprofloxacin`: AUROC `0.9849`, MCC `0.9283`
  - `meropenem`: AUROC `0.9427`, MCC `0.7766`
  - `gentamicin`: AUROC `0.8976`, MCC `0.6292`
- **Tree Overfitting on k-mers:** `combined | xgboost` dropped **`-0.2944` MCC** on ciprofloxacin (`0.8488` random -> `0.5544` lineage-grouped), `-0.2149` on gentamicin, and `-0.1813` on meropenem.

### Slide 6 — SHAP Explainability: Causal Recovery vs. Clonal Proxies (1.5 min)
- **Visuals:** [m5_shap_top_features.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_shap_top_features.png) & [m5_kmer_confounding_shap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_kmer_confounding_shap.png).
- **Clean Models Recover Biology:** Top drivers are `CTX-M-15` (ceftriaxone, `29.6%`), `gyrA D87N` (ciprofloxacin, `10.1%`), `AAC(3)-IIe` (gentamicin, `17.7%`), and `KPC-2`/`KPC-3`/`NDM-1`/`OXA-232`/`OXA-48` (meropenem).
- **Confounded Model Exposed:** `combined | xgboost` placed **`89.09%`** of SHAP attribution mass on anonymous `6`-mers (`8/12` top features) instead of `gyrA`.

### Slide 7 — Calibration, Error Diagnosis & Clinical Takeaways (1 min)
- **Visuals:** [m5_calibration_curves.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_calibration_curves.png) & [m5_intermediate_probabilities.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_intermediate_probabilities.png).
- **Error Diagnosis:** Meropenem (`33 FN / 7 FP`) and gentamicin (`34 FP / 33 FN`) errors concentrate in held-out `ST147` (`LG_0006`) with intact assemblies (`N50 >= 254 kb`), pointing to unmodeled porin truncations (*ompK35/36*) and aminoglycoside substrate specificity rather than sequencing artifacts.
- **Takeaway:** Lineage-grouped validation + ontology-grounded features + SHAP auditing are mandatory before trusting genomic AMR classifiers in new clinical lineages.
