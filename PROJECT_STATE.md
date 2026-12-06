# Project State Tracker

**Project:** Project 01 — Lineage-Aware and Explainable ML for Genomic Prediction of Antimicrobial Resistance  
**Last Updated (UTC):** 2026-12-06T20:06:19Z  
**Active Milestone:** M5 — Explainability, Calibration & Error Analysis (**COMPLETE — Project Complete**)  
**Execution Architecture:** 100% Native Windows Python 3.12 (`ADR-008`)

## Milestone Gate Status
| Milestone | Scope | Status | Gate Outcome |
| --- | --- | --- | --- |
| **M0** | Repository skeleton, pinned environment, BV-BRC measured-AST feasibility audit, learning & governance docs | **COMPLETE** | **PASS** (4/4 drugs pass; 9,218 AST genomes; 97.96% BioSample coverage) |
| **M1** | Phenotype curation, `OTHER_OR_MISSING` audit, metadata QC, 2,000-genome MLST-stratified `.fna.gz` acquisition & Biopython QC, data dictionary | **COMPLETE** | **PASS** (`2,000/2,000` assemblies downloaded & Biopython QC-passed; `6,678` binary isolate-drug pairs) |
| **M2** | CARD `4.0.2` + Windows BLAST+ `2.17.0+` setup, homolog + SNP-verified variant AMR features, canonical `k=6` k-mers | **COMPLETE** | **PASS** (`2,000 x 177` AMR matrix + `2,000 x 2,080` k-mer matrix; 100% aligned, 0 NaNs) |
| **M3** | `k=21` MinHash average-linkage clustering, zero-leakage `lineage_grouped` vs. random splits, Dummy & L2 LogReg baselines | **COMPLETE** | **PASS** (`389` lineage groups, largest `17.05% <= 25%`; `0` leakage on all 4 drugs) |
| **M4** | `4` drugs × `3` representations (`amr_genes`, `kmers_6`, `combined`) × `3` model families (`logreg_l2`, `random_forest`, `xgboost`) + random-split gap check | **COMPLETE** | **PASS** (`48` total tuned runs logged; `36` saved `.joblib` pipelines; `amr_genes` wins all 4 drugs) |
| **M5** | SHAP explainability (`shap==0.54.1`), causal recovery audit, 1,000-bootstrap 95% CIs, calibration, error diagnosis & final chronicle | **COMPLETE** | **PASS** (All 4 figures, `m5_interpretation_report.md`, `research_report.md`, `presentation_outline.md`, and `COMPLETE_PROJECT_GUIDE.md` verified) |
