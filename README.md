# Project 01: Lineage-Aware and Explainable Machine Learning for Genomic Prediction of Antimicrobial Resistance

## Overview
A reproducible, leakage-resistant computational biology and machine learning pipeline predicting antimicrobial resistance (AMR) phenotypes from *Klebsiella pneumoniae* (`Taxon ID 573`) whole-genome assemblies across four clinically critical agents (`ceftriaxone`, `ciprofloxacin`, `gentamicin`, `meropenem`). Built **100% natively on Windows** (`Python 3.12.10`, `CARD 4.0.2`, `NCBI BLAST+ 2.17.0+`).

## Key Findings
1. **Strict Provenance Matters:** Out of `288,191` raw BV-BRC `genome_amr` records, **`87.10%` (`251,017`) were computational predictions** and `8,737` were uninterpreted MICs; filtering strictly to explicit laboratory-measured ASTs and Biopython-verified assemblies yielded `2,000` curated genomes (`6,678` clean binary `R/S` pairs).
2. **Lineage-Grouped Validation Eliminates Clonal Leakage:** Average-linkage clustering on `k=21` MinHash distances (`D <= 0.001`) united with MLST produced `389` lineage groups (`0.0%` seen MLSTs in test vs. `80.5%–86.7%` under random splits).
3. **Curated Mechanistic Features Outperform Unfiltered k-mers Out-of-Lineage:** `CARD` homolog + codon-verified SNP features (`177`) beat canonical `6`-mers (`2,080`) and `combined` (`2,257`) across all 4 drugs (`ceftriaxone` AUROC `0.9972`, `ciprofloxacin` `0.9849`, `meropenem` `0.9427`, `gentamicin` `0.8976`), whereas `combined | xgboost` lost `-0.2944` MCC on ciprofloxacin (`89.09%` SHAP mass on clonal `6`-mers).

## Repository Structure
- `configs/` — Pinned YAML configurations (`m0_feasibility.yaml` through `m5_interpretation.yaml`)
- `src/` — Reproducible pipeline scripts (`m0` through `m5`)
- `tests/` — Unit and integration test suite (`pytest`)
- `data/` — Data dictionary (`data/DATA_DICTIONARY.md`) and provenance-tracked tables (large raw assemblies/external DBs gitignored)
- `reports/` — Milestone reports, figures (`reports/figures/`), [research_report.md](file:///C:/Users/amank/Downloads/Project1/reports/research_report.md), and [presentation_outline.md](file:///C:/Users/amank/Downloads/Project1/reports/presentation_outline.md)

## Quickstart & Verification
```powershell
pip install -r requirements.txt
python -m pytest -v
```
- Reproduce downstream modeling/explainability from curated processed tables:
  ```powershell
  python -m src.m3_build_splits --config configs/m3_splits_baselines.yaml
  python -m src.m3_train_baselines --config configs/m3_splits_baselines.yaml
  python -m src.m4_model_comparison --config configs/m4_model_comparison.yaml
  python -m src.m5_explainability_and_calibration --config configs/m5_interpretation.yaml
  ```
