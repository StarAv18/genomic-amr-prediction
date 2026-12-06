# Project Handoff: Project 01 Complete (M0–M5)

**Current State:** All milestones (**M0–M5**) are **COMPLETE** and **PASSED**. Personal learning files (`learning/` and `reports/COMPLETE_PROJECT_GUIDE.md`) are excluded from Git via `.gitignore` and retained on local disk only.

---

## 1. Final Deliverables Index
- **Reports & Presentation:**
  - [reports/research_report.md](file:///C:/Users/amank/Downloads/Project1/reports/research_report.md) — Publication-style full project report
  - [reports/presentation_outline.md](file:///C:/Users/amank/Downloads/Project1/reports/presentation_outline.md) — 5–10 minute slide-by-slide talk script
  - Milestone reports: `m0_feasibility_report.md`, `m1_curation_report.md`, `m2_features_report.md`, `m3_baselines_report.md`, `m5_interpretation_report.md`
  - Local-only personal reading docs (gitignored): `learning/LEARNING_NOTEBOOK.md`, `learning/glossary.md`, `reports/COMPLETE_PROJECT_GUIDE.md`
- **Figures (`reports/figures/`):**
  - `m4_mcc_auprc_comparison.png`, `m4_lineage_vs_random_gap.png`
  - `m5_shap_top_features.png`, `m5_kmer_confounding_shap.png`, `m5_calibration_curves.png`, `m5_intermediate_probabilities.png`
- **Tests (`pytest`):** `tests/test_m0_feasibility_audit.py`, `tests/test_m1_curation.py`, `tests/test_m2_features.py`, `tests/test_m3_splits_baselines.py`, `tests/test_m4_model_comparison.py`, `tests/test_m5_interpretation.py`

## 2. Full Verification Commands
```powershell
python -m pytest -v
python -m src.m5_explainability_and_calibration --config configs/m5_interpretation.yaml
```
