# Milestone 3 Report — Lineage Clustering, Leakage Audit & Baseline Models

**Generated (UTC):** 2026-12-06T15:31:28Z  
**Execution Architecture:** 100% Native Windows (`ADR-008`)  
**Feature Matrix:** `data/processed/features_amr_genes.parquet` (`177` CARD homolog + SNP-verified features)  

---

## 1. Whole-Genome Sequence Clustering & Threshold Calibration (`k=21` MinHash + MLST)
- **Genomes clustered:** `2,000` (`k=21`, `sketch_size=1000`)
- **Chosen Mash distance threshold:** `D <= 0.001` (giant-component cap `<= 500` = 25% of cohort)
- **Pure sequence clusters (`sequence_cluster_id`):** `1,158` (largest: `59`)
- **Connected lineage groups (`lineage_group_id`, uniting shared `mlst_st` + `D <= 0.001`):** `389` (largest: `341` = `17.05%` of cohort; singletons: `261`)
- **Missing-MLST rescue:** `5/23` missing-MLST genomes merged into multi-genome sequence clusters.

| Mash Threshold `D` | Sequence Clusters | Largest Seq Cluster | Lineage Groups | Largest Lineage Group (%) | Giant-Component Guard (`<=25%`) | `ST258`–`ST512` United |
| ---: | ---: | ---: | ---: | ---: | :---: | :---: |
| 0.0010 | 1,158 | 59 | 389 | 341 (17.05%) | PASS | Yes |
| 0.0020 | 888 | 167 | 381 | 610 (30.50%) | FAIL | Yes |
| 0.0030 | 701 | 238 | 372 | 632 (31.60%) | FAIL | Yes |
| 0.0040 | 555 | 247 | 354 | 667 (33.35%) | FAIL | Yes |
| 0.0050 | 442 | 344 | 327 | 671 (33.55%) | FAIL | Yes |

## 2. Split Leakage Audit (`lineage_grouped` vs. `random_baseline_split`)

| Antibiotic | Split Scheme | Train (R / S) | Test (R / S) | Shared BioSamples | Shared MLSTs | Shared Lineage Groups | Test Isolates in Seen MLSTs | Audit |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | :---: |
| ceftriaxone | `lineage_grouped` | 978 (775/203) | 260 (209/51) | 0 | 0 | 0 | 0.0% | PASS |
| ceftriaxone | `random_baseline_split` | 990 (787/203) | 248 (197/51) | 0 | 39 | 35 | 80.5% | LEAKAGE_DETECTED |
| ciprofloxacin | `lineage_grouped` | 1,438 (1036/402) | 334 (234/100) | 0 | 0 | 0 | 0.0% | PASS |
| ciprofloxacin | `random_baseline_split` | 1,417 (1016/401) | 355 (254/101) | 0 | 72 | 65 | 84.8% | LEAKAGE_DETECTED |
| gentamicin | `lineage_grouped` | 1,525 (619/906) | 373 (153/220) | 0 | 0 | 0 | 0.0% | PASS |
| gentamicin | `random_baseline_split` | 1,518 (617/901) | 380 (155/225) | 0 | 79 | 72 | 83.5% | LEAKAGE_DETECTED |
| meropenem | `lineage_grouped` | 1,419 (657/762) | 351 (161/190) | 0 | 0 | 0 | 0.0% | PASS |
| meropenem | `random_baseline_split` | 1,416 (654/762) | 354 (164/190) | 0 | 78 | 73 | 86.7% | LEAKAGE_DETECTED |

## 3. Held-Out Test Performance: L2 Logistic Regression vs. Dummy Baseline

| Antibiotic | Split Scheme | Model | Macro-F1 | Bal. Acc | MCC | AUROC | AUPRC | Brier | Prec/Rec (R) | Prec/Rec (S) | Confusion (TN/FP/FN/TP) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| ceftriaxone | `lineage_grouped` | Dummy (Most Freq) | 0.4456 | 0.5000 | 0.0000 | 0.5000 | 0.8038 | 0.1962 | 0.804/1.000 | 0.000/0.000 | 0/51/0/209 |
| ceftriaxone | `lineage_grouped` | LogReg L2 (C=1.0, cw=None) | 0.9693 | 0.9658 | 0.9386 | 0.9982 | 0.9996 | 0.0168 | 0.986/0.990 | 0.960/0.941 | 48/3/2/207 |
| ceftriaxone | `random_baseline_split` | Dummy (Most Freq) | 0.4427 | 0.5000 | 0.0000 | 0.5000 | 0.7944 | 0.2056 | 0.794/1.000 | 0.000/0.000 | 0/51/0/197 |
| ceftriaxone | `random_baseline_split` | LogReg L2 (C=1.0, cw=None) | 0.9392 | 0.9456 | 0.8786 | 0.9899 | 0.9975 | 0.0332 | 0.980/0.970 | 0.887/0.922 | 47/4/6/191 |
| ciprofloxacin | `lineage_grouped` | Dummy (Most Freq) | 0.4120 | 0.5000 | 0.0000 | 0.5000 | 0.7006 | 0.2994 | 0.701/1.000 | 0.000/0.000 | 0/100/0/234 |
| ciprofloxacin | `lineage_grouped` | LogReg L2 (C=0.1, cw=balanced) | 0.9509 | 0.9586 | 0.9026 | 0.9868 | 0.9933 | 0.0679 | 0.983/0.957 | 0.906/0.960 | 96/4/10/224 |
| ciprofloxacin | `random_baseline_split` | Dummy (Most Freq) | 0.4171 | 0.5000 | 0.0000 | 0.5000 | 0.7155 | 0.2845 | 0.716/1.000 | 0.000/0.000 | 0/101/0/254 |
| ciprofloxacin | `random_baseline_split` | LogReg L2 (C=1.0, cw=None) | 0.9078 | 0.8981 | 0.8170 | 0.9757 | 0.9906 | 0.0528 | 0.935/0.965 | 0.903/0.832 | 84/17/9/245 |
| gentamicin | `lineage_grouped` | Dummy (Most Freq) | 0.3710 | 0.5000 | 0.0000 | 0.5000 | 0.4102 | 0.4102 | 0.000/0.000 | 0.590/1.000 | 220/0/153/0 |
| gentamicin | `lineage_grouped` | LogReg L2 (C=1.0, cw=balanced) | 0.8039 | 0.8105 | 0.6125 | 0.8837 | 0.8151 | 0.1365 | 0.734/0.830 | 0.870/0.791 | 174/46/26/127 |
| gentamicin | `random_baseline_split` | Dummy (Most Freq) | 0.3719 | 0.5000 | 0.0000 | 0.5000 | 0.4079 | 0.4079 | 0.000/0.000 | 0.592/1.000 | 225/0/155/0 |
| gentamicin | `random_baseline_split` | LogReg L2 (C=1.0, cw=balanced) | 0.8794 | 0.8771 | 0.7592 | 0.9578 | 0.9305 | 0.0795 | 0.873/0.839 | 0.892/0.916 | 206/19/25/130 |
| meropenem | `lineage_grouped` | Dummy (Most Freq) | 0.3512 | 0.5000 | 0.0000 | 0.5000 | 0.4587 | 0.4587 | 0.000/0.000 | 0.541/1.000 | 190/0/161/0 |
| meropenem | `lineage_grouped` | LogReg L2 (C=1.0, cw=balanced) | 0.8815 | 0.8793 | 0.7655 | 0.9362 | 0.9234 | 0.0859 | 0.905/0.832 | 0.867/0.926 | 176/14/27/134 |
| meropenem | `random_baseline_split` | Dummy (Most Freq) | 0.3493 | 0.5000 | 0.0000 | 0.5000 | 0.4633 | 0.4633 | 0.000/0.000 | 0.537/1.000 | 190/0/164/0 |
| meropenem | `random_baseline_split` | LogReg L2 (C=1.0, cw=balanced) | 0.9174 | 0.9162 | 0.8355 | 0.9534 | 0.9396 | 0.0652 | 0.930/0.890 | 0.909/0.942 | 179/11/18/146 |

## 4. Random-Split Inflation Summary (`LogReg L2`: Random minus Lineage-Grouped)

| Antibiotic | AUROC Gap (Random - Lineage) | MCC Gap (Random - Lineage) | Macro-F1 Gap (Random - Lineage) | Brier Diff (Random - Lineage) |
| --- | ---: | ---: | ---: | ---: |
| ceftriaxone | -0.0083 | -0.0600 | -0.0301 | +0.0164 |
| ciprofloxacin | -0.0111 | -0.0856 | -0.0431 | -0.0151 |
| gentamicin | +0.0741 | +0.1467 | +0.0755 | -0.0570 |
| meropenem | +0.0172 | +0.0700 | +0.0359 | -0.0207 |
