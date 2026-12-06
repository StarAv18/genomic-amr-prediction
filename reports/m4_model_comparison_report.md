# Milestone 4 Report — Multi-Representation & Model Family Comparison

**Generated (UTC):** 2026-12-06T19:38:22Z  
**Execution Architecture:** 100% Native Windows (`ADR-008`)  
**Frozen Splits:** `data/processed/dataset_splits.parquet` (`random_state=42`, 5-fold `StratifiedGroupKFold` CV + untouched held-out `test`)  

---

## 1. Primary Held-Out Results (`lineage_grouped` Split — All 36 Experiments)

| Antibiotic | Representation | Model | CV AUROC (Mean±Std) | Macro-F1 | Bal. Acc | MCC | AUROC | AUPRC | Brier | Prec/Rec (R) | Prec/Rec (S) | Confusion (TN/FP/FN/TP) |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| ceftriaxone | `amr_genes` | `logreg_l2` | 0.9668±0.0197 | 0.9693 | 0.9658 | **0.9386** | 0.9982 | 0.9996 | 0.0168 | 0.986/0.990 | 0.960/0.941 | 48/3/2/207 |
| ceftriaxone | `amr_genes` | `random_forest` | 0.9713±0.0163 | 0.9563 | 0.9462 | **0.9133** | 0.9972 | 0.9993 | 0.0210 | 0.976/0.990 | 0.958/0.902 | 46/5/2/207 |
| ceftriaxone | `amr_genes` | `xgboost` | 0.9690±0.0198 | 0.9816 | 0.9780 | **0.9632** | 0.9989 | 0.9997 | 0.0118 | 0.991/0.995 | 0.980/0.961 | 49/2/1/208 |
| ceftriaxone | `kmers_6` | `logreg_l2` | 0.9370±0.0241 | 0.9235 | 0.9393 | **0.8486** | 0.9815 | 0.9952 | 0.0541 | 0.980/0.957 | 0.839/0.922 | 47/4/9/200 |
| ceftriaxone | `kmers_6` | `random_forest` | 0.8560±0.0769 | 0.7485 | 0.7413 | **0.4979** | 0.8524 | 0.9481 | 0.1612 | 0.897/0.914 | 0.617/0.569 | 29/22/18/191 |
| ceftriaxone | `kmers_6` | `xgboost` | 0.8909±0.0804 | 0.6738 | 0.7809 | **0.4505** | 0.8601 | 0.9586 | 0.1971 | 0.960/0.679 | 0.402/0.882 | 45/6/67/142 |
| ceftriaxone | `combined` | `logreg_l2` | 0.9434±0.0217 | 0.9344 | 0.9440 | **0.8693** | 0.9849 | 0.9961 | 0.0486 | 0.981/0.967 | 0.870/0.922 | 47/4/7/202 |
| ceftriaxone | `combined` | `random_forest` | 0.9151±0.0268 | 0.9076 | 0.8776 | **0.8228** | 0.9320 | 0.9725 | 0.1095 | 0.945/0.990 | 0.951/0.765 | 39/12/2/207 |
| ceftriaxone | `combined` | `xgboost` | 0.9608±0.0173 | 0.9582 | 0.9684 | **0.9171** | 0.9928 | 0.9984 | 0.0290 | 0.990/0.976 | 0.907/0.961 | 49/2/5/204 |
| ciprofloxacin | `amr_genes` | `logreg_l2` | 0.9222±0.0294 | 0.9641 | 0.9615 | **0.9283** | 0.9849 | 0.9918 | 0.0478 | 0.975/0.983 | 0.959/0.940 | 94/6/4/230 |
| ciprofloxacin | `amr_genes` | `random_forest` | 0.9156±0.0370 | 0.9574 | 0.9600 | **0.9149** | 0.9650 | 0.9739 | 0.0873 | 0.978/0.970 | 0.931/0.950 | 95/5/7/227 |
| ciprofloxacin | `amr_genes` | `xgboost` | 0.9213±0.0445 | 0.9540 | 0.9579 | **0.9082** | 0.9848 | 0.9908 | 0.0382 | 0.978/0.966 | 0.922/0.950 | 95/5/8/226 |
| ciprofloxacin | `kmers_6` | `logreg_l2` | 0.8978±0.0665 | 0.9001 | 0.9151 | **0.8037** | 0.9614 | 0.9593 | 0.0856 | 0.964/0.910 | 0.814/0.920 | 92/8/21/213 |
| ciprofloxacin | `kmers_6` | `random_forest` | 0.8531±0.0945 | 0.5863 | 0.6464 | **0.2713** | 0.7655 | 0.8312 | 0.2252 | 0.845/0.513 | 0.406/0.780 | 78/22/114/120 |
| ciprofloxacin | `kmers_6` | `xgboost` | 0.8739±0.0938 | 0.6619 | 0.7492 | **0.4682** | 0.9339 | 0.9495 | 0.2028 | 0.969/0.538 | 0.471/0.960 | 96/4/108/126 |
| ciprofloxacin | `combined` | `logreg_l2` | 0.9015±0.0644 | 0.8937 | 0.9109 | **0.7921** | 0.9601 | 0.9557 | 0.0877 | 0.964/0.902 | 0.800/0.920 | 92/8/23/211 |
| ciprofloxacin | `combined` | `random_forest` | 0.8799±0.0814 | 0.5797 | 0.6486 | **0.2780** | 0.8203 | 0.8714 | 0.2144 | 0.857/0.487 | 0.403/0.810 | 81/19/120/114 |
| ciprofloxacin | `combined` | `xgboost` | 0.9126±0.0545 | 0.7417 | 0.8026 | **0.5544** | 0.9403 | 0.9618 | 0.1692 | 0.958/0.675 | 0.550/0.930 | 93/7/76/158 |
| gentamicin | `amr_genes` | `logreg_l2` | 0.8867±0.0562 | 0.8039 | 0.8105 | **0.6125** | 0.8837 | 0.8151 | 0.1365 | 0.734/0.830 | 0.870/0.791 | 174/46/26/127 |
| gentamicin | `amr_genes` | `random_forest` | 0.9006±0.0466 | 0.8146 | 0.8149 | **0.6292** | 0.8976 | 0.8159 | 0.1315 | 0.779/0.784 | 0.849/0.846 | 186/34/33/120 |
| gentamicin | `amr_genes` | `xgboost` | 0.8914±0.0657 | 0.8225 | 0.8284 | **0.6486** | 0.8933 | 0.8146 | 0.1288 | 0.759/0.843 | 0.882/0.814 | 179/41/24/129 |
| gentamicin | `kmers_6` | `logreg_l2` | 0.8067±0.0667 | 0.7682 | 0.7693 | **0.5366** | 0.8610 | 0.7341 | 0.1481 | 0.720/0.739 | 0.815/0.800 | 176/44/40/113 |
| gentamicin | `kmers_6` | `random_forest` | 0.6766±0.1013 | 0.7169 | 0.7164 | **0.4337** | 0.8335 | 0.6971 | 0.1768 | 0.669/0.660 | 0.766/0.773 | 170/50/52/101 |
| gentamicin | `kmers_6` | `xgboost` | 0.7516±0.0924 | 0.7826 | 0.7903 | **0.5719** | 0.8412 | 0.7332 | 0.1601 | 0.706/0.817 | 0.857/0.764 | 168/52/28/125 |
| gentamicin | `combined` | `logreg_l2` | 0.8182±0.0651 | 0.7741 | 0.7758 | **0.5487** | 0.8658 | 0.7429 | 0.1447 | 0.723/0.752 | 0.822/0.800 | 176/44/38/115 |
| gentamicin | `combined` | `random_forest` | 0.7849±0.0999 | 0.7949 | 0.7997 | **0.5925** | 0.8615 | 0.7127 | 0.1617 | 0.732/0.804 | 0.854/0.795 | 175/45/30/123 |
| gentamicin | `combined` | `xgboost` | 0.8870±0.0483 | 0.7967 | 0.7953 | **0.5937** | 0.8960 | 0.8286 | 0.1324 | 0.770/0.745 | 0.827/0.846 | 186/34/39/114 |
| meropenem | `amr_genes` | `logreg_l2` | 0.9294±0.0371 | 0.8815 | 0.8793 | **0.7655** | 0.9362 | 0.9234 | 0.0859 | 0.905/0.832 | 0.867/0.926 | 176/14/27/134 |
| meropenem | `amr_genes` | `random_forest` | 0.9326±0.0363 | 0.8843 | 0.8819 | **0.7715** | 0.9447 | 0.9429 | 0.0986 | 0.912/0.832 | 0.868/0.932 | 177/13/27/134 |
| meropenem | `amr_genes` | `xgboost` | 0.9391±0.0263 | 0.8832 | 0.8791 | **0.7766** | 0.9427 | 0.9261 | 0.0882 | 0.948/0.795 | 0.847/0.963 | 183/7/33/128 |
| meropenem | `kmers_6` | `logreg_l2` | 0.8864±0.0595 | 0.8767 | 0.8769 | **0.7534** | 0.9253 | 0.8829 | 0.1063 | 0.864/0.870 | 0.889/0.884 | 168/22/21/140 |
| meropenem | `kmers_6` | `random_forest` | 0.8166±0.0479 | 0.7197 | 0.7207 | **0.4765** | 0.8566 | 0.8178 | 0.1729 | 0.815/0.547 | 0.700/0.895 | 170/20/73/88 |
| meropenem | `kmers_6` | `xgboost` | 0.8577±0.0266 | 0.7853 | 0.7835 | **0.5749** | 0.8817 | 0.8319 | 0.1408 | 0.804/0.714 | 0.779/0.853 | 162/28/46/115 |
| meropenem | `combined` | `logreg_l2` | 0.8904±0.0573 | 0.8796 | 0.8800 | **0.7593** | 0.9277 | 0.8859 | 0.1036 | 0.865/0.876 | 0.894/0.884 | 168/22/20/141 |
| meropenem | `combined` | `random_forest` | 0.8476±0.0270 | 0.7051 | 0.7078 | **0.4560** | 0.8607 | 0.8192 | 0.1711 | 0.814/0.515 | 0.687/0.900 | 171/19/78/83 |
| meropenem | `combined` | `xgboost` | 0.9169±0.0402 | 0.8364 | 0.8332 | **0.6825** | 0.9157 | 0.8789 | 0.1278 | 0.889/0.745 | 0.810/0.921 | 175/15/41/120 |

## 2. Best Model per Antibiotic (`lineage_grouped`, Selected by Inner-CV AUROC)

| Antibiotic | Best Representation | Best Model Family | CV AUROC | Held-Out MCC | Held-Out AUROC | Held-Out AUPRC | Saved Pipeline |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| ceftriaxone | `amr_genes` | `random_forest` | 0.9713 | **0.9133** | 0.9972 | 0.9993 | `models\m4\ceftriaxone__amr_genes__random_forest__lineage_grouped.joblib` |
| ciprofloxacin | `amr_genes` | `logreg_l2` | 0.9222 | **0.9283** | 0.9849 | 0.9918 | `models\m4\ciprofloxacin__amr_genes__logreg_l2__lineage_grouped.joblib` |
| gentamicin | `amr_genes` | `random_forest` | 0.9006 | **0.6292** | 0.8976 | 0.8159 | `models\m4\gentamicin__amr_genes__random_forest__lineage_grouped.joblib` |
| meropenem | `amr_genes` | `xgboost` | 0.9391 | **0.7766** | 0.9427 | 0.9261 | `models\m4\meropenem__amr_genes__xgboost__lineage_grouped.joblib` |

## 3. Clonal Confounding Check: `random_baseline_split` vs. `lineage_grouped` by Representation
*(Evaluated on the CV-selected best model family for each `(antibiotic, representation)` pair)*

| Antibiotic | Representation | Model | Lineage MCC | Random MCC | MCC Gap (Rnd−Lin) | Lineage AUROC | Random AUROC | AUROC Gap (Rnd−Lin) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ceftriaxone | `amr_genes` | `random_forest` | 0.9133 | 0.9130 | **-0.0003** | 0.9972 | 0.9896 | **-0.0076** |
| ceftriaxone | `kmers_6` | `logreg_l2` | 0.8486 | 0.8384 | **-0.0102** | 0.9815 | 0.9655 | **-0.0160** |
| ceftriaxone | `combined` | `xgboost` | 0.9171 | 0.8194 | **-0.0977** | 0.9928 | 0.9807 | **-0.0121** |
| ciprofloxacin | `amr_genes` | `logreg_l2` | 0.9283 | 0.8170 | **-0.1113** | 0.9849 | 0.9757 | **-0.0092** |
| ciprofloxacin | `kmers_6` | `logreg_l2` | 0.8037 | 0.8138 | **+0.0101** | 0.9614 | 0.9681 | **+0.0067** |
| ciprofloxacin | `combined` | `xgboost` | 0.5544 | 0.8488 | **+0.2944** | 0.9403 | 0.9793 | **+0.0390** |
| gentamicin | `amr_genes` | `random_forest` | 0.6292 | 0.7645 | **+0.1353** | 0.8976 | 0.9543 | **+0.0567** |
| gentamicin | `kmers_6` | `logreg_l2` | 0.5366 | 0.6878 | **+0.1512** | 0.8610 | 0.9176 | **+0.0566** |
| gentamicin | `combined` | `xgboost` | 0.5937 | 0.8086 | **+0.2149** | 0.8960 | 0.9498 | **+0.0538** |
| meropenem | `amr_genes` | `xgboost` | 0.7766 | 0.8808 | **+0.1042** | 0.9427 | 0.9627 | **+0.0200** |
| meropenem | `kmers_6` | `logreg_l2` | 0.7534 | 0.8133 | **+0.0599** | 0.9253 | 0.9549 | **+0.0296** |
| meropenem | `combined` | `xgboost` | 0.6825 | 0.8638 | **+0.1813** | 0.9157 | 0.9661 | **+0.0504** |

## 4. Visual Summaries
- [m4_mcc_auprc_comparison.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_mcc_auprc_comparison.png)
- [m4_lineage_vs_random_gap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_lineage_vs_random_gap.png)
