# Milestone 5 Report — SHAP Explainability, Calibration & Error Analysis

**Generated (UTC):** 2026-12-06T20:06:19Z  
**Execution Architecture:** 100% Native Windows (`ADR-008`)  
**Bootstrap Resamples:** `1000` stratified resamples (`seed=42`)  

---

## 1. Held-Out Lineage-Grouped Performance with Stratified Bootstrap 95% CIs

| Antibiotic | Selected Model (`M4`) | MCC (95% CI) | AUROC (95% CI) | AUPRC (95% CI) | Brier Score | ECE (10-bin) |
| --- | --- | --- | --- | --- | ---: | ---: |
| ceftriaxone | `amr_genes / random_forest` | **0.9133** (0.8488–0.9638) | 0.9972 (0.9926–0.9996) | 0.9993 (0.9983–0.9999) | 0.0210 | 0.0502 |
| ciprofloxacin | `amr_genes / logreg_l2` | **0.9283** (0.8845–0.9714) | 0.9849 (0.9664–0.9974) | 0.9918 (0.9810–0.9989) | 0.0478 | 0.1389 |
| gentamicin | `amr_genes / random_forest` | **0.6292** (0.5498–0.7167) | 0.8976 (0.8646–0.9297) | 0.8159 (0.7540–0.8783) | 0.1315 | 0.0922 |
| meropenem | `amr_genes / xgboost` | **0.7766** (0.7135–0.8373) | 0.9427 (0.9151–0.9667) | 0.9261 (0.8798–0.9642) | 0.0882 | 0.0687 |

## 2. SHAP Global Feature Rankings & Biological Plausibility Audit

### Ceftriaxone — Top 8 Held-Out SHAP Drivers

| Rank | Feature | Type | Mean \|SHAP\| | Share (%) | Direction | CARD Drug Class / Gene Family |
| ---: | --- | --- | ---: | ---: | --- | --- |
| 1 | `homolog__ARO_3001878__CTX_M_15` | homolog_gene | 0.20522 | 29.62% | Resistant (+) | azole antibiotic;cephalosporin;imidazole antibiotic;penicillin beta-lactam (CTX-M beta-lactamase) |
| 2 | `variant__ARO_3003926__Sent_gyrA_FLO__D87N` | variant_snp | 0.06015 | 8.68% | Resistant (+) | fluoroquinolone antibiotic;nybomycin-like antibiotic (fluoroquinolone resistant gyrA) |
| 3 | `homolog__ARO_3002581__AAC_6_Ib10` | homolog_gene | 0.04136 | 5.97% | Resistant (+) | aminoglycoside antibiotic (AAC(6')) |
| 4 | `homolog__ARO_3002312__KPC_2` | homolog_gene | 0.03595 | 5.19% | Resistant (+) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam (KPC beta-lactamase) |
| 5 | `homolog__ARO_3004580__Kpne_KpnE` | homolog_gene | 0.02969 | 4.29% | Resistant (+) | aminoglycoside antibiotic;cephalosporin;disinfecting agents and antiseptics;macrolide antibiotic;nonribosomal peptide antibiotics;peptide antibiotic;rifamycin antibiotic;tetracycline antibiotic (small multidrug resistance (SMR) antibiotic efflux pump) |
| 6 | `homolog__ARO_3004583__Kpne_KpnF` | homolog_gene | 0.02865 | 4.14% | Resistant (+) | aminoglycoside antibiotic;cephalosporin;disinfecting agents and antiseptics;macrolide antibiotic;nonribosomal peptide antibiotics;peptide antibiotic;rifamycin antibiotic;tetracycline antibiotic (small multidrug resistance (SMR) antibiotic efflux pump) |
| 7 | `homolog__ARO_3002859__dfrA14` | homolog_gene | 0.02767 | 3.99% | Resistant (+) | diaminopyrimidine antibiotic (trimethoprim resistant dihydrofolate reductase dfr) |
| 8 | `homolog__ARO_3000410__sul1` | homolog_gene | 0.01992 | 2.88% | Resistant (+) | sulfonamide antibiotic (sulfonamide resistant sul) |

### Ciprofloxacin — Top 8 Held-Out SHAP Drivers

| Rank | Feature | Type | Mean \|SHAP\| | Share (%) | Direction | CARD Drug Class / Gene Family |
| ---: | --- | --- | ---: | ---: | --- | --- |
| 1 | `variant__ARO_3003926__Sent_gyrA_FLO__D87N` | variant_snp | 0.54336 | 10.10% | Resistant (+) | fluoroquinolone antibiotic;nybomycin-like antibiotic (fluoroquinolone resistant gyrA) |
| 2 | `homolog__ARO_3002581__AAC_6_Ib10` | homolog_gene | 0.37092 | 6.89% | Resistant (+) | aminoglycoside antibiotic (AAC(6')) |
| 3 | `homolog__ARO_3002859__dfrA14` | homolog_gene | 0.32290 | 6.00% | Resistant (+) | diaminopyrimidine antibiotic (trimethoprim resistant dihydrofolate reductase dfr) |
| 4 | `homolog__ARO_3001878__CTX_M_15` | homolog_gene | 0.26770 | 4.97% | Resistant (+) | azole antibiotic;cephalosporin;imidazole antibiotic;penicillin beta-lactam (CTX-M beta-lactamase) |
| 5 | `homolog__ARO_3002602__aadA2` | homolog_gene | 0.22835 | 4.24% | Resistant (+) | aminoglycoside antibiotic (ANT(3'')) |
| 6 | `homolog__ARO_3002312__KPC_2` | homolog_gene | 0.16655 | 3.10% | Resistant (+) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam (KPC beta-lactamase) |
| 7 | `homolog__ARO_3001364__SHV_182` | homolog_gene | 0.16544 | 3.07% | Resistant (+) | cephalosporin;penicillin beta-lactam (SHV beta-lactamase) |
| 8 | `homolog__ARO_3001086__SHV_28` | homolog_gene | 0.16183 | 3.01% | Resistant (+) | cephalosporin;penicillin beta-lactam (SHV beta-lactamase) |

### Gentamicin — Top 8 Held-Out SHAP Drivers

| Rank | Feature | Type | Mean \|SHAP\| | Share (%) | Direction | CARD Drug Class / Gene Family |
| ---: | --- | --- | ---: | ---: | --- | --- |
| 1 | `homolog__ARO_3004621__AAC_3_IIe` | homolog_gene | 0.08922 | 17.66% | Resistant (+) | aminoglycoside antibiotic (AAC(3)) |
| 2 | `homolog__ARO_3001878__CTX_M_15` | homolog_gene | 0.04139 | 8.19% | Resistant (+) | azole antibiotic;cephalosporin;imidazole antibiotic;penicillin beta-lactam (CTX-M beta-lactamase) |
| 3 | `homolog__ARO_3001396__OXA_1` | homolog_gene | 0.02630 | 5.21% | Resistant (+) | cephalosporin;penicillin beta-lactam (OXA-1-like beta-lactamase) |
| 4 | `homolog__ARO_3004623__AAC_3_IId` | homolog_gene | 0.02592 | 5.13% | Resistant (+) | aminoglycoside antibiotic (AAC(3)) |
| 5 | `homolog__ARO_3000966__TEM_103` | homolog_gene | 0.02367 | 4.69% | Resistant (+) | cephalosporin;monobactam;penicillin beta-lactam (TEM beta-lactamase) |
| 6 | `homolog__ARO_3002601__aadA` | homolog_gene | 0.02303 | 4.56% | Resistant (+) | aminoglycoside antibiotic (ANT(3'')) |
| 7 | `homolog__ARO_3001086__SHV_28` | homolog_gene | 0.01913 | 3.79% | Resistant (+) | cephalosporin;penicillin beta-lactam (SHV beta-lactamase) |
| 8 | `homolog__ARO_3002859__dfrA14` | homolog_gene | 0.01871 | 3.71% | Resistant (+) | diaminopyrimidine antibiotic (trimethoprim resistant dihydrofolate reductase dfr) |

### Meropenem — Top 8 Held-Out SHAP Drivers

| Rank | Feature | Type | Mean \|SHAP\| | Share (%) | Direction | CARD Drug Class / Gene Family |
| ---: | --- | --- | ---: | ---: | --- | --- |
| 1 | `homolog__ARO_3002312__KPC_2` | homolog_gene | 1.04524 | 17.77% | Resistant (+) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam (KPC beta-lactamase) |
| 2 | `homolog__ARO_3002313__KPC_3` | homolog_gene | 0.61560 | 10.46% | Resistant (+) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam (KPC beta-lactamase) |
| 3 | `homolog__ARO_3000589__NDM_1` | homolog_gene | 0.53991 | 9.18% | Resistant (+) | carbapenem;cephalosporin;penicillin beta-lactam (NDM beta-lactamase) |
| 4 | `homolog__ARO_3004111__FosA6` | homolog_gene | 0.30871 | 5.25% | Susceptible (-) | phosphonic acid antibiotic (fosfomycin thiol transferase) |
| 5 | `homolog__ARO_3001778__OXA_232` | homolog_gene | 0.30763 | 5.23% | Resistant (+) | carbapenem;penicillin beta-lactam (OXA-48-like beta-lactamase) |
| 6 | `homolog__ARO_3002581__AAC_6_Ib10` | homolog_gene | 0.28820 | 4.90% | Resistant (+) | aminoglycoside antibiotic (AAC(6')) |
| 7 | `homolog__ARO_3001782__OXA_48` | homolog_gene | 0.28708 | 4.88% | Resistant (+) | carbapenem;penicillin beta-lactam (OXA-48-like beta-lactamase) |
| 8 | `homolog__ARO_3002854__dfrA1` | homolog_gene | 0.20219 | 3.44% | Resistant (+) | diaminopyrimidine antibiotic (trimethoprim resistant dihydrofolate reductase dfr) |

## 3. Clonal Confounding SHAP Audit (`ciprofloxacin`: `amr_genes | logreg_l2` vs. `combined | xgboost`)
- **`amr_genes | logreg_l2`:** Held-out MCC = `0.9283` (`100.0%` attribution on curated CARD determinants).
- **`combined | xgboost`:** Held-out MCC = `0.5544` (`89.09%` of total mean |SHAP| mass placed on `kmer_*` background features vs. `10.91%` on CARD AMR features; `8/12` top drivers are anonymous `6`-mers).

## 4. Lineage, Testing Standard & Assembly-QC Error Breakdown

| Antibiotic | Test Errors (FP / FN) | Error Rate (%) | CLSI Error (%) | EUCAST Error (%) | Median Contigs (Correct vs. FN) |
| --- | --- | ---: | ---: | ---: | --- |
| ceftriaxone | 7 (5 FP / 2 FN) / 260 | 2.69% | 2.42% (n=248) | — | 91.0 vs. 65.5 |
| ciprofloxacin | 10 (6 FP / 4 FN) / 334 | 2.99% | 3.83% (n=261) | 0.00% (n=52) | 90.0 vs. 57.5 |
| gentamicin | 67 (34 FP / 33 FN) / 373 | 17.96% | 14.85% (n=202) | 14.77% (n=88) | 82.0 vs. 88.0 |
| meropenem | 40 (7 FP / 33 FN) / 351 | 11.40% | 11.73% (n=196) | 6.25% (n=80) | 82.0 vs. 82.0 |

## 5. Unseen-Lineage `Intermediate` (`I`) Probability Diagnostics
> **Note:** Sample sizes for `I` isolates strictly inside held-out test lineages are small (`n = 1` to `8` per drug; `18` total), so distributions are descriptive rather than statistically powered.

| Antibiotic | Test `S` Median P(R) (n) | Unseen-Lineage `I` Median P(R) (n) | Test `R` Median P(R) (n) |
| --- | --- | --- | --- |
| ceftriaxone | 0.032 (n=51) | 0.960 (n=1) | 0.963 (n=209) |
| ciprofloxacin | 0.219 (n=100) | 0.862 (n=3) | 0.878 (n=234) |
| gentamicin | 0.110 (n=220) | 0.595 (n=6) | 0.604 (n=153) |
| meropenem | 0.082 (n=190) | 0.567 (n=8) | 0.847 (n=161) |

## 6. Generated Figures
- [m5_shap_top_features.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_shap_top_features.png)
- [m5_kmer_confounding_shap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_kmer_confounding_shap.png)
- [m5_calibration_curves.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_calibration_curves.png)
- [m5_intermediate_probabilities.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_intermediate_probabilities.png)
