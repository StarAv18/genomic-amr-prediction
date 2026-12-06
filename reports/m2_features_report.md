# Milestone 2 Genomic Feature Engineering Report

**Generated (UTC):** 2026-12-05T21:05:40Z  
**Execution Architecture:** 100% Native Windows (`ADR-008`)  
**CARD Release Version:** `4.0.2` (`sha256:94b89501fc26daafbe65e4151c17a8b007dc1272c4f8201737e44e44cdd4c065`)  
**NCBI BLAST+ Version:** `2.17.0+` (`sha256:ccde8788641e8f4137536aaadedfeac2f3599dbbc6166e701b5d89d19fa79038`)  

---

## 1. Feature Matrix Summary (Strictly Aligned to `curated_genomes_qc.parquet`)

| Feature Matrix | Output File | Shape (`rows x features`) | Missing / NaN | Sparsity (% Zero) | Notes |
| --- | --- | --- | ---: | ---: | --- |
| AMR Determinants (`CARD`) | `data/processed/features_amr_genes.parquet` | `2,000 x 177` | `0` | `88.02%` | `168` homolog + `9` SNP-verified variant features; mean `21.20` active/genome |
| Canonical DNA `6`-mers | `data/processed/features_kmers.parquet` | `2,000 x 2,080` | `0` | `0.00%` | Filtered from `2,080` canonical `6`-mers (`df` in `[0.01, 1.0]`) |

## 2. Top Detected Acquired AMR Genes (`protein_homolog_model`)

| Feature Column | Detected Genomes (%) | Drug Class (CARD ARO) | AMR Gene Family |
| --- | ---: | --- | --- |
| `homolog__ARO_3005053__ArnT` | 1,999 (100.0%) | nonribosomal peptide antibiotics;peptide antibiotic | pmr phosphoethanolamine transferase |
| `homolog__ARO_3005047__eptB` | 1,999 (100.0%) | nonribosomal peptide antibiotics;peptide antibiotic | pmr phosphoethanolamine transferase |
| `homolog__ARO_3007682__MdtQ` | 1,998 (99.9%) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam | Outer Membrane Porin (Opr) |
| `homolog__ARO_3004041__Kpne_acrA` | 1,998 (99.9%) | cephalosporin;disinfecting agents and antiseptics;fluoroquinolone antibiotic;glycylcycline;penicillin beta-lactam;phenicol antibiotic;rifamycin antibiotic;tetracycline antibiotic | resistance-nodulation-cell division (RND) antibiotic efflux pump |
| `homolog__ARO_3005059__LptD` | 1,997 (99.8%) | aminocoumarin antibiotic;carbapenem;nonribosomal peptide antibiotics;peptide antibiotic;rifamycin antibiotic | ATP-binding cassette (ABC) antibiotic efflux pump |
| `homolog__ARO_3004588__Kpne_KpnG` | 1,995 (99.8%) | aminoglycoside antibiotic;carbapenem;cephalosporin;fluoroquinolone antibiotic;macrolide antibiotic;nonribosomal peptide antibiotics;penicillin beta-lactam;peptide antibiotic | major facilitator superfamily (MFS) antibiotic efflux pump |
| `homolog__ARO_3005044__OmpA` | 1,991 (99.5%) | nonribosomal peptide antibiotics;peptide antibiotic | General Bacterial Porin with reduced permeability to peptide antibiotics |
| `homolog__ARO_3003922__oqxA` | 1,924 (96.2%) | diaminopyrimidine antibiotic;fluoroquinolone antibiotic;glycylcycline;nitrofuran antibiotic;tetracycline antibiotic | resistance-nodulation-cell division (RND) antibiotic efflux pump |
| `homolog__ARO_3003923__oqxB` | 1,900 (95.0%) | diaminopyrimidine antibiotic;fluoroquinolone antibiotic;glycylcycline;nitrofuran antibiotic;tetracycline antibiotic | resistance-nodulation-cell division (RND) antibiotic efflux pump |
| `homolog__ARO_3004122__Kpne_OmpK37` | 1,866 (93.3%) | carbapenem;cephalosporin;monobactam;penicillin beta-lactam | General Bacterial Porin with reduced permeability to beta-lactams |
| `homolog__ARO_3004111__FosA6` | 1,659 (83.0%) | phosphonic acid antibiotic | fosfomycin thiol transferase |
| `homolog__ARO_3004583__Kpne_KpnF` | 1,445 (72.2%) | aminoglycoside antibiotic;cephalosporin;disinfecting agents and antiseptics;macrolide antibiotic;nonribosomal peptide antibiotics;peptide antibiotic;rifamycin antibiotic;tetracycline antibiotic | small multidrug resistance (SMR) antibiotic efflux pump |
| `homolog__ARO_3004580__Kpne_KpnE` | 1,441 (72.0%) | aminoglycoside antibiotic;cephalosporin;disinfecting agents and antiseptics;macrolide antibiotic;nonribosomal peptide antibiotics;peptide antibiotic;rifamycin antibiotic;tetracycline antibiotic | small multidrug resistance (SMR) antibiotic efflux pump |
| `homolog__ARO_3002581__AAC_6_Ib10` | 865 (43.2%) | aminoglycoside antibiotic | AAC(6') |
| `homolog__ARO_3001878__CTX_M_15` | 854 (42.7%) | azole antibiotic;cephalosporin;imidazole antibiotic;penicillin beta-lactam | CTX-M beta-lactamase |
| `homolog__ARO_3000410__sul1` | 797 (39.9%) | sulfonamide antibiotic | sulfonamide resistant sul |
| `homolog__ARO_3005010__qacEdelta1` | 694 (34.7%) | disinfecting agents and antiseptics | major facilitator superfamily (MFS) antibiotic efflux pump |
| `homolog__ARO_3002859__dfrA14` | 609 (30.4%) | diaminopyrimidine antibiotic | trimethoprim resistant dihydrofolate reductase dfr |
| `homolog__ARO_3001396__OXA_1` | 562 (28.1%) | cephalosporin;penicillin beta-lactam | OXA-1-like beta-lactamase |
| `homolog__ARO_3002602__aadA2` | 533 (26.6%) | aminoglycoside antibiotic | ANT(3'') |

## 3. Verified Resistance-Conferring SNPs (`protein_variant_model` + `snps.txt`)

| Verified Variant Feature | Detected Genomes (%) | Reference Gene (`CARD`) | Mutation |
| --- | ---: | --- | --- |
| `variant__ARO_3003890__Ecol_UhpT_FOF__E350Q` | 643 (32.1%) | Ecol_UhpT_FOF | `E350Q` |
| `variant__ARO_3003926__Sent_gyrA_FLO__D87N` | 352 (17.6%) | Sent_gyrA_FLO | `D87N` |
| `variant__ARO_3003307__Sser_gyrB_FLO__E466D` | 247 (12.3%) | Sser_gyrB_FLO | `E466D` |
| `variant__ARO_3003926__Sent_gyrA_FLO__S83F` | 207 (10.3%) | Sent_gyrA_FLO | `S83F` |
| `variant__ARO_3003380__Kpne_ramR__A19V` | 125 (6.2%) | Kpne_ramR | `A19V` |
| `variant__ARO_3003373__Kpne_acrR_MULT__Y114F` | 30 (1.5%) | Kpne_acrR_MULT | `Y114F` |
| `variant__ARO_3003373__Kpne_acrR_MULT__V165I` | 28 (1.4%) | Kpne_acrR_MULT | `V165I` |
| `variant__ARO_3003926__Sent_gyrA_FLO__D87Y` | 17 (0.8%) | Sent_gyrA_FLO | `D87Y` |
| `variant__ARO_3003373__Kpne_acrR_MULT__M109I` | 5 (0.2%) | Kpne_acrR_MULT | `M109I` |

## 4. Reproducibility & Checksums
- `data/processed/card_aro_metadata.parquet`: `sha256:f5842a283f715df97bff1cb5a1820e3037c6ba1e51450a66621c9e0406181f9a`
- `data/processed/features_amr_genes.parquet`: `sha256:5a384365094cebfeed86ea78433089322e5bd10e5209473ed042ed5a222db51b`
- `data/processed/features_kmers.parquet`: `sha256:0851fed223f5f0c51041bb023c42a359932a396406fc9a3fb5380dbbefaa6b73`

> **Zero-Leakage Guarantee:** All M2 features were constructed strictly from genomic assemblies and reference databases (`CARD`) without accessing AST phenotype labels.
