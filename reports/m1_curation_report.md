# Milestone 1 Curation, Assembly Acquisition & Sequence QC Report

**Generated (UTC):** 2026-12-05T20:17:41Z  
**Target Species:** *Klebsiella pneumoniae* (NCBI Taxon ID `573`)  
**Execution Architecture:** 100% Native Windows Python 3.12 (`ADR-008`)  
**M1 Cohort Gate:** **PASS**

---

## 1. Step-by-Step Retention & Attrition Funnel

| Stage | Description | Records / Pairs | Unique Genomes | Notes |
| --- | --- | ---: | ---: | --- |
| 0 | Raw BV-BRC `genome_amr` query (4-drug panel) | 288,191 | — | Includes computational predictions |
| 1 | Provenance filter (`evidence == 'Laboratory Method'`) | 32,623 | — | Excluded 255,568 non-measured rows |
| 2 | Exclude `OTHER_OR_MISSING` (no categorical R/S/I) | 23,886 | 6,912 | Excluded 8,737 MIC-only rows without inference |
| 3 | Genome metadata QC (non-Deprecated, CheckM, contigs, length) | 23,512 | 6,816 | Failed metadata QC: 96 genomes |
| 4 | BioSample isolate deduplication & conflict removal (full cohort) | 22,719 | 6,808 | Collapsed 8 duplicate genomes; 662 `I` pairs; 3 conflicts |
| 4b | Deterministic lineage-stratified cohort cap (`stratify_by=['mlst']`, `seed=42`) | — | 2,000 | Preserved 388/805 MLST strata (`ADR-009`) |
| 5 | Assembly download & Biopython sequence QC (`PASS`) | 6,678 | 2,000 | Download failed: 0; sequence QC failed: 0 |

### Genome Metadata QC Failure Breakdown (`Stage 3`)
- Exclusion flags (non-exclusive): `{"excluded_status_deprecated": 1, "checkm_completeness_below_threshold": 22, "checkm_contamination_above_threshold": 53, "contigs_above_threshold": 64, "genome_length_out_of_range": 27}`

## 2. Audit of `OTHER_OR_MISSING` Phenotype Rows (No Inference Applied)
- **Total excluded `OTHER_OR_MISSING` records:** 8,737 across 4,163 unique genomes
- **Raw value breakdown:** `{"<empty_string>": 4838, "<NaN/None>": 3899}`
- **With quantitative MIC (`measurement` present):** 8,737 (with both MIC + `testing_standard`: 5,823)
- **Without MIC measurement:** 0
- **By antibiotic:** `{"ceftriaxone": {"total_records": 1107, "unique_genomes": 1107, "raw_buckets": {"<empty_string>": 818, "<NaN/None>": 289}, "with_mic_measurement": 1107, "without_mic_measurement": 0}, "ciprofloxacin": {"total_records": 2401, "unique_genomes": 2339, "raw_buckets": {"<empty_string>": 1394, "<NaN/None>": 1007}, "with_mic_measurement": 2401, "without_mic_measurement": 0}, "gentamicin": {"total_records": 1996, "unique_genomes": 1933, "raw_buckets": {"<empty_string>": 1406, "<NaN/None>": 590}, "with_mic_measurement": 1996, "without_mic_measurement": 0}, "meropenem": {"total_records": 3233, "unique_genomes": 3200, "raw_buckets": {"<NaN/None>": 2013, "<empty_string>": 1220}, "with_mic_measurement": 3233, "without_mic_measurement": 0}}`
- **Policy:** Per strict label provenance (`ADR-006`), none of these rows were computationally converted to S/I/R labels.

## 3. Final Curated Cohort by Antibiotic (Post-Cap & Post-Sequence QC)

| Antibiotic | Clean Binary Isolates | Resistant (`y=1`) | Susceptible (`y=0`) | R Prevalence (%) | Intermediate (`I`, Separate) | Pre-Cap Conflicts Excluded |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ceftriaxone | 1,238 | 984 | 254 | 79.48% | 25 | 0 |
| ciprofloxacin | 1,772 | 1,270 | 502 | 71.67% | 52 | 0 |
| gentamicin | 1,898 | 772 | 1,126 | 40.67% | 69 | 2 |
| meropenem | 1,770 | 818 | 952 | 46.21% | 65 | 1 |

## 4. Assembly Acquisition & Biopython Sequence QC Summary
- **Attempted downloads (stratified cohort):** 2,000
- **Downloads succeeded:** 2,000 | **Downloads failed:** 0
- **Sequence QC PASS:** 2,000 | **Sequence QC FAIL:** 0

| Metric (QC-Passing Assemblies) | Min | P10 | Median | P90 | Max |
| --- | ---: | ---: | ---: | ---: | ---: |
| Assembly Length (bp) | 4.767e+06 | 5.353e+06 | 5.55e+06 | 5.767e+06 | 6.575e+06 |
| Contig Count | 1 | 52 | 91 | 155 | 491 |
| Contig N50 (bp) | 3.067e+04 | 1.305e+05 | 2.29e+05 | 3.826e+05 | 5.592e+06 |
| GC Content (%) | 55.42 | 56.82 | 57.19 | 57.41 | 58.32 |
| Ambiguous `N` Fraction | 0 | 0 | 0 | 2e-06 | 0.001547 |

## 5. Native Windows Architecture (No WSL2)
- Per `ADR-008`, the pipeline runs **100% natively on Windows** without Ubuntu/WSL2.
- M2 feature extraction will use versioned **CARD + native Windows BLAST+ / Python** sequence matching and k-mer representations; M3 clustering will use **MLST + Python k-mer/ANI similarity clustering**.

## 6. Curated Outputs
- Curated binary phenotypes (post-cap, post-QC): `data/processed/curated_amr_phenotypes.parquet` (6,678 isolate-drug rows)
- Full pre-cap curated phenotypes (6,808-genome cohort): `data/interim/m1_phenotypes_full_pre_cap.parquet`
- Curated QC-passing genomes: `data/processed/curated_genomes_qc.parquet` (2,000 genomes)
