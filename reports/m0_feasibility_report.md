# Milestone 0 Feasibility Report — Measured AST & Lineage Metadata Audit

**Generated (UTC):** 2026-12-05T11:38:28Z  
**Target Species:** *Klebsiella pneumoniae* (NCBI Taxon ID `573`)  
**Data Provider:** BV-BRC (`genome_amr` + `genome` endpoints)  
**M0 Acceptance Gate Verdict:** **PASS**

---

## 1. Provenance Filtering Audit (Zero-Leakage Label Hygiene)
- **Total raw `genome_amr` records queried across panel:** 288,191
- **Strictly measured AST records retained (`evidence == 'Laboratory Method'`):** 32,623
- **Excluded non-measured / computational records:** 255,568
  - `evidence` breakdown (raw): `{"Computational Method": 251017, "Laboratory Method": 32623, "<missing>": 4551}`
  - Exclusion breakdown: `{"evidence_not_laboratory_method": 255568, "excluded_typing_method": 0, "non_empty_computational_method": 0}`
- **Unique `genome_id`s with measured AST:** 9,218
- **Unique `isolate_key`s (`biosample_accession` fallback `genome_id`):** 9,209
  - Records backed by `biosample_accession`: 32,093
  - Records falling back to `genome_id`: 530

## 2. Per-Antibiotic Measured AST Feasibility Table (Isolate-Level Deduplicated)

| Antibiotic | Measured Records | Unique Genomes | Unique Isolates | Multi-Record Isolates | R | S | I | Conflict | Clean R+S | R Prevalence (%) | Minority Support | MIC Available (%) | Gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| ciprofloxacin | 8,701 | 7,405 | 7,396 | 1,241 | 4,326 | 1,792 | 161 | 0 | 6,118 | 70.71% | 1,792 | 64.10% | PASS |
| meropenem | 9,618 | 8,595 | 8,586 | 1,029 | 2,755 | 3,338 | 223 | 1 | 6,093 | 45.22% | 2,755 | 69.04% | PASS |
| ceftriaxone | 5,503 | 4,677 | 4,668 | 835 | 3,342 | 962 | 72 | 0 | 4,304 | 77.65% | 962 | 69.13% | PASS |
| gentamicin | 8,801 | 7,497 | 7,488 | 1,247 | 2,660 | 3,908 | 212 | 2 | 6,568 | 40.50% | 2,660 | 62.33% | PASS |

> **Intermediate (`I`) Policy:** As predeclared in `DECISIONS_LOG.md` (ADR-003), `Intermediate` phenotypes are excluded from the primary binary `R` vs. `S` counts (`Clean R+S`) and retained for sensitivity/ordinal analyses in later milestones. Discordant replicate records within the same isolate (`Conflict`) are excluded from binary labels.

## 3. Testing Standards & Laboratory Typing Methods (Top 5 per Drug)
- **ciprofloxacin**: standards=`{"CLSI": 4713, "EUCAST": 1620, "<missing>": 1572, "clsi": 471, "eucast": 209}`, methods=`{"Broth dilution": 3956, "MIC": 1594, "<missing>": 1021, "Disk diffusion": 912, "Vitek 2 Compact": 328}`
- **meropenem**: standards=`{"CLSI": 5898, "<missing>": 1701, "EUCAST": 1541, "clsi": 471, "EUCAST,CLSI": 4}`, methods=`{"Broth dilution": 5744, "MIC": 1658, "<missing>": 688, "Disk diffusion": 656, "Vitek 2 Compact": 328}`
- **ceftriaxone**: standards=`{"CLSI": 3823, "<missing>": 1015, "clsi": 471, "EUCAST": 194}`, methods=`{"Broth dilution": 3548, "MIC": 1094, "Vitek 2 Compact": 327, "VITEK2": 293, "Disk diffusion": 219}`
- **gentamicin**: standards=`{"CLSI": 4751, "EUCAST": 1763, "<missing>": 1541, "clsi": 471, "eucast": 209}`, methods=`{"Broth dilution": 4099, "MIC": 1624, "<missing>": 1015, "Disk diffusion": 817, "Vitek 2 Compact": 329}`

## 4. Lineage, Grouping & Assembly Quality Metadata Coverage
- **Unique AST-matched genomes queried:** 9,218

| Metadata Field | Non-Missing Coverage (%) | Role in M1+ Pipeline |
| --- | ---: | --- |
| `biosample_accession` | 97.96% | Primary isolate grouping key (prevents duplicate-sample leakage) |
| `bioproject_accession` | 96.92% | Study/cohort batch covariate |
| `assembly_accession` | 28.52% | Cross-reference to NCBI RefSeq/GenBank assemblies |
| `strain` | 96.56% | Supplementary isolate/strain identifier |
| `mlst` | 98.77% | Classical sequence type (7-gene MLST) for preliminary lineage audit |
| `genome_status` | 100.00% | Assembly completeness tier (Complete vs. WGS) |
| `contigs` | 100.00% | Assembly fragmentation QC filter |
| `genome_length` | 100.00% | Genome size QC filter (~5.0–6.2 Mb expected for K. pneumoniae) |
| `checkm_completeness` | 100.00% | Assembly completeness QC filter |
| `checkm_contamination` | 100.00% | Assembly contamination QC filter |
| `isolation_country` | 99.39% | Geographic stratification / external-validation metadata |
| `collection_year` | 61.54% | Temporal split / drift evaluation metadata |

- **Top 10 MLST labels observed:** `{"MLST.klebsiella.258": 1106, "MLST.klebsiella.307": 801, "MLST.klebsiella.11": 567, "MLST.klebsiella.15": 526, "MLST.klebsiella.147": 351, "MLST.klebsiella.512": 330, "MLST.klebsiella.101": 239, "MLST.klebsiella.2096": 231, "MLST.klebsiella.16": 212, "MLST.klebsiella.14": 198}`
- **Assembly quality summary (median / p10–p90):** `{"contigs": {"count": 9218, "median": 93.0, "p10": 52.0, "p90": 168.0}, "genome_length": {"count": 9218, "median": 5551562.5, "p10": 5349853.9, "p90": 5779125.5}, "checkm_completeness": {"count": 9218, "median": 100.0, "p10": 99.78, "p90": 100.0}, "checkm_contamination": {"count": 9218, "median": 0.0, "p10": 0.0, "p90": 0.3}}`

## 5. M0 Acceptance Gate Decision & Rationale
**Outcome:** **PASS — Ready for M1 (Cohort Construction & Lineage Clustering)**

- 4/4 antibiotics meet clean binary support (>= 500 R+S isolates and >= 100 minority-class isolates): ciprofloxacin, meropenem, ceftriaxone, gentamicin.
- Isolate-level grouping coverage via biosample_accession is 97.96% (threshold >= 50.0%).
- Metadata MLST coverage is 98.77%, and M1 will still verify clusters with whole-genome Mash/PopPUNK sequence clustering prior to splitting.

## 6. Provenance & SHA-256 Checksums
- `raw_amr_parquet`: `data\raw\m0_bvbrc_klebsiella_amr_audit.parquet` (`sha256:aff241977731fcdccf542c6b029f2a1974cc1b5d73fc6cef7a902166a22816b1`)
- `raw_genome_parquet`: `data\raw\m0_bvbrc_klebsiella_genomes_audit.parquet` (`sha256:852ad1b6f4ac3f3ab00c8e3482315efaae244e9b5da5488be2238f1720379392`)
