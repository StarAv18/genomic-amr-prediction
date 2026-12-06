# Data Dictionary — Milestone 1 Curated Outputs

## 1. `data/processed/curated_amr_phenotypes.parquet`
Tidy, isolate-antibiotic binary ground-truth table (`R=1`, `S=0`). Strictly laboratory-measured AST (`evidence == "Laboratory Method"`), excluding computational predictions, `OTHER_OR_MISSING` uninterpreted records, `Intermediate` (`I`) records, and discordant `CONFLICT` replicates.

| Column | Type | Description |
| --- | --- | --- |
| `isolate_key` | string | Primary isolate grouping key (`biosample_accession` when present; fallback `genome_id`). |
| `isolate_key_source` | string | Origin of `isolate_key`: `biosample_accession` or `genome_id_fallback`. |
| `representative_genome_id` | string | Deterministically selected QC-passing BV-BRC `genome_id` representing this isolate (`Complete` > `WGS`, lowest contamination, highest completeness, fewest contigs). |
| `all_genome_ids` | string | Semicolon-delimited list of all QC-passing `genome_id`s mapped to `isolate_key`. |
| `biosample_accession` | string | NCBI/ENA BioSample accession (if available). |
| `bioproject_accession` | string | NCBI/ENA BioProject accession (study/batch covariate). |
| `assembly_accession` | string | NCBI Assembly accession (`GCA_`/`GCF_`, when populated in BV-BRC). |
| `strain` | string | Isolate/strain name from BV-BRC metadata. |
| `mlst` | string | Raw BV-BRC 7-gene MLST annotation (e.g., `MLST.klebsiella.258`). |
| `mlst_st` | string | Standardized sequence type label (e.g., `ST258`, or `<missing>`). |
| `isolation_country` | string | Country of isolation. |
| `collection_year` | float/int | Year of isolate collection (nullable). |
| `antibiotic` | string | Normalized lowercase antimicrobial name (`ciprofloxacin`, `meropenem`, `ceftriaxone`, `gentamicin`). |
| `n_source_records` | int64 | Number of raw `Laboratory Method` AST records collapsed for this `(isolate_key, antibiotic)`. |
| `n_source_genomes` | int64 | Number of distinct `genome_id`s collapsed for this `(isolate_key, antibiotic)`. |
| `has_mic` | bool | Whether at least one source record included a quantitative MIC/measurement value. |
| `measurement_raw` | string | Quantitative measurement value from prioritized source record (empty if absent). |
| `measurement_sign` | string | Inequality sign (`=`, `<`, `<=`, `>`, `>=`) associated with `measurement_raw`. |
| `measurement_unit` | string | Unit of `measurement_raw` (e.g., `mg/L`, `ug/mL`, `mm`). |
| `testing_standard_raw` | string | Raw `testing_standard` string from prioritized source record. |
| `testing_standard_std` | string | Normalized testing standard(s) (`CLSI`, `EUCAST`, `CLSI+EUCAST`, `<missing>`). |
| `laboratory_typing_method_raw` | string | Raw `laboratory_typing_method` string. |
| `laboratory_typing_method_std` | string | Normalized typing method(s) (`Broth dilution`, `MIC (unspecified)`, `Disk diffusion`, `VITEK 2`, etc.). |
| `evidence` | string | Provenance tag (`Laboratory Method` for all rows). |
| `phenotype_class` | string | Categorical phenotype (`R` or `S`). |
| `y` | int64 | Binary modeling target: `1` = Resistant (`R`), `0` = Susceptible (`S`). |

---

## 2. `data/processed/curated_genomes_qc.parquet`
Representative isolate-level genome cohort passing both BV-BRC metadata QC and Biopython FASTA sequence QC.

| Column | Type | Description |
| --- | --- | --- |
| `genome_id` | string | Unique BV-BRC genome identifier (matches `representative_genome_id`). |
| `isolate_key` | string | Primary isolate grouping key (`biosample_accession` fallback `genome_id`). |
| `isolate_key_source` | string | Origin of `isolate_key`. |
| `genome_name` | string | Organism/strain name in BV-BRC. |
| `taxon_id` | int64 | NCBI Taxonomy ID (`573` for *Klebsiella pneumoniae*). |
| `biosample_accession` | string | BioSample accession. |
| `bioproject_accession` | string | BioProject accession. |
| `assembly_accession` | string | NCBI Assembly accession (if populated). |
| `strain` | string | Strain identifier. |
| `mlst` | string | Raw BV-BRC MLST label. |
| `mlst_st` | string | Standardized ST label (e.g., `ST258`). |
| `genome_status` | string | BV-BRC assembly status (`WGS` or `Complete`; `Deprecated` excluded). |
| `contigs` | int64 | BV-BRC metadata contig count (`<= 500`). |
| `genome_length` | int64 | BV-BRC metadata assembly length in bp (`4,500,000`–`6,800,000`). |
| `checkm_completeness` | float64 | CheckM completeness percentage (`>= 95.0`). |
| `checkm_contamination` | float64 | CheckM contamination percentage (`<= 5.0`). |
| `metadata_qc_status` | string | Metadata QC verdict (`PASS`). |
| `fasta_path` | string | Local path to gzipped assembly FASTA (`data/raw/assemblies/<genome_id>.fna.gz`). |
| `file_size_bytes` | int64 | Compressed `.fna.gz` file size in bytes. |
| `sha256` | string | SHA-256 checksum of the `.fna.gz` file. |
| `seq_contig_count` | int64 | Contig count measured directly from FASTA via Biopython `SeqIO`. |
| `seq_total_length` | int64 | Total base pairs measured directly from FASTA via Biopython `SeqIO`. |
| `seq_n50` | int64 | Contig N50 length (bp) computed from FASTA (`>= 20,000`). |
| `seq_gc_pct` | float64 | Length-weighted GC content percentage (`54.0`–`60.0`). |
| `seq_ambiguous_n_frac` | float64 | Fraction of ambiguous `N` bases across total assembly length (`<= 0.02`). |
| `sequence_qc_status` | string | Biopython sequence QC verdict (`PASS`). |

---

## 3. Diagnostic / Excluded Interim Tables (`data/interim/`)
- `m1_intermediate_phenotypes.parquet` — Concordant `Intermediate` (`I`) isolate-antibiotic pairs preserved separately for M3+ sensitivity analysis.
- `m1_conflict_phenotypes.parquet` — Discordant `(isolate_key, antibiotic)` pairs (`observed_phenotypes`, e.g., `R,S`) excluded from modeling.
- `m1_other_missing_phenotypes.parquet` — Laboratory-method records lacking categorical `R`/`S`/`I` interpretations (`OTHER_OR_MISSING`), preserving raw `measurement`/`measurement_unit`/`testing_standard` without inference.
- `m1_assembly_manifest.parquet` — Full download and Biopython sequence QC log across all attempted representative genomes (including any failed downloads or sequence QC failures).


---

## 4. `data/processed/card_aro_metadata.parquet` (Milestone 2)
Parsed reference catalog from CARD `4.0.2` (`6,298` reference nucleotide models: `6,059` `protein homolog model` + `239` `protein variant model`) merged with `aro_index.tsv` and `snps.txt`.

| Column | Type | Description |
| --- | --- | --- |
| `sseqid` | string | Unique CARD FASTA sequence identifier (matches BLAST `sseqid`). |
| `aro_accession` | string | Antibiotic Resistance Ontology accession (e.g., `ARO:3001878`). |
| `fasta_gene_name` | string | Gene/model short symbol parsed from FASTA header. |
| `model_type` | string | `protein homolog model` or `protein variant model`. |
| `seq_length_nt` | int64 | Reference coding sequence length (bp) used to compute `subject_coverage_pct`. |
| `aro_name` | string | Official ARO term name. |
| `amr_gene_family` | string | CARD AMR gene family classification. |
| `drug_class` | string | Semicolon-delimited drug class(es) from `aro_index.tsv`. |
| `resistance_mechanism` | string | Biochemical resistance mechanism (e.g., antibiotic inactivation, target alteration). |
| `card_short_name` | string | Canonical CARD short gene name. |
| `known_snps_count` | int64 | Number of curated resistance SNPs linked in `snps.txt` (`0` for homolog models). |
| `known_snps_sample` | string | Sample semicolon-delimited SNP labels from `snps.txt`. |

---

## 5. `data/processed/features_amr_genes.parquet` (Milestone 2)
Isolate-aligned binary presence/absence (`uint8`: `0`/`1`) feature matrix of CARD AMR determinants (`2,000` rows × `177` features: `168` `homolog__*` + `9` `variant__*`; prevalence `>= 5` genomes).

| Column | Type | Description |
| --- | --- | --- |
| `genome_id` | string | BV-BRC genome ID aligned 1-to-1 to `curated_genomes_qc.parquet`. |
| `isolate_key` | string | Isolate grouping key (`biosample_accession` fallback `genome_id`). |
| `homolog__ARO_<id>__<gene>` | uint8 | Binary presence (`1`/`0`) of a non-overlapping `blastn` hit (`pident >= 90%`, `subject_cov >= 80%`, `evalue <= 1e-10`, `bitscore >= 100`) to a CARD `protein_homolog_model`. |
| `variant__ARO_<id>__<gene>__<SNP>` | uint8 | Binary presence (`1`/`0`) of an alignment (`pident >= 85%`, `subject_cov >= 80%`) **plus exact codon-level verification** of both reference and resistance-conferring mutant amino acids from CARD `snps.txt`. |

---

## 6. `data/processed/features_kmers.parquet` (Milestone 2)
Isolate-aligned canonical DNA `6`-mer relative-frequency matrix (`2,000` rows × `2,080` `kmer_*` features, `float32`).

| Column | Type | Description |
| --- | --- | --- |
| `genome_id` | string | BV-BRC genome ID aligned 1-to-1 to `curated_genomes_qc.parquet`. |
| `isolate_key` | string | Isolate grouping key. |
| `kmer_<6MER>` | float32 | Relative frequency (sum across all `2,080` canonical 6-mers = `1.0` per genome) of the lexicographically smaller of each 6-mer and its reverse complement, ignoring windows containing `N` or ambiguous bases. |


---

## 7. `data/processed/genome_lineage_clusters.parquet` (Milestone 3)
Evolutionary relatedness assignments across all `2,000` curated genomes (`k=21`, `sketch_size=1000` MinHash + average-linkage hierarchical clustering at `D <= 0.001` reconciled with `mlst_st`).

| Column | Type | Description |
| --- | --- | --- |
| `genome_id` | string | BV-BRC genome ID aligned 1-to-1 to `curated_genomes_qc.parquet`. |
| `isolate_key` | string | Primary isolate grouping key (`biosample_accession` fallback `genome_id`). |
| `biosample_accession` | string | BioSample accession. |
| `mlst` | string | Raw BV-BRC 7-gene MLST annotation. |
| `mlst_st` | string | Standardized sequence type (e.g., `ST258`, or `<missing>`). |
| `sequence_cluster_id` | string | Average-linkage Mash sequence cluster ID (`SC_0000`–`SC_1157`) at `D <= 0.001`. |
| `lineage_group_id` | string | Union-Find lineage group ID (`LG_0000`–`LG_0388`) uniting `sequence_cluster_id` and shared non-missing `mlst_st` (largest group `LG_0072` = `341` genomes = `17.05%`). |

---

## 8. `data/processed/dataset_splits.parquet` (Milestone 3)
Pre-registered train/CV/test partitions for all 4 antibiotics under both `lineage_grouped` (primary) and `random_baseline_split` (comparison).

| Column | Type | Description |
| --- | --- | --- |
| `antibiotic` | string | Normalized antimicrobial agent (`ceftriaxone`, `ciprofloxacin`, `gentamicin`, `meropenem`). |
| `split_scheme` | string | `lineage_grouped` (grouped strictly by `lineage_group_id`) or `random_baseline_split`. |
| `split` | string | `train_cv` (~80%) or `test` (~20%, untouched held-out set). |
| `cv_fold` | int64 | Inner 5-fold CV fold index (`0`–`4` for `train_cv`; `-1` for held-out `test`). |
| `representative_genome_id` | string | Curated isolate representative genome ID. |
| `isolate_key` | string | Isolate grouping key. |
| `biosample_accession` | string | BioSample accession. |
| `mlst_st` | string | Standardized MLST sequence type. |
| `sequence_cluster_id` | string | Whole-genome Mash sequence cluster ID. |
| `lineage_group_id` | string | Connected lineage group ID used as the grouping variable in `StratifiedGroupKFold`. |
| `y` | int64 | Binary AST label (`1` = Resistant, `0` = Susceptible). |
