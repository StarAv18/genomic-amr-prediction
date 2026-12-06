# Data Directory Governance

## Tiers
- `data/raw/` — Immutable snapshots downloaded directly from public repositories (BV-BRC API, NCBI BioSample/NDARO). Never manually edited.
- `data/interim/` — Cleaned, deduplicated, provenance-filtered metadata tables, JSON summaries, and command/checksum logs.
- `data/processed/` — Modeling-ready feature matrices, isolate-level phenotype tables, and pre-registered lineage-grouped split manifests.

## Milestone 0 Policy
- **No large genome FASTA collections** are downloaded in M0.
- Only metadata tables (`genome_amr` and `genome` attributes) are retrieved to audit measured AST phenotype availability, quality, and lineage-grouping metadata.
- Every retrieved file is accompanied by its query parameters, UTC timestamp, and SHA-256 checksum recorded in `data/interim/m0_feasibility_summary.json` and `data/interim/m0_audit_command.log`.
