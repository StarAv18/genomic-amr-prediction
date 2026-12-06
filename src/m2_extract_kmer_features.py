"""Milestone 2: Canonical DNA k-mer Feature Extraction & M2 Report Generator.

Computes canonical (reverse-complement collapsed) DNA k-mer relative-frequency
profiles across all 2,000 curated .fna.gz assemblies using vectorized NumPy
base-4 bit-packing, filters by unsupervised document frequency, aligns rows
1-to-1 to curated_genomes_qc.parquet, and renders reports/m2_features_report.md.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import gzip
import json
import logging
from pathlib import Path
from typing import Any

from Bio import SeqIO
import numpy as np
import pandas as pd
import yaml

from src.m0_feasibility_audit import compute_sha256


# Lookup table mapping ASCII bytes to 0(A), 1(C), 2(G), 3(T), 255(other/N)
_BASE_LUT = np.full(256, 255, dtype=np.uint8)
for ch, val in [(b"A", 0), (b"a", 0), (b"C", 1), (b"c", 1), (b"G", 2), (b"g", 2), (b"T", 3), (b"t", 3)]:
    _BASE_LUT[ord(ch)] = val

_ALPHABET = "ACGT"


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M2 feature engineering."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def build_canonical_kmer_lut(k: int) -> tuple[np.ndarray, list[str]]:
    """Build mapping from 4^k raw k-mer codes to dense canonical reverse-complement indices."""
    n_raw = 4 ** k
    raw_to_canon_code = np.empty(n_raw, dtype=np.int32)
    mask_2bit = 0b11

    for code in range(n_raw):
        # Compute reverse complement code directly in base-4: complement = 3 - base
        rc = 0
        tmp = code
        for _ in range(k):
            base = tmp & mask_2bit
            rc = (rc << 2) | (3 - base)
            tmp >>= 2
        raw_to_canon_code[code] = min(code, rc)

    unique_canon_codes = np.unique(raw_to_canon_code)
    code_to_dense = np.empty(n_raw, dtype=np.int32)
    for dense_idx, c_code in enumerate(unique_canon_codes):
        code_to_dense[c_code] = dense_idx

    raw_to_dense = code_to_dense[raw_to_canon_code]

    labels: list[str] = []
    for c_code in unique_canon_codes:
        chars = []
        tmp = int(c_code)
        for _ in range(k):
            chars.append(_ALPHABET[tmp & 3])
            tmp >>= 2
        labels.append("kmer_" + "".join(reversed(chars)))

    return raw_to_dense, labels


def count_canonical_kmers_in_sequence(
    seq_str: str,
    k: int,
    raw_to_dense: np.ndarray,
    n_canonical: int,
) -> np.ndarray:
    """Count canonical k-mers in a single DNA string, skipping windows with ambiguous bases."""
    if len(seq_str) < k:
        return np.zeros(n_canonical, dtype=np.int64)

    arr = _BASE_LUT[np.frombuffer(seq_str.encode("ascii", errors="ignore"), dtype=np.uint8)]
    n = len(arr)
    valid = np.ones(n - k + 1, dtype=bool)
    codes = np.zeros(n - k + 1, dtype=np.int32)

    for offset in range(k):
        sl = arr[offset : n - k + 1 + offset]
        valid &= sl < 4
        codes = (codes << 2) | np.where(sl < 4, sl, 0).astype(np.int32)

    valid_codes = codes[valid]
    if valid_codes.size == 0:
        return np.zeros(n_canonical, dtype=np.int64)

    dense_ids = raw_to_dense[valid_codes]
    return np.bincount(dense_ids, minlength=n_canonical)


def extract_kmer_profile_for_fasta(
    fasta_path: str | Path,
    k: int,
    raw_to_dense: np.ndarray,
    n_canonical: int,
) -> tuple[np.ndarray, int]:
    """Compute normalized canonical k-mer relative frequencies across all contigs in a FASTA."""
    p = Path(fasta_path)
    total_counts = np.zeros(n_canonical, dtype=np.int64)
    opener = gzip.open if p.name.endswith(".gz") else open
    with opener(p, "rt", encoding="utf-8") as handle:
        for rec in SeqIO.parse(handle, "fasta"):
            total_counts += count_canonical_kmers_in_sequence(str(rec.seq), k, raw_to_dense, n_canonical)

    total_kmers = int(total_counts.sum())
    if total_kmers == 0:
        return np.zeros(n_canonical, dtype=np.float32), 0
    freqs = (total_counts / float(total_kmers)).astype(np.float32)
    return freqs, total_kmers


def filter_kmers_by_doc_freq(
    freq_matrix: np.ndarray,
    labels: list[str],
    min_doc_freq: float,
    max_doc_freq: float,
) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Keep k-mer columns whose document prevalence lies within [min_doc_freq, max_doc_freq]."""
    doc_freq = (freq_matrix > 0).mean(axis=0)
    keep_mask = (doc_freq >= float(min_doc_freq)) & (doc_freq <= float(max_doc_freq))
    kept_labels = [lbl for lbl, k_flag in zip(labels, keep_mask) if k_flag]
    return freq_matrix[:, keep_mask], kept_labels, doc_freq


def render_m2_features_report(
    setup_manifest: dict[str, Any],
    amr_df: pd.DataFrame,
    amr_hits_df: pd.DataFrame,
    variant_snps_df: pd.DataFrame,
    kmer_df: pd.DataFrame,
    k: int,
    kmer_pre_filter: int,
    min_doc_freq: float,
    max_doc_freq: float,
    amr_sha256: str,
    kmer_sha256: str,
) -> str:
    """Render Milestone 2 Feature Engineering Report in Markdown."""
    amr_cols = [c for c in amr_df.columns if c not in {"genome_id", "isolate_key"}]
    homolog_cols = [c for c in amr_cols if c.startswith("homolog__")]
    variant_cols = [c for c in amr_cols if c.startswith("variant__")]
    kmer_cols = [c for c in kmer_df.columns if c not in {"genome_id", "isolate_key"}]

    n_genomes = len(amr_df)
    amr_mat = amr_df[amr_cols].to_numpy() if amr_cols else np.zeros((n_genomes, 0))
    amr_sparsity = (
        100.0 * (1.0 - float(amr_mat.sum()) / (n_genomes * len(amr_cols)))
        if amr_cols
        else 100.0
    )
    mean_amr_per_genome = float(amr_mat.sum(axis=1).mean()) if amr_cols else 0.0

    kmer_mat = kmer_df[kmer_cols].to_numpy() if kmer_cols else np.zeros((n_genomes, 0))
    kmer_zero_pct = 100.0 * float((kmer_mat == 0).sum()) / max(kmer_mat.size, 1)

    lines: list[str] = [
        "# Milestone 2 Genomic Feature Engineering Report",
        "",
        f"**Generated (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}  ",
        f"**Execution Architecture:** 100% Native Windows (`ADR-008`)  ",
        f"**CARD Release Version:** `{setup_manifest['card']['version']}` (`sha256:{setup_manifest['card']['archive_sha256']}`)  ",
        f"**NCBI BLAST+ Version:** `{setup_manifest['blast']['pinned_version']}` (`sha256:{setup_manifest['blast']['archive_sha256']}`)  ",
        "",
        "---",
        "",
        "## 1. Feature Matrix Summary (Strictly Aligned to `curated_genomes_qc.parquet`)",
        "",
        "| Feature Matrix | Output File | Shape (`rows x features`) | Missing / NaN | Sparsity (% Zero) | Notes |",
        "| --- | --- | --- | ---: | ---: | --- |",
        f"| AMR Determinants (`CARD`) | `data/processed/features_amr_genes.parquet` | `{n_genomes:,} x {len(amr_cols):,}` | `0` | `{amr_sparsity:.2f}%` | `{len(homolog_cols)}` homolog + `{len(variant_cols)}` SNP-verified variant features; mean `{mean_amr_per_genome:.2f}` active/genome |",
        f"| Canonical DNA `{k}`-mers | `data/processed/features_kmers.parquet` | `{len(kmer_df):,} x {len(kmer_cols):,}` | `0` | `{kmer_zero_pct:.2f}%` | Filtered from `{kmer_pre_filter:,}` canonical `{k}`-mers (`df` in `[{min_doc_freq}, {max_doc_freq}]`) |",
        "",
        "## 2. Top Detected Acquired AMR Genes (`protein_homolog_model`)",
        "",
        "| Feature Column | Detected Genomes (%) | Drug Class (CARD ARO) | AMR Gene Family |",
        "| --- | ---: | --- | --- |",
    ]

    if homolog_cols:
        counts = amr_df[homolog_cols].sum().sort_values(ascending=False).head(20)
        hit_meta = (
            amr_hits_df.drop_duplicates(subset=["feature_name"]).set_index("feature_name")
            if not amr_hits_df.empty
            else pd.DataFrame()
        )
        for col, cnt in counts.items():
            pct = 100.0 * float(cnt) / n_genomes
            d_cls = str(hit_meta.loc[col, "drug_class"]) if (not hit_meta.empty and col in hit_meta.index) else ""
            fam = str(hit_meta.loc[col, "amr_gene_family"]) if (not hit_meta.empty and col in hit_meta.index) else ""
            lines.append(f"| `{col}` | {int(cnt):,} ({pct:.1f}%) | {d_cls} | {fam} |")

    lines.extend([
        "",
        "## 3. Verified Resistance-Conferring SNPs (`protein_variant_model` + `snps.txt`)",
        "",
        "| Verified Variant Feature | Detected Genomes (%) | Reference Gene (`CARD`) | Mutation |",
        "| --- | ---: | --- | --- |",
    ])
    if variant_cols:
        v_counts = amr_df[variant_cols].sum().sort_values(ascending=False).head(20)
        v_meta = (
            variant_snps_df.drop_duplicates(subset=["feature_name"]).set_index("feature_name")
            if not variant_snps_df.empty
            else pd.DataFrame()
        )
        for col, cnt in v_counts.items():
            pct = 100.0 * float(cnt) / n_genomes
            short = str(v_meta.loc[col, "card_short_name"]) if (not v_meta.empty and col in v_meta.index) else ""
            mut = str(v_meta.loc[col, "mutation"]) if (not v_meta.empty and col in v_meta.index) else ""
            lines.append(f"| `{col}` | {int(cnt):,} ({pct:.1f}%) | {short} | `{mut}` |")
    else:
        lines.append("| *(none passing prevalence threshold)* | 0 | — | — |")

    lines.extend([
        "",
        "## 4. Reproducibility & Checksums",
        f"- `data/processed/card_aro_metadata.parquet`: `sha256:{setup_manifest['card']['aro_metadata_sha256']}`",
        f"- `data/processed/features_amr_genes.parquet`: `sha256:{amr_sha256}`",
        f"- `data/processed/features_kmers.parquet`: `sha256:{kmer_sha256}`",
        "",
        "> **Zero-Leakage Guarantee:** All M2 features were constructed strictly from genomic assemblies and reference databases (`CARD`) without accessing AST phenotype labels.",
        "",
    ])
    return "\n".join(lines)


def run_kmer_extraction_and_report(config_path: str | Path) -> dict[str, Any]:
    """Extract canonical k-mers for all curated genomes and write M2 summary report."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    log_path = Path(outputs["kmer_extract_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m2_extract_kmer_features")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    k_cfg = cfg["kmers"]
    k = int(k_cfg["k"])
    min_df = float(k_cfg["min_doc_freq"])
    max_df = float(k_cfg["max_doc_freq"])
    workers = int(k_cfg["workers"])

    genomes_df = pd.read_parquet(cfg["inputs"]["curated_genomes_parquet"])
    raw_to_dense, labels = build_canonical_kmer_lut(k)
    n_canonical = len(labels)
    logger.info("Extracting canonical %d-mers (%d features) across %d genomes (workers=%d)...", k, n_canonical, len(genomes_df), workers)

    fasta_paths = genomes_df["fasta_path"].astype(str).tolist()
    freq_matrix = np.zeros((len(genomes_df), n_canonical), dtype=np.float32)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {
            pool.submit(extract_kmer_profile_for_fasta, fp, k, raw_to_dense, n_canonical): idx
            for idx, fp in enumerate(fasta_paths)
        }
        done = 0
        for fut in as_completed(futs):
            idx = futs[fut]
            freqs, _ = fut.result()
            freq_matrix[idx] = freqs
            done += 1
            if done % 400 == 0 or done == len(fasta_paths):
                logger.info("k-mer extraction progress: %d/%d genomes", done, len(fasta_paths))

    filtered_mat, kept_labels, _ = filter_kmers_by_doc_freq(freq_matrix, labels, min_df, max_df)
    logger.info("Document-frequency filter [%s, %s]: %d -> %d canonical %d-mers", min_df, max_df, n_canonical, len(kept_labels), k)

    base_index = genomes_df[["genome_id", "isolate_key"]].copy().reset_index(drop=True)
    base_index["genome_id"] = base_index["genome_id"].astype(str)
    kmer_feat_df = pd.DataFrame(filtered_mat, columns=kept_labels)
    kmer_out_df = pd.concat([base_index, kmer_feat_df], axis=1)

    assert len(kmer_out_df) == len(genomes_df), "Row count mismatch in features_kmers"
    assert kmer_out_df["genome_id"].tolist() == genomes_df["genome_id"].astype(str).tolist(), "Index mismatch in features_kmers"
    assert not kmer_out_df.isna().any().any(), "NaNs detected in features_kmers"

    kmer_out_path = Path(outputs["features_kmers_parquet"])
    kmer_out_path.parent.mkdir(parents=True, exist_ok=True)
    kmer_out_df.to_parquet(kmer_out_path, index=False)
    kmer_sha = compute_sha256(kmer_out_path)

    # Render M2 summary report if AMR features already exist
    amr_path = Path(outputs["features_amr_genes_parquet"])
    with Path(outputs["setup_manifest_json"]).open("r", encoding="utf-8") as handle:
        setup_manifest = json.load(handle)

    if amr_path.exists():
        amr_df = pd.read_parquet(amr_path)
        amr_hits_df = pd.read_parquet(outputs["amr_hits_audit_parquet"])
        variant_snps_df = pd.read_parquet(outputs["variant_snps_audit_parquet"])
        amr_sha = compute_sha256(amr_path)
        report_md = render_m2_features_report(
            setup_manifest=setup_manifest,
            amr_df=amr_df,
            amr_hits_df=amr_hits_df,
            variant_snps_df=variant_snps_df,
            kmer_df=kmer_out_df,
            k=k,
            kmer_pre_filter=n_canonical,
            min_doc_freq=min_df,
            max_doc_freq=max_df,
            amr_sha256=amr_sha,
            kmer_sha256=kmer_sha,
        )
        report_path = Path(outputs["report_path"])
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(report_md, encoding="utf-8")
        logger.info("M2 features report written to %s", report_path)

    summary = {
        "n_genomes": int(len(kmer_out_df)),
        "k": k,
        "canonical_kmers_total": n_canonical,
        "canonical_kmers_kept": len(kept_labels),
        "features_kmers_sha256": kmer_sha,
    }
    logger.info("k-mer extraction complete: %s", json.dumps(summary))
    return summary


def render_report_from_outputs(config_path: str | Path) -> Path:
    """Render reports/m2_features_report.md from existing M2 parquet outputs."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    k_cfg = cfg["kmers"]
    with Path(outputs["setup_manifest_json"]).open("r", encoding="utf-8") as handle:
        setup_manifest = json.load(handle)

    amr_path = Path(outputs["features_amr_genes_parquet"])
    kmer_path = Path(outputs["features_kmers_parquet"])
    amr_df = pd.read_parquet(amr_path)
    amr_hits_df = pd.read_parquet(outputs["amr_hits_audit_parquet"])
    variant_snps_df = pd.read_parquet(outputs["variant_snps_audit_parquet"])
    kmer_out_df = pd.read_parquet(kmer_path)
    _, labels = build_canonical_kmer_lut(int(k_cfg["k"]))

    report_md = render_m2_features_report(
        setup_manifest=setup_manifest,
        amr_df=amr_df,
        amr_hits_df=amr_hits_df,
        variant_snps_df=variant_snps_df,
        kmer_df=kmer_out_df,
        k=int(k_cfg["k"]),
        kmer_pre_filter=len(labels),
        min_doc_freq=float(k_cfg["min_doc_freq"]),
        max_doc_freq=float(k_cfg["max_doc_freq"]),
        amr_sha256=compute_sha256(amr_path),
        kmer_sha256=compute_sha256(kmer_path),
    )
    report_path = Path(outputs["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report_md, encoding="utf-8")
    return report_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract canonical DNA k-mer features and generate M2 report.")
    parser.add_argument("--config", default="configs/m2_features.yaml", help="Path to M2 YAML config.")
    parser.add_argument(
        "--render-report-only",
        action="store_true",
        help="Render reports/m2_features_report.md from existing parquet outputs without recomputing k-mers.",
    )
    args = parser.parse_args()
    if args.render_report_only:
        report_path = render_report_from_outputs(args.config)
        print(json.dumps({"report_path": str(report_path)}, indent=2))
    else:
        summary = run_kmer_extraction_and_report(args.config)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
