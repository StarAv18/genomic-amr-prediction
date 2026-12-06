"""Milestone 1: BV-BRC Assembly Acquisition & Biopython Sequence QC.

Downloads .fna.gz genome assemblies keyed by BV-BRC genome_id for the
QC-passing curated cohort (via the BV-BRC genome_sequence FASTA API with
retry, bounded concurrency, resume support, and SHA-256 manifests), runs
Biopython sequence QC on every assembly, verifies WSL2 readiness for M2, and
generates reports/m1_curation_report.md.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import gzip
import hashlib
import json
import logging
import math
from pathlib import Path
import time
from typing import Any, Callable
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

from Bio import SeqIO
import numpy as np
import pandas as pd
import yaml

from src.m0_feasibility_audit import _parse_content_range_total, compute_sha256


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M1 curation and assembly QC."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def compute_n50(lengths: list[int]) -> int:
    """Compute N50 contig length from a list of positive contig lengths."""
    valid = sorted((int(x) for x in lengths if x > 0), reverse=True)
    if not valid:
        return 0
    total = sum(valid)
    half = total / 2.0
    cumsum = 0
    for length in valid:
        cumsum += length
        if cumsum >= half:
            return length
    return valid[-1]


def fetch_genome_fasta_via_api(
    genome_id: str,
    api_base_url: str,
    timeout_seconds: int = 60,
    max_retries: int = 3,
    page_size: int = 1000,
) -> bytes:
    """Fetch complete multi-contig FASTA bytes for a BV-BRC genome_id."""
    base = api_base_url.rstrip("/")
    encoded_gid = quote(str(genome_id).strip(), safe=".")
    headers = {
        "Accept": "application/dna+fasta",
        "User-Agent": "Project01-LineageAMR-M1Fetch/1.0",
    }

    chunks: list[bytes] = []
    offset = 0
    total_expected: int | None = None

    while True:
        url = f"{base}/genome_sequence/?eq(genome_id,{encoded_gid})&limit({page_size},{offset})"
        last_err: Exception | None = None
        page_bytes = b""
        content_range: str | None = None

        for attempt in range(1, max_retries + 1):
            req = Request(url, headers=headers, method="GET")
            try:
                with urlopen(req, timeout=timeout_seconds) as resp:
                    page_bytes = resp.read()
                    content_range = resp.headers.get("Content-Range")
                    last_err = None
                    break
            except (HTTPError, URLError, TimeoutError) as exc:
                last_err = exc
                if attempt < max_retries:
                    time.sleep(min(2 ** attempt, 8))

        if last_err is not None:
            raise RuntimeError(f"Failed FASTA fetch for {genome_id}: {last_err}")

        if total_expected is None:
            total_expected = _parse_content_range_total(content_range)

        if page_bytes.strip():
            chunks.append(page_bytes if page_bytes.endswith(b"\n") else page_bytes + b"\n")

        n_headers = page_bytes.count(b"\n>") + (1 if page_bytes.startswith(b">") else 0)
        offset += n_headers
        if n_headers == 0 or n_headers < page_size:
            break
        if total_expected is not None and offset >= total_expected:
            break

    combined = b"".join(chunks)
    if not combined.strip() or not combined.lstrip().startswith(b">"):
        raise ValueError(f"Empty or non-FASTA response for genome_id={genome_id}")
    return combined


def inspect_fasta_with_biopython(fasta_path: str | Path) -> dict[str, Any]:
    """Parse a .fna or .fna.gz file with Biopython SeqIO and compute sequence QC metrics."""
    path = Path(fasta_path)
    if not path.exists() or path.stat().st_size == 0:
        return {
            "parse_ok": False,
            "parse_error": "missing_or_empty_file",
            "seq_contig_count": 0,
            "seq_total_length": 0,
            "seq_n50": 0,
            "seq_gc_pct": 0.0,
            "seq_ambiguous_n_frac": 1.0,
        }

    lengths: list[int] = []
    gc_count = 0
    n_count = 0

    try:
        opener = gzip.open if path.name.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                seq_str = str(record.seq).upper()
                seq_len = len(seq_str)
                if seq_len == 0:
                    continue
                lengths.append(seq_len)
                gc_count += seq_str.count("G") + seq_str.count("C")
                n_count += seq_str.count("N")
    except Exception as exc:
        return {
            "parse_ok": False,
            "parse_error": f"{type(exc).__name__}: {exc}",
            "seq_contig_count": 0,
            "seq_total_length": 0,
            "seq_n50": 0,
            "seq_gc_pct": 0.0,
            "seq_ambiguous_n_frac": 1.0,
        }

    total_len = sum(lengths)
    if total_len == 0 or not lengths:
        return {
            "parse_ok": False,
            "parse_error": "zero_bp_fasta",
            "seq_contig_count": 0,
            "seq_total_length": 0,
            "seq_n50": 0,
            "seq_gc_pct": 0.0,
            "seq_ambiguous_n_frac": 1.0,
        }

    return {
        "parse_ok": True,
        "parse_error": "",
        "seq_contig_count": int(len(lengths)),
        "seq_total_length": int(total_len),
        "seq_n50": int(compute_n50(lengths)),
        "seq_gc_pct": round(100.0 * gc_count / total_len, 4),
        "seq_ambiguous_n_frac": round(n_count / total_len, 6),
    }


def evaluate_sequence_qc(metrics: dict[str, Any], seq_qc_cfg: dict[str, Any]) -> tuple[str, str]:
    """Evaluate Biopython sequence metrics against configured thresholds."""
    if not metrics.get("parse_ok", False):
        return "FAIL", str(metrics.get("parse_error", "parse_error"))

    reasons: list[str] = []
    contigs = int(metrics["seq_contig_count"])
    length = int(metrics["seq_total_length"])
    n50 = int(metrics["seq_n50"])
    gc = float(metrics["seq_gc_pct"])
    n_frac = float(metrics["seq_ambiguous_n_frac"])

    if contigs < int(seq_qc_cfg["min_contigs"]) or contigs > int(seq_qc_cfg["max_contigs"]):
        reasons.append(f"seq_contigs={contigs}")
    if length < int(seq_qc_cfg["min_genome_length"]) or length > int(seq_qc_cfg["max_genome_length"]):
        reasons.append(f"seq_length={length}")
    if n50 < int(seq_qc_cfg["min_n50"]):
        reasons.append(f"low_n50={n50}")
    if n_frac > float(seq_qc_cfg["max_ambiguous_n_frac"]):
        reasons.append(f"high_n_frac={n_frac}")
    if gc < float(seq_qc_cfg["min_gc_pct"]) or gc > float(seq_qc_cfg["max_gc_pct"]):
        reasons.append(f"out_of_range_gc={gc}")

    if reasons:
        return "FAIL", ";".join(reasons)
    return "PASS", "PASS"


def stratified_subsample_genomes(
    genomes_df: pd.DataFrame,
    max_genomes: int,
    stratify_by: list[str],
    random_seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Deterministically subsample genomes proportionally across strata (Hamilton allocation).

    Preserves lineage proportions (e.g., MLST) while giving rare/singleton strata
    seeded stochastic representation without submission-order bias.
    """
    n_total = len(genomes_df)
    if max_genomes <= 0 or n_total <= max_genomes:
        return genomes_df.sort_values("genome_id").reset_index(drop=True), {
            "applied": False,
            "input_genomes": int(n_total),
            "selected_genomes": int(n_total),
            "max_genomes": int(max_genomes),
            "stratify_by": stratify_by,
            "random_seed": int(random_seed),
            "n_strata_input": 0,
            "n_strata_selected": 0,
        }

    df = genomes_df.sort_values("genome_id").reset_index(drop=True).copy()
    strata_cols = list(stratify_by)
    for col in strata_cols:
        if col not in df.columns:
            df[col] = "<missing>"
        else:
            df[col] = df[col].fillna("<missing>").astype(str).str.strip().replace("", "<missing>")

    grouped = list(df.groupby(strata_cols, sort=True))
    rng = np.random.default_rng(int(random_seed))

    # Assign shuffled tie-breaker per stratum so remainder slots among ties are unbiased
    tie_breakers = rng.permutation(len(grouped))
    strata_records: list[dict[str, Any]] = []
    for idx, (key, grp) in enumerate(grouped):
        num = max_genomes * len(grp)
        base_alloc = min(len(grp), num // n_total)
        remainder = num % n_total
        strata_records.append(
            {
                "idx": idx,
                "key": key,
                "grp": grp,
                "alloc": base_alloc,
                "remainder": remainder,
                "tie": int(tie_breakers[idx]),
            }
        )

    remaining = max_genomes - sum(r["alloc"] for r in strata_records)
    if remaining > 0:
        candidates = [r for r in strata_records if r["alloc"] < len(r["grp"])]
        candidates.sort(key=lambda r: (-r["remainder"], r["tie"]))
        for r in candidates[:remaining]:
            r["alloc"] += 1

    sampled_parts: list[pd.DataFrame] = []
    for r in strata_records:
        k = r["alloc"]
        if k <= 0:
            continue
        grp = r["grp"]
        if k == len(grp):
            sampled_parts.append(grp)
        else:
            chosen_pos = rng.choice(len(grp), size=k, replace=False)
            sampled_parts.append(grp.iloc[np.sort(chosen_pos)])

    sampled_df = pd.concat(sampled_parts, ignore_index=True).sort_values("genome_id").reset_index(drop=True)
    n_strata_selected = sum(1 for r in strata_records if r["alloc"] > 0)

    return sampled_df, {
        "applied": True,
        "input_genomes": int(n_total),
        "selected_genomes": int(len(sampled_df)),
        "max_genomes": int(max_genomes),
        "stratify_by": strata_cols,
        "random_seed": int(random_seed),
        "n_strata_input": int(len(grouped)),
        "n_strata_selected": int(n_strata_selected),
    }


def download_and_qc_one_genome(
    genome_id: str,
    assemblies_dir: Path,
    api_base_url: str,
    timeout_seconds: int,
    max_retries: int,
    request_delay_seconds: float,
    seq_qc_cfg: dict[str, Any],
    fetcher: Callable[[str, str, int, int], bytes] = fetch_genome_fasta_via_api,
) -> dict[str, Any]:
    """Download (or resume existing) .fna.gz for one genome_id and run Biopython QC."""
    out_path = assemblies_dir / f"{genome_id}.fna.gz"
    tmp_path = assemblies_dir / f"{genome_id}.fna.gz.tmp"
    download_status = "resumed"
    download_error = ""

    if not out_path.exists() or out_path.stat().st_size == 0:
        if request_delay_seconds > 0:
            time.sleep(request_delay_seconds)
        try:
            fasta_bytes = fetcher(genome_id, api_base_url, timeout_seconds, max_retries)
            with gzip.open(tmp_path, "wb", compresslevel=6) as gz_out:
                gz_out.write(fasta_bytes)
            tmp_path.replace(out_path)
            download_status = "downloaded"
        except Exception as exc:
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            return {
                "genome_id": genome_id,
                "fasta_path": "",
                "file_size_bytes": 0,
                "sha256": "",
                "download_status": "failed",
                "download_error": f"{type(exc).__name__}: {exc}",
                "parse_ok": False,
                "parse_error": "download_failed",
                "seq_contig_count": 0,
                "seq_total_length": 0,
                "seq_n50": 0,
                "seq_gc_pct": 0.0,
                "seq_ambiguous_n_frac": 1.0,
                "sequence_qc_status": "FAIL",
                "sequence_qc_reasons": "download_failed",
            }

    metrics = inspect_fasta_with_biopython(out_path)
    if not metrics["parse_ok"] and download_status == "resumed":
        # Corrupt cached file: re-fetch once
        try:
            fasta_bytes = fetcher(genome_id, api_base_url, timeout_seconds, max_retries)
            with gzip.open(tmp_path, "wb", compresslevel=6) as gz_out:
                gz_out.write(fasta_bytes)
            tmp_path.replace(out_path)
            download_status = "redownloaded"
            metrics = inspect_fasta_with_biopython(out_path)
        except Exception as exc:
            download_error = f"{type(exc).__name__}: {exc}"

    qc_status, qc_reasons = evaluate_sequence_qc(metrics, seq_qc_cfg)
    return {
        "genome_id": genome_id,
        "fasta_path": str(out_path),
        "file_size_bytes": int(out_path.stat().st_size) if out_path.exists() else 0,
        "sha256": compute_sha256(out_path) if out_path.exists() else "",
        "download_status": download_status,
        "download_error": download_error,
        **metrics,
        "sequence_qc_status": qc_status,
        "sequence_qc_reasons": qc_reasons,
    }


def render_m1_curation_report(
    attrition: dict[str, Any],
    subsampling_summary: dict[str, Any],
    manifest_df: pd.DataFrame,
    curated_genomes_df: pd.DataFrame,
    final_phenotypes_df: pd.DataFrame,
    final_intermediate_df: pd.DataFrame,
) -> str:
    """Render Milestone 1 Curation & Assembly QC Report in Markdown."""
    s1 = attrition["stage_1_provenance"]
    s2 = attrition["stage_2_other_or_missing_audit"]
    s2b = attrition["stage_2b_valid_categorical_rsi"]
    s3 = attrition["stage_3_genome_metadata_qc"]
    s4 = attrition["stage_4_isolate_resolution"]

    n_dl_ok = int((manifest_df["download_status"] != "failed").sum()) if not manifest_df.empty else 0
    n_dl_fail = int((manifest_df["download_status"] == "failed").sum()) if not manifest_df.empty else 0
    n_seq_pass = int((manifest_df["sequence_qc_status"] == "PASS").sum()) if not manifest_df.empty else 0
    n_seq_fail = int((manifest_df["sequence_qc_status"] == "FAIL").sum()) if not manifest_df.empty else 0

    lines: list[str] = [
        "# Milestone 1 Curation, Assembly Acquisition & Sequence QC Report",
        "",
        f"**Generated (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}  ",
        f"**Target Species:** *Klebsiella pneumoniae* (NCBI Taxon ID `573`)  ",
        f"**Execution Architecture:** 100% Native Windows Python 3.12 (`ADR-008`)  ",
        f"**M1 Cohort Gate:** **{'PASS' if n_seq_pass >= 1500 and not final_phenotypes_df.empty else 'REVIEW_REQUIRED'}**",
        "",
        "---",
        "",
        "## 1. Step-by-Step Retention & Attrition Funnel",
        "",
        "| Stage | Description | Records / Pairs | Unique Genomes | Notes |",
        "| --- | --- | ---: | ---: | --- |",
        f"| 0 | Raw BV-BRC `genome_amr` query (4-drug panel) | {s1['total_raw_records']:,} | — | Includes computational predictions |",
        f"| 1 | Provenance filter (`evidence == 'Laboratory Method'`) | {s1['measured_records']:,} | — | Excluded {s1['excluded_records']:,} non-measured rows |",
        f"| 2 | Exclude `OTHER_OR_MISSING` (no categorical R/S/I) | {s2b['records']:,} | {s2b['unique_genomes']:,} | Excluded {s2['total_other_or_missing_records']:,} MIC-only rows without inference |",
        f"| 3 | Genome metadata QC (non-Deprecated, CheckM, contigs, length) | {s4['records_after_genome_qc']:,} | {s3['passed_genomes']:,} | Failed metadata QC: {s3['failed_genomes']:,} genomes |",
        f"| 4 | BioSample isolate deduplication & conflict removal (full cohort) | {s4['total_clean_binary_isolate_drug_pairs']:,} | {s4['selected_representative_genomes_for_download']:,} | Collapsed {s4['duplicate_genomes_collapsed_by_biosample']:,} duplicate genomes; {s4['total_intermediate_isolate_drug_pairs']:,} `I` pairs; {s4['total_conflict_isolate_drug_pairs']:,} conflicts |",
        f"| 4b | Deterministic lineage-stratified cohort cap (`stratify_by={subsampling_summary.get('stratify_by')}`, `seed={subsampling_summary.get('random_seed')}`) | — | {subsampling_summary['selected_genomes']:,} | Preserved {subsampling_summary.get('n_strata_selected', 0):,}/{subsampling_summary.get('n_strata_input', 0):,} MLST strata (`ADR-009`) |",
        f"| 5 | Assembly download & Biopython sequence QC (`PASS`) | {len(final_phenotypes_df):,} | {n_seq_pass:,} | Download failed: {n_dl_fail:,}; sequence QC failed: {n_seq_fail:,} |",
        "",
        "### Genome Metadata QC Failure Breakdown (`Stage 3`)",
        f"- Exclusion flags (non-exclusive): `{json.dumps(s3['individual_failure_flags'])}`",
        "",
        "## 2. Audit of `OTHER_OR_MISSING` Phenotype Rows (No Inference Applied)",
        f"- **Total excluded `OTHER_OR_MISSING` records:** {s2['total_other_or_missing_records']:,} across {s2.get('unique_genomes', 0):,} unique genomes",
        f"- **Raw value breakdown:** `{json.dumps(s2['raw_value_breakdown'])}`",
        f"- **With quantitative MIC (`measurement` present):** {s2['with_mic_measurement']:,} (with both MIC + `testing_standard`: {s2['with_mic_and_testing_standard']:,})",
        f"- **Without MIC measurement:** {s2['without_mic_measurement']:,}",
        f"- **By antibiotic:** `{json.dumps(s2['by_antibiotic'])}`",
        "- **Policy:** Per strict label provenance (`ADR-006`), none of these rows were computationally converted to S/I/R labels.",
        "",
        "## 3. Final Curated Cohort by Antibiotic (Post-Cap & Post-Sequence QC)",
        "",
        "| Antibiotic | Clean Binary Isolates | Resistant (`y=1`) | Susceptible (`y=0`) | R Prevalence (%) | Intermediate (`I`, Separate) | Pre-Cap Conflicts Excluded |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    for drug in sorted(s4["per_antibiotic"].keys()):
        d_pre = s4["per_antibiotic"][drug]
        d_post = final_phenotypes_df[final_phenotypes_df["antibiotic"] == drug] if not final_phenotypes_df.empty else final_phenotypes_df
        i_post = final_intermediate_df[final_intermediate_df["antibiotic"] == drug] if not final_intermediate_df.empty else final_intermediate_df
        n_tot = int(len(d_post))
        n_r = int((d_post["y"] == 1).sum()) if n_tot > 0 else 0
        n_s = int((d_post["y"] == 0).sum()) if n_tot > 0 else 0
        n_i = int(len(i_post))
        r_pct = round(100.0 * n_r / n_tot, 2) if n_tot > 0 else 0.0
        lines.append(
            f"| {drug} | {n_tot:,} | {n_r:,} | {n_s:,} | {r_pct:.2f}% | "
            f"{n_i:,} | "
            f"{d_pre['conflict_isolates_excluded']:,} |"
        )

    lines.extend([
        "",
        "## 4. Assembly Acquisition & Biopython Sequence QC Summary",
        f"- **Attempted downloads (stratified cohort):** {len(manifest_df):,}",
        f"- **Downloads succeeded:** {n_dl_ok:,} | **Downloads failed:** {n_dl_fail:,}",
        f"- **Sequence QC PASS:** {n_seq_pass:,} | **Sequence QC FAIL:** {n_seq_fail:,}",
        "",
    ])

    passed_m = manifest_df[manifest_df["sequence_qc_status"] == "PASS"] if not manifest_df.empty else manifest_df
    if not passed_m.empty:
        lines.extend([
            "| Metric (QC-Passing Assemblies) | Min | P10 | Median | P90 | Max |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ])
        for col, label in [
            ("seq_total_length", "Assembly Length (bp)"),
            ("seq_contig_count", "Contig Count"),
            ("seq_n50", "Contig N50 (bp)"),
            ("seq_gc_pct", "GC Content (%)"),
            ("seq_ambiguous_n_frac", "Ambiguous `N` Fraction"),
        ]:
            s = pd.to_numeric(passed_m[col], errors="coerce").dropna()
            lines.append(
                f"| {label} | {s.min():,.4g} | {s.quantile(0.10):,.4g} | "
                f"{s.median():,.4g} | {s.quantile(0.90):,.4g} | {s.max():,.4g} |"
            )

    failed_m = manifest_df[manifest_df["sequence_qc_status"] == "FAIL"] if not manifest_df.empty else manifest_df
    if not failed_m.empty:
        fail_reasons = failed_m["sequence_qc_reasons"].value_counts().head(10).to_dict()
        lines.extend([
            "",
            f"- **Sequence QC failure reason breakdown:** `{json.dumps({str(k): int(v) for k, v in fail_reasons.items()})}`",
        ])

    lines.extend([
        "",
        "## 5. Native Windows Architecture (No WSL2)",
        "- Per `ADR-008`, the pipeline runs **100% natively on Windows** without Ubuntu/WSL2.",
        "- M2 feature extraction will use versioned **CARD + native Windows BLAST+ / Python** sequence matching and k-mer representations; M3 clustering will use **MLST + Python k-mer/ANI similarity clustering**.",
        "",
        "## 6. Curated Outputs",
        f"- Curated binary phenotypes (post-cap, post-QC): `data/processed/curated_amr_phenotypes.parquet` ({len(final_phenotypes_df):,} isolate-drug rows)",
        f"- Full pre-cap curated phenotypes (6,808-genome cohort): `data/interim/m1_phenotypes_full_pre_cap.parquet`",
        f"- Curated QC-passing genomes: `data/processed/curated_genomes_qc.parquet` ({len(curated_genomes_df):,} genomes)",
        "",
    ])
    return "\n".join(lines)


def run_fetch_and_qc(config_path: str | Path) -> dict[str, Any]:
    """Subsample cohort if configured, download curated FASTAs, run Biopython QC, and write report."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    log_path = Path(outputs["fetch_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m1_fetch_assemblies")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(formatter)
    sh = logging.StreamHandler()
    sh.setFormatter(formatter)
    logger.addHandler(fh)
    logger.addHandler(sh)

    pre_genomes_df = pd.read_parquet(outputs["curated_genomes_pre_download_parquet"])
    pre_cap_pheno_path = Path(outputs["pre_cap_phenotypes_parquet"])
    if pre_cap_pheno_path.exists():
        pheno_df = pd.read_parquet(pre_cap_pheno_path)
    else:
        pheno_df = pd.read_parquet(outputs["curated_phenotypes_parquet"])
        pre_cap_pheno_path.parent.mkdir(parents=True, exist_ok=True)
        pheno_df.to_parquet(pre_cap_pheno_path, index=False)

    inter_df = pd.read_parquet(outputs["intermediate_phenotypes_parquet"])
    with Path(outputs["phenotype_attrition_json"]).open("r", encoding="utf-8") as handle:
        attrition = json.load(handle)

    sub_cfg = cfg.get("subsampling", {})
    if sub_cfg.get("enabled", False):
        target_genomes_df, sub_summary = stratified_subsample_genomes(
            pre_genomes_df,
            max_genomes=int(sub_cfg["max_genomes"]),
            stratify_by=list(sub_cfg["stratify_by"]),
            random_seed=int(sub_cfg["random_seed"]),
        )
        strat_path = Path(outputs["stratified_genomes_parquet"])
        strat_path.parent.mkdir(parents=True, exist_ok=True)
        target_genomes_df.to_parquet(strat_path, index=False)
        logger.info("Lineage-stratified subsampling applied: %s", json.dumps(sub_summary))
    else:
        target_genomes_df = pre_genomes_df.copy()
        sub_summary = {
            "applied": False,
            "input_genomes": int(len(pre_genomes_df)),
            "selected_genomes": int(len(pre_genomes_df)),
            "stratify_by": [],
            "random_seed": None,
            "n_strata_input": 0,
            "n_strata_selected": 0,
        }

    dl_cfg = cfg["assembly_download"]
    seq_qc_cfg = cfg["sequence_qc"]
    assemblies_dir = Path(dl_cfg["assemblies_dir"])
    assemblies_dir.mkdir(parents=True, exist_ok=True)

    genome_ids = sorted(target_genomes_df["genome_id"].astype(str).unique().tolist())
    n_cached = sum(1 for gid in genome_ids if (assemblies_dir / f"{gid}.fna.gz").exists() and (assemblies_dir / f"{gid}.fna.gz").stat().st_size > 0)
    logger.info(
        "Starting download & Biopython QC for %d curated representative genomes (%d already cached, workers=%d)...",
        len(genome_ids),
        n_cached,
        int(dl_cfg["max_workers"]),
    )

    manifest_rows: list[dict[str, Any]] = []
    max_workers = int(dl_cfg["max_workers"])
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {
            pool.submit(
                download_and_qc_one_genome,
                gid,
                assemblies_dir,
                str(dl_cfg["api_base_url"]),
                int(dl_cfg["timeout_seconds"]),
                int(dl_cfg["max_retries"]),
                float(dl_cfg["request_delay_seconds"]),
                seq_qc_cfg,
            ): gid
            for gid in genome_ids
        }
        completed = 0
        for fut in as_completed(futures):
            row = fut.result()
            manifest_rows.append(row)
            completed += 1
            if completed % 200 == 0 or completed == len(genome_ids):
                n_fail = sum(1 for r in manifest_rows if r["download_status"] == "failed")
                n_qc_pass = sum(1 for r in manifest_rows if r["sequence_qc_status"] == "PASS")
                logger.info(
                    "Progress: %d/%d genomes processed (seq_qc_pass=%d, download_failed=%d)",
                    completed,
                    len(genome_ids),
                    n_qc_pass,
                    n_fail,
                )

    manifest_df = pd.DataFrame(manifest_rows).sort_values("genome_id").reset_index(drop=True)
    manifest_path = Path(outputs["assembly_manifest_parquet"])
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_df.to_parquet(manifest_path, index=False)

    # Merge sequence QC back onto target genomes and filter final phenotypes to sequence-QC PASS
    passed_manifest = manifest_df[manifest_df["sequence_qc_status"] == "PASS"].copy()
    curated_genomes_df = target_genomes_df.merge(
        passed_manifest[
            [
                "genome_id",
                "fasta_path",
                "file_size_bytes",
                "sha256",
                "seq_contig_count",
                "seq_total_length",
                "seq_n50",
                "seq_gc_pct",
                "seq_ambiguous_n_frac",
                "sequence_qc_status",
            ]
        ],
        on="genome_id",
        how="inner",
    )
    curated_genomes_path = Path(outputs["curated_genomes_qc_parquet"])
    curated_genomes_path.parent.mkdir(parents=True, exist_ok=True)
    curated_genomes_df.to_parquet(curated_genomes_path, index=False)

    passed_gids = set(curated_genomes_df["genome_id"].astype(str).tolist())
    final_pheno_df = pheno_df[pheno_df["representative_genome_id"].astype(str).isin(passed_gids)].copy()
    final_pheno_df.to_parquet(outputs["curated_phenotypes_parquet"], index=False)

    final_inter_df = (
        inter_df[inter_df["representative_genome_id"].astype(str).isin(passed_gids)].copy()
        if not inter_df.empty
        else inter_df
    )
    final_inter_df.to_parquet(outputs["intermediate_phenotypes_parquet"], index=False)

    report_md = render_m1_curation_report(
        attrition=attrition,
        subsampling_summary=sub_summary,
        manifest_df=manifest_df,
        curated_genomes_df=curated_genomes_df,
        final_phenotypes_df=final_pheno_df,
        final_intermediate_df=final_inter_df,
    )
    report_path = Path(outputs["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report_md, encoding="utf-8")

    summary = {
        "subsampling": sub_summary,
        "attempted_genomes": int(len(genome_ids)),
        "download_failed": int((manifest_df["download_status"] == "failed").sum()),
        "sequence_qc_passed": int(len(curated_genomes_df)),
        "sequence_qc_failed": int((manifest_df["sequence_qc_status"] == "FAIL").sum()),
        "final_binary_phenotype_rows": int(len(final_pheno_df)),
        "curated_genomes_sha256": compute_sha256(curated_genomes_path),
        "curated_phenotypes_sha256": compute_sha256(outputs["curated_phenotypes_parquet"]),
    }
    logger.info("Milestone 1 fetch & QC complete: %s", json.dumps(summary))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Milestone 1 assembly download & Biopython QC.")
    parser.add_argument("--config", default="configs/m1_curation.yaml", help="Path to M1 YAML config.")
    args = parser.parse_args()
    summary = run_fetch_and_qc(args.config)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
