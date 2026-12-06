"""Milestone 0: Reproducible Data Feasibility Audit for Measured AMR Phenotypes.

Queries the BV-BRC Data API (or loads local fixture tables during testing) for a
configured pathogen and antibiotic panel, enforces strict provenance filtering for
measured laboratory AST/antibiogram phenotypes, evaluates isolate-level deduplication
and conflict rates, audits lineage/grouping metadata coverage, and determines
whether the dataset passes the M0 Acceptance Gate.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import time
from typing import Any, Callable
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

import pandas as pd
import yaml


AMR_SELECT_FIELDS = [
    "id",
    "genome_id",
    "genome_name",
    "taxon_id",
    "antibiotic",
    "resistant_phenotype",
    "measurement",
    "measurement_sign",
    "measurement_unit",
    "laboratory_typing_method",
    "laboratory_typing_platform",
    "testing_standard",
    "testing_standard_year",
    "evidence",
    "computational_method",
    "pmid",
    "source",
]

GENOME_SELECT_FIELDS = [
    "genome_id",
    "genome_name",
    "taxon_id",
    "biosample_accession",
    "bioproject_accession",
    "assembly_accession",
    "strain",
    "mlst",
    "genome_status",
    "contigs",
    "genome_length",
    "checkm_completeness",
    "checkm_contamination",
    "isolation_country",
    "collection_year",
    "host_name",
]


@dataclass(frozen=True)
class GateConfig:
    """Acceptance gate thresholds for Milestone 0."""

    min_measured_isolates_per_drug: int
    min_minority_class_isolates_per_drug: int
    min_drugs_passing_gate: int
    min_lineage_metadata_coverage_pct: float


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M0 feasibility audit."""
    path = Path(config_path)
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def compute_sha256(file_path: str | Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with Path(file_path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _is_nonempty(series: pd.Series) -> pd.Series:
    """Return boolean mask of non-null, non-empty string values."""
    if series.empty:
        return pd.Series(dtype=bool, index=series.index)
    return series.notna() & series.astype(str).str.strip().ne("") & series.astype(str).str.lower().ne("nan") & series.astype(str).str.lower().ne("none")


def _clean_str_col(df: pd.DataFrame, col: str) -> pd.Series:
    """Return stripped string series with missing values represented as empty strings."""
    if col not in df.columns:
        return pd.Series("", index=df.index, dtype="object")
    s = df[col].fillna("").astype(str).str.strip()
    return s.mask(s.str.lower().isin(["nan", "none", "null"]), "")


def _http_get_json(
    url: str,
    timeout_seconds: int = 60,
    max_retries: int = 3,
) -> tuple[list[dict[str, Any]], str | None]:
    """Perform an HTTP GET returning parsed JSON list and Content-Range header."""
    headers = {
        "Accept": "application/json",
        "User-Agent": "Project01-LineageAMR-M0Audit/1.0",
    }
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        req = Request(url, headers=headers, method="GET")
        try:
            with urlopen(req, timeout=timeout_seconds) as resp:
                raw_bytes = resp.read()
                content_range = resp.headers.get("Content-Range")
                payload = json.loads(raw_bytes.decode("utf-8"))
                if not isinstance(payload, list):
                    raise ValueError(f"Expected JSON list from {url}, got {type(payload).__name__}")
                return payload, content_range
        except (HTTPError, URLError, TimeoutError, ValueError) as exc:
            last_err = exc
            if attempt < max_retries:
                time.sleep(min(2 ** attempt, 8))
    raise RuntimeError(f"Failed GET {url} after {max_retries} attempts: {last_err}")


def _parse_content_range_total(content_range: str | None) -> int | None:
    """Extract total count from HTTP Content-Range header like 'items 0-2499/12345'."""
    if not content_range or "/" not in content_range:
        return None
    total_part = content_range.rsplit("/", 1)[-1].strip()
    if total_part.isdigit():
        return int(total_part)
    return None


def fetch_bvbrc_amr_records(
    api_base_url: str,
    taxon_id: int,
    antibiotics: list[str],
    page_size: int = 2500,
    timeout_seconds: int = 60,
    max_retries: int = 3,
    fetcher: Callable[[str, int, int], tuple[list[dict[str, Any]], str | None]] = _http_get_json,
    logger: logging.Logger | None = None,
) -> pd.DataFrame:
    """Fetch all BV-BRC genome_amr records for a taxon_id and list of antibiotics."""
    all_rows: list[dict[str, Any]] = []
    select_clause = f"select({','.join(AMR_SELECT_FIELDS)})"
    base = api_base_url.rstrip("/")

    for drug in antibiotics:
        offset = 0
        total_expected: int | None = None
        encoded_drug = quote(drug, safe="")
        while True:
            rql = f"and(eq(taxon_id,{int(taxon_id)}),eq(antibiotic,{encoded_drug}))"
            url = f"{base}/genome_amr/?{rql}&{select_clause}&limit({page_size},{offset})"
            rows, content_range = fetcher(url, timeout_seconds, max_retries)
            if total_expected is None:
                total_expected = _parse_content_range_total(content_range)
                if logger is not None:
                    logger.info("BV-BRC genome_amr query drug=%s expected_total=%s", drug, total_expected)
            if not rows:
                break
            all_rows.extend(rows)
            offset += len(rows)
            if len(rows) < page_size:
                break
            if total_expected is not None and offset >= total_expected:
                break

    if not all_rows:
        return pd.DataFrame(columns=AMR_SELECT_FIELDS)
    df = pd.DataFrame(all_rows)
    for col in AMR_SELECT_FIELDS:
        if col not in df.columns:
            df[col] = None
    return df[AMR_SELECT_FIELDS]


def fetch_bvbrc_genome_metadata(
    api_base_url: str,
    genome_ids: list[str],
    batch_size: int = 150,
    timeout_seconds: int = 60,
    max_retries: int = 3,
    fetcher: Callable[[str, int, int], tuple[list[dict[str, Any]], str | None]] = _http_get_json,
    logger: logging.Logger | None = None,
) -> pd.DataFrame:
    """Fetch BV-BRC genome metadata for a deduplicated list of genome_id values."""
    unique_ids = sorted({str(gid).strip() for gid in genome_ids if pd.notna(gid) and str(gid).strip()})
    if not unique_ids:
        return pd.DataFrame(columns=GENOME_SELECT_FIELDS)

    all_rows: list[dict[str, Any]] = []
    select_clause = f"select({','.join(GENOME_SELECT_FIELDS)})"
    base = api_base_url.rstrip("/")

    for start in range(0, len(unique_ids), batch_size):
        batch = unique_ids[start : start + batch_size]
        encoded_ids = ",".join(quote(gid, safe=".") for gid in batch)
        rql = f"in(genome_id,({encoded_ids}))"
        url = f"{base}/genome/?{rql}&{select_clause}&limit({max(len(batch) * 2, 500)},0)"
        rows, _ = fetcher(url, timeout_seconds, max_retries)
        all_rows.extend(rows)
        if logger is not None and ((start // batch_size) % 10 == 0 or start + batch_size >= len(unique_ids)):
            logger.info(
                "Fetched genome metadata batch %d-%d of %d (cumulative rows=%d)",
                start + 1,
                min(start + batch_size, len(unique_ids)),
                len(unique_ids),
                len(all_rows),
            )

    if not all_rows:
        return pd.DataFrame(columns=GENOME_SELECT_FIELDS)
    df = pd.DataFrame(all_rows)
    for col in GENOME_SELECT_FIELDS:
        if col not in df.columns:
            df[col] = None
    return df[GENOME_SELECT_FIELDS].drop_duplicates(subset=["genome_id"])


def filter_measured_ast(
    amr_df: pd.DataFrame,
    allowed_evidence: list[str],
    excluded_typing_methods: list[str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Filter raw AMR records strictly to measured laboratory AST/antibiogram phenotypes.

    Returns the filtered DataFrame and a provenance summary dictionary detailing
    excluded computational predictions and evidence/typing-method distributions.
    """
    if amr_df.empty:
        return amr_df.copy(), {
            "total_raw_records": 0,
            "measured_records": 0,
            "excluded_records": 0,
            "evidence_counts": {},
            "typing_method_counts_raw": {},
            "excluded_reasons": {},
        }

    df = amr_df.copy()
    evidence_clean = _clean_str_col(df, "evidence")
    typing_clean = _clean_str_col(df, "laboratory_typing_method")
    comp_method_clean = _clean_str_col(df, "computational_method")

    allowed_lower = {v.strip().lower() for v in allowed_evidence}
    excluded_typing_lower = {v.strip().lower() for v in excluded_typing_methods}

    is_allowed_evidence = evidence_clean.str.lower().isin(allowed_lower)
    is_excluded_typing = typing_clean.str.lower().isin(excluded_typing_lower)
    has_comp_method = comp_method_clean.ne("")

    keep_mask = is_allowed_evidence & (~is_excluded_typing) & (~has_comp_method)

    evidence_counts = (
        evidence_clean.replace("", "<missing>").value_counts().to_dict()
    )
    typing_counts_raw = (
        typing_clean.replace("", "<missing>").value_counts().to_dict()
    )

    excluded_reasons = {
        "evidence_not_laboratory_method": int((~is_allowed_evidence).sum()),
        "excluded_typing_method": int((is_allowed_evidence & is_excluded_typing).sum()),
        "non_empty_computational_method": int((is_allowed_evidence & (~is_excluded_typing) & has_comp_method).sum()),
    }

    filtered = df.loc[keep_mask].copy()
    provenance_summary = {
        "total_raw_records": int(len(df)),
        "measured_records": int(len(filtered)),
        "excluded_records": int((~keep_mask).sum()),
        "evidence_counts": {str(k): int(v) for k, v in evidence_counts.items()},
        "typing_method_counts_raw": {str(k): int(v) for k, v in typing_counts_raw.items()},
        "excluded_reasons": excluded_reasons,
    }
    return filtered, provenance_summary


def normalize_phenotype_series(
    series: pd.Series,
    mapping: dict[str, str],
) -> pd.Series:
    """Map raw resistant_phenotype strings to canonical R, S, I, or OTHER_OR_MISSING."""
    lowered_map = {k.strip().lower(): v.strip().upper() for k, v in mapping.items()}
    cleaned = series.fillna("").astype(str).str.strip().str.lower()
    return cleaned.map(lambda val: lowered_map.get(val, "OTHER_OR_MISSING"))


def build_isolate_level_labels(
    measured_amr_df: pd.DataFrame,
    genome_df: pd.DataFrame,
    phenotype_mapping: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Join measured AMR records with genome metadata and resolve isolate-level labels.

    Grouping key is `biosample_accession` when non-empty, falling back to `genome_id`.
    Conflicting S/I/R phenotypes within the same `(isolate_key, antibiotic)` are
    explicitly flagged as `CONFLICT` rather than arbitrarily resolved.
    """
    if measured_amr_df.empty:
        empty_cols = [
            "isolate_key",
            "isolate_key_source",
            "antibiotic",
            "resolved_phenotype",
            "n_records",
            "n_genomes",
            "has_mic",
            "testing_standard",
            "laboratory_typing_method",
        ]
        return pd.DataFrame(columns=empty_cols), {
            "unique_genomes_in_measured_ast": 0,
            "unique_isolates_in_measured_ast": 0,
            "biosample_backed_records": 0,
            "genome_id_fallback_records": 0,
        }

    amr = measured_amr_df.copy()
    amr["antibiotic_norm"] = _clean_str_col(amr, "antibiotic").str.lower()
    amr["phenotype_norm"] = normalize_phenotype_series(
        amr["resistant_phenotype"] if "resistant_phenotype" in amr.columns else pd.Series("", index=amr.index),
        phenotype_mapping,
    )
    amr["has_mic"] = _is_nonempty(amr["measurement"]) if "measurement" in amr.columns else False
    amr["testing_standard_clean"] = _clean_str_col(amr, "testing_standard").replace("", "<missing>")
    amr["typing_method_clean"] = _clean_str_col(amr, "laboratory_typing_method").replace("", "<missing>")

    if not genome_df.empty:
        g_meta = genome_df[["genome_id", "biosample_accession"]].drop_duplicates(subset=["genome_id"])
        merged = amr.merge(g_meta, on="genome_id", how="left")
    else:
        merged = amr.copy()
        merged["biosample_accession"] = ""

    biosample_clean = _clean_str_col(merged, "biosample_accession")
    genome_id_clean = _clean_str_col(merged, "genome_id")
    use_biosample = biosample_clean.ne("")

    merged["isolate_key"] = biosample_clean.where(use_biosample, genome_id_clean)
    merged["isolate_key_source"] = "biosample_accession"
    merged.loc[~use_biosample, "isolate_key_source"] = "genome_id_fallback"

    records_rows: list[dict[str, Any]] = []
    for (isolate_key, drug), grp in merged.groupby(["isolate_key", "antibiotic_norm"], sort=False):
        valid_calls = sorted({p for p in grp["phenotype_norm"] if p in {"R", "S", "I"}})
        if len(valid_calls) == 1:
            resolved = valid_calls[0]
        elif len(valid_calls) > 1:
            resolved = "CONFLICT"
        else:
            resolved = "OTHER_OR_MISSING"

        sources = grp["isolate_key_source"].unique().tolist()
        key_source = "biosample_accession" if "biosample_accession" in sources else "genome_id_fallback"

        standards = [s for s in grp["testing_standard_clean"].tolist() if s != "<missing>"]
        methods = [m for m in grp["typing_method_clean"].tolist() if m != "<missing>"]

        records_rows.append(
            {
                "isolate_key": isolate_key,
                "isolate_key_source": key_source,
                "antibiotic": drug,
                "resolved_phenotype": resolved,
                "n_records": int(len(grp)),
                "n_genomes": int(grp["genome_id"].nunique()),
                "has_mic": bool(grp["has_mic"].any()),
                "testing_standard": standards[0] if standards else "<missing>",
                "laboratory_typing_method": methods[0] if methods else "<missing>",
            }
        )

    isolate_df = pd.DataFrame(records_rows)
    grouping_meta = {
        "unique_genomes_in_measured_ast": int(merged["genome_id"].nunique()),
        "unique_isolates_in_measured_ast": int(merged["isolate_key"].nunique()),
        "biosample_backed_records": int(use_biosample.sum()),
        "genome_id_fallback_records": int((~use_biosample).sum()),
    }
    return isolate_df, grouping_meta


def summarize_per_antibiotic(
    measured_amr_df: pd.DataFrame,
    isolate_df: pd.DataFrame,
    antibiotics: list[str],
    gate_cfg: GateConfig,
) -> list[dict[str, Any]]:
    """Compute per-antibiotic record counts, isolate counts, class balance, methods, and gate status."""
    amr = measured_amr_df.copy()
    if not amr.empty:
        amr["antibiotic_norm"] = _clean_str_col(amr, "antibiotic").str.lower()
        amr["has_mic"] = _is_nonempty(amr["measurement"]) if "measurement" in amr.columns else False
        amr["testing_standard_clean"] = _clean_str_col(amr, "testing_standard").replace("", "<missing>")
        amr["typing_method_clean"] = _clean_str_col(amr, "laboratory_typing_method").replace("", "<missing>")

    summaries: list[dict[str, Any]] = []
    for drug in antibiotics:
        drug_norm = drug.strip().lower()
        drug_amr = amr[amr["antibiotic_norm"] == drug_norm] if not amr.empty else amr
        drug_iso = isolate_df[isolate_df["antibiotic"] == drug_norm] if not isolate_df.empty else isolate_df

        n_records = int(len(drug_amr))
        n_genomes = int(drug_amr["genome_id"].nunique()) if not drug_amr.empty else 0
        n_isolates = int(len(drug_iso))
        n_multi_record_isolates = int((drug_iso["n_records"] > 1).sum()) if not drug_iso.empty else 0

        counts = drug_iso["resolved_phenotype"].value_counts().to_dict() if not drug_iso.empty else {}
        n_r = int(counts.get("R", 0))
        n_s = int(counts.get("S", 0))
        n_i = int(counts.get("I", 0))
        n_conflict = int(counts.get("CONFLICT", 0))
        n_other_missing = int(counts.get("OTHER_OR_MISSING", 0))

        n_binary_clean = n_r + n_s
        r_prevalence_pct = round((100.0 * n_r / n_binary_clean), 2) if n_binary_clean > 0 else 0.0
        minority_support = min(n_r, n_s)
        mic_pct = round((100.0 * float(drug_iso["has_mic"].mean())), 2) if n_isolates > 0 else 0.0

        std_dist = (
            {str(k): int(v) for k, v in drug_amr["testing_standard_clean"].value_counts().head(5).items()}
            if not drug_amr.empty
            else {}
        )
        method_dist = (
            {str(k): int(v) for k, v in drug_amr["typing_method_clean"].value_counts().head(5).items()}
            if not drug_amr.empty
            else {}
        )

        passes_drug_gate = (
            n_binary_clean >= gate_cfg.min_measured_isolates_per_drug
            and minority_support >= gate_cfg.min_minority_class_isolates_per_drug
        )

        summaries.append(
            {
                "antibiotic": drug_norm,
                "measured_records": n_records,
                "unique_genomes": n_genomes,
                "unique_isolates": n_isolates,
                "multi_record_isolates": n_multi_record_isolates,
                "resistant_R": n_r,
                "susceptible_S": n_s,
                "intermediate_I": n_i,
                "conflict": n_conflict,
                "other_or_missing": n_other_missing,
                "clean_binary_RS": n_binary_clean,
                "resistant_pct_of_RS": r_prevalence_pct,
                "minority_class_support": minority_support,
                "mic_available_pct": mic_pct,
                "top_testing_standards": std_dist,
                "top_typing_methods": method_dist,
                "passes_drug_gate": passes_drug_gate,
            }
        )
    return summaries


def audit_genome_lineage_metadata(genome_df: pd.DataFrame) -> dict[str, Any]:
    """Summarize lineage, grouping, quality, and epidemiological metadata coverage."""
    n = int(len(genome_df))
    if n == 0:
        return {
            "total_ast_genomes": 0,
            "field_coverage_pct": {},
            "top_mlst": {},
            "genome_status_counts": {},
            "quality_summary": {},
        }

    tracked_fields = [
        "biosample_accession",
        "bioproject_accession",
        "assembly_accession",
        "strain",
        "mlst",
        "genome_status",
        "contigs",
        "genome_length",
        "checkm_completeness",
        "checkm_contamination",
        "isolation_country",
        "collection_year",
    ]
    coverage_pct: dict[str, float] = {}
    for col in tracked_fields:
        if col in genome_df.columns:
            pct = 100.0 * float(_is_nonempty(genome_df[col]).sum()) / n
            coverage_pct[col] = round(pct, 2)
        else:
            coverage_pct[col] = 0.0

    mlst_clean = _clean_str_col(genome_df, "mlst")
    non_empty_mlst = mlst_clean[mlst_clean.ne("")]
    top_mlst = {str(k): int(v) for k, v in non_empty_mlst.value_counts().head(10).items()}

    status_clean = _clean_str_col(genome_df, "genome_status").replace("", "<missing>")
    genome_status_counts = {str(k): int(v) for k, v in status_clean.value_counts().items()}

    quality_summary: dict[str, Any] = {}
    for qcol in ["contigs", "genome_length", "checkm_completeness", "checkm_contamination"]:
        if qcol in genome_df.columns:
            numeric = pd.to_numeric(genome_df[qcol], errors="coerce").dropna()
            if not numeric.empty:
                quality_summary[qcol] = {
                    "count": int(len(numeric)),
                    "median": round(float(numeric.median()), 2),
                    "p10": round(float(numeric.quantile(0.10)), 2),
                    "p90": round(float(numeric.quantile(0.90)), 2),
                }

    return {
        "total_ast_genomes": n,
        "field_coverage_pct": coverage_pct,
        "top_mlst": top_mlst,
        "genome_status_counts": genome_status_counts,
        "quality_summary": quality_summary,
    }


def evaluate_m0_gate(
    drug_summaries: list[dict[str, Any]],
    lineage_audit: dict[str, Any],
    gate_cfg: GateConfig,
) -> dict[str, Any]:
    """Evaluate overall M0 Acceptance Gate from drug summaries and lineage metadata coverage."""
    passing_drugs = [d["antibiotic"] for d in drug_summaries if d["passes_drug_gate"]]
    biosample_cov = float(lineage_audit.get("field_coverage_pct", {}).get("biosample_accession", 0.0))
    mlst_cov = float(lineage_audit.get("field_coverage_pct", {}).get("mlst", 0.0))

    drugs_ok = len(passing_drugs) >= gate_cfg.min_drugs_passing_gate
    grouping_ok = biosample_cov >= gate_cfg.min_lineage_metadata_coverage_pct

    passed = drugs_ok and grouping_ok
    reasons: list[str] = []
    if drugs_ok:
        reasons.append(
            f"{len(passing_drugs)}/{len(drug_summaries)} antibiotics meet clean binary support "
            f"(>= {gate_cfg.min_measured_isolates_per_drug} R+S isolates and "
            f">= {gate_cfg.min_minority_class_isolates_per_drug} minority-class isolates): {', '.join(passing_drugs)}."
        )
    else:
        reasons.append(
            f"Only {len(passing_drugs)} antibiotics passed support thresholds "
            f"(required >= {gate_cfg.min_drugs_passing_gate})."
        )

    if grouping_ok:
        reasons.append(
            f"Isolate-level grouping coverage via biosample_accession is {biosample_cov:.2f}% "
            f"(threshold >= {gate_cfg.min_lineage_metadata_coverage_pct:.1f}%)."
        )
    else:
        reasons.append(
            f"biosample_accession coverage ({biosample_cov:.2f}%) is below threshold "
            f"({gate_cfg.min_lineage_metadata_coverage_pct:.1f}%)."
        )

    if mlst_cov < 80.0:
        reasons.append(
            f"Metadata MLST coverage is {mlst_cov:.2f}%; therefore M1 MUST compute whole-genome "
            f"sequence clusters (e.g., Mash distance clustering / PopPUNK / in-silico MLST) from "
            f"downloaded assemblies rather than relying solely on BV-BRC mlst metadata."
        )
    else:
        reasons.append(
            f"Metadata MLST coverage is {mlst_cov:.2f}%, and M1 will still verify clusters with "
            f"whole-genome Mash/PopPUNK sequence clustering prior to splitting."
        )

    return {
        "gate_passed": passed,
        "passing_drugs": passing_drugs,
        "n_passing_drugs": len(passing_drugs),
        "biosample_coverage_pct": biosample_cov,
        "mlst_coverage_pct": mlst_cov,
        "reasons": reasons,
    }


def render_feasibility_markdown(summary: dict[str, Any]) -> str:
    """Render the Milestone 0 Feasibility Report in Markdown."""
    org = summary["organism"]
    prov = summary["provenance"]
    grp = summary["grouping"]
    lin = summary["lineage_metadata"]
    gate = summary["acceptance_gate"]
    drugs = summary["per_antibiotic"]

    lines: list[str] = [
        "# Milestone 0 Feasibility Report — Measured AST & Lineage Metadata Audit",
        "",
        f"**Generated (UTC):** {summary['generated_utc']}  ",
        f"**Target Species:** *{org['species_name']}* (NCBI Taxon ID `{org['taxon_id']}`)  ",
        f"**Data Provider:** {summary['data_source']} (`genome_amr` + `genome` endpoints)  ",
        f"**M0 Acceptance Gate Verdict:** **{'PASS' if gate['gate_passed'] else 'FAIL'}**",
        "",
        "---",
        "",
        "## 1. Provenance Filtering Audit (Zero-Leakage Label Hygiene)",
        f"- **Total raw `genome_amr` records queried across panel:** {prov['total_raw_records']:,}",
        f"- **Strictly measured AST records retained (`evidence == 'Laboratory Method'`):** {prov['measured_records']:,}",
        f"- **Excluded non-measured / computational records:** {prov['excluded_records']:,}",
        f"  - `evidence` breakdown (raw): `{json.dumps(prov['evidence_counts'])}`",
        f"  - Exclusion breakdown: `{json.dumps(prov['excluded_reasons'])}`",
        f"- **Unique `genome_id`s with measured AST:** {grp['unique_genomes_in_measured_ast']:,}",
        f"- **Unique `isolate_key`s (`biosample_accession` fallback `genome_id`):** {grp['unique_isolates_in_measured_ast']:,}",
        f"  - Records backed by `biosample_accession`: {grp['biosample_backed_records']:,}",
        f"  - Records falling back to `genome_id`: {grp['genome_id_fallback_records']:,}",
        "",
        "## 2. Per-Antibiotic Measured AST Feasibility Table (Isolate-Level Deduplicated)",
        "",
        "| Antibiotic | Measured Records | Unique Genomes | Unique Isolates | Multi-Record Isolates | R | S | I | Conflict | Clean R+S | R Prevalence (%) | Minority Support | MIC Available (%) | Gate |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |",
    ]

    for d in drugs:
        lines.append(
            f"| {d['antibiotic']} | {d['measured_records']:,} | {d['unique_genomes']:,} | "
            f"{d['unique_isolates']:,} | {d['multi_record_isolates']:,} | "
            f"{d['resistant_R']:,} | {d['susceptible_S']:,} | {d['intermediate_I']:,} | "
            f"{d['conflict']:,} | {d['clean_binary_RS']:,} | {d['resistant_pct_of_RS']:.2f}% | "
            f"{d['minority_class_support']:,} | {d['mic_available_pct']:.2f}% | "
            f"{'PASS' if d['passes_drug_gate'] else 'FAIL'} |"
        )

    lines.extend([
        "",
        "> **Intermediate (`I`) Policy:** As predeclared in `DECISIONS_LOG.md` (ADR-003), `Intermediate` phenotypes are excluded from the primary binary `R` vs. `S` counts (`Clean R+S`) and retained for sensitivity/ordinal analyses in later milestones. Discordant replicate records within the same isolate (`Conflict`) are excluded from binary labels.",
        "",
        "## 3. Testing Standards & Laboratory Typing Methods (Top 5 per Drug)",
    ])

    for d in drugs:
        lines.append(
            f"- **{d['antibiotic']}**: standards=`{json.dumps(d['top_testing_standards'])}`, "
            f"methods=`{json.dumps(d['top_typing_methods'])}`"
        )

    lines.extend([
        "",
        "## 4. Lineage, Grouping & Assembly Quality Metadata Coverage",
        f"- **Unique AST-matched genomes queried:** {lin['total_ast_genomes']:,}",
        "",
        "| Metadata Field | Non-Missing Coverage (%) | Role in M1+ Pipeline |",
        "| --- | ---: | --- |",
    ])
    field_roles = {
        "biosample_accession": "Primary isolate grouping key (prevents duplicate-sample leakage)",
        "bioproject_accession": "Study/cohort batch covariate",
        "assembly_accession": "Cross-reference to NCBI RefSeq/GenBank assemblies",
        "strain": "Supplementary isolate/strain identifier",
        "mlst": "Classical sequence type (7-gene MLST) for preliminary lineage audit",
        "genome_status": "Assembly completeness tier (Complete vs. WGS)",
        "contigs": "Assembly fragmentation QC filter",
        "genome_length": "Genome size QC filter (~5.0–6.2 Mb expected for K. pneumoniae)",
        "checkm_completeness": "Assembly completeness QC filter",
        "checkm_contamination": "Assembly contamination QC filter",
        "isolation_country": "Geographic stratification / external-validation metadata",
        "collection_year": "Temporal split / drift evaluation metadata",
    }
    for field, pct in lin["field_coverage_pct"].items():
        lines.append(f"| `{field}` | {pct:.2f}% | {field_roles.get(field, '')} |")

    if lin["top_mlst"]:
        lines.extend([
            "",
            f"- **Top 10 MLST labels observed:** `{json.dumps(lin['top_mlst'])}`",
        ])
    if lin["quality_summary"]:
        lines.extend([
            f"- **Assembly quality summary (median / p10–p90):** `{json.dumps(lin['quality_summary'])}`",
        ])

    lines.extend([
        "",
        "## 5. M0 Acceptance Gate Decision & Rationale",
        f"**Outcome:** **{'PASS — Ready for M1 (Cohort Construction & Lineage Clustering)' if gate['gate_passed'] else 'FAIL — Scope Revision Required'}**",
        "",
    ])
    for r in gate["reasons"]:
        lines.append(f"- {r}")

    if summary.get("artifacts"):
        lines.extend([
            "",
            "## 6. Provenance & SHA-256 Checksums",
        ])
        for label, info in summary["artifacts"].items():
            lines.append(f"- `{label}`: `{info['path']}` (`sha256:{info['sha256']}`)")

    lines.append("")
    return "\n".join(lines)


def run_audit(config_path: str | Path) -> dict[str, Any]:
    """Execute the complete M0 feasibility audit from YAML configuration."""
    cfg = load_config(config_path)
    log_path = Path(cfg["outputs"]["audit_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m0_feasibility_audit")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(formatter)
    sh = logging.StreamHandler()
    sh.setFormatter(formatter)
    logger.addHandler(fh)
    logger.addHandler(sh)

    taxon_id = int(cfg["organism"]["taxon_id"])
    species_name = str(cfg["organism"]["species_name"])
    antibiotics = [str(a).strip().lower() for a in cfg["antibiotic_panel"]]
    ds = cfg["data_source"]
    prov_cfg = cfg["provenance_filter"]
    gate_raw = cfg["acceptance_gate"]
    gate_cfg = GateConfig(
        min_measured_isolates_per_drug=int(gate_raw["min_measured_isolates_per_drug"]),
        min_minority_class_isolates_per_drug=int(gate_raw["min_minority_class_isolates_per_drug"]),
        min_drugs_passing_gate=int(gate_raw["min_drugs_passing_gate"]),
        min_lineage_metadata_coverage_pct=float(gate_raw["min_lineage_metadata_coverage_pct"]),
    )

    logger.info("Starting M0 feasibility audit for %s (taxon_id=%d), panel=%s", species_name, taxon_id, antibiotics)
    raw_amr_df = fetch_bvbrc_amr_records(
        api_base_url=ds["api_base_url"],
        taxon_id=taxon_id,
        antibiotics=antibiotics,
        page_size=int(ds["page_size"]),
        timeout_seconds=int(ds["timeout_seconds"]),
        max_retries=int(ds["max_retries"]),
        logger=logger,
    )
    logger.info("Retrieved %d total raw genome_amr rows.", len(raw_amr_df))

    measured_df, prov_summary = filter_measured_ast(
        raw_amr_df,
        allowed_evidence=list(prov_cfg["allowed_evidence_values"]),
        excluded_typing_methods=list(prov_cfg["excluded_typing_methods"]),
    )
    logger.info(
        "Provenance filter: kept %d measured AST rows, excluded %d non-measured rows.",
        prov_summary["measured_records"],
        prov_summary["excluded_records"],
    )

    ast_genome_ids = sorted(measured_df["genome_id"].dropna().astype(str).unique().tolist())
    logger.info("Fetching genome metadata for %d unique genome_ids...", len(ast_genome_ids))
    genome_df = fetch_bvbrc_genome_metadata(
        api_base_url=ds["api_base_url"],
        genome_ids=ast_genome_ids,
        timeout_seconds=int(ds["timeout_seconds"]),
        max_retries=int(ds["max_retries"]),
        logger=logger,
    )
    logger.info("Retrieved metadata for %d genomes.", len(genome_df))

    raw_amr_path = Path(cfg["outputs"]["raw_amr_parquet"])
    raw_genome_path = Path(cfg["outputs"]["raw_genome_parquet"])
    raw_amr_path.parent.mkdir(parents=True, exist_ok=True)
    raw_genome_path.parent.mkdir(parents=True, exist_ok=True)

    raw_amr_df.to_parquet(raw_amr_path, index=False)
    genome_df.to_parquet(raw_genome_path, index=False)

    isolate_df, grouping_meta = build_isolate_level_labels(
        measured_df,
        genome_df,
        phenotype_mapping=dict(prov_cfg["phenotype_normalization"]),
    )
    drug_summaries = summarize_per_antibiotic(measured_df, isolate_df, antibiotics, gate_cfg)
    lineage_audit = audit_genome_lineage_metadata(genome_df)
    gate_eval = evaluate_m0_gate(drug_summaries, lineage_audit, gate_cfg)

    summary: dict[str, Any] = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "organism": {"species_name": species_name, "taxon_id": taxon_id},
        "data_source": ds["provider"],
        "provenance": prov_summary,
        "grouping": grouping_meta,
        "per_antibiotic": drug_summaries,
        "lineage_metadata": lineage_audit,
        "acceptance_gate": gate_eval,
        "artifacts": {
            "raw_amr_parquet": {"path": str(raw_amr_path), "sha256": compute_sha256(raw_amr_path)},
            "raw_genome_parquet": {"path": str(raw_genome_path), "sha256": compute_sha256(raw_genome_path)},
        },
    }

    summary_json_path = Path(cfg["outputs"]["audit_summary_json"])
    summary_json_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_json_path.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    report_path = Path(cfg["outputs"]["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_md = render_feasibility_markdown(summary)
    report_path.write_text(report_md, encoding="utf-8")

    logger.info("M0 Feasibility Report written to %s (gate_passed=%s)", report_path, gate_eval["gate_passed"])
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Milestone 0 BV-BRC AMR feasibility audit.")
    parser.add_argument(
        "--config",
        default="configs/m0_feasibility.yaml",
        help="Path to M0 feasibility YAML configuration.",
    )
    args = parser.parse_args()
    summary = run_audit(args.config)
    print(json.dumps(summary["acceptance_gate"], indent=2))


if __name__ == "__main__":
    main()
