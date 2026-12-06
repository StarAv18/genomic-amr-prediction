"""Milestone 1: Phenotype Curation, Provenance Hygiene & Conflict Resolution.

Loads raw BV-BRC M0 audit parquets, audits uninterpreted OTHER_OR_MISSING
phenotypes without computationally inferring S/I/R labels, applies genome metadata
QC (excluding Deprecated assemblies and CheckM/contig failures), standardizes
testing standards and typing methods, resolves multi-record isolates
deterministically, and exports curated isolate-antibiotic phenotypes.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

from src.m0_feasibility_audit import (
    _clean_str_col,
    _is_nonempty,
    compute_sha256,
    filter_measured_ast,
    normalize_phenotype_series,
)


TESTING_STANDARD_MAP: dict[str, str] = {
    "clsi": "CLSI",
    "eucast": "EUCAST",
    "eucast,clsi": "CLSI+EUCAST",
    "clsi,eucast": "CLSI+EUCAST",
    "fda": "FDA",
    "bsac": "BSAC",
    "din": "DIN",
    "sfm": "SFM",
}

TYPING_METHOD_MAP: dict[str, str] = {
    "broth dilution": "Broth dilution",
    "broth_microplate_dilution": "Broth dilution",
    "broth microdilution": "Broth dilution",
    "mic": "MIC (unspecified)",
    "disk diffusion": "Disk diffusion",
    "agar dilution": "Agar dilution",
    "vitek 2 compact": "VITEK 2",
    "vitek2": "VITEK 2",
    "vitek": "VITEK",
    "beckman_coulter": "Beckman Coulter MicroScan",
    "thermo_scientific_sensititre": "Thermo Scientific Sensititre",
    "measurement_unit_mm": "Disk diffusion (mm unit)",
    "sigma-aldrich": "Other (Sigma-Aldrich)",
    "hi_media": "Other (HiMedia)",
}


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M1 curation."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def normalize_testing_standard(series: pd.Series) -> pd.Series:
    """Normalize testing_standard casing and known multi-standard tokens."""
    cleaned = series.fillna("").astype(str).str.strip()
    lowered = cleaned.str.lower()

    def _map_one(raw: str, low: str) -> str:
        if not low or low in {"nan", "none", "null"}:
            return "<missing>"
        if low in TESTING_STANDARD_MAP:
            return TESTING_STANDARD_MAP[low]
        return raw.upper() if len(raw) <= 6 else raw

    return pd.Series([_map_one(r, l) for r, l in zip(cleaned, lowered)], index=series.index)


def normalize_typing_method(series: pd.Series) -> pd.Series:
    """Standardize laboratory_typing_method strings while preserving unknown labels."""
    cleaned = series.fillna("").astype(str).str.strip()
    lowered = cleaned.str.lower()

    def _map_one(raw: str, low: str) -> str:
        if not low or low in {"nan", "none", "null"}:
            return "<missing>"
        return TYPING_METHOD_MAP.get(low, raw)

    return pd.Series([_map_one(r, l) for r, l in zip(cleaned, lowered)], index=series.index)


def extract_mlst_st(series: pd.Series) -> pd.Series:
    """Extract canonical ST label (e.g., 'ST258') from BV-BRC mlst tags like 'MLST.klebsiella.258'."""
    cleaned = series.fillna("").astype(str).str.strip()

    def _parse(val: str) -> str:
        if not val or val.lower() in {"nan", "none", "null"}:
            return "<missing>"
        if val.startswith("MLST.") and "." in val:
            tail = val.rsplit(".", 1)[-1].strip()
            return f"ST{tail}" if tail.isdigit() else tail
        return val

    return cleaned.map(_parse)


def audit_other_or_missing_phenotypes(
    measured_df: pd.DataFrame,
    phenotype_mapping: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Audit laboratory-measured records lacking categorical R/S/I interpretations.

    Strictly does NOT infer S/I/R from quantitative MIC measurements.
    """
    df = measured_df.copy()
    df["phenotype_norm"] = normalize_phenotype_series(
        df["resistant_phenotype"] if "resistant_phenotype" in df.columns else pd.Series("", index=df.index),
        phenotype_mapping,
    )
    other_df = df[df["phenotype_norm"] == "OTHER_OR_MISSING"].copy()

    if other_df.empty:
        return other_df, {
            "total_other_or_missing_records": 0,
            "raw_value_breakdown": {},
            "by_antibiotic": {},
            "with_mic_measurement": 0,
            "with_mic_and_testing_standard": 0,
            "without_mic_measurement": 0,
        }

    raw_vals = other_df["resistant_phenotype"].copy()
    raw_bucket = raw_vals.map(
        lambda v: "<NaN/None>"
        if pd.isna(v)
        else ("<empty_string>" if str(v).strip() == "" else str(v).strip())
    )
    has_mic = _is_nonempty(other_df["measurement"]) if "measurement" in other_df.columns else pd.Series(False, index=other_df.index)
    has_std = _is_nonempty(other_df["testing_standard"]) if "testing_standard" in other_df.columns else pd.Series(False, index=other_df.index)

    other_df["raw_phenotype_bucket"] = raw_bucket
    other_df["has_mic_measurement"] = has_mic
    other_df["testing_standard_std"] = normalize_testing_standard(other_df["testing_standard"])
    other_df["laboratory_typing_method_std"] = normalize_typing_method(other_df["laboratory_typing_method"])

    by_drug: dict[str, Any] = {}
    for drug, grp in other_df.groupby(_clean_str_col(other_df, "antibiotic").str.lower()):
        by_drug[str(drug)] = {
            "total_records": int(len(grp)),
            "unique_genomes": int(grp["genome_id"].nunique()),
            "raw_buckets": {str(k): int(v) for k, v in grp["raw_phenotype_bucket"].value_counts().items()},
            "with_mic_measurement": int(grp["has_mic_measurement"].sum()),
            "without_mic_measurement": int((~grp["has_mic_measurement"]).sum()),
        }

    audit_summary = {
        "total_other_or_missing_records": int(len(other_df)),
        "unique_genomes": int(other_df["genome_id"].nunique()),
        "raw_value_breakdown": {str(k): int(v) for k, v in raw_bucket.value_counts().items()},
        "by_antibiotic": by_drug,
        "with_mic_measurement": int(has_mic.sum()),
        "with_mic_and_testing_standard": int((has_mic & has_std).sum()),
        "without_mic_measurement": int((~has_mic).sum()),
        "policy_note": (
            "Excluded from primary R/S/I labels; MIC values were NOT computationally converted "
            "to S/I/R because breakpoints depend on testing standard and edition year."
        ),
    }
    return other_df, audit_summary


def apply_genome_metadata_qc(
    genome_df: pd.DataFrame,
    qc_cfg: dict[str, Any],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Filter genomes on status, CheckM completeness/contamination, contigs, and length."""
    df = genome_df.copy()
    status_clean = _clean_str_col(df, "genome_status")
    excluded_statuses = {str(s).strip().lower() for s in qc_cfg.get("exclude_genome_statuses", ["Deprecated"])}

    comp = pd.to_numeric(df["checkm_completeness"], errors="coerce")
    contam = pd.to_numeric(df["checkm_contamination"], errors="coerce")
    contigs = pd.to_numeric(df["contigs"], errors="coerce")
    length = pd.to_numeric(df["genome_length"], errors="coerce")

    fail_status = status_clean.str.lower().isin(excluded_statuses)
    fail_comp = comp.isna() | (comp < float(qc_cfg["min_checkm_completeness"]))
    fail_contam = contam.isna() | (contam > float(qc_cfg["max_checkm_contamination"]))
    fail_contigs = contigs.isna() | (contigs > int(qc_cfg["max_contigs"])) | (contigs < 1)
    fail_length = (
        length.isna()
        | (length < int(qc_cfg["min_genome_length"]))
        | (length > int(qc_cfg["max_genome_length"]))
    )

    pass_mask = ~(fail_status | fail_comp | fail_contam | fail_contigs | fail_length)

    reasons: list[str] = []
    for idx in df.index:
        r: list[str] = []
        if fail_status.loc[idx]:
            r.append(f"status={status_clean.loc[idx]}")
        if fail_comp.loc[idx]:
            r.append("low_checkm_completeness")
        if fail_contam.loc[idx]:
            r.append("high_checkm_contamination")
        if fail_contigs.loc[idx]:
            r.append("excess_contigs")
        if fail_length.loc[idx]:
            r.append("out_of_range_genome_length")
        reasons.append(";".join(r) if r else "PASS")

    df["metadata_qc_status"] = ["PASS" if p else "FAIL" for p in pass_mask]
    df["metadata_qc_reasons"] = reasons
    df["mlst_st"] = extract_mlst_st(df["mlst"]) if "mlst" in df.columns else "<missing>"

    passed_df = df.loc[pass_mask].copy()
    failed_df = df.loc[~pass_mask].copy()

    qc_summary = {
        "input_genomes": int(len(df)),
        "passed_genomes": int(len(passed_df)),
        "failed_genomes": int(len(failed_df)),
        "individual_failure_flags": {
            "excluded_status_deprecated": int(fail_status.sum()),
            "checkm_completeness_below_threshold": int(fail_comp.sum()),
            "checkm_contamination_above_threshold": int(fail_contam.sum()),
            "contigs_above_threshold": int(fail_contigs.sum()),
            "genome_length_out_of_range": int(fail_length.sum()),
        },
    }
    return passed_df, failed_df, qc_summary


def _select_representative_genome(genomes_grp: pd.DataFrame) -> str:
    """Deterministically select one representative genome_id for an isolate."""
    ranked = genomes_grp.copy()
    ranked["_status_rank"] = (
        _clean_str_col(ranked, "genome_status").str.lower().map({"complete": 0, "wgs": 1}).fillna(2)
    )
    ranked["_contam"] = pd.to_numeric(ranked["checkm_contamination"], errors="coerce").fillna(999.0)
    ranked["_comp_neg"] = -pd.to_numeric(ranked["checkm_completeness"], errors="coerce").fillna(0.0)
    ranked["_contigs"] = pd.to_numeric(ranked["contigs"], errors="coerce").fillna(999999)
    ranked = ranked.sort_values(
        by=["_status_rank", "_contam", "_comp_neg", "_contigs", "genome_id"],
        ascending=[True, True, True, True, True],
    )
    return str(ranked.iloc[0]["genome_id"])


def resolve_isolate_phenotypes(
    amr_valid_df: pd.DataFrame,
    qc_genomes_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Resolve isolate-level phenotypes deterministically across multi-record and multi-genome isolates.

    Returns:
      - binary_df: clean R (y=1) vs S (y=0) isolate-antibiotic rows
      - intermediate_df: concordant I isolate-antibiotic rows (diagnostic track)
      - conflict_df: discordant isolate-antibiotic rows excluded from modeling
      - selected_genomes_df: unique representative QC-passing genomes carrying >=1 R/S/I record
      - summary: counts of deduplication, conflicts, and per-drug retention
    """
    genomes = qc_genomes_df.copy()
    biosample_g = _clean_str_col(genomes, "biosample_accession")
    gid_g = _clean_str_col(genomes, "genome_id")
    use_bio = biosample_g.ne("")
    genomes["isolate_key"] = biosample_g.where(use_bio, gid_g)
    genomes["isolate_key_source"] = ["biosample_accession" if b else "genome_id_fallback" for b in use_bio]

    # Map each isolate_key to a single deterministic representative genome
    rep_map: dict[str, str] = {}
    all_gids_map: dict[str, str] = {}
    for iso_key, g_grp in genomes.groupby("isolate_key", sort=True):
        rep_map[str(iso_key)] = _select_representative_genome(g_grp)
        all_gids_map[str(iso_key)] = ";".join(sorted(g_grp["genome_id"].astype(str).unique().tolist()))

    # Inner join keeps only AST records whose genome passed metadata QC
    merged = amr_valid_df.merge(
        genomes[
            [
                "genome_id",
                "isolate_key",
                "isolate_key_source",
                "biosample_accession",
                "bioproject_accession",
                "assembly_accession",
                "strain",
                "mlst",
                "mlst_st",
                "genome_status",
                "isolation_country",
                "collection_year",
            ]
        ],
        on="genome_id",
        how="inner",
    )

    merged["antibiotic_norm"] = _clean_str_col(merged, "antibiotic").str.lower()
    merged["testing_standard_std"] = normalize_testing_standard(merged["testing_standard"])
    merged["laboratory_typing_method_std"] = normalize_typing_method(merged["laboratory_typing_method"])
    merged["has_mic"] = _is_nonempty(merged["measurement"]) if "measurement" in merged.columns else False

    binary_rows: list[dict[str, Any]] = []
    intermediate_rows: list[dict[str, Any]] = []
    conflict_rows: list[dict[str, Any]] = []
    isolates_with_valid_phenotype: set[str] = set()

    for (iso_key, drug), grp in merged.groupby(["isolate_key", "antibiotic_norm"], sort=True):
        grp_sorted = grp.sort_values(by=["has_mic", "genome_id", "id"], ascending=[False, True, True])
        calls = sorted({str(c) for c in grp_sorted["phenotype_norm"].tolist() if c in {"R", "S", "I"}})
        rep_gid = rep_map[str(iso_key)]
        rep_meta_rows = genomes[genomes["genome_id"] == rep_gid]
        rep_meta = rep_meta_rows.iloc[0] if not rep_meta_rows.empty else grp_sorted.iloc[0]

        first = grp_sorted.iloc[0]
        stds = sorted({s for s in grp_sorted["testing_standard_std"].tolist() if s != "<missing>"})
        methods = sorted({m for m in grp_sorted["laboratory_typing_method_std"].tolist() if m != "<missing>"})

        base_row = {
            "isolate_key": str(iso_key),
            "isolate_key_source": str(first["isolate_key_source"]),
            "representative_genome_id": rep_gid,
            "all_genome_ids": all_gids_map[str(iso_key)],
            "biosample_accession": str(rep_meta["biosample_accession"]) if pd.notna(rep_meta["biosample_accession"]) else "",
            "bioproject_accession": str(rep_meta["bioproject_accession"]) if pd.notna(rep_meta["bioproject_accession"]) else "",
            "assembly_accession": str(rep_meta["assembly_accession"]) if pd.notna(rep_meta["assembly_accession"]) else "",
            "strain": str(rep_meta["strain"]) if pd.notna(rep_meta["strain"]) else "",
            "mlst": str(rep_meta["mlst"]) if pd.notna(rep_meta["mlst"]) else "",
            "mlst_st": str(rep_meta["mlst_st"]) if pd.notna(rep_meta["mlst_st"]) else "<missing>",
            "isolation_country": str(rep_meta["isolation_country"]) if pd.notna(rep_meta["isolation_country"]) else "",
            "collection_year": rep_meta["collection_year"],
            "antibiotic": str(drug),
            "n_source_records": int(len(grp_sorted)),
            "n_source_genomes": int(grp_sorted["genome_id"].nunique()),
            "has_mic": bool(grp_sorted["has_mic"].any()),
            "measurement_raw": str(first["measurement"]) if pd.notna(first["measurement"]) else "",
            "measurement_sign": str(first["measurement_sign"]) if pd.notna(first["measurement_sign"]) else "",
            "measurement_unit": str(first["measurement_unit"]) if pd.notna(first["measurement_unit"]) else "",
            "testing_standard_raw": str(first["testing_standard"]) if pd.notna(first["testing_standard"]) else "",
            "testing_standard_std": ";".join(stds) if stds else "<missing>",
            "laboratory_typing_method_raw": str(first["laboratory_typing_method"]) if pd.notna(first["laboratory_typing_method"]) else "",
            "laboratory_typing_method_std": ";".join(methods) if methods else "<missing>",
            "evidence": "Laboratory Method",
        }

        if len(calls) > 1:
            conflict_rows.append(
                {
                    **base_row,
                    "observed_phenotypes": ",".join(calls),
                }
            )
            continue

        call = calls[0]
        isolates_with_valid_phenotype.add(str(iso_key))
        if call in {"R", "S"}:
            binary_rows.append(
                {
                    **base_row,
                    "phenotype_class": call,
                    "y": 1 if call == "R" else 0,
                }
            )
        elif call == "I":
            intermediate_rows.append(
                {
                    **base_row,
                    "phenotype_class": "I",
                }
            )

    binary_df = pd.DataFrame(binary_rows)
    intermediate_df = pd.DataFrame(intermediate_rows)
    conflict_df = pd.DataFrame(conflict_rows)

    selected_rep_gids = {rep_map[iso] for iso in isolates_with_valid_phenotype}
    selected_genomes_df = genomes[genomes["genome_id"].isin(selected_rep_gids)].copy()

    per_drug: dict[str, Any] = {}
    for drug in sorted(merged["antibiotic_norm"].unique().tolist()):
        b_sub = binary_df[binary_df["antibiotic"] == drug] if not binary_df.empty else binary_df
        i_sub = intermediate_df[intermediate_df["antibiotic"] == drug] if not intermediate_df.empty else intermediate_df
        c_sub = conflict_df[conflict_df["antibiotic"] == drug] if not conflict_df.empty else conflict_df
        n_r = int((b_sub["y"] == 1).sum()) if not b_sub.empty else 0
        n_s = int((b_sub["y"] == 0).sum()) if not b_sub.empty else 0
        per_drug[drug] = {
            "clean_binary_isolates": int(len(b_sub)),
            "resistant_R": n_r,
            "susceptible_S": n_s,
            "resistant_pct": round(100.0 * n_r / len(b_sub), 2) if len(b_sub) > 0 else 0.0,
            "intermediate_I_isolates": int(len(i_sub)),
            "conflict_isolates_excluded": int(len(c_sub)),
            "deduplicated_multi_record_isolates": int((b_sub["n_source_records"] > 1).sum()) if not b_sub.empty else 0,
        }

    summary = {
        "records_after_genome_qc": int(len(merged)),
        "unique_qc_genomes_with_valid_ast": int(merged["genome_id"].nunique()),
        "selected_representative_genomes_for_download": int(len(selected_genomes_df)),
        "duplicate_genomes_collapsed_by_biosample": int(merged["genome_id"].nunique() - len(selected_genomes_df)),
        "total_clean_binary_isolate_drug_pairs": int(len(binary_df)),
        "total_intermediate_isolate_drug_pairs": int(len(intermediate_df)),
        "total_conflict_isolate_drug_pairs": int(len(conflict_df)),
        "per_antibiotic": per_drug,
    }
    return binary_df, intermediate_df, conflict_df, selected_genomes_df, summary


def run_phenotype_curation(config_path: str | Path) -> dict[str, Any]:
    """Execute Milestone 1 phenotype curation and export curated tables + attrition JSON."""
    cfg = load_config(config_path)
    log_path = Path(cfg["outputs"]["curation_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m1_curate_phenotypes")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(formatter)
    sh = logging.StreamHandler()
    sh.setFormatter(formatter)
    logger.addHandler(fh)
    logger.addHandler(sh)

    raw_amr_path = Path(cfg["inputs"]["raw_amr_parquet"])
    raw_genome_path = Path(cfg["inputs"]["raw_genome_parquet"])
    logger.info("Loading raw M0 parquets: %s, %s", raw_amr_path, raw_genome_path)
    raw_amr_df = pd.read_parquet(raw_amr_path)
    raw_genome_df = pd.read_parquet(raw_genome_path)

    prov_cfg = cfg["provenance_filter"]
    measured_df, prov_summary = filter_measured_ast(
        raw_amr_df,
        allowed_evidence=list(prov_cfg["allowed_evidence_values"]),
        excluded_typing_methods=list(prov_cfg["excluded_typing_methods"]),
    )
    logger.info(
        "Stage 1 (Provenance): %d raw -> %d Laboratory Method records (%d excluded).",
        prov_summary["total_raw_records"],
        prov_summary["measured_records"],
        prov_summary["excluded_records"],
    )

    phenotype_map = dict(prov_cfg["phenotype_normalization"])
    other_df, other_audit = audit_other_or_missing_phenotypes(measured_df, phenotype_map)
    logger.info(
        "Stage 2 (OTHER_OR_MISSING audit): %d records lack categorical R/S/I (%s); excluded without inference.",
        other_audit["total_other_or_missing_records"],
        other_audit["raw_value_breakdown"],
    )

    measured_df["phenotype_norm"] = normalize_phenotype_series(
        measured_df["resistant_phenotype"],
        phenotype_map,
    )
    valid_rsi_df = measured_df[measured_df["phenotype_norm"].isin(["R", "S", "I"])].copy()
    logger.info(
        "Stage 2b (Explicit R/S/I filter): %d categorical R/S/I records across %d unique genomes.",
        len(valid_rsi_df),
        valid_rsi_df["genome_id"].nunique(),
    )

    # Restrict genome metadata QC to genomes that have at least one valid R/S/I phenotype
    candidate_genome_ids = set(valid_rsi_df["genome_id"].astype(str).unique().tolist())
    candidate_genomes_df = raw_genome_df[raw_genome_df["genome_id"].astype(str).isin(candidate_genome_ids)].copy()
    qc_passed_genomes_df, qc_failed_genomes_df, qc_summary = apply_genome_metadata_qc(
        candidate_genomes_df,
        cfg["genome_metadata_qc"],
    )
    logger.info(
        "Stage 3 (Genome Metadata QC): %d candidate genomes -> %d passed, %d failed (%s).",
        qc_summary["input_genomes"],
        qc_summary["passed_genomes"],
        qc_summary["failed_genomes"],
        qc_summary["individual_failure_flags"],
    )

    binary_df, intermediate_df, conflict_df, selected_genomes_df, resolve_summary = resolve_isolate_phenotypes(
        valid_rsi_df,
        qc_passed_genomes_df,
    )
    logger.info(
        "Stage 4 (Isolate Resolution): %d clean binary R/S pairs, %d I pairs, %d conflicts, %d representative genomes for download.",
        resolve_summary["total_clean_binary_isolate_drug_pairs"],
        resolve_summary["total_intermediate_isolate_drug_pairs"],
        resolve_summary["total_conflict_isolate_drug_pairs"],
        resolve_summary["selected_representative_genomes_for_download"],
    )

    outputs = cfg["outputs"]
    out_paths = {
        "curated_phenotypes_parquet": Path(outputs["curated_phenotypes_parquet"]),
        "intermediate_phenotypes_parquet": Path(outputs["intermediate_phenotypes_parquet"]),
        "conflict_phenotypes_parquet": Path(outputs["conflict_phenotypes_parquet"]),
        "other_missing_audit_parquet": Path(outputs["other_missing_audit_parquet"]),
        "curated_genomes_pre_download_parquet": Path(outputs["curated_genomes_pre_download_parquet"]),
        "phenotype_attrition_json": Path(outputs["phenotype_attrition_json"]),
    }
    for p in out_paths.values():
        p.parent.mkdir(parents=True, exist_ok=True)

    binary_df.to_parquet(out_paths["curated_phenotypes_parquet"], index=False)
    intermediate_df.to_parquet(out_paths["intermediate_phenotypes_parquet"], index=False)
    conflict_df.to_parquet(out_paths["conflict_phenotypes_parquet"], index=False)
    other_df.to_parquet(out_paths["other_missing_audit_parquet"], index=False)
    selected_genomes_df.to_parquet(out_paths["curated_genomes_pre_download_parquet"], index=False)

    attrition_doc = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "stage_1_provenance": prov_summary,
        "stage_2_other_or_missing_audit": other_audit,
        "stage_2b_valid_categorical_rsi": {
            "records": int(len(valid_rsi_df)),
            "unique_genomes": int(valid_rsi_df["genome_id"].nunique()),
        },
        "stage_3_genome_metadata_qc": qc_summary,
        "stage_4_isolate_resolution": resolve_summary,
        "artifacts": {
            name: {"path": str(path), "sha256": compute_sha256(path)}
            for name, path in out_paths.items()
            if name != "phenotype_attrition_json"
        },
    }
    with out_paths["phenotype_attrition_json"].open("w", encoding="utf-8") as handle:
        json.dump(attrition_doc, handle, indent=2)

    logger.info("Saved curated phenotypes and attrition summary to %s", out_paths["phenotype_attrition_json"])
    return attrition_doc


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Milestone 1 phenotype curation & metadata QC.")
    parser.add_argument("--config", default="configs/m1_curation.yaml", help="Path to M1 YAML config.")
    args = parser.parse_args()
    summary = run_phenotype_curation(args.config)
    print(json.dumps(summary["stage_4_isolate_resolution"], indent=2))


if __name__ == "__main__":
    main()
