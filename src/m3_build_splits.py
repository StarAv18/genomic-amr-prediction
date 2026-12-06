"""Milestone 3: Leakage-Resistant Lineage-Grouped & Random Baseline Split Builder.

For each antibiotic, constructs:
  1. Primary `lineage_grouped` 80/20 train_cv/test + 5-fold CV splits grouped
     strictly by `lineage_group_id` (StratifiedGroupKFold).
  2. Comparison `random_baseline_split` 80/20 stratified random isolate splits.

Executes automated zero-leakage audits across genome_id, isolate_key,
biosample_accession, mlst_st, sequence_cluster_id, and lineage_group_id, and
exports data/processed/dataset_splits.parquet + data/interim/m3_split_leakage_audit.json.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold, StratifiedShuffleSplit
import yaml

from src.m0_feasibility_audit import compute_sha256


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M3 splits and baselines."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def _clean_nonempty_set(series: pd.Series, ignore_tokens: set[str] | None = None) -> set[str]:
    """Return set of clean non-empty string identifiers."""
    ignore = ignore_tokens or {"", "<missing>", "nan", "none", "null"}
    out: set[str] = set()
    for val in series.tolist():
        if pd.isna(val):
            continue
        s = str(val).strip()
        if s.lower() in ignore or s in ignore:
            continue
        out.add(s)
    return out


def audit_split_leakage(df_split: pd.DataFrame) -> dict[str, Any]:
    """Verify train_cv vs. test overlap across all biological and clustering keys."""
    tr = df_split[df_split["split"] == "train_cv"]
    te = df_split[df_split["split"] == "test"]

    checks: dict[str, int] = {}
    for col, ignore in [
        ("representative_genome_id", {"", "nan", "none"}),
        ("isolate_key", {"", "nan", "none"}),
        ("biosample_accession", {"", "nan", "none"}),
        ("mlst_st", {"", "<missing>", "nan", "none"}),
        ("sequence_cluster_id", {"", "nan", "none"}),
        ("lineage_group_id", {"", "nan", "none"}),
    ]:
        tr_set = _clean_nonempty_set(tr[col], ignore)
        te_set = _clean_nonempty_set(te[col], ignore)
        checks[f"shared_{col}"] = int(len(tr_set & te_set))

    # Fraction of test rows whose MLST or lineage_group_id was seen in train_cv
    tr_mlst = _clean_nonempty_set(tr["mlst_st"], {"", "<missing>", "nan", "none"})
    te_mlst_vals = [str(v).strip() for v in te["mlst_st"].tolist()]
    te_with_mlst = [v for v in te_mlst_vals if v not in {"", "<missing>", "nan", "None"}]
    pct_te_seen_mlst = (
        100.0 * sum(1 for v in te_with_mlst if v in tr_mlst) / len(te_with_mlst)
        if te_with_mlst
        else 0.0
    )

    tr_lg = set(tr["lineage_group_id"].astype(str).tolist())
    te_lg = te["lineage_group_id"].astype(str).tolist()
    pct_te_seen_lg = 100.0 * sum(1 for v in te_lg if v in tr_lg) / len(te_lg) if te_lg else 0.0

    # Check CV fold group disjointness
    fold_group_overlap = 0
    unique_folds = sorted(f for f in tr["cv_fold"].unique().tolist() if int(f) >= 0)
    for f in unique_folds:
        f_groups = set(tr.loc[tr["cv_fold"] == f, "lineage_group_id"].astype(str))
        rest_groups = set(tr.loc[tr["cv_fold"] != f, "lineage_group_id"].astype(str))
        fold_group_overlap += len(f_groups & rest_groups)

    return {
        "n_train_cv": int(len(tr)),
        "n_test": int(len(te)),
        "train_R": int((tr["y"] == 1).sum()),
        "train_S": int((tr["y"] == 0).sum()),
        "test_R": int((te["y"] == 1).sum()),
        "test_S": int((te["y"] == 0).sum()),
        "train_R_pct": round(100.0 * float(tr["y"].mean()), 2) if len(tr) else 0.0,
        "test_R_pct": round(100.0 * float(te["y"].mean()), 2) if len(te) else 0.0,
        **checks,
        "pct_test_known_mlst_seen_in_train": round(pct_te_seen_mlst, 2),
        "pct_test_lineage_group_seen_in_train": round(pct_te_seen_lg, 2),
        "cv_fold_lineage_group_overlap": int(fold_group_overlap),
        "zero_leakage_passed": all(v == 0 for v in checks.values()) and fold_group_overlap == 0,
    }


def build_drug_splits(
    drug_df: pd.DataFrame,
    test_size_fraction: float = 0.20,
    n_cv_splits: int = 5,
    random_state: int = 42,
) -> pd.DataFrame:
    """Construct both `lineage_grouped` and `random_baseline_split` for one antibiotic."""
    df = drug_df.sort_values("representative_genome_id").reset_index(drop=True).copy()
    y = df["y"].to_numpy(dtype=int)
    groups = df["lineage_group_id"].astype(str).to_numpy()
    n = len(df)
    overall_prev = float(y.mean())

    # 1. Primary: lineage_grouped via StratifiedGroupKFold
    outer_n_splits = max(2, int(round(1.0 / test_size_fraction)))
    sgkf_outer = StratifiedGroupKFold(n_splits=outer_n_splits, shuffle=True, random_state=random_state)
    best_test_idx: np.ndarray | None = None
    best_train_idx: np.ndarray | None = None
    best_score = float("inf")

    for tr_idx, te_idx in sgkf_outer.split(np.zeros(n), y, groups):
        te_y = y[te_idx]
        if len(np.unique(te_y)) < 2 or len(np.unique(y[tr_idx])) < 2:
            continue
        size_err = abs((len(te_idx) / float(n)) - test_size_fraction)
        prev_err = abs(float(te_y.mean()) - overall_prev)
        score = size_err + prev_err
        if score < best_score:
            best_score = score
            best_train_idx = tr_idx
            best_test_idx = te_idx

    if best_test_idx is None or best_train_idx is None:
        raise RuntimeError("Could not construct balanced lineage_grouped outer split")

    lg_df = df.copy()
    lg_df["split_scheme"] = "lineage_grouped"
    lg_df["split"] = "train_cv"
    lg_df.loc[best_test_idx, "split"] = "test"
    lg_df["cv_fold"] = -1

    sgkf_inner = StratifiedGroupKFold(n_splits=n_cv_splits, shuffle=True, random_state=random_state)
    y_tr = y[best_train_idx]
    g_tr = groups[best_train_idx]
    for fold_id, (_, val_pos) in enumerate(sgkf_inner.split(np.zeros(len(best_train_idx)), y_tr, g_tr)):
        orig_indices = best_train_idx[val_pos]
        lg_df.loc[orig_indices, "cv_fold"] = int(fold_id)

    # 2. Comparison: random_baseline_split (stratified random isolate split)
    sss = StratifiedShuffleSplit(n_splits=1, test_size=test_size_fraction, random_state=random_state)
    r_tr_idx, r_te_idx = next(sss.split(np.zeros(n), y))

    rnd_df = df.copy()
    rnd_df["split_scheme"] = "random_baseline_split"
    rnd_df["split"] = "train_cv"
    rnd_df.loc[r_te_idx, "split"] = "test"
    rnd_df["cv_fold"] = -1

    skf_inner = StratifiedKFold(n_splits=n_cv_splits, shuffle=True, random_state=random_state)
    for fold_id, (_, val_pos) in enumerate(skf_inner.split(np.zeros(len(r_tr_idx)), y[r_tr_idx])):
        orig_indices = r_tr_idx[val_pos]
        rnd_df.loc[orig_indices, "cv_fold"] = int(fold_id)

    cols = [
        "antibiotic",
        "split_scheme",
        "split",
        "cv_fold",
        "representative_genome_id",
        "isolate_key",
        "biosample_accession",
        "mlst_st",
        "sequence_cluster_id",
        "lineage_group_id",
        "y",
    ]
    return pd.concat([lg_df[cols], rnd_df[cols]], ignore_index=True)


def run_build_splits(config_path: str | Path) -> dict[str, Any]:
    """Generate dataset_splits.parquet and run automated zero-leakage audits."""
    cfg = load_config(config_path)
    sp_cfg = cfg["splits"]
    outputs = cfg["outputs"]

    log_path = Path(outputs["splits_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("m3_build_splits")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    pheno_df = pd.read_parquet(cfg["inputs"]["curated_phenotypes_parquet"])
    clusters_df = pd.read_parquet(outputs["lineage_clusters_parquet"])

    joined = pheno_df.merge(
        clusters_df[["genome_id", "sequence_cluster_id", "lineage_group_id"]],
        left_on="representative_genome_id",
        right_on="genome_id",
        how="inner",
    )
    assert len(joined) == len(pheno_df), "Missing lineage cluster assignment for phenotype rows"

    split_frames: list[pd.DataFrame] = []
    audit_results: dict[str, Any] = {}

    for drug in sp_cfg["antibiotics"]:
        drug_norm = str(drug).strip().lower()
        drug_df = joined[joined["antibiotic"] == drug_norm].copy()
        drug_splits = build_drug_splits(
            drug_df,
            test_size_fraction=float(sp_cfg["test_size_fraction"]),
            n_cv_splits=int(sp_cfg["n_cv_splits"]),
            random_state=int(sp_cfg["random_state"]),
        )
        split_frames.append(drug_splits)

        audit_results[drug_norm] = {}
        for scheme in ["lineage_grouped", "random_baseline_split"]:
            sub = drug_splits[drug_splits["split_scheme"] == scheme]
            res = audit_split_leakage(sub)
            audit_results[drug_norm][scheme] = res
            if scheme == "lineage_grouped" and not res["zero_leakage_passed"]:
                raise AssertionError(f"Zero-leakage audit FAILED for {drug_norm}: {res}")
            logger.info(
                "%s [%s]: train=%d (R=%d, S=%d), test=%d (R=%d, S=%d), shared_lg=%d, seen_mlst_pct=%.1f%%",
                drug_norm,
                scheme,
                res["n_train_cv"],
                res["train_R"],
                res["train_S"],
                res["n_test"],
                res["test_R"],
                res["test_S"],
                res["shared_lineage_group_id"],
                res["pct_test_known_mlst_seen_in_train"],
            )

    all_splits = pd.concat(split_frames, ignore_index=True)
    out_path = Path(outputs["dataset_splits_parquet"])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    all_splits.to_parquet(out_path, index=False)

    audit_doc = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "random_state": int(sp_cfg["random_state"]),
        "test_size_fraction": float(sp_cfg["test_size_fraction"]),
        "n_cv_splits": int(sp_cfg["n_cv_splits"]),
        "dataset_splits_sha256": compute_sha256(out_path),
        "audits": audit_results,
    }
    audit_path = Path(outputs["leakage_audit_json"])
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    with audit_path.open("w", encoding="utf-8") as handle:
        json.dump(audit_doc, handle, indent=2)

    logger.info("Saved dataset_splits.parquet and leakage audit to %s", audit_path)
    return audit_doc


def main() -> None:
    parser = argparse.ArgumentParser(description="Build lineage-grouped and random splits with leakage audit.")
    parser.add_argument("--config", default="configs/m3_splits_baselines.yaml", help="Path to M3 YAML config.")
    args = parser.parse_args()
    audit_doc = run_build_splits(args.config)
    print(json.dumps({"dataset_splits_sha256": audit_doc["dataset_splits_sha256"]}, indent=2))


if __name__ == "__main__":
    main()
