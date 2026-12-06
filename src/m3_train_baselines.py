"""Milestone 3: Baseline Models & Leakage Inflation Quantification.

Trains DummyClassifier (most_frequent) and L2-regularized LogisticRegression
(tuning C and class_weight strictly within training CV folds) on CARD AMR
features (features_amr_genes.parquet) across all 4 antibiotics under both
`lineage_grouped` and `random_baseline_split`. Evaluates held-out test sets
using Macro-F1, Balanced Accuracy, MCC, AUROC, AUPRC, Brier Score, and
per-class Precision/Recall + confusion matrix counts, and generates
reports/m3_baselines_report.md.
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
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    precision_recall_fscore_support,
    roc_auc_score,
)
import yaml


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M3 splits and baselines."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def compute_classification_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_prob: np.ndarray,
) -> dict[str, Any]:
    """Compute all mandated evaluation metrics and per-class confusion counts."""
    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    prec, rec, f1_cls, _ = precision_recall_fscore_support(
        y_true, y_pred, labels=[0, 1], zero_division=0
    )

    return {
        "n_test": int(len(y_true)),
        "macro_f1": round(float(f1_score(y_true, y_pred, average="macro", zero_division=0)), 4),
        "balanced_accuracy": round(float(balanced_accuracy_score(y_true, y_pred)), 4),
        "mcc": round(float(matthews_corrcoef(y_true, y_pred)), 4),
        "auroc": round(float(roc_auc_score(y_true, y_prob)), 4),
        "auprc": round(float(average_precision_score(y_true, y_prob)), 4),
        "brier_score": round(float(brier_score_loss(y_true, y_prob)), 4),
        "precision_S": round(float(prec[0]), 4),
        "recall_S": round(float(rec[0]), 4),
        "f1_S": round(float(f1_cls[0]), 4),
        "precision_R": round(float(prec[1]), 4),
        "recall_R": round(float(rec[1]), 4),
        "f1_R": round(float(f1_cls[1]), 4),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def evaluate_baselines_for_split(
    X_train: np.ndarray,
    y_train: np.ndarray,
    cv_folds_train: np.ndarray,
    X_test: np.ndarray,
    y_test: np.ndarray,
    c_grid: list[float],
    class_weight_grid: list[str | None],
    max_iter: int = 2000,
    random_state: int = 42,
) -> dict[str, Any]:
    """Fit DummyClassifier and CV-tuned L2 LogisticRegression strictly on train_cv."""
    # 1. DummyClassifier (most_frequent)
    dummy = DummyClassifier(strategy="most_frequent")
    dummy.fit(X_train, y_train)
    dummy_pred = dummy.predict(X_test)
    dummy_prob = dummy.predict_proba(X_test)[:, 1]
    dummy_metrics = compute_classification_metrics(y_test, dummy_pred, dummy_prob)

    # 2. L2-regularized LogisticRegression (hyperparameters selected strictly via CV on train_cv)
    unique_folds = sorted(f for f in np.unique(cv_folds_train).tolist() if f >= 0)
    best_cv_score = -1.0
    best_params: dict[str, Any] = {"C": c_grid[0], "class_weight": class_weight_grid[0]}

    for c_val in c_grid:
        for cw in class_weight_grid:
            oof_probs = np.zeros(len(y_train), dtype=float)
            valid_folds = 0
            for f in unique_folds:
                val_mask = cv_folds_train == f
                tr_mask = ~val_mask
                if len(np.unique(y_train[tr_mask])) < 2 or len(np.unique(y_train[val_mask])) < 2:
                    continue
                clf = LogisticRegression(
                    C=float(c_val),
                    class_weight=cw,
                    solver="lbfgs",
                    max_iter=max_iter,
                    random_state=random_state,
                )
                clf.fit(X_train[tr_mask], y_train[tr_mask])
                oof_probs[val_mask] = clf.predict_proba(X_train[val_mask])[:, 1]
                valid_folds += 1
            if valid_folds == len(unique_folds):
                cv_auc = float(roc_auc_score(y_train, oof_probs))
                if cv_auc > best_cv_score:
                    best_cv_score = cv_auc
                    best_params = {"C": float(c_val), "class_weight": cw}

    final_lr = LogisticRegression(
        C=float(best_params["C"]),
        class_weight=best_params["class_weight"],
        solver="lbfgs",
        max_iter=max_iter,
        random_state=random_state,
    )
    final_lr.fit(X_train, y_train)
    lr_prob = final_lr.predict_proba(X_test)[:, 1]
    lr_pred = (lr_prob >= 0.5).astype(int)
    lr_metrics = compute_classification_metrics(y_test, lr_pred, lr_prob)

    return {
        "dummy_most_frequent": dummy_metrics,
        "logreg_l2": {
            "best_cv_params": best_params,
            "best_cv_auroc": round(best_cv_score, 4),
            **lr_metrics,
        },
    }


def render_m3_baselines_report(
    clustering_summary: dict[str, Any],
    leakage_doc: dict[str, Any],
    metrics_doc: dict[str, Any],
) -> str:
    """Render Milestone 3 Lineage Clustering, Leakage Audit & Baseline Report."""
    lines: list[str] = [
        "# Milestone 3 Report — Lineage Clustering, Leakage Audit & Baseline Models",
        "",
        f"**Generated (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}  ",
        f"**Execution Architecture:** 100% Native Windows (`ADR-008`)  ",
        f"**Feature Matrix:** `data/processed/features_amr_genes.parquet` (`177` CARD homolog + SNP-verified features)  ",
        "",
        "---",
        "",
        "## 1. Whole-Genome Sequence Clustering & Threshold Calibration (`k=21` MinHash + MLST)",
        f"- **Genomes clustered:** `{clustering_summary['n_genomes']:,}` (`k={clustering_summary['kmer_size']}`, `sketch_size={clustering_summary['sketch_size']}`)",
        f"- **Chosen Mash distance threshold:** `D <= {clustering_summary['chosen_mash_threshold']}` (giant-component cap `<= {clustering_summary['max_allowed_cluster_size']}` = 25% of cohort)",
        f"- **Pure sequence clusters (`sequence_cluster_id`):** `{clustering_summary['n_sequence_clusters']:,}` (largest: `{clustering_summary['largest_sequence_cluster_size']:,}`)",
        f"- **Connected lineage groups (`lineage_group_id`, uniting shared `mlst_st` + `D <= {clustering_summary['chosen_mash_threshold']}`):** `{clustering_summary['n_lineage_groups']:,}` (largest: `{clustering_summary['largest_lineage_group_size']:,}` = `{clustering_summary['largest_lineage_group_pct']:.2f}%` of cohort; singletons: `{clustering_summary['singleton_lineage_groups']:,}`)",
        f"- **Missing-MLST rescue:** `{clustering_summary['missing_mlst_assigned_to_multigenome_lineage']}/{clustering_summary['missing_mlst_genomes_total']}` missing-MLST genomes merged into multi-genome sequence clusters.",
        "",
        "| Mash Threshold `D` | Sequence Clusters | Largest Seq Cluster | Lineage Groups | Largest Lineage Group (%) | Giant-Component Guard (`<=25%`) | `ST258`–`ST512` United |",
        "| ---: | ---: | ---: | ---: | ---: | :---: | :---: |",
    ]
    for row in clustering_summary["threshold_calibration_sweep"]:
        lines.append(
            f"| {row['threshold']:.4f} | {row['n_sequence_clusters']:,} | {row['largest_sequence_cluster']:,} | "
            f"{row['n_lineage_groups']:,} | {row['largest_lineage_group']:,} ({row['largest_lineage_group_pct']:.2f}%) | "
            f"{'PASS' if row['passes_giant_component_guard'] else 'FAIL'} | "
            f"{'Yes' if row['st258_st512_united'] else 'No'} |"
        )

    lines.extend([
        "",
        "## 2. Split Leakage Audit (`lineage_grouped` vs. `random_baseline_split`)",
        "",
        "| Antibiotic | Split Scheme | Train (R / S) | Test (R / S) | Shared BioSamples | Shared MLSTs | Shared Lineage Groups | Test Isolates in Seen MLSTs | Audit |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | :---: |",
    ])
    for drug, schemes in leakage_doc["audits"].items():
        for scheme, a in schemes.items():
            lines.append(
                f"| {drug} | `{scheme}` | {a['n_train_cv']:,} ({a['train_R']}/{a['train_S']}) | "
                f"{a['n_test']:,} ({a['test_R']}/{a['test_S']}) | "
                f"{a['shared_biosample_accession']} | {a['shared_mlst_st']} | {a['shared_lineage_group_id']} | "
                f"{a['pct_test_known_mlst_seen_in_train']:.1f}% | "
                f"{'PASS' if a['zero_leakage_passed'] else 'LEAKAGE_DETECTED'} |"
            )

    lines.extend([
        "",
        "## 3. Held-Out Test Performance: L2 Logistic Regression vs. Dummy Baseline",
        "",
        "| Antibiotic | Split Scheme | Model | Macro-F1 | Bal. Acc | MCC | AUROC | AUPRC | Brier | Prec/Rec (R) | Prec/Rec (S) | Confusion (TN/FP/FN/TP) |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |",
    ])
    for drug, schemes in metrics_doc["results"].items():
        for scheme in ["lineage_grouped", "random_baseline_split"]:
            for model_name in ["dummy_most_frequent", "logreg_l2"]:
                m = schemes[scheme][model_name]
                lbl = "Dummy (Most Freq)" if model_name == "dummy_most_frequent" else f"LogReg L2 (C={m['best_cv_params']['C']}, cw={m['best_cv_params']['class_weight']})"
                lines.append(
                    f"| {drug} | `{scheme}` | {lbl} | {m['macro_f1']:.4f} | {m['balanced_accuracy']:.4f} | "
                    f"{m['mcc']:.4f} | {m['auroc']:.4f} | {m['auprc']:.4f} | {m['brier_score']:.4f} | "
                    f"{m['precision_R']:.3f}/{m['recall_R']:.3f} | {m['precision_S']:.3f}/{m['recall_S']:.3f} | "
                    f"{m['tn']}/{m['fp']}/{m['fn']}/{m['tp']} |"
                )

    lines.extend([
        "",
        "## 4. Random-Split Inflation Summary (`LogReg L2`: Random minus Lineage-Grouped)",
        "",
        "| Antibiotic | AUROC Gap (Random - Lineage) | MCC Gap (Random - Lineage) | Macro-F1 Gap (Random - Lineage) | Brier Diff (Random - Lineage) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ])
    for drug, schemes in metrics_doc["results"].items():
        r_m = schemes["random_baseline_split"]["logreg_l2"]
        l_m = schemes["lineage_grouped"]["logreg_l2"]
        lines.append(
            f"| {drug} | {r_m['auroc'] - l_m['auroc']:+.4f} | {r_m['mcc'] - l_m['mcc']:+.4f} | "
            f"{r_m['macro_f1'] - l_m['macro_f1']:+.4f} | {r_m['brier_score'] - l_m['brier_score']:+.4f} |"
        )

    lines.append("")
    return "\n".join(lines)


def run_train_baselines(config_path: str | Path) -> dict[str, Any]:
    """Train and evaluate baseline models across all 4 antibiotics and both split schemes."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    sp_cfg = cfg["splits"]
    bl_cfg = cfg["baselines"]

    log_path = Path(outputs["baselines_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("m3_train_baselines")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    splits_df = pd.read_parquet(outputs["dataset_splits_parquet"])
    amr_feat_df = pd.read_parquet(cfg["inputs"]["features_amr_parquet"])
    feat_cols = [c for c in amr_feat_df.columns if c not in {"genome_id", "isolate_key"}]
    amr_indexed = amr_feat_df.set_index("genome_id")[feat_cols]

    with Path(outputs["clustering_summary_json"]).open("r", encoding="utf-8") as handle:
        clustering_summary = json.load(handle)
    with Path(outputs["leakage_audit_json"]).open("r", encoding="utf-8") as handle:
        leakage_doc = json.load(handle)

    c_grid = [float(c) for c in bl_cfg["c_grid"]]
    cw_grid = list(bl_cfg["class_weight_grid"])
    max_iter = int(bl_cfg["max_iter"])
    random_state = int(sp_cfg["random_state"])

    results: dict[str, Any] = {}
    for drug in sp_cfg["antibiotics"]:
        drug_norm = str(drug).strip().lower()
        results[drug_norm] = {}
        for scheme in ["lineage_grouped", "random_baseline_split"]:
            sub = splits_df[
                (splits_df["antibiotic"] == drug_norm) & (splits_df["split_scheme"] == scheme)
            ].copy()
            tr_df = sub[sub["split"] == "train_cv"]
            te_df = sub[sub["split"] == "test"]

            X_tr = amr_indexed.loc[tr_df["representative_genome_id"].astype(str).tolist()].to_numpy(dtype=np.float32)
            y_tr = tr_df["y"].to_numpy(dtype=int)
            cv_tr = tr_df["cv_fold"].to_numpy(dtype=int)

            X_te = amr_indexed.loc[te_df["representative_genome_id"].astype(str).tolist()].to_numpy(dtype=np.float32)
            y_te = te_df["y"].to_numpy(dtype=int)

            res = evaluate_baselines_for_split(
                X_train=X_tr,
                y_train=y_tr,
                cv_folds_train=cv_tr,
                X_test=X_te,
                y_test=y_te,
                c_grid=c_grid,
                class_weight_grid=cw_grid,
                max_iter=max_iter,
                random_state=random_state,
            )
            results[drug_norm][scheme] = res
            lr = res["logreg_l2"]
            logger.info(
                "%s [%s] LogReg L2: AUROC=%.4f, AUPRC=%.4f, MCC=%.4f, MacroF1=%.4f, BalAcc=%.4f, Brier=%.4f",
                drug_norm,
                scheme,
                lr["auroc"],
                lr["auprc"],
                lr["mcc"],
                lr["macro_f1"],
                lr["balanced_accuracy"],
                lr["brier_score"],
            )

    metrics_doc = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_features": len(feat_cols),
        "results": results,
    }
    metrics_path = Path(outputs["baseline_metrics_json"])
    metrics_path.parent.mkdir(parents=True, exist_ok=True)
    with metrics_path.open("w", encoding="utf-8") as handle:
        json.dump(metrics_doc, handle, indent=2)

    report_md = render_m3_baselines_report(clustering_summary, leakage_doc, metrics_doc)
    report_path = Path(outputs["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report_md, encoding="utf-8")
    logger.info("M3 baseline report written to %s", report_path)
    return metrics_doc


def main() -> None:
    parser = argparse.ArgumentParser(description="Train M3 baseline models and evaluate leakage gaps.")
    parser.add_argument("--config", default="configs/m3_splits_baselines.yaml", help="Path to M3 YAML config.")
    args = parser.parse_args()
    metrics_doc = run_train_baselines(args.config)
    print(json.dumps({"n_features": metrics_doc["n_features"], "antibiotics": list(metrics_doc["results"].keys())}, indent=2))


if __name__ == "__main__":
    main()
