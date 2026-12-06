"""Milestone 4: Multi-Representation & Model Family Benchmarking.

Compares three feature representations (amr_genes, kmers_6, combined) across
all four antibiotics and three model families (L2 Logistic Regression, Random
Forest, XGBoost) using identical frozen lineage_grouped splits and inner
StratifiedGroupKFold CV from Milestone 3. Also runs secondary evaluations on
random_baseline_split for the best CV-selected model per (drug, representation)
to quantify clonal-confounding drop-off across representations.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Any

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier
import yaml

from src.m0_feasibility_audit import compute_sha256
from src.m3_train_baselines import compute_classification_metrics


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M4 model comparison."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def load_aligned_feature_representations(
    amr_path: str | Path,
    kmers_path: str | Path,
) -> tuple[dict[str, pd.DataFrame], dict[str, list[int]]]:
    """Load amr_genes, kmers_6, and combined matrices indexed by genome_id.

    Returns:
      - tables: {rep_name: DataFrame indexed by genome_id}
      - kmer_col_indices: {rep_name: list of integer column positions to scale}
    """
    amr_df = pd.read_parquet(amr_path)
    kmer_df = pd.read_parquet(kmers_path)

    assert amr_df["genome_id"].astype(str).tolist() == kmer_df["genome_id"].astype(str).tolist(), (
        "genome_id alignment mismatch between features_amr_genes and features_kmers"
    )
    assert not amr_df.isna().any().any(), "NaNs in features_amr_genes"
    assert not kmer_df.isna().any().any(), "NaNs in features_kmers"

    amr_cols = [c for c in amr_df.columns if c not in {"genome_id", "isolate_key"}]
    kmer_cols = [c for c in kmer_df.columns if c not in {"genome_id", "isolate_key"}]

    amr_idx = amr_df.set_index("genome_id")[amr_cols].astype(np.float32)
    kmer_idx = kmer_df.set_index("genome_id")[kmer_cols].astype(np.float32)
    comb_idx = pd.concat([amr_idx, kmer_idx], axis=1)

    tables = {
        "amr_genes": amr_idx,
        "kmers_6": kmer_idx,
        "combined": comb_idx,
    }
    kmer_col_indices = {
        "amr_genes": [],
        "kmers_6": list(range(len(kmer_cols))),
        "combined": list(range(len(amr_cols), len(amr_cols) + len(kmer_cols))),
    }
    return tables, kmer_col_indices


def build_candidate_grids(
    tuning_cfg: dict[str, Any],
    random_state: int = 42,
) -> dict[str, list[dict[str, Any]]]:
    """Expand hyperparameter grids for logreg_l2, random_forest, and xgboost."""
    lr_cfg = tuning_cfg["logreg_l2"]
    lr_grid = [
        {"C": float(c), "class_weight": cw, "max_iter": int(lr_cfg["max_iter"]), "random_state": random_state}
        for c in lr_cfg["C"]
        for cw in lr_cfg["class_weight"]
    ]

    rf_cfg = tuning_cfg["random_forest"]
    rf_grid = [
        {
            "n_estimators": int(rf_cfg["n_estimators"]),
            "max_depth": md,
            "min_samples_leaf": int(msl),
            "class_weight": cw,
            "n_jobs": int(rf_cfg["n_jobs"]),
            "random_state": random_state,
        }
        for md in rf_cfg["max_depth"]
        for msl in rf_cfg["min_samples_leaf"]
        for cw in rf_cfg["class_weight"]
    ]

    xgb_cfg = tuning_cfg["xgboost"]
    xgb_grid = [
        {
            "n_estimators": int(xgb_cfg["n_estimators"]),
            "learning_rate": float(lr),
            "max_depth": int(md),
            "scale_pos_weight_mode": str(spw_mode),
            "subsample": float(xgb_cfg["subsample"]),
            "colsample_bytree": float(xgb_cfg["colsample_bytree"]),
            "n_jobs": int(xgb_cfg["n_jobs"]),
            "random_state": random_state,
        }
        for lr in xgb_cfg["learning_rate"]
        for md in xgb_cfg["max_depth"]
        for spw_mode in xgb_cfg["scale_pos_weight_mode"]
    ]

    return {
        "logreg_l2": lr_grid,
        "random_forest": rf_grid,
        "xgboost": xgb_grid,
    }


def make_model_pipeline(
    model_family: str,
    params: dict[str, Any],
    kmer_indices: list[int],
    y_train_fold: np.ndarray,
) -> Pipeline:
    """Construct a leakage-free sklearn Pipeline for a given model family and feature set."""
    if model_family == "logreg_l2":
        clf = LogisticRegression(
            C=float(params["C"]),
            class_weight=params["class_weight"],
            solver="lbfgs",
            max_iter=int(params["max_iter"]),
            random_state=int(params["random_state"]),
        )
        if kmer_indices:
            prep = ColumnTransformer(
                transformers=[("scale_kmers", StandardScaler(), kmer_indices)],
                remainder="passthrough",
            )
            return Pipeline([("prep", prep), ("clf", clf)])
        return Pipeline([("clf", clf)])

    if model_family == "random_forest":
        clf = RandomForestClassifier(
            n_estimators=int(params["n_estimators"]),
            max_depth=params["max_depth"],
            min_samples_leaf=int(params["min_samples_leaf"]),
            class_weight=params["class_weight"],
            n_jobs=int(params["n_jobs"]),
            random_state=int(params["random_state"]),
        )
        return Pipeline([("clf", clf)])

    if model_family == "xgboost":
        if params["scale_pos_weight_mode"] == "balanced":
            n_neg = float((y_train_fold == 0).sum())
            n_pos = max(float((y_train_fold == 1).sum()), 1.0)
            spw = n_neg / n_pos
        else:
            spw = 1.0
        clf = XGBClassifier(
            n_estimators=int(params["n_estimators"]),
            learning_rate=float(params["learning_rate"]),
            max_depth=int(params["max_depth"]),
            scale_pos_weight=spw,
            subsample=float(params["subsample"]),
            colsample_bytree=float(params["colsample_bytree"]),
            tree_method="hist",
            eval_metric="logloss",
            n_jobs=int(params["n_jobs"]),
            random_state=int(params["random_state"]),
        )
        return Pipeline([("clf", clf)])

    raise ValueError(f"Unsupported model_family: {model_family}")


def tune_and_evaluate_model(
    X_train: np.ndarray,
    y_train: np.ndarray,
    cv_folds_train: np.ndarray,
    X_test: np.ndarray,
    y_test: np.ndarray,
    model_family: str,
    candidate_grid: list[dict[str, Any]],
    kmer_indices: list[int],
) -> tuple[dict[str, Any], Pipeline]:
    """Tune hyperparameters strictly on train_cv folds, refit on train_cv, and score test."""
    unique_folds = sorted(int(f) for f in np.unique(cv_folds_train).tolist() if int(f) >= 0)
    best_params: dict[str, Any] = candidate_grid[0]
    best_mean_auc = -1.0
    best_std_auc = float("inf")

    for params in candidate_grid:
        fold_aucs: list[float] = []
        for f in unique_folds:
            val_mask = cv_folds_train == f
            tr_mask = ~val_mask
            y_tr_f = y_train[tr_mask]
            y_val_f = y_train[val_mask]
            if len(np.unique(y_tr_f)) < 2 or len(np.unique(y_val_f)) < 2:
                continue
            pipe = make_model_pipeline(model_family, params, kmer_indices, y_tr_f)
            pipe.fit(X_train[tr_mask], y_tr_f)
            val_prob = pipe.predict_proba(X_train[val_mask])[:, 1]
            fold_aucs.append(float(roc_auc_score(y_val_f, val_prob)))

        if not fold_aucs:
            continue
        mean_auc = float(np.mean(fold_aucs))
        std_auc = float(np.std(fold_aucs))
        if (mean_auc > best_mean_auc + 1e-12) or (abs(mean_auc - best_mean_auc) <= 1e-12 and std_auc < best_std_auc):
            best_mean_auc = mean_auc
            best_std_auc = std_auc
            best_params = params

    final_pipe = make_model_pipeline(model_family, best_params, kmer_indices, y_train)
    final_pipe.fit(X_train, y_train)
    y_prob = final_pipe.predict_proba(X_test)[:, 1]
    y_pred = (y_prob >= 0.5).astype(int)
    test_metrics = compute_classification_metrics(y_test, y_pred, y_prob)

    clean_params = {k: v for k, v in best_params.items() if k not in {"n_jobs", "random_state", "max_iter"}}
    record = {
        "best_params_json": json.dumps(clean_params, sort_keys=True),
        "cv_auroc_mean": round(best_mean_auc, 4),
        "cv_auroc_std": round(best_std_auc, 4),
        **test_metrics,
    }
    return record, final_pipe


def plot_m4_comparisons(
    results_df: pd.DataFrame,
    fig_mcc_auprc_path: Path,
    fig_gap_path: Path,
) -> None:
    """Generate publication-quality M4 comparison plots in reports/figures/."""
    fig_mcc_auprc_path.parent.mkdir(parents=True, exist_ok=True)
    primary = results_df[results_df["split_scheme"] == "lineage_grouped"].copy()
    drugs = ["ceftriaxone", "ciprofloxacin", "gentamicin", "meropenem"]
    reps = ["amr_genes", "kmers_6", "combined"]
    models = ["logreg_l2", "random_forest", "xgboost"]
    model_labels = {"logreg_l2": "LogReg L2", "random_forest": "Random Forest", "xgboost": "XGBoost"}
    colors = {"logreg_l2": "#1f77b4", "random_forest": "#2ca02c", "xgboost": "#d62728"}

    # Figure 1: Held-out MCC & AUPRC across drugs, representations, and model families
    fig, axes = plt.subplots(2, 4, figsize=(16, 7.5), sharey="row")
    x = np.arange(len(reps))
    width = 0.25

    for col_idx, drug in enumerate(drugs):
        sub_d = primary[primary["antibiotic"] == drug]
        for row_idx, (metric, ylabel) in enumerate([("mcc", "Held-out MCC (Lineage-Grouped)"), ("auprc", "Held-out AUPRC (Lineage-Grouped)")]):
            ax = axes[row_idx, col_idx]
            for m_idx, mf in enumerate(models):
                vals = []
                for rep in reps:
                    hit = sub_d[(sub_d["representation"] == rep) & (sub_d["model_family"] == mf)]
                    vals.append(float(hit.iloc[0][metric]) if not hit.empty else 0.0)
                ax.bar(
                    x + (m_idx - 1) * width,
                    vals,
                    width=width,
                    label=model_labels[mf] if (row_idx == 0 and col_idx == 0) else "",
                    color=colors[mf],
                    alpha=0.88,
                )
            ax.set_xticks(x)
            ax.set_xticklabels(["AMR\n(177)", "6-mers\n(2,080)", "Combined\n(2,257)"], fontsize=8.5)
            ax.grid(axis="y", linestyle="--", alpha=0.35)
            if row_idx == 0:
                ax.set_title(drug.capitalize(), fontsize=11, fontweight="bold")
                ax.set_ylim(0.0, 1.05)
            else:
                ax.set_ylim(0.35, 1.03)
            if col_idx == 0:
                ax.set_ylabel(ylabel, fontsize=9.5)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 0.99))
    fig.suptitle("Milestone 4: Lineage-Grouped Held-Out Performance Across Representations & Model Families", y=1.03, fontsize=13, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_mcc_auprc_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Figure 2: Random vs. Lineage-Grouped MCC drop-off across representations (best model per rep)
    comp = results_df[results_df["is_best_for_rep_random_check"]].copy()
    if not comp.empty:
        fig2, axes2 = plt.subplots(1, 2, figsize=(13, 5))
        for ax_idx, (metric, title) in enumerate([
            ("mcc", "MCC Inflation Gap (Random - Lineage-Grouped)"),
            ("auroc", "AUROC Inflation Gap (Random - Lineage-Grouped)"),
        ]):
            ax = axes2[ax_idx]
            x2 = np.arange(len(drugs))
            w2 = 0.25
            rep_colors = {"amr_genes": "#2b5c8f", "kmers_6": "#e07a5f", "combined": "#3d9970"}
            rep_names = {"amr_genes": "AMR Genes (177)", "kmers_6": "Canonical 6-mers (2,080)", "combined": "Combined (2,257)"}
            for r_idx, rep in enumerate(reps):
                gaps = []
                for drug in drugs:
                    lin_row = comp[(comp["antibiotic"] == drug) & (comp["representation"] == rep) & (comp["split_scheme"] == "lineage_grouped")]
                    rnd_row = comp[(comp["antibiotic"] == drug) & (comp["representation"] == rep) & (comp["split_scheme"] == "random_baseline_split")]
                    if not lin_row.empty and not rnd_row.empty:
                        gaps.append(float(rnd_row.iloc[0][metric]) - float(lin_row.iloc[0][metric]))
                    else:
                        gaps.append(0.0)
                ax.bar(x2 + (r_idx - 1) * w2, gaps, width=w2, label=rep_names[rep], color=rep_colors[rep], alpha=0.9)
            ax.axhline(0.0, color="black", linewidth=0.9)
            ax.set_xticks(x2)
            ax.set_xticklabels([d.capitalize() for d in drugs], fontsize=9.5)
            ax.set_ylabel("Inflation Gap (Random - Lineage)", fontsize=9.5)
            ax.set_title(title, fontsize=11, fontweight="bold")
            ax.grid(axis="y", linestyle="--", alpha=0.35)
            if ax_idx == 0:
                ax.legend(fontsize=8.5)
        fig2.suptitle("Clonal Leakage Inflation Across Feature Representations (Best CV-Selected Model per Rep)", fontsize=12.5, fontweight="bold")
        fig2.tight_layout()
        fig2.savefig(fig_gap_path, dpi=180, bbox_inches="tight")
        plt.close(fig2)


def render_m4_report(
    results_df: pd.DataFrame,
    summary: dict[str, Any],
) -> str:
    """Render Milestone 4 Multi-Representation & Model Family Comparison Report."""
    primary = results_df[results_df["split_scheme"] == "lineage_grouped"].copy()

    lines: list[str] = [
        "# Milestone 4 Report — Multi-Representation & Model Family Comparison",
        "",
        f"**Generated (UTC):** {summary['generated_utc']}  ",
        f"**Execution Architecture:** 100% Native Windows (`ADR-008`)  ",
        f"**Frozen Splits:** `data/processed/dataset_splits.parquet` (`random_state=42`, 5-fold `StratifiedGroupKFold` CV + untouched held-out `test`)  ",
        "",
        "---",
        "",
        "## 1. Primary Held-Out Results (`lineage_grouped` Split — All 36 Experiments)",
        "",
        "| Antibiotic | Representation | Model | CV AUROC (Mean±Std) | Macro-F1 | Bal. Acc | MCC | AUROC | AUPRC | Brier | Prec/Rec (R) | Prec/Rec (S) | Confusion (TN/FP/FN/TP) |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |",
    ]

    for _, r in primary.iterrows():
        lines.append(
            f"| {r['antibiotic']} | `{r['representation']}` | `{r['model_family']}` | "
            f"{r['cv_auroc_mean']:.4f}±{r['cv_auroc_std']:.4f} | "
            f"{r['macro_f1']:.4f} | {r['balanced_accuracy']:.4f} | **{r['mcc']:.4f}** | "
            f"{r['auroc']:.4f} | {r['auprc']:.4f} | {r['brier_score']:.4f} | "
            f"{r['precision_R']:.3f}/{r['recall_R']:.3f} | {r['precision_S']:.3f}/{r['recall_S']:.3f} | "
            f"{int(r['tn'])}/{int(r['fp'])}/{int(r['fn'])}/{int(r['tp'])} |"
        )

    lines.extend([
        "",
        "## 2. Best Model per Antibiotic (`lineage_grouped`, Selected by Inner-CV AUROC)",
        "",
        "| Antibiotic | Best Representation | Best Model Family | CV AUROC | Held-Out MCC | Held-Out AUROC | Held-Out AUPRC | Saved Pipeline |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | --- |",
    ])
    for drug, info in summary["best_overall_per_drug"].items():
        lines.append(
            f"| {drug} | `{info['representation']}` | `{info['model_family']}` | "
            f"{info['cv_auroc_mean']:.4f} | **{info['mcc']:.4f}** | {info['auroc']:.4f} | "
            f"{info['auprc']:.4f} | `{info['model_path']}` |"
        )

    lines.extend([
        "",
        "## 3. Clonal Confounding Check: `random_baseline_split` vs. `lineage_grouped` by Representation",
        "*(Evaluated on the CV-selected best model family for each `(antibiotic, representation)` pair)*",
        "",
        "| Antibiotic | Representation | Model | Lineage MCC | Random MCC | MCC Gap (Rnd−Lin) | Lineage AUROC | Random AUROC | AUROC Gap (Rnd−Lin) |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for row in summary["representation_leakage_gaps"]:
        lines.append(
            f"| {row['antibiotic']} | `{row['representation']}` | `{row['model_family']}` | "
            f"{row['lineage_mcc']:.4f} | {row['random_mcc']:.4f} | **{row['mcc_gap']:+.4f}** | "
            f"{row['lineage_auroc']:.4f} | {row['random_auroc']:.4f} | **{row['auroc_gap']:+.4f}** |"
        )

    lines.extend([
        "",
        "## 4. Visual Summaries",
        "- [m4_mcc_auprc_comparison.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_mcc_auprc_comparison.png)",
        "- [m4_lineage_vs_random_gap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m4_lineage_vs_random_gap.png)",
        "",
    ])
    return "\n".join(lines)


def run_m4_comparison(config_path: str | Path) -> dict[str, Any]:
    """Execute Milestone 4 multi-representation and model-family benchmark."""
    cfg = load_config(config_path)
    exp = cfg["experiment"]
    outputs = cfg["outputs"]
    random_state = int(exp["random_state"])

    log_path = Path(outputs["log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("m4_model_comparison")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    splits_df = pd.read_parquet(cfg["inputs"]["dataset_splits_parquet"])
    tables, kmer_col_indices = load_aligned_feature_representations(
        cfg["inputs"]["features_amr_parquet"],
        cfg["inputs"]["features_kmers_parquet"],
    )
    grids = build_candidate_grids(cfg["tuning_grids"], random_state=random_state)

    models_dir = Path(outputs["models_dir"])
    models_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    best_model_per_drug_rep: dict[tuple[str, str], str] = {}

    # 1. Primary 36 experiments on lineage_grouped splits
    for drug in exp["antibiotics"]:
        drug_norm = str(drug).strip().lower()
        sub = splits_df[
            (splits_df["antibiotic"] == drug_norm)
            & (splits_df["split_scheme"] == exp["primary_split_scheme"])
        ].copy()
        tr_df = sub[sub["split"] == "train_cv"]
        te_df = sub[sub["split"] == "test"]
        tr_gids = tr_df["representative_genome_id"].astype(str).tolist()
        te_gids = te_df["representative_genome_id"].astype(str).tolist()
        y_tr = tr_df["y"].to_numpy(dtype=int)
        cv_tr = tr_df["cv_fold"].to_numpy(dtype=int)
        y_te = te_df["y"].to_numpy(dtype=int)

        for rep in exp["representations"]:
            X_tr = tables[rep].loc[tr_gids].to_numpy(dtype=np.float32)
            X_te = tables[rep].loc[te_gids].to_numpy(dtype=np.float32)
            kmer_idx = kmer_col_indices[rep]

            best_mf = ""
            best_mf_cv = -1.0
            for mf in exp["model_families"]:
                rec, fitted_pipe = tune_and_evaluate_model(
                    X_train=X_tr,
                    y_train=y_tr,
                    cv_folds_train=cv_tr,
                    X_test=X_te,
                    y_test=y_te,
                    model_family=mf,
                    candidate_grid=grids[mf],
                    kmer_indices=kmer_idx,
                )
                model_path = models_dir / f"{drug_norm}__{rep}__{mf}__lineage_grouped.joblib"
                joblib.dump(fitted_pipe, model_path)

                rows.append(
                    {
                        "antibiotic": drug_norm,
                        "split_scheme": exp["primary_split_scheme"],
                        "representation": rep,
                        "n_features": int(X_tr.shape[1]),
                        "model_family": mf,
                        "model_path": str(model_path),
                        "is_best_for_rep_random_check": False,
                        **rec,
                    }
                )
                logger.info(
                    "%s | %-9s | %-13s | lineage_grouped | CV_AUC=%.4f±%.4f | MCC=%.4f | AUROC=%.4f | AUPRC=%.4f | Brier=%.4f",
                    drug_norm,
                    rep,
                    mf,
                    rec["cv_auroc_mean"],
                    rec["cv_auroc_std"],
                    rec["mcc"],
                    rec["auroc"],
                    rec["auprc"],
                    rec["brier_score"],
                )
                if rec["cv_auroc_mean"] > best_mf_cv:
                    best_mf_cv = rec["cv_auroc_mean"]
                    best_mf = mf

            best_model_per_drug_rep[(drug_norm, rep)] = best_mf

    # Mark winning lineage_grouped rows for the random comparison check
    for r in rows:
        if best_model_per_drug_rep.get((r["antibiotic"], r["representation"])) == r["model_family"]:
            r["is_best_for_rep_random_check"] = True

    # 2. Secondary 12 experiments on random_baseline_split for best model per (drug, representation)
    for drug in exp["antibiotics"]:
        drug_norm = str(drug).strip().lower()
        sub = splits_df[
            (splits_df["antibiotic"] == drug_norm)
            & (splits_df["split_scheme"] == exp["comparison_split_scheme"])
        ].copy()
        tr_df = sub[sub["split"] == "train_cv"]
        te_df = sub[sub["split"] == "test"]
        tr_gids = tr_df["representative_genome_id"].astype(str).tolist()
        te_gids = te_df["representative_genome_id"].astype(str).tolist()
        y_tr = tr_df["y"].to_numpy(dtype=int)
        cv_tr = tr_df["cv_fold"].to_numpy(dtype=int)
        y_te = te_df["y"].to_numpy(dtype=int)

        for rep in exp["representations"]:
            mf = best_model_per_drug_rep[(drug_norm, rep)]
            X_tr = tables[rep].loc[tr_gids].to_numpy(dtype=np.float32)
            X_te = tables[rep].loc[te_gids].to_numpy(dtype=np.float32)
            kmer_idx = kmer_col_indices[rep]

            rec, _ = tune_and_evaluate_model(
                X_train=X_tr,
                y_train=y_tr,
                cv_folds_train=cv_tr,
                X_test=X_te,
                y_test=y_te,
                model_family=mf,
                candidate_grid=grids[mf],
                kmer_indices=kmer_idx,
            )
            rows.append(
                {
                    "antibiotic": drug_norm,
                    "split_scheme": exp["comparison_split_scheme"],
                    "representation": rep,
                    "n_features": int(X_tr.shape[1]),
                    "model_family": mf,
                    "model_path": "",
                    "is_best_for_rep_random_check": True,
                    **rec,
                }
            )
            logger.info(
                "%s | %-9s | %-13s | random_baseline | CV_AUC=%.4f±%.4f | MCC=%.4f | AUROC=%.4f | AUPRC=%.4f",
                drug_norm,
                rep,
                mf,
                rec["cv_auroc_mean"],
                rec["cv_auroc_std"],
                rec["mcc"],
                rec["auroc"],
                rec["auprc"],
            )

    results_df = pd.DataFrame(rows)
    res_path = Path(outputs["results_parquet"])
    res_path.parent.mkdir(parents=True, exist_ok=True)
    results_df.to_parquet(res_path, index=False)

    # Summarize best overall model per drug (on lineage_grouped by CV AUROC) & gaps
    primary_df = results_df[results_df["split_scheme"] == exp["primary_split_scheme"]]
    best_overall: dict[str, Any] = {}
    for drug in exp["antibiotics"]:
        d_norm = str(drug).strip().lower()
        sub_d = primary_df[primary_df["antibiotic"] == d_norm].sort_values(
            by=["cv_auroc_mean", "mcc"], ascending=[False, False]
        )
        top = sub_d.iloc[0]
        best_overall[d_norm] = {
            "representation": str(top["representation"]),
            "model_family": str(top["model_family"]),
            "cv_auroc_mean": float(top["cv_auroc_mean"]),
            "mcc": float(top["mcc"]),
            "auroc": float(top["auroc"]),
            "auprc": float(top["auprc"]),
            "brier_score": float(top["brier_score"]),
            "model_path": str(top["model_path"]),
        }

    gaps: list[dict[str, Any]] = []
    comp_df = results_df[results_df["is_best_for_rep_random_check"]]
    for drug in exp["antibiotics"]:
        d_norm = str(drug).strip().lower()
        for rep in exp["representations"]:
            lin_r = comp_df[(comp_df["antibiotic"] == d_norm) & (comp_df["representation"] == rep) & (comp_df["split_scheme"] == "lineage_grouped")].iloc[0]
            rnd_r = comp_df[(comp_df["antibiotic"] == d_norm) & (comp_df["representation"] == rep) & (comp_df["split_scheme"] == "random_baseline_split")].iloc[0]
            gaps.append(
                {
                    "antibiotic": d_norm,
                    "representation": rep,
                    "model_family": str(lin_r["model_family"]),
                    "lineage_mcc": float(lin_r["mcc"]),
                    "random_mcc": float(rnd_r["mcc"]),
                    "mcc_gap": round(float(rnd_r["mcc"]) - float(lin_r["mcc"]), 4),
                    "lineage_auroc": float(lin_r["auroc"]),
                    "random_auroc": float(rnd_r["auroc"]),
                    "auroc_gap": round(float(rnd_r["auroc"]) - float(lin_r["auroc"]), 4),
                }
            )

    summary = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "total_experiments": int(len(results_df)),
        "results_parquet_sha256": compute_sha256(res_path),
        "best_overall_per_drug": best_overall,
        "representation_leakage_gaps": gaps,
    }
    summary_path = Path(outputs["summary_json"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    plot_m4_comparisons(
        results_df,
        fig_mcc_auprc_path=Path(outputs["fig_mcc_auprc"]),
        fig_gap_path=Path(outputs["fig_lineage_gap"]),
    )

    report_md = render_m4_report(results_df, summary)
    report_path = Path(outputs["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report_md, encoding="utf-8")

    logger.info("M4 model comparison complete (%d total runs). Report saved to %s", len(results_df), report_path)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Milestone 4 multi-representation & model comparison.")
    parser.add_argument("--config", default="configs/m4_model_comparison.yaml", help="Path to M4 YAML config.")
    args = parser.parse_args()
    summary = run_m4_comparison(args.config)
    print(json.dumps(summary["best_overall_per_drug"], indent=2))


if __name__ == "__main__":
    main()
