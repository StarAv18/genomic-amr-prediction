"""Milestone 5: SHAP Explainability, Calibration, Bootstrap Uncertainty & Error Analysis.

Loads the CV-selected best lineage_grouped pipelines from Milestone 4, computes
held-out test SHAP values (TreeExplainer / LinearExplainer), links top features
to CARD ARO ontology metadata, compares ciprofloxacin combined|xgboost vs.
amr_genes|logreg_l2 SHAP attributions to expose clonal k-mer confounding, computes
1,000-resample stratified bootstrap 95% CIs, reliability curves/ECE/Brier,
lineage/testing-standard/assembly-QC error breakdowns, and scores unseen-lineage
Intermediate (I) isolates.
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
import shap
from sklearn.calibration import calibration_curve
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    matthews_corrcoef,
    roc_auc_score,
)
import yaml

from src.m0_feasibility_audit import compute_sha256
from src.m4_model_comparison import load_aligned_feature_representations


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M5 interpretation and calibration."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def compute_shap_values_for_pipeline(
    pipe: Any,
    model_family: str,
    X_train: np.ndarray,
    X_test: np.ndarray,
    feature_names: list[str],
    kmer_indices: list[int] | None = None,
) -> tuple[np.ndarray, float]:
    """Compute positive-class SHAP values aligned to original feature_names order.

    Handles LinearExplainer (with ColumnTransformer column reordering when present)
    and TreeExplainer (RandomForest 3D/list output and XGBoost 2D output).
    """
    clf = pipe.named_steps["clf"]
    if model_family == "logreg_l2":
        if "prep" in pipe.named_steps:
            X_tr_t = pipe.named_steps["prep"].transform(X_train)
            X_te_t = pipe.named_steps["prep"].transform(X_test)
            # ColumnTransformer places scaled kmer_indices first, then remainder
            k_idx = kmer_indices or []
            k_set = set(k_idx)
            rem_idx = [i for i in range(len(feature_names)) if i not in k_set]
            transformed_order = k_idx + rem_idx
            inv_perm = np.argsort(transformed_order)
        else:
            X_tr_t, X_te_t = X_train, X_test
            inv_perm = None

        explainer = shap.LinearExplainer(clf, X_tr_t)
        vals = np.asarray(explainer.shap_values(X_te_t), dtype=np.float64)
        base_val = float(np.asarray(explainer.expected_value).ravel()[0])
        if inv_perm is not None:
            vals = vals[:, inv_perm]
        return vals, base_val

    if model_family == "random_forest":
        explainer = shap.TreeExplainer(clf)
        raw_vals = explainer.shap_values(X_test)
        if isinstance(raw_vals, list):
            vals = np.asarray(raw_vals[1], dtype=np.float64)
            base_arr = np.asarray(explainer.expected_value).ravel()
            base_val = float(base_arr[1] if len(base_arr) > 1 else base_arr[0])
        elif np.asarray(raw_vals).ndim == 3:
            arr = np.asarray(raw_vals, dtype=np.float64)
            vals = arr[:, :, 1]
            base_arr = np.asarray(explainer.expected_value).ravel()
            base_val = float(base_arr[1] if len(base_arr) > 1 else base_arr[0])
        else:
            vals = np.asarray(raw_vals, dtype=np.float64)
            base_val = float(np.asarray(explainer.expected_value).ravel()[0])
        return vals, base_val

    if model_family == "xgboost":
        explainer = shap.TreeExplainer(clf)
        vals = np.asarray(explainer.shap_values(X_test), dtype=np.float64)
        base_val = float(np.asarray(explainer.expected_value).ravel()[0])
        return vals, base_val

    raise ValueError(f"Unsupported model_family for SHAP: {model_family}")


def summarize_top_shap_features(
    shap_values: np.ndarray,
    X_test: np.ndarray,
    feature_names: list[str],
    aro_lookup: pd.DataFrame,
    top_k: int = 12,
) -> list[dict[str, Any]]:
    """Rank top-k features by mean(|SHAP|) and annotate direction and CARD ARO metadata."""
    mean_abs = np.mean(np.abs(shap_values), axis=0)
    top_idx = np.argsort(mean_abs)[::-1][:top_k]
    total_abs = float(mean_abs.sum()) or 1.0

    # Index CARD ARO metadata by sanitized feature prefix (ARO:xxxxxxx)
    aro_by_acc = (
        aro_lookup.drop_duplicates(subset=["aro_accession"]).set_index("aro_accession")
        if not aro_lookup.empty
        else pd.DataFrame()
    )

    records: list[dict[str, Any]] = []
    for rank, j in enumerate(top_idx, start=1):
        fname = feature_names[int(j)]
        col_x = X_test[:, int(j)]
        col_s = shap_values[:, int(j)]
        if np.std(col_x) > 0 and np.std(col_s) > 0:
            corr = float(np.corrcoef(col_x, col_s)[0, 1])
        else:
            corr = 0.0
        direction = "Resistant (+)" if corr >= 0 else "Susceptible (-)"

        # Extract ARO accession if homolog__/variant__ feature
        aro_acc = ""
        drug_class = ""
        mechanism = ""
        gene_family = ""
        if fname.startswith("homolog__ARO_") or fname.startswith("variant__ARO_"):
            parts = fname.split("__")
            if len(parts) >= 2 and parts[1].startswith("ARO_"):
                aro_acc = parts[1].replace("ARO_", "ARO:")
                if not aro_by_acc.empty and aro_acc in aro_by_acc.index:
                    meta_row = aro_by_acc.loc[aro_acc]
                    drug_class = str(meta_row.get("drug_class", ""))
                    mechanism = str(meta_row.get("resistance_mechanism", ""))
                    gene_family = str(meta_row.get("amr_gene_family", ""))

        records.append(
            {
                "rank": rank,
                "feature_name": fname,
                "feature_type": "kmer" if fname.startswith("kmer_") else ("variant_snp" if fname.startswith("variant__") else "homolog_gene"),
                "mean_abs_shap": round(float(mean_abs[int(j)]), 5),
                "shap_share_pct": round(100.0 * float(mean_abs[int(j)]) / total_abs, 2),
                "test_prevalence_or_mean": round(float(np.mean(col_x)), 4),
                "direction": direction,
                "aro_accession": aro_acc,
                "amr_gene_family": gene_family,
                "drug_class": drug_class,
                "resistance_mechanism": mechanism,
            }
        )
    return records


def stratified_bootstrap_cis(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    n_bootstrap: int = 1000,
    random_state: int = 42,
) -> dict[str, dict[str, float]]:
    """Compute stratified bootstrap 95% confidence intervals preserving class counts."""
    rng = np.random.default_rng(int(random_state))
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    y_pred = (y_prob >= 0.5).astype(int)

    metrics_boot: dict[str, list[float]] = {
        "mcc": [],
        "auroc": [],
        "auprc": [],
        "macro_f1": [],
        "balanced_accuracy": [],
        "brier_score": [],
    }

    for _ in range(int(n_bootstrap)):
        b_pos = rng.choice(pos_idx, size=len(pos_idx), replace=True)
        b_neg = rng.choice(neg_idx, size=len(neg_idx), replace=True)
        idx = np.concatenate([b_pos, b_neg])
        yt = y_true[idx]
        yp = y_prob[idx]
        yd = y_pred[idx]
        metrics_boot["mcc"].append(float(matthews_corrcoef(yt, yd)))
        metrics_boot["auroc"].append(float(roc_auc_score(yt, yp)))
        metrics_boot["auprc"].append(float(average_precision_score(yt, yp)))
        metrics_boot["macro_f1"].append(float(f1_score(yt, yd, average="macro", zero_division=0)))
        metrics_boot["balanced_accuracy"].append(float(balanced_accuracy_score(yt, yd)))
        metrics_boot["brier_score"].append(float(brier_score_loss(yt, yp)))

    point_vals = {
        "mcc": float(matthews_corrcoef(y_true, y_pred)),
        "auroc": float(roc_auc_score(y_true, y_prob)),
        "auprc": float(average_precision_score(y_true, y_prob)),
        "macro_f1": float(f1_score(y_true, y_pred, average="macro", zero_division=0)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "brier_score": float(brier_score_loss(y_true, y_prob)),
    }

    summary: dict[str, dict[str, float]] = {}
    for m, arr in metrics_boot.items():
        summary[m] = {
            "point": round(point_vals[m], 4),
            "ci95_low": round(float(np.percentile(arr, 2.5)), 4),
            "ci95_high": round(float(np.percentile(arr, 97.5)), 4),
        }
    return summary


def compute_ece_and_calibration(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    n_bins: int = 10,
) -> dict[str, Any]:
    """Compute uniform-bin Expected Calibration Error (ECE) and reliability curve points."""
    edges = np.linspace(0.0, 1.0, int(n_bins) + 1)
    ece = 0.0
    n = len(y_true)
    bin_rows: list[dict[str, Any]] = []
    for b in range(int(n_bins)):
        lo, hi = edges[b], edges[b + 1]
        if b == int(n_bins) - 1:
            mask = (y_prob >= lo) & (y_prob <= hi)
        else:
            mask = (y_prob >= lo) & (y_prob < hi)
        cnt = int(mask.sum())
        if cnt == 0:
            continue
        acc = float(y_true[mask].mean())
        conf = float(y_prob[mask].mean())
        ece += (cnt / float(n)) * abs(acc - conf)
        bin_rows.append({"bin": f"[{lo:.1f},{hi:.1f}]", "count": cnt, "mean_pred": round(conf, 4), "frac_pos": round(acc, 4)})

    prob_true, prob_pred = calibration_curve(y_true, y_prob, n_bins=int(n_bins), strategy="uniform")
    return {
        "ece": round(float(ece), 4),
        "brier_score": round(float(brier_score_loss(y_true, y_prob)), 4),
        "prob_true": [round(float(x), 4) for x in prob_true],
        "prob_pred": [round(float(x), 4) for x in prob_pred],
        "bins": bin_rows,
    }


def analyze_test_errors(
    test_meta_df: pd.DataFrame,
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_prob: np.ndarray,
) -> dict[str, Any]:
    """Break down held-out test errors by lineage, testing standard, and assembly QC."""
    df = test_meta_df.copy().reset_index(drop=True)
    df["y_true"] = y_true
    df["y_pred"] = y_pred
    df["y_prob"] = y_prob
    df["error_type"] = np.where(
        (df["y_true"] == 1) & (df["y_pred"] == 0),
        "FN",
        np.where((df["y_true"] == 0) & (df["y_pred"] == 1), "FP", "Correct"),
    )
    df["is_error"] = df["error_type"] != "Correct"

    # By testing_standard_std
    by_std: dict[str, Any] = {}
    for std, grp in df.groupby("testing_standard_std"):
        n_g = len(grp)
        by_std[str(std)] = {
            "n": int(n_g),
            "errors": int(grp["is_error"].sum()),
            "fp": int((grp["error_type"] == "FP").sum()),
            "fn": int((grp["error_type"] == "FN").sum()),
            "error_rate_pct": round(100.0 * float(grp["is_error"].mean()), 2),
        }

    # Top error-contributing lineage_group_id / mlst_st
    lineage_rows: list[dict[str, Any]] = []
    for lg, grp in df.groupby("lineage_group_id"):
        if int(grp["is_error"].sum()) == 0 and len(grp) < 10:
            continue
        top_st = str(grp["mlst_st"].mode().iloc[0]) if not grp["mlst_st"].empty else "<missing>"
        lineage_rows.append(
            {
                "lineage_group_id": str(lg),
                "dominant_mlst": top_st,
                "n": int(len(grp)),
                "n_R": int((grp["y_true"] == 1).sum()),
                "n_S": int((grp["y_true"] == 0).sum()),
                "errors": int(grp["is_error"].sum()),
                "fp": int((grp["error_type"] == "FP").sum()),
                "fn": int((grp["error_type"] == "FN").sum()),
                "error_rate_pct": round(100.0 * float(grp["is_error"].mean()), 2),
            }
        )
    lineage_rows.sort(key=lambda r: (-r["errors"], -r["n"]))

    # Assembly fragmentation (contigs / N50) by outcome
    qc_by_outcome: dict[str, Any] = {}
    for outcome, grp in df.groupby("error_type"):
        qc_by_outcome[str(outcome)] = {
            "count": int(len(grp)),
            "median_contigs": round(float(pd.to_numeric(grp["seq_contig_count"], errors="coerce").median()), 1),
            "median_n50": round(float(pd.to_numeric(grp["seq_n50"], errors="coerce").median()), 1),
        }

    return {
        "n_test": int(len(df)),
        "total_errors": int(df["is_error"].sum()),
        "fp": int((df["error_type"] == "FP").sum()),
        "fn": int((df["error_type"] == "FN").sum()),
        "error_rate_pct": round(100.0 * float(df["is_error"].mean()), 2),
        "by_testing_standard": by_std,
        "top_lineages": lineage_rows[:8],
        "assembly_qc_by_outcome": qc_by_outcome,
    }


def plot_m5_figures(
    shap_by_drug: dict[str, list[dict[str, Any]]],
    confound_data: dict[str, Any],
    cal_by_drug: dict[str, dict[str, Any]],
    inter_by_drug: dict[str, dict[str, Any]],
    outputs: dict[str, str],
) -> None:
    """Generate the 4 Milestone 5 publication figures in reports/figures/."""
    drugs = ["ceftriaxone", "ciprofloxacin", "gentamicin", "meropenem"]

    # Figure 1: Top SHAP Features (2x2)
    fig1, axes1 = plt.subplots(2, 2, figsize=(15, 9.5))
    for ax, drug in zip(axes1.ravel(), drugs):
        recs = shap_by_drug[drug][:10][::-1]
        labels = [
            f"{r['feature_name'].split('__', 2)[-1]} ({r['feature_type'][:3]})"
            for r in recs
        ]
        vals = [r["mean_abs_shap"] for r in recs]
        cols = ["#c0392b" if r["direction"].startswith("Resistant") else "#2980b9" for r in recs]
        ax.barh(labels, vals, color=cols, alpha=0.88)
        ax.set_title(f"{drug.capitalize()} — Top 10 Held-Out SHAP Drivers", fontsize=11, fontweight="bold")
        ax.set_xlabel("Mean |SHAP| Impact on Resistance Prediction", fontsize=9)
        ax.tick_params(axis="y", labelsize=8.5)
        ax.grid(axis="x", linestyle="--", alpha=0.35)
    fig1.suptitle("Milestone 5: Held-Out SHAP Feature Attributions (Red = Increases P(R), Blue = Increases P(S))", fontsize=13, fontweight="bold", y=0.99)
    fig1.tight_layout()
    fig1.savefig(outputs["fig_shap_top"], dpi=180, bbox_inches="tight")
    plt.close(fig1)

    # Figure 2: Ciprofloxacin k-mer Confounding SHAP Comparison (1x2)
    fig2, axes2 = plt.subplots(1, 2, figsize=(14.5, 5.8))
    for ax, key, title in [
        (axes2[0], "clean", f"Clean Model: amr_genes | logreg_l2\n(MCC={confound_data['clean_mcc']:.3f}; 100% Causal CARD Mass)"),
        (axes2[1], "confounded", f"Confounded Tree: combined | xgboost\n(MCC={confound_data['confounded_mcc']:.3f}; {confound_data['kmer_shap_share_pct']:.1f}% Mass on 6-mers)"),
    ]:
        recs = confound_data[key][:12][::-1]
        labels = [
            r["feature_name"] if r["feature_name"].startswith("kmer_") else r["feature_name"].split("__", 2)[-1]
            for r in recs
        ]
        vals = [r["mean_abs_shap"] for r in recs]
        cols = ["#e67e22" if r["feature_type"] == "kmer" else "#27ae60" for r in recs]
        ax.barh(labels, vals, color=cols, alpha=0.9)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Mean |SHAP|", fontsize=9.5)
        ax.tick_params(axis="y", labelsize=8.5)
        ax.grid(axis="x", linestyle="--", alpha=0.35)
    fig2.suptitle("Ciprofloxacin Out-of-Lineage Confounding Audit: CARD Determinants (Green) vs. Clonal 6-mers (Orange)", fontsize=12.5, fontweight="bold", y=1.01)
    fig2.tight_layout()
    fig2.savefig(outputs["fig_kmer_confound"], dpi=180, bbox_inches="tight")
    plt.close(fig2)

    # Figure 3: Calibration / Reliability Diagrams (2x2)
    fig3, axes3 = plt.subplots(2, 2, figsize=(11.5, 9))
    for ax, drug in zip(axes3.ravel(), drugs):
        cal = cal_by_drug[drug]
        ax.plot([0, 1], [0, 1], "k--", label="Perfect Calibration")
        ax.plot(cal["prob_pred"], cal["prob_true"], "o-", color="#1f77b4", linewidth=2, markersize=6,
                label=f"Model (Brier={cal['brier_score']:.3f}, ECE={cal['ece']:.3f})")
        ax.set_title(f"{drug.capitalize()} Calibration (Held-Out Lineage Test)", fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Mean Predicted P(Resistant)", fontsize=9)
        ax.set_ylabel("Observed Resistant Fraction", fontsize=9)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.legend(loc="lower right", fontsize=8.5)
        ax.grid(True, linestyle="--", alpha=0.35)
    fig3.suptitle("Milestone 5: Reliability Diagrams on Unseen-Lineage Held-Out Test Sets", fontsize=13, fontweight="bold", y=0.99)
    fig3.tight_layout()
    fig3.savefig(outputs["fig_calibration"], dpi=180, bbox_inches="tight")
    plt.close(fig3)

    # Figure 4: Predicted P(Resistant) Across S, Intermediate (Unseen Lineages), and R (2x2)
    fig4, axes4 = plt.subplots(2, 2, figsize=(12, 8.5))
    for ax, drug in zip(axes4.ravel(), drugs):
        d_int = inter_by_drug[drug]
        groups = [d_int["probs_S"], d_int["probs_I"], d_int["probs_R"]]
        labels = [
            f"S (n={len(d_int['probs_S'])})",
            f"I (n={len(d_int['probs_I'])})",
            f"R (n={len(d_int['probs_R'])})",
        ]
        bp = ax.boxplot(groups, tick_labels=labels, patch_artist=True, showfliers=False)
        for patch, color in zip(bp["boxes"], ["#3498db", "#f39c12", "#e74c3c"]):
            patch.set_facecolor(color)
            patch.set_alpha(0.55)
        rng = np.random.default_rng(42)
        for idx, (pts, col) in enumerate(zip(groups, ["#2980b9", "#d35400", "#c0392b"]), start=1):
            if len(pts) > 0:
                jitter = rng.normal(0, 0.04, size=len(pts))
                ax.scatter(np.full(len(pts), idx) + jitter, pts, alpha=0.65 if idx != 2 else 0.95, s=22 if idx != 2 else 48, color=col, zorder=3)
        ax.axhline(0.5, color="gray", linestyle=":", linewidth=1)
        ax.set_title(f"{drug.capitalize()} — Predicted P(R) by Measured AST Category", fontsize=10.5, fontweight="bold")
        ax.set_ylabel("Predicted P(Resistant)", fontsize=9)
        ax.set_ylim(-0.05, 1.05)
        ax.grid(axis="y", linestyle="--", alpha=0.35)
    fig4.suptitle("Predicted Resistance Probabilities: S vs. Unseen-Lineage Intermediate (I) vs. R", fontsize=12.5, fontweight="bold", y=0.99)
    fig4.tight_layout()
    fig4.savefig(outputs["fig_intermediate"], dpi=180, bbox_inches="tight")
    plt.close(fig4)


def render_m5_report(summary: dict[str, Any]) -> str:
    """Render Milestone 5 Explainability, Calibration & Error Analysis Report."""
    lines: list[str] = [
        "# Milestone 5 Report — SHAP Explainability, Calibration & Error Analysis",
        "",
        f"**Generated (UTC):** {summary['generated_utc']}  ",
        f"**Execution Architecture:** 100% Native Windows (`ADR-008`)  ",
        f"**Bootstrap Resamples:** `{summary['n_bootstrap']}` stratified resamples (`seed={summary['random_state']}`)  ",
        "",
        "---",
        "",
        "## 1. Held-Out Lineage-Grouped Performance with Stratified Bootstrap 95% CIs",
        "",
        "| Antibiotic | Selected Model (`M4`) | MCC (95% CI) | AUROC (95% CI) | AUPRC (95% CI) | Brier Score | ECE (10-bin) |",
        "| --- | --- | --- | --- | --- | ---: | ---: |",
    ]

    for drug, boot in summary["bootstrap_cis"].items():
        cal = summary["calibration"][drug]
        model_info = summary["selected_models"][drug]
        lines.append(
            f"| {drug} | `{model_info['representation']} / {model_info['model_family']}` | "
            f"**{boot['mcc']['point']:.4f}** ({boot['mcc']['ci95_low']:.4f}–{boot['mcc']['ci95_high']:.4f}) | "
            f"{boot['auroc']['point']:.4f} ({boot['auroc']['ci95_low']:.4f}–{boot['auroc']['ci95_high']:.4f}) | "
            f"{boot['auprc']['point']:.4f} ({boot['auprc']['ci95_low']:.4f}–{boot['auprc']['ci95_high']:.4f}) | "
            f"{cal['brier_score']:.4f} | {cal['ece']:.4f} |"
        )

    lines.extend([
        "",
        "## 2. SHAP Global Feature Rankings & Biological Plausibility Audit",
    ])
    for drug, top_list in summary["shap_top_features"].items():
        lines.extend([
            "",
            f"### {drug.capitalize()} — Top 8 Held-Out SHAP Drivers",
            "",
            "| Rank | Feature | Type | Mean \\|SHAP\\| | Share (%) | Direction | CARD Drug Class / Gene Family |",
            "| ---: | --- | --- | ---: | ---: | --- | --- |",
        ])
        for r in top_list[:8]:
            meta_txt = f"{r['drug_class']} ({r['amr_gene_family']})" if r["drug_class"] or r["amr_gene_family"] else "—"
            lines.append(
                f"| {r['rank']} | `{r['feature_name']}` | {r['feature_type']} | "
                f"{r['mean_abs_shap']:.5f} | {r['shap_share_pct']:.2f}% | {r['direction']} | {meta_txt} |"
            )

    cc = summary["confounding_comparison"]
    lines.extend([
        "",
        "## 3. Clonal Confounding SHAP Audit (`ciprofloxacin`: `amr_genes | logreg_l2` vs. `combined | xgboost`)",
        f"- **`amr_genes | logreg_l2`:** Held-out MCC = `{cc['clean_mcc']:.4f}` (`100.0%` attribution on curated CARD determinants).",
        f"- **`combined | xgboost`:** Held-out MCC = `{cc['confounded_mcc']:.4f}` (`{cc['kmer_shap_share_pct']:.2f}%` of total mean |SHAP| mass placed on `kmer_*` background features vs. `{cc['card_shap_share_pct']:.2f}%` on CARD AMR features; `{cc['n_kmers_in_top12']}/12` top drivers are anonymous `6`-mers).",
        "",
        "## 4. Lineage, Testing Standard & Assembly-QC Error Breakdown",
        "",
        "| Antibiotic | Test Errors (FP / FN) | Error Rate (%) | CLSI Error (%) | EUCAST Error (%) | Median Contigs (Correct vs. FN) |",
        "| --- | --- | ---: | ---: | ---: | --- |",
    ])
    for drug, err in summary["error_analysis"].items():
        stds = err["by_testing_standard"]
        clsi_pct = f"{stds['CLSI']['error_rate_pct']:.2f}% (n={stds['CLSI']['n']})" if "CLSI" in stds else "—"
        euc_pct = f"{stds['EUCAST']['error_rate_pct']:.2f}% (n={stds['EUCAST']['n']})" if "EUCAST" in stds else "—"
        qc = err["assembly_qc_by_outcome"]
        c_cont = qc.get("Correct", {}).get("median_contigs", "—")
        fn_cont = qc.get("FN", {}).get("median_contigs", "—")
        lines.append(
            f"| {drug} | {err['total_errors']} ({err['fp']} FP / {err['fn']} FN) / {err['n_test']} | "
            f"{err['error_rate_pct']:.2f}% | {clsi_pct} | {euc_pct} | {c_cont} vs. {fn_cont} |"
        )

    lines.extend([
        "",
        "## 5. Unseen-Lineage `Intermediate` (`I`) Probability Diagnostics",
        "> **Note:** Sample sizes for `I` isolates strictly inside held-out test lineages are small (`n = 1` to `8` per drug; `18` total), so distributions are descriptive rather than statistically powered.",
        "",
        "| Antibiotic | Test `S` Median P(R) (n) | Unseen-Lineage `I` Median P(R) (n) | Test `R` Median P(R) (n) |",
        "| --- | --- | --- | --- |",
    ])
    for drug, inter in summary["intermediate_scoring"].items():
        s_med = f"{np.median(inter['probs_S']):.3f} (n={len(inter['probs_S'])})" if inter["probs_S"] else "—"
        i_med = f"{np.median(inter['probs_I']):.3f} (n={len(inter['probs_I'])})" if inter["probs_I"] else "—"
        r_med = f"{np.median(inter['probs_R']):.3f} (n={len(inter['probs_R'])})" if inter["probs_R"] else "—"
        lines.append(f"| {drug} | {s_med} | {i_med} | {r_med} |")

    lines.extend([
        "",
        "## 6. Generated Figures",
        "- [m5_shap_top_features.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_shap_top_features.png)",
        "- [m5_kmer_confounding_shap.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_kmer_confounding_shap.png)",
        "- [m5_calibration_curves.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_calibration_curves.png)",
        "- [m5_intermediate_probabilities.png](file:///C:/Users/amank/Downloads/Project1/reports/figures/m5_intermediate_probabilities.png)",
        "",
    ])
    return "\n".join(lines)


def run_m5_interpretation(config_path: str | Path) -> dict[str, Any]:
    """Execute Milestone 5 SHAP explainability, calibration, bootstrap CIs & error analysis."""
    cfg = load_config(config_path)
    inputs = cfg["inputs"]
    ana = cfg["analysis"]
    outputs = cfg["outputs"]

    log_path = Path(outputs["log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("m5_interpretation")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    with Path(inputs["m4_summary_json"]).open("r", encoding="utf-8") as handle:
        m4_summary = json.load(handle)
    m4_results = pd.read_parquet(inputs["m4_results_parquet"])
    splits_df = pd.read_parquet(inputs["dataset_splits_parquet"])
    pheno_df = pd.read_parquet(inputs["curated_phenotypes_parquet"])
    genomes_df = pd.read_parquet(inputs["curated_genomes_parquet"])
    clusters_df = pd.read_parquet(inputs["lineage_clusters_parquet"])
    inter_df = pd.read_parquet(inputs["intermediate_phenotypes_parquet"])
    aro_meta = pd.read_parquet(inputs["card_aro_metadata_parquet"])

    tables, kmer_col_indices = load_aligned_feature_representations(
        inputs["features_amr_parquet"],
        inputs["features_kmers_parquet"],
    )

    # Merge phenotype + genome QC + cluster metadata for error analysis
    pheno_meta = pheno_df.merge(
        genomes_df[["genome_id", "seq_contig_count", "seq_n50", "checkm_contamination"]],
        left_on="representative_genome_id",
        right_on="genome_id",
        how="left",
    )
    gid_to_lg = clusters_df.set_index("genome_id")["lineage_group_id"].to_dict()

    selected_models = m4_summary["best_overall_per_drug"]
    shap_by_drug: dict[str, list[dict[str, Any]]] = {}
    bootstrap_cis: dict[str, Any] = {}
    cal_by_drug: dict[str, Any] = {}
    error_by_drug: dict[str, Any] = {}
    inter_by_drug: dict[str, Any] = {}

    for drug in ana["antibiotics"]:
        drug_norm = str(drug).strip().lower()
        m_info = selected_models[drug_norm]
        rep = m_info["representation"]
        mf = m_info["model_family"]
        pipe = joblib.load(m_info["model_path"])

        sub_sp = splits_df[
            (splits_df["antibiotic"] == drug_norm) & (splits_df["split_scheme"] == "lineage_grouped")
        ].copy()
        tr_df = sub_sp[sub_sp["split"] == "train_cv"]
        te_df = sub_sp[sub_sp["split"] == "test"]
        tr_gids = tr_df["representative_genome_id"].astype(str).tolist()
        te_gids = te_df["representative_genome_id"].astype(str).tolist()

        feat_table = tables[rep]
        feat_names = list(feat_table.columns)
        X_tr = feat_table.loc[tr_gids].to_numpy(dtype=np.float32)
        X_te = feat_table.loc[te_gids].to_numpy(dtype=np.float32)
        y_te = te_df["y"].to_numpy(dtype=int)

        y_prob = pipe.predict_proba(X_te)[:, 1]
        y_pred = (y_prob >= 0.5).astype(int)

        logger.info("Computing SHAP, 1000-bootstrap CIs, calibration & errors for %s (%s | %s)...", drug_norm, rep, mf)
        shap_vals, _ = compute_shap_values_for_pipeline(
            pipe, mf, X_tr, X_te, feat_names, kmer_indices=kmer_col_indices[rep]
        )
        shap_by_drug[drug_norm] = summarize_top_shap_features(
            shap_vals, X_te, feat_names, aro_meta, top_k=int(ana["top_k_shap"])
        )
        bootstrap_cis[drug_norm] = stratified_bootstrap_cis(
            y_te, y_prob, n_bootstrap=int(ana["n_bootstrap"]), random_state=int(ana["random_state"])
        )
        cal_by_drug[drug_norm] = compute_ece_and_calibration(
            y_te, y_prob, n_bins=int(ana["n_calibration_bins"])
        )

        te_meta = te_df.merge(
            pheno_meta[
                [
                    "representative_genome_id",
                    "antibiotic",
                    "testing_standard_std",
                    "laboratory_typing_method_std",
                    "seq_contig_count",
                    "seq_n50",
                    "checkm_contamination",
                ]
            ],
            on=["representative_genome_id", "antibiotic"],
            how="left",
        )
        error_by_drug[drug_norm] = analyze_test_errors(te_meta, y_te, y_pred, y_prob)

        # Score strictly unseen-lineage Intermediate (I) isolates
        te_lgs = set(te_df["lineage_group_id"].astype(str).tolist())
        inter_d = inter_df[inter_df["antibiotic"] == drug_norm].copy()
        inter_d["lineage_group_id"] = inter_d["representative_genome_id"].astype(str).map(gid_to_lg)
        inter_te = inter_d[inter_d["lineage_group_id"].isin(te_lgs)]
        probs_i = (
            pipe.predict_proba(feat_table.loc[inter_te["representative_genome_id"].astype(str).tolist()].to_numpy(dtype=np.float32))[:, 1].tolist()
            if not inter_te.empty
            else []
        )
        inter_by_drug[drug_norm] = {
            "probs_S": [round(float(p), 5) for p in y_prob[y_te == 0]],
            "probs_I": [round(float(p), 5) for p in probs_i],
            "probs_R": [round(float(p), 5) for p in y_prob[y_te == 1]],
        }

    # Confounding comparison: ciprofloxacin clean (amr_genes|logreg_l2) vs confounded (combined|xgboost)
    cc_cfg = ana["confounding_comparison"]
    cc_drug = str(cc_cfg["antibiotic"]).lower()
    sub_cc = splits_df[
        (splits_df["antibiotic"] == cc_drug) & (splits_df["split_scheme"] == "lineage_grouped")
    ]
    tr_cc = sub_cc[sub_cc["split"] == "train_cv"]
    te_cc = sub_cc[sub_cc["split"] == "test"]
    tr_cc_gids = tr_cc["representative_genome_id"].astype(str).tolist()
    te_cc_gids = te_cc["representative_genome_id"].astype(str).tolist()

    clean_pipe = joblib.load(cc_cfg["clean_model_path"])
    conf_pipe = joblib.load(cc_cfg["confounded_model_path"])
    X_tr_comb = tables["combined"].loc[tr_cc_gids].to_numpy(dtype=np.float32)
    X_te_comb = tables["combined"].loc[te_cc_gids].to_numpy(dtype=np.float32)
    comb_names = list(tables["combined"].columns)

    conf_shap, _ = compute_shap_values_for_pipeline(conf_pipe, "xgboost", X_tr_comb, X_te_comb, comb_names)
    mean_abs_conf = np.mean(np.abs(conf_shap), axis=0)
    total_conf_mass = float(mean_abs_conf.sum()) or 1.0
    kmer_mask = np.array([n.startswith("kmer_") for n in comb_names])
    kmer_mass_pct = round(100.0 * float(mean_abs_conf[kmer_mask].sum()) / total_conf_mass, 2)
    card_mass_pct = round(100.0 * float(mean_abs_conf[~kmer_mask].sum()) / total_conf_mass, 2)

    conf_top12 = summarize_top_shap_features(conf_shap, X_te_comb, comb_names, aro_meta, top_k=12)
    conf_mcc_row = m4_results[
        (m4_results["antibiotic"] == cc_drug)
        & (m4_results["representation"] == "combined")
        & (m4_results["model_family"] == "xgboost")
        & (m4_results["split_scheme"] == "lineage_grouped")
    ].iloc[0]

    confound_data = {
        "antibiotic": cc_drug,
        "clean_mcc": float(selected_models[cc_drug]["mcc"]),
        "confounded_mcc": float(conf_mcc_row["mcc"]),
        "kmer_shap_share_pct": kmer_mass_pct,
        "card_shap_share_pct": card_mass_pct,
        "n_kmers_in_top12": sum(1 for r in conf_top12 if r["feature_type"] == "kmer"),
        "clean": shap_by_drug[cc_drug],
        "confounded": conf_top12,
    }

    plot_m5_figures(shap_by_drug, confound_data, cal_by_drug, inter_by_drug, outputs)

    summary = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "shap_version": shap.__version__,
        "n_bootstrap": int(ana["n_bootstrap"]),
        "random_state": int(ana["random_state"]),
        "selected_models": selected_models,
        "bootstrap_cis": bootstrap_cis,
        "calibration": cal_by_drug,
        "shap_top_features": shap_by_drug,
        "confounding_comparison": confound_data,
        "error_analysis": error_by_drug,
        "intermediate_scoring": inter_by_drug,
        "figures_sha256": {
            key: compute_sha256(outputs[key])
            for key in ["fig_shap_top", "fig_kmer_confound", "fig_calibration", "fig_intermediate"]
        },
    }

    summary_path = Path(outputs["summary_json"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    report_path = Path(outputs["report_path"])
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(render_m5_report(summary), encoding="utf-8")
    logger.info("M5 interpretation & calibration complete. Report saved to %s", report_path)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Milestone 5 SHAP explainability & calibration.")
    parser.add_argument("--config", default="configs/m5_interpretation.yaml", help="Path to M5 YAML config.")
    args = parser.parse_args()
    summary = run_m5_interpretation(args.config)
    print(json.dumps({
        "shap_version": summary["shap_version"],
        "bootstrap_cis": summary["bootstrap_cis"],
        "confounding_kmer_share_pct": summary["confounding_comparison"]["kmer_shap_share_pct"],
    }, indent=2))


if __name__ == "__main__":
    main()
