"""Unit tests for Milestone 5 SHAP explainability, bootstrap CIs, calibration & error analysis."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

from src.m5_explainability_and_calibration import (
    analyze_test_errors,
    compute_ece_and_calibration,
    compute_shap_values_for_pipeline,
    plot_m5_figures,
    stratified_bootstrap_cis,
    summarize_top_shap_features,
)


def test_shap_shapes_and_additivity_for_all_three_families() -> None:
    rng = np.random.default_rng(42)
    X_tr = rng.normal(size=(60, 4)).astype(np.float32)
    y_tr = (X_tr[:, 0] - 0.8 * X_tr[:, 1] > 0).astype(int)
    X_te = rng.normal(size=(15, 4)).astype(np.float32)
    fnames = ["homolog__ARO_1__KPC", "variant__ARO_2__gyrA", "kmer_AAAAAA", "kmer_CCCCCC"]

    # 1. LogisticRegression with ColumnTransformer reordering (kmers [2,3] scaled first)
    prep = ColumnTransformer([("scale_kmers", StandardScaler(), [2, 3])], remainder="passthrough")
    lr_pipe = Pipeline([("prep", prep), ("clf", LogisticRegression(max_iter=500, random_state=42))])
    lr_pipe.fit(X_tr, y_tr)
    sv_lr, base_lr = compute_shap_values_for_pipeline(lr_pipe, "logreg_l2", X_tr, X_te, fnames, kmer_indices=[2, 3])
    assert sv_lr.shape == X_te.shape
    # Column 0 (homolog__ARO_1__KPC) should dominate Column 3 (noise kmer_CCCCCC) after inverse perm!
    assert np.mean(np.abs(sv_lr[:, 0])) > np.mean(np.abs(sv_lr[:, 3]))
    # Additivity: base_lr + sum(shap) == decision_function
    logits = lr_pipe.named_steps["clf"].decision_function(lr_pipe.named_steps["prep"].transform(X_te))
    assert np.allclose(base_lr + sv_lr.sum(axis=1), logits, atol=1e-4)

    # 2. RandomForest
    rf_pipe = Pipeline([("clf", RandomForestClassifier(n_estimators=20, max_depth=4, random_state=42))])
    rf_pipe.fit(X_tr, y_tr)
    sv_rf, base_rf = compute_shap_values_for_pipeline(rf_pipe, "random_forest", X_tr, X_te, fnames)
    assert sv_rf.shape == X_te.shape
    assert np.allclose(base_rf + sv_rf.sum(axis=1), rf_pipe.predict_proba(X_te)[:, 1], atol=1e-4)

    # 3. XGBoost
    xgb_pipe = Pipeline([("clf", XGBClassifier(n_estimators=20, max_depth=3, learning_rate=0.1, eval_metric="logloss", random_state=42))])
    xgb_pipe.fit(X_tr, y_tr)
    sv_xgb, _ = compute_shap_values_for_pipeline(xgb_pipe, "xgboost", X_tr, X_te, fnames)
    assert sv_xgb.shape == X_te.shape

    aro_meta = pd.DataFrame(
        [
            {
                "aro_accession": "ARO:1",
                "amr_gene_family": "KPC beta-lactamase",
                "drug_class": "carbapenem",
                "resistance_mechanism": "antibiotic inactivation",
            }
        ]
    )
    top = summarize_top_shap_features(sv_lr, X_te, fnames, aro_meta, top_k=4)
    assert len(top) == 4
    assert top[0]["feature_name"] in {"homolog__ARO_1__KPC", "variant__ARO_2__gyrA"}


def test_bootstrap_calibration_error_and_plots(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)
    y_true = np.array([0] * 50 + [1] * 50)
    y_prob = np.clip(np.where(y_true == 1, 0.85, 0.15) + rng.normal(0, 0.1, size=100), 0.01, 0.99)

    cis = stratified_bootstrap_cis(y_true, y_prob, n_bootstrap=200, random_state=42)
    for m in ["mcc", "auroc", "auprc", "brier_score"]:
        assert cis[m]["ci95_low"] <= cis[m]["point"] <= cis[m]["ci95_high"]

    cal = compute_ece_and_calibration(y_true, y_prob, n_bins=10)
    assert 0.0 <= cal["ece"] <= 1.0
    assert cal["brier_score"] < 0.10

    meta = pd.DataFrame(
        {
            "lineage_group_id": [f"LG_{i % 5}" for i in range(100)],
            "mlst_st": [f"ST{i % 5}" for i in range(100)],
            "testing_standard_std": ["CLSI" if i % 2 == 0 else "EUCAST" for i in range(100)],
            "seq_contig_count": [90 + (i % 10) for i in range(100)],
            "seq_n50": [200000 for _ in range(100)],
        }
    )
    err = analyze_test_errors(meta, y_true, (y_prob >= 0.5).astype(int), y_prob)
    assert err["n_test"] == 100
    assert "CLSI" in err["by_testing_standard"]

    # Smoke-test figure generation
    dummy_shap = [
        {"feature_name": "homolog__ARO_1__KPC", "feature_type": "homolog_gene", "mean_abs_shap": 0.5, "direction": "Resistant (+)"},
        {"feature_name": "kmer_AAAAAA", "feature_type": "kmer", "mean_abs_shap": 0.2, "direction": "Susceptible (-)"},
    ]
    drugs = ["ceftriaxone", "ciprofloxacin", "gentamicin", "meropenem"]
    outs = {
        "fig_shap_top": str(tmp_path / "f1.png"),
        "fig_kmer_confound": str(tmp_path / "f2.png"),
        "fig_calibration": str(tmp_path / "f3.png"),
        "fig_intermediate": str(tmp_path / "f4.png"),
    }
    plot_m5_figures(
        shap_by_drug={d: dummy_shap for d in drugs},
        confound_data={"clean_mcc": 0.92, "confounded_mcc": 0.55, "kmer_shap_share_pct": 80.0, "clean": dummy_shap, "confounded": dummy_shap},
        cal_by_drug={d: cal for d in drugs},
        inter_by_drug={d: {"probs_S": [0.1, 0.2], "probs_I": [0.5], "probs_R": [0.8, 0.9]} for d in drugs},
        outputs=outs,
    )
    for p in outs.values():
        assert Path(p).exists() and Path(p).stat().st_size > 1000
