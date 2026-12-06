"""Unit tests for Milestone 4 multi-representation benchmarking and zero-leakage pipelines."""

from __future__ import annotations

from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import pytest

from src.m4_model_comparison import (
    build_candidate_grids,
    load_aligned_feature_representations,
    make_model_pipeline,
    tune_and_evaluate_model,
)


def test_aligned_feature_representations_and_scaler_isolation(tmp_path: Path) -> None:
    gids = [f"573.{i}" for i in range(10)]
    amr = pd.DataFrame(
        {
            "genome_id": gids,
            "isolate_key": [f"SAMN{i}" for i in range(10)],
            "homolog__kpc2": [1, 1, 0, 0, 1, 0, 1, 0, 1, 0],
            "variant__gyrA": [0, 1, 0, 0, 1, 0, 0, 1, 0, 1],
        }
    )
    kmers = pd.DataFrame(
        {
            "genome_id": gids,
            "isolate_key": [f"SAMN{i}" for i in range(10)],
            "kmer_AAAAAA": np.linspace(0.001, 0.010, 10, dtype=np.float32),
            "kmer_CCCCCC": np.linspace(0.010, 0.001, 10, dtype=np.float32),
        }
    )
    amr_p = tmp_path / "amr.parquet"
    kmers_p = tmp_path / "kmers.parquet"
    amr.to_parquet(amr_p, index=False)
    kmers.to_parquet(kmers_p, index=False)

    tables, kmer_idx = load_aligned_feature_representations(amr_p, kmers_p)
    assert tables["amr_genes"].shape == (10, 2)
    assert tables["kmers_6"].shape == (10, 2)
    assert tables["combined"].shape == (10, 4)
    assert kmer_idx["amr_genes"] == []
    assert kmer_idx["kmers_6"] == [0, 1]
    assert kmer_idx["combined"] == [2, 3]

    # Verify StandardScaler inside Pipeline fits strictly on train rows (not test rows!)
    X_comb = tables["combined"].to_numpy()
    X_tr = X_comb[:8].copy()
    X_te = X_comb[8:].copy()
    # Inject extreme outlier in test kmer column to prove scaler ignores test
    X_te[:, 2] = 999.0
    y_tr = np.array([1, 1, 0, 0, 1, 0, 1, 0])

    pipe = make_model_pipeline(
        "logreg_l2",
        {"C": 1.0, "class_weight": None, "max_iter": 500, "random_state": 42},
        kmer_indices=kmer_idx["combined"],
        y_train_fold=y_tr,
    )
    pipe.fit(X_tr, y_tr)
    scaler = pipe.named_steps["prep"].named_transformers_["scale_kmers"]
    assert scaler.mean_[0] == pytest.approx(float(X_tr[:, 2].mean()), abs=1e-5)


def test_tune_evaluate_and_joblib_roundtrip_all_three_families(tmp_path: Path) -> None:
    rng = np.random.default_rng(42)
    X_tr = rng.normal(size=(90, 6)).astype(np.float32)
    y_tr = (X_tr[:, 0] + 0.5 * X_tr[:, 1] + 0.2 * rng.normal(size=90) > 0).astype(int)
    cv_tr = np.array([i % 5 for i in range(90)])

    X_te = rng.normal(size=(30, 6)).astype(np.float32)
    y_te = (X_te[:, 0] + 0.5 * X_te[:, 1] + 0.2 * rng.normal(size=30) > 0).astype(int)

    grids = build_candidate_grids(
        {
            "logreg_l2": {"C": [0.1, 1.0], "class_weight": [None], "max_iter": 500},
            "random_forest": {"n_estimators": 20, "max_depth": [5], "min_samples_leaf": [1], "class_weight": [None], "n_jobs": 1},
            "xgboost": {"n_estimators": 20, "learning_rate": [0.1], "max_depth": [3], "scale_pos_weight_mode": ["unit"], "subsample": 0.8, "colsample_bytree": 0.8, "n_jobs": 1},
        },
        random_state=42,
    )

    for mf in ["logreg_l2", "random_forest", "xgboost"]:
        rec, pipe = tune_and_evaluate_model(
            X_tr, y_tr, cv_tr, X_te, y_te, mf, grids[mf], kmer_indices=[4, 5] if mf == "logreg_l2" else []
        )
        assert rec["auroc"] > 0.75
        assert rec["mcc"] > 0.30
        out_p = tmp_path / f"{mf}.joblib"
        joblib.dump(pipe, out_p)
        reloaded = joblib.load(out_p)
        assert np.allclose(pipe.predict_proba(X_te), reloaded.predict_proba(X_te))
