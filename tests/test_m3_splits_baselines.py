"""Unit tests for Milestone 3 MinHash lineage clustering, split leakage audits, and baselines."""

from __future__ import annotations

import gzip
from pathlib import Path

from Bio.Seq import Seq
import numpy as np
import pandas as pd
import pytest

from src.m3_build_splits import audit_split_leakage, build_drug_splits
from src.m3_lineage_clustering import (
    build_average_linkage_clusters,
    build_connected_clusters,
    compute_minhash_sketch_for_fasta,
    compute_pairwise_mash_matrix,
    find_close_pairs_via_sparse_index,
    mash_distance_from_sketches,
)
from src.m3_train_baselines import compute_classification_metrics, evaluate_baselines_for_split


def test_minhash_reverse_complement_and_mash_distance(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)
    bases = np.array(list("ACGT"))
    seq_a = "".join(rng.choice(bases, size=4000))
    seq_rc = str(Seq(seq_a).reverse_complement())

    # Mutate ~2% of bases for seq_b
    chars_b = list(seq_a)
    for pos in range(0, 4000, 50):
        chars_b[pos] = "T" if chars_b[pos] != "T" else "A"
    seq_b = "".join(chars_b)

    fa_a = tmp_path / "a.fna.gz"
    fa_rc = tmp_path / "rc.fna.gz"
    fa_b = tmp_path / "b.fna.gz"
    for p, s in [(fa_a, seq_a), (fa_rc, seq_rc), (fa_b, seq_b)]:
        with gzip.open(p, "wt", encoding="utf-8") as h:
            h.write(f">c1\n{s}\n")

    sk_a = compute_minhash_sketch_for_fasta(fa_a, k=21, sketch_size=500)
    sk_rc = compute_minhash_sketch_for_fasta(fa_rc, k=21, sketch_size=500)
    sk_b = compute_minhash_sketch_for_fasta(fa_b, k=21, sketch_size=500)

    assert np.array_equal(sk_a, sk_rc)
    assert mash_distance_from_sketches(sk_a, sk_rc, k=21) == 0.0
    d_ab = mash_distance_from_sketches(sk_a, sk_b, k=21)
    assert 0.005 < d_ab < 0.06


def test_connected_clusters_and_zero_leakage_splits() -> None:
    # Build 10 clonal lineages (4 genomes each = 40 genomes) with mixed R/S labels
    rows = []
    sketches = []
    rng = np.random.default_rng(123)
    for g_idx in range(10):
        base_sketch = np.sort(rng.choice(np.arange(1, 100000, dtype=np.uint64), size=50, replace=False))
        for m_idx in range(4):
            gid = f"573.{g_idx * 10 + m_idx}"
            st = f"ST{100 + g_idx}" if not (g_idx == 0 and m_idx == 3) else "<missing>"
            rows.append(
                {
                    "representative_genome_id": gid,
                    "isolate_key": f"SAMN{g_idx}_{m_idx}",
                    "biosample_accession": f"SAMN{g_idx}_{m_idx}",
                    "mlst_st": st,
                    "antibiotic": "ciprofloxacin",
                    "y": 1 if (g_idx % 2 == 0) else 0,
                }
            )
            sketches.append(base_sketch)

    df = pd.DataFrame(rows)
    sk_mat = np.vstack(sketches)
    dist_mat = compute_pairwise_mash_matrix(sk_mat, k=21, min_shared_for_exact=10)
    seq_cl, lin_grps = build_average_linkage_clusters(
        dist_mat, df["mlst_st"].tolist(), distance_threshold=0.005, linkage_method="average", unite_shared_mlst=True
    )
    df["sequence_cluster_id"] = [f"SC_{c:04d}" for c in seq_cl]
    df["lineage_group_id"] = [f"LG_{g:04d}" for g in lin_grps]

    # Missing-MLST isolate (index 3) should unite with its sequence cluster (group 0)
    assert df.loc[3, "lineage_group_id"] == df.loc[0, "lineage_group_id"]
    assert df["lineage_group_id"].nunique() == 10

    splits = build_drug_splits(df, test_size_fraction=0.20, n_cv_splits=4, random_state=42)
    lg_split = splits[splits["split_scheme"] == "lineage_grouped"]
    audit_lg = audit_split_leakage(lg_split)
    assert audit_lg["zero_leakage_passed"] is True
    assert audit_lg["shared_lineage_group_id"] == 0
    assert audit_lg["shared_mlst_st"] == 0
    assert audit_lg["shared_biosample_accession"] == 0
    assert audit_lg["cv_fold_lineage_group_overlap"] == 0


def test_baseline_evaluation_and_metrics() -> None:
    rng = np.random.default_rng(42)
    X_tr = rng.normal(size=(80, 5))
    y_tr = (X_tr[:, 0] + 0.3 * rng.normal(size=80) > 0).astype(int)
    cv_tr = np.array([i % 4 for i in range(80)])

    X_te = rng.normal(size=(20, 5))
    y_te = (X_te[:, 0] + 0.3 * rng.normal(size=20) > 0).astype(int)

    res = evaluate_baselines_for_split(
        X_tr, y_tr, cv_tr, X_te, y_te, c_grid=[0.1, 1.0], class_weight_grid=[None, "balanced"]
    )
    assert res["dummy_most_frequent"]["auroc"] == 0.5
    assert res["dummy_most_frequent"]["mcc"] == 0.0
    assert res["logreg_l2"]["auroc"] > 0.75
    assert res["logreg_l2"]["mcc"] > 0.3
    assert 0.0 <= res["logreg_l2"]["brier_score"] <= 1.0

    m = compute_classification_metrics(np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1]), np.array([0.1, 0.6, 0.4, 0.9]))
    assert (m["tn"], m["fp"], m["fn"], m["tp"]) == (1, 1, 1, 1)
    assert m["balanced_accuracy"] == pytest.approx(0.5)
