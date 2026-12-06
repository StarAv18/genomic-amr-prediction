"""Milestone 3: Native Python Whole-Genome MinHash & MLST Lineage Clustering.

Computes deterministic canonical k=21 bottom-s MinHash sketches natively in
Python/NumPy across all 2,000 curated .fna.gz assemblies (with .npz caching),
computes pairwise Mash-equivalent distances via sparse hash indexing, runs
average-linkage hierarchical clustering (to prevent single-linkage chaining),
reconciles shared non-missing MLST sequence types via Union-Find, enforces the
<=25% giant-component guardrail, and exports genome_lineage_clusters.parquet.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import heapq
import json
import logging
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import csr_matrix
from scipy.spatial.distance import squareform
import yaml

from src.m0_feasibility_audit import compute_sha256
from src.m3_sketch_worker import compute_minhash_sketch_for_fasta, hash_canonical_kmers_in_sequence


class UnionFind:
    """Deterministic disjoint-set structure for connected-component clustering."""

    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]

    def components(self) -> list[int]:
        roots = [self.find(i) for i in range(len(self.parent))]
        unique_roots = sorted(set(roots))
        root_to_cid = {r: idx for idx, r in enumerate(unique_roots)}
        return [root_to_cid[r] for r in roots]


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M3 clustering, splits, and baselines."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def mash_distance_from_sketches(sketch_a: np.ndarray, sketch_b: np.ndarray, k: int = 21) -> float:
    """Compute Mash distance between two sorted bottom-s sketches."""
    if sketch_a.size == 0 or sketch_b.size == 0:
        return 1.0
    s = min(sketch_a.size, sketch_b.size)
    merged_gen = heapq.merge(sketch_a.tolist(), sketch_b.tolist())
    union_count = 0
    shared_count = 0
    prev = None
    in_prev_dup = False
    for val in merged_gen:
        if val == prev:
            if not in_prev_dup:
                shared_count += 1
                in_prev_dup = True
        else:
            if union_count >= s:
                break
            prev = val
            in_prev_dup = False
            union_count += 1

    if union_count == 0 or shared_count == 0:
        return 1.0
    jaccard = shared_count / float(union_count)
    if jaccard >= 1.0:
        return 0.0
    dist = -math.log((2.0 * jaccard) / (1.0 + jaccard)) / float(k)
    return max(0.0, min(1.0, dist))


def compute_pairwise_mash_matrix(
    sketches: np.ndarray,
    k: int = 21,
    min_shared_for_exact: int | None = None,
) -> np.ndarray:
    """Compute NxN symmetric Mash distance matrix via sparse hash intersection.

    Uses exact sketch-intersection count c = |S_i ∩ S_j| via sparse matrix
    multiplication (Jaccard = c / (2s - c)), taking <2s for N=2,000. Optionally
    refines pairs sharing >= min_shared_for_exact hashes with bottom-s merge.
    """
    n, s = sketches.shape
    flat_hashes = sketches.ravel()
    uniq_vals, inverse, counts = np.unique(flat_hashes, return_inverse=True, return_counts=True)
    keep_col = counts >= 2
    old_to_new = np.full(len(uniq_vals), -1, dtype=np.int32)
    old_to_new[keep_col] = np.arange(int(keep_col.sum()), dtype=np.int32)

    mapped = old_to_new[inverse]
    row_idx = np.repeat(np.arange(n, dtype=np.int32), s)
    mask = mapped >= 0

    mat = csr_matrix(
        (np.ones(int(mask.sum()), dtype=np.float32), (row_idx[mask], mapped[mask])),
        shape=(n, int(keep_col.sum())),
    )
    inter_dense = (mat @ mat.T).toarray()
    np.fill_diagonal(inter_dense, s)

    c = np.clip(inter_dense.astype(np.float64), 0.0, float(s))
    jac = np.where(c > 0, c / (2.0 * s - c), 0.0)
    ratio = np.where(jac > 0, (2.0 * jac) / (1.0 + jac), 1.0)
    dist_mat = np.where(jac > 0, np.clip(-np.log(ratio) / float(k), 0.0, 1.0), 1.0)
    np.fill_diagonal(dist_mat, 0.0)

    if min_shared_for_exact is not None:
        rows, cols = np.where(np.triu(inter_dense >= min_shared_for_exact, k=1))
        for i, j in zip(rows.tolist(), cols.tolist()):
            d = mash_distance_from_sketches(sketches[i], sketches[j], k=k)
            dist_mat[i, j] = d
            dist_mat[j, i] = d

    return dist_mat


def find_close_pairs_via_sparse_index(
    sketches: np.ndarray,
    k: int,
    max_distance: float,
) -> list[tuple[int, int, float]]:
    """Find all pairs (i < j) with Mash distance <= max_distance via sparse hash index."""
    dist_mat = compute_pairwise_mash_matrix(sketches, k=k, min_shared_for_exact=50)
    rows, cols = np.where(np.triu(dist_mat <= max_distance, k=1))
    return [(int(i), int(j), float(dist_mat[i, j])) for i, j in zip(rows.tolist(), cols.tolist())]


def build_average_linkage_clusters(
    dist_mat: np.ndarray,
    mlst_labels: list[str],
    distance_threshold: float,
    linkage_method: str = "average",
    unite_shared_mlst: bool = True,
) -> tuple[list[int], list[int]]:
    """Cluster genomes via hierarchical average-linkage on Mash distances and unite shared MLSTs."""
    n = dist_mat.shape[0]
    if n <= 1:
        return [0] * n, [0] * n

    condensed = squareform(dist_mat, checks=False)
    Z = linkage(condensed, method=linkage_method)
    raw_seq = fcluster(Z, t=distance_threshold, criterion="distance")
    # Renumber sequence clusters 0..K-1 deterministically by first occurrence
    seen_sc: dict[int, int] = {}
    seq_clusters: list[int] = []
    for cid in raw_seq.tolist():
        if cid not in seen_sc:
            seen_sc[cid] = len(seen_sc)
        seq_clusters.append(seen_sc[cid])

    uf = UnionFind(n)
    by_sc: dict[int, list[int]] = {}
    for idx, sc in enumerate(seq_clusters):
        by_sc.setdefault(sc, []).append(idx)
    for indices in by_sc.values():
        head = indices[0]
        for nxt in indices[1:]:
            uf.union(head, nxt)

    if unite_shared_mlst:
        by_mlst: dict[str, list[int]] = {}
        for idx, st in enumerate(mlst_labels):
            st_clean = str(st).strip()
            if st_clean and st_clean not in {"<missing>", "nan", "None"}:
                by_mlst.setdefault(st_clean, []).append(idx)
        for indices in by_mlst.values():
            head = indices[0]
            for nxt in indices[1:]:
                uf.union(head, nxt)

    lineage_groups = uf.components()
    return seq_clusters, lineage_groups


def build_connected_clusters(
    n_genomes: int,
    mlst_labels: list[str],
    close_pairs: list[tuple[int, int, float]],
    distance_threshold: float,
    unite_shared_mlst: bool = True,
) -> tuple[list[int], list[int]]:
    """Build pure connected-component sequence clusters and MLST-united lineage groups."""
    uf_seq = UnionFind(n_genomes)
    for i, j, d in close_pairs:
        if d <= distance_threshold:
            uf_seq.union(i, j)
    seq_clusters = uf_seq.components()

    uf_lin = UnionFind(n_genomes)
    for i, j, d in close_pairs:
        if d <= distance_threshold:
            uf_lin.union(i, j)

    if unite_shared_mlst:
        by_mlst: dict[str, list[int]] = {}
        for idx, st in enumerate(mlst_labels):
            st_clean = str(st).strip()
            if st_clean and st_clean not in {"<missing>", "nan", "None"}:
                by_mlst.setdefault(st_clean, []).append(idx)
        for indices in by_mlst.values():
            head = indices[0]
            for nxt in indices[1:]:
                uf_lin.union(head, nxt)

    return seq_clusters, uf_lin.components()


def run_lineage_clustering(config_path: str | Path) -> dict[str, Any]:
    """Run M3 MinHash sketching, average-linkage calibration, and MLST lineage grouping."""
    cfg = load_config(config_path)
    cl_cfg = cfg["clustering"]
    outputs = cfg["outputs"]

    log_path = Path(outputs["clustering_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("m3_lineage_clustering")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    genomes_df = pd.read_parquet(cfg["inputs"]["curated_genomes_parquet"]).reset_index(drop=True)
    k = int(cl_cfg["kmer_size"])
    s = int(cl_cfg["sketch_size"])
    workers = int(cl_cfg["workers"])
    linkage_method = str(cl_cfg.get("linkage_method", "average"))
    fasta_paths = genomes_df["fasta_path"].astype(str).tolist()
    genome_ids = genomes_df["genome_id"].astype(str).tolist()
    n = len(genomes_df)

    cache_path = Path(outputs.get("sketches_cache_npz", "data/interim/m3_minhash_sketches.npz"))
    sketches: np.ndarray | None = None
    if cache_path.exists():
        cached = np.load(cache_path, allow_pickle=False)
        if list(cached["genome_ids"]) == genome_ids and cached["sketches"].shape == (n, s):
            sketches = cached["sketches"]
            logger.info("Loaded cached MinHash sketches (%s) from %s", sketches.shape, cache_path)

    if sketches is None:
        logger.info("Computing canonical k=%d bottom-%d MinHash sketches across %d genomes (workers=%d)...", k, s, n, workers)
        sketches = np.zeros((n, s), dtype=np.uint64)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futs = {
                pool.submit(compute_minhash_sketch_for_fasta, fp, k, s): idx
                for idx, fp in enumerate(fasta_paths)
            }
            done = 0
            for fut in as_completed(futs):
                idx = futs[fut]
                sk = fut.result()
                if sk.size != s:
                    raise ValueError(f"Sketch for genome index {idx} has size {sk.size} != {s}")
                sketches[idx] = sk
                done += 1
                if done % 200 == 0 or done == n:
                    logger.info("MinHash sketch progress: %d/%d genomes", done, n)

        cache_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, genome_ids=np.array(genome_ids), sketches=sketches)
        logger.info("Saved MinHash sketches cache to %s", cache_path)

    logger.info("Computing %dx%d pairwise Mash distance matrix...", n, n)
    dist_mat = compute_pairwise_mash_matrix(sketches, k=k)

    mlst_labels = genomes_df["mlst_st"].fillna("<missing>").astype(str).tolist()
    unite_mlst = bool(cl_cfg.get("unite_shared_mlst", True))
    max_frac = float(cl_cfg["max_largest_cluster_fraction"])
    max_allowed_size = int(math.floor(max_frac * n))
    candidate_thresholds = sorted(float(t) for t in cl_cfg["candidate_thresholds"])

    st258_indices = [i for i, st in enumerate(mlst_labels) if st == "ST258"]
    st512_indices = [i for i, st in enumerate(mlst_labels) if st == "ST512"]
    sweep_results: list[dict[str, Any]] = []

    for thr in candidate_thresholds:
        seq_cl, lin_grps = build_average_linkage_clusters(
            dist_mat, mlst_labels, distance_threshold=thr, linkage_method=linkage_method, unite_shared_mlst=unite_mlst
        )
        seq_sizes = pd.Series(seq_cl).value_counts()
        lin_sizes = pd.Series(lin_grps).value_counts()
        st258_512_united = False
        if st258_indices and st512_indices:
            st258_512_united = bool(set(lin_grps[i] for i in st258_indices) & set(lin_grps[i] for i in st512_indices))
        sweep_results.append(
            {
                "threshold": thr,
                "linkage_method": linkage_method,
                "n_sequence_clusters": int(seq_sizes.shape[0]),
                "largest_sequence_cluster": int(seq_sizes.max()),
                "n_lineage_groups": int(lin_sizes.shape[0]),
                "largest_lineage_group": int(lin_sizes.max()),
                "largest_lineage_group_pct": round(100.0 * int(lin_sizes.max()) / n, 2),
                "passes_giant_component_guard": bool(int(lin_sizes.max()) <= max_allowed_size),
                "st258_st512_united": st258_512_united,
            }
        )

    chosen_thr = float(cl_cfg["mash_distance_threshold"])
    chosen_row = next((r for r in sweep_results if abs(r["threshold"] - chosen_thr) < 1e-9), None)
    if chosen_row is None or not chosen_row["passes_giant_component_guard"]:
        passing = [r for r in sweep_results if r["passes_giant_component_guard"]]
        if not passing:
            raise RuntimeError(f"All candidate thresholds exceeded giant-component cap {max_allowed_size}: {sweep_results}")
        cc258_ok = [r for r in passing if r["st258_st512_united"]]
        chosen_row = cc258_ok[-1] if cc258_ok else passing[-1]
        chosen_thr = float(chosen_row["threshold"])

    seq_cl, lin_grps = build_average_linkage_clusters(
        dist_mat, mlst_labels, distance_threshold=chosen_thr, linkage_method=linkage_method, unite_shared_mlst=unite_mlst
    )
    out_df = genomes_df[["genome_id", "isolate_key", "biosample_accession", "mlst", "mlst_st"]].copy()
    out_df["sequence_cluster_id"] = [f"SC_{cid:04d}" for cid in seq_cl]
    out_df["lineage_group_id"] = [f"LG_{gid:04d}" for gid in lin_grps]

    missing_mask = out_df["mlst_st"].isin(["<missing>", ""]) | out_df["mlst_st"].isna()
    lin_sizes = out_df["lineage_group_id"].value_counts()
    missing_joined_existing = int(out_df.loc[missing_mask, "lineage_group_id"].map(lin_sizes).gt(1).sum())

    out_path = Path(outputs["lineage_clusters_parquet"])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_parquet(out_path, index=False)

    summary = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_genomes": n,
        "kmer_size": k,
        "sketch_size": s,
        "linkage_method": linkage_method,
        "chosen_mash_threshold": chosen_thr,
        "max_allowed_cluster_size": max_allowed_size,
        "n_sequence_clusters": int(out_df["sequence_cluster_id"].nunique()),
        "n_lineage_groups": int(out_df["lineage_group_id"].nunique()),
        "largest_sequence_cluster_size": int(out_df["sequence_cluster_id"].value_counts().max()),
        "largest_lineage_group_size": int(lin_sizes.max()),
        "largest_lineage_group_pct": round(100.0 * int(lin_sizes.max()) / n, 2),
        "singleton_lineage_groups": int((lin_sizes == 1).sum()),
        "missing_mlst_genomes_total": int(missing_mask.sum()),
        "missing_mlst_assigned_to_multigenome_lineage": missing_joined_existing,
        "top_10_lineage_groups": {str(k_id): int(v) for k_id, v in lin_sizes.head(10).items()},
        "threshold_calibration_sweep": sweep_results,
        "lineage_clusters_sha256": compute_sha256(out_path),
    }

    summary_path = Path(outputs["clustering_summary_json"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    logger.info(
        "Lineage clustering complete (method=%s, thr=%.4f): %s",
        linkage_method,
        chosen_thr,
        json.dumps(
            {
                "n_sequence_clusters": summary["n_sequence_clusters"],
                "n_lineage_groups": summary["n_lineage_groups"],
                "largest_lineage_group_size": summary["largest_lineage_group_size"],
                "largest_lineage_group_pct": summary["largest_lineage_group_pct"],
            }
        ),
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Cluster genomes natively using k=21 MinHash + MLST.")
    parser.add_argument("--config", default="configs/m3_splits_baselines.yaml", help="Path to M3 YAML config.")
    args = parser.parse_args()
    summary = run_lineage_clustering(args.config)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
