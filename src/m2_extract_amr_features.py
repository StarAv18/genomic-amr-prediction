"""Milestone 2: Extract CARD AMR Gene & Verified Point-Mutation Features.

Runs native Windows NCBI blastn across all curated .fna.gz assemblies against the
pinned CARD protein_homolog_model (acquired genes) and protein_variant_model
(chromosomal mutation targets) databases. Enforces predeclared identity/coverage
thresholds, resolves overlapping contig hits, verifies exact resistance-conferring
amino-acid substitutions against CARD snps.txt, and exports an isolate-aligned
feature matrix (data/processed/features_amr_genes.parquet).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import gzip
import json
import logging
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any

from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd
import yaml

from src.m0_feasibility_audit import compute_sha256


BLAST_OUTFMT = (
    "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qseq sseq"
)
BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qseq",
    "sseq",
]
SNP_PATTERN = re.compile(r"^([A-Z*])([0-9]+)([A-Z*])$")


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M2 feature engineering."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def sanitize_feature_token(text: str) -> str:
    """Convert ARO or gene symbol text into a clean column-safe token."""
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", str(text).strip())
    return cleaned.strip("_") or "unknown"


def parse_blast_tabular(tsv_text: str) -> pd.DataFrame:
    """Parse BLAST tabular output (with qseq/sseq) into a typed DataFrame."""
    lines = [ln for ln in tsv_text.splitlines() if ln.strip()]
    if not lines:
        return pd.DataFrame(columns=BLAST_COLUMNS + ["subject_coverage_pct", "genome_id", "contig_id"])

    rows: list[list[str]] = [ln.split("\t") for ln in lines]
    df = pd.DataFrame(rows, columns=BLAST_COLUMNS)
    for col in ["pident", "evalue", "bitscore"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    for col in ["length", "qlen", "slen", "qstart", "qend", "sstart", "send"]:
        df[col] = pd.to_numeric(df[col], errors="coerce").astype("int64")

    df["subject_coverage_pct"] = (100.0 * df["length"] / df["slen"].clip(lower=1)).round(3)
    split_ids = df["qseqid"].astype(str).str.split("||", n=1, expand=True, regex=False)
    df["genome_id"] = split_ids[0]
    df["contig_id"] = split_ids[1] if split_ids.shape[1] > 1 else df["qseqid"]
    return df


def filter_and_dedup_blast_hits(
    hits_df: pd.DataFrame,
    min_pident: float,
    min_subject_coverage_pct: float,
    max_evalue: float,
    min_bitscore: float,
    overlap_threshold: float = 0.50,
) -> pd.DataFrame:
    """Filter BLAST hits on identity/coverage/evalue/bitscore and resolve overlapping loci."""
    if hits_df.empty:
        return hits_df.copy()

    mask = (
        (hits_df["pident"] >= float(min_pident))
        & (hits_df["subject_coverage_pct"] >= float(min_subject_coverage_pct))
        & (hits_df["evalue"] <= float(max_evalue))
        & (hits_df["bitscore"] >= float(min_bitscore))
    )
    filtered = hits_df.loc[mask].copy()
    if filtered.empty:
        return filtered

    filtered["_q_lo"] = filtered[["qstart", "qend"]].min(axis=1)
    filtered["_q_hi"] = filtered[["qstart", "qend"]].max(axis=1)
    filtered = filtered.sort_values(
        by=["genome_id", "contig_id", "bitscore", "pident", "length", "sseqid"],
        ascending=[True, True, False, False, False, True],
    )

    kept_indices: list[Any] = []
    for (_, _), grp in filtered.groupby(["genome_id", "contig_id"], sort=False):
        accepted: list[tuple[int, int]] = []
        for idx, row in grp.iterrows():
            lo = int(row["_q_lo"])
            hi = int(row["_q_hi"])
            span = max(hi - lo + 1, 1)
            overlaps = False
            for a_lo, a_hi in accepted:
                inter = min(hi, a_hi) - max(lo, a_lo) + 1
                if inter > 0:
                    min_span = max(min(span, a_hi - a_lo + 1), 1)
                    if (inter / min_span) >= overlap_threshold:
                        overlaps = True
                        break
            if not overlaps:
                accepted.append((lo, hi))
                kept_indices.append(idx)

    dedup = filtered.loc[kept_indices].drop(columns=["_q_lo", "_q_hi"]).reset_index(drop=True)
    return dedup


def load_single_resistance_snps(snps_path: Path) -> dict[str, list[tuple[str, str, int, str]]]:
    """Parse CARD snps.txt into {aro_accession: [(mutation_str, ref_aa, pos, mut_aa), ...]}."""
    df = pd.read_csv(snps_path, sep="\t", dtype=str).fillna("")
    sub = df[
        (df["Model Type"].str.strip().str.lower() == "protein variant model")
        & (df["Parameter Type"].str.strip().str.lower() == "single resistance variant")
    ]
    out: dict[str, list[tuple[str, str, int, str]]] = {}
    for _, row in sub.iterrows():
        acc_raw = str(row["Accession"]).strip()
        aro = acc_raw if acc_raw.startswith("ARO:") else f"ARO:{acc_raw}"
        mut = str(row["Mutations"]).strip()
        m = SNP_PATTERN.match(mut)
        if not m:
            continue
        ref_aa, pos_str, mut_aa = m.group(1), m.group(2), m.group(3)
        out.setdefault(aro, []).append((mut, ref_aa, int(pos_str), mut_aa))
    for aro in out:
        out[aro] = sorted(set(out[aro]), key=lambda x: (x[2], x[0]))
    return out


def verify_variant_snps_in_alignment(
    sstart: int,
    send: int,
    qseq: str,
    sseq: str,
    candidate_snps: list[tuple[str, str, int, str]],
) -> list[dict[str, Any]]:
    """Verify exact codon-level resistance mutations from a BLAST nucleotide alignment.

    Normalizes minus-strand subject alignments back to 5'->3' coding orientation,
    maps 1-based reference coding coordinates to aligned query nucleotides, and
    requires both reference amino-acid verification and mutant amino-acid match.
    """
    if not candidate_snps or not qseq or not sseq or len(qseq) != len(sseq):
        return []

    if sstart > send:
        q_oriented = str(Seq(qseq).reverse_complement()).upper()
        s_oriented = str(Seq(sseq).reverse_complement()).upper()
        s_pos = int(send)
    else:
        q_oriented = qseq.upper()
        s_oriented = sseq.upper()
        s_pos = int(sstart)

    ref_nt_map: dict[int, str] = {}
    qry_nt_map: dict[int, str] = {}
    for s_ch, q_ch in zip(s_oriented, q_oriented):
        if s_ch != "-":
            ref_nt_map[s_pos] = s_ch
            qry_nt_map[s_pos] = q_ch
            s_pos += 1

    verified: list[dict[str, Any]] = []
    valid_bases = {"A", "C", "G", "T"}
    for mut_str, expected_ref_aa, aa_pos, expected_mut_aa in candidate_snps:
        nt_start = 3 * (aa_pos - 1) + 1
        coords = (nt_start, nt_start + 1, nt_start + 2)
        if not all(c in ref_nt_map for c in coords):
            continue
        ref_codon = "".join(ref_nt_map[c] for c in coords)
        qry_codon = "".join(qry_nt_map[c] for c in coords)
        if not (set(ref_codon) <= valid_bases and set(qry_codon) <= valid_bases):
            continue

        ref_aa = str(Seq(ref_codon).translate(table=11))
        qry_aa = str(Seq(qry_codon).translate(table=11))
        # Bacterial start codon (pos==1) can use GTG/TTG/ATT translated as M
        ref_ok = (ref_aa == expected_ref_aa) or (aa_pos == 1 and expected_ref_aa == "M" and ref_codon in {"ATG", "GTG", "TTG"})
        if ref_ok and qry_aa == expected_mut_aa:
            verified.append(
                {
                    "mutation": mut_str,
                    "aa_pos": aa_pos,
                    "expected_ref_aa": expected_ref_aa,
                    "observed_ref_aa": ref_aa,
                    "observed_query_aa": qry_aa,
                    "query_codon": qry_codon,
                }
            )
    return verified


def _run_blastn_batch(
    batch_items: list[tuple[str, str]],
    blastn_exe: str,
    db_prefix: str,
    perc_identity: float,
    evalue: float,
    max_target_seqs: int,
    threads: int,
) -> str:
    """Write a temporary multi-genome FASTA batch and run blastn returning stdout."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fna", delete=False, encoding="utf-8") as tmp:
        tmp_path = Path(tmp.name)
        for gid, fasta_path in batch_items:
            p = Path(fasta_path)
            opener = gzip.open if p.name.endswith(".gz") else open
            with opener(p, "rt", encoding="utf-8") as handle:
                for rec in SeqIO.parse(handle, "fasta"):
                    tmp.write(f">{gid}||{rec.id}\n{str(rec.seq)}\n")

    try:
        cmd = [
            str(Path(blastn_exe).resolve()),
            "-query",
            str(tmp_path.resolve()),
            "-db",
            str(Path(db_prefix).resolve()),
            "-outfmt",
            BLAST_OUTFMT,
            "-perc_identity",
            str(perc_identity),
            "-evalue",
            str(evalue),
            "-max_target_seqs",
            str(max_target_seqs),
            "-num_threads",
            str(threads),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"blastn failed (rc={proc.returncode}): stderr={proc.stderr!r}"
            )
        return proc.stdout
    finally:
        tmp_path.unlink(missing_ok=True)


def build_amr_matrix_and_save(
    genomes_df: pd.DataFrame,
    homolog_hits: pd.DataFrame,
    variant_snps_df: pd.DataFrame,
    min_prev: int,
    out_path: Path,
    logger: logging.Logger,
) -> dict[str, Any]:
    """Build 1-to-1 aligned binary AMR gene/SNP matrix and save to parquet."""
    base_index = genomes_df[["genome_id", "isolate_key"]].copy()
    base_index["genome_id"] = base_index["genome_id"].astype(str)

    pair_frames: list[pd.DataFrame] = []
    if not homolog_hits.empty:
        pair_frames.append(homolog_hits[["genome_id", "feature_name"]].drop_duplicates())
    if not variant_snps_df.empty:
        pair_frames.append(variant_snps_df[["genome_id", "feature_name"]].drop_duplicates())

    if pair_frames:
        all_pairs = pd.concat(pair_frames, ignore_index=True).drop_duplicates()
        all_pairs["present"] = 1
        piv = all_pairs.pivot(index="genome_id", columns="feature_name", values="present").fillna(0)
        piv = piv.reindex(base_index["genome_id"].tolist(), fill_value=0).astype("uint8")
    else:
        piv = pd.DataFrame(index=base_index["genome_id"].tolist())

    pre_filter_cols = int(piv.shape[1])
    if pre_filter_cols > 0 and min_prev > 1:
        keep_cols = [c for c in piv.columns if int(piv[c].sum()) >= min_prev]
        piv = piv[sorted(keep_cols)]

    features_df = pd.concat([base_index.reset_index(drop=True), piv.reset_index(drop=True)], axis=1)
    assert len(features_df) == len(genomes_df), "Row count mismatch with curated_genomes_qc"
    assert features_df["genome_id"].tolist() == genomes_df["genome_id"].astype(str).tolist(), "Index alignment mismatch"
    assert not features_df.isna().any().any(), "NaN values found in AMR feature matrix"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    features_df.to_parquet(out_path, index=False)

    feature_cols = [c for c in features_df.columns if c not in {"genome_id", "isolate_key"}]
    n_homolog_cols = sum(1 for c in feature_cols if c.startswith("homolog__"))
    n_variant_cols = sum(1 for c in feature_cols if c.startswith("variant__"))
    sparsity = (
        1.0 - float(features_df[feature_cols].to_numpy().sum()) / (len(features_df) * len(feature_cols))
        if feature_cols
        else 1.0
    )

    summary = {
        "n_genomes": int(len(features_df)),
        "pre_prevalence_filter_features": pre_filter_cols,
        "final_features": int(len(feature_cols)),
        "homolog_features": n_homolog_cols,
        "verified_variant_snp_features": n_variant_cols,
        "matrix_sparsity_pct": round(100.0 * sparsity, 2),
        "mean_active_features_per_genome": round(float(features_df[feature_cols].sum(axis=1).mean()), 2) if feature_cols else 0.0,
        "features_amr_sha256": compute_sha256(out_path),
    }
    logger.info("AMR feature extraction complete: %s", json.dumps(summary))
    return summary


def rebuild_amr_features_from_cached_audits(config_path: str | Path) -> dict[str, Any]:
    """Repair genome_id/contig_id from saved BLAST audit parquets and rebuild matrix."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    log_path = Path(outputs["amr_extract_log_path"])
    logger = logging.getLogger("m2_extract_amr_features")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="a", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    genomes_df = pd.read_parquet(cfg["inputs"]["curated_genomes_parquet"])
    hits_path = Path(outputs["amr_hits_audit_parquet"])
    variant_path = Path(outputs["variant_snps_audit_parquet"])
    homolog_hits = pd.read_parquet(hits_path)
    variant_snps_df = pd.read_parquet(variant_path)

    if not homolog_hits.empty and "qseqid" in homolog_hits.columns:
        sp = homolog_hits["qseqid"].astype(str).str.split("||", n=1, expand=True, regex=False)
        homolog_hits["genome_id"] = sp[0]
        if sp.shape[1] > 1:
            homolog_hits["contig_id"] = sp[1]
        homolog_hits.to_parquet(hits_path, index=False)

    if not variant_snps_df.empty and variant_snps_df["genome_id"].astype(str).eq("").any():
        sp_v = variant_snps_df["contig_id"].astype(str).str.split("||", n=1, expand=True, regex=False)
        variant_snps_df["genome_id"] = sp_v[0]
        if sp_v.shape[1] > 1:
            variant_snps_df["contig_id"] = sp_v[1]
        variant_snps_df.to_parquet(variant_path, index=False)

    min_prev = int(cfg["amr_alignment_filter"].get("min_feature_prevalence_count", 1))
    return build_amr_matrix_and_save(
        genomes_df=genomes_df,
        homolog_hits=homolog_hits,
        variant_snps_df=variant_snps_df,
        min_prev=min_prev,
        out_path=Path(outputs["features_amr_genes_parquet"]),
        logger=logger,
    )


def extract_amr_features(config_path: str | Path) -> dict[str, Any]:
    """Run CARD BLAST alignment across all curated genomes and export feature matrix."""
    cfg = load_config(config_path)
    outputs = cfg["outputs"]
    log_path = Path(outputs["amr_extract_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m2_extract_amr_features")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    with Path(outputs["setup_manifest_json"]).open("r", encoding="utf-8") as handle:
        setup_manifest = json.load(handle)

    genomes_df = pd.read_parquet(cfg["inputs"]["curated_genomes_parquet"])
    aro_meta = pd.read_parquet(outputs["card_aro_metadata_parquet"])
    blastn_exe = setup_manifest["blast"]["blastn_exe"]
    homolog_db = setup_manifest["card"]["homolog_db_prefix"]
    variant_db = setup_manifest["card"]["variant_db_prefix"]
    snps_path = Path(setup_manifest["card"]["extract_dir"]) / cfg["card"]["snps_file_name"]

    blast_cfg = cfg["blast"]
    filt_cfg = cfg["amr_alignment_filter"]
    batch_size = int(blast_cfg["genomes_per_batch"])
    batch_workers = int(blast_cfg["batch_workers"])
    threads_per_worker = int(blast_cfg["threads_per_worker"])

    genome_pairs = list(
        zip(genomes_df["genome_id"].astype(str).tolist(), genomes_df["fasta_path"].astype(str).tolist())
    )
    batches = [genome_pairs[i : i + batch_size] for i in range(0, len(genome_pairs), batch_size)]
    logger.info(
        "Running blastn across %d genomes in %d batches (workers=%d, threads/worker=%d)...",
        len(genome_pairs),
        len(batches),
        batch_workers,
        threads_per_worker,
    )

    # 1. Acquired AMR genes (protein_homolog_model)
    homolog_frames: list[pd.DataFrame] = []
    if filt_cfg.get("include_homolog_model", True):
        with ThreadPoolExecutor(max_workers=batch_workers) as pool:
            futs = {
                pool.submit(
                    _run_blastn_batch,
                    b,
                    blastn_exe,
                    homolog_db,
                    float(filt_cfg["min_pident"]),
                    float(filt_cfg["max_evalue"]),
                    25,
                    threads_per_worker,
                ): idx
                for idx, b in enumerate(batches)
            }
            done = 0
            for fut in as_completed(futs):
                tsv = fut.result()
                parsed = parse_blast_tabular(tsv)
                dedup = filter_and_dedup_blast_hits(
                    parsed,
                    min_pident=float(filt_cfg["min_pident"]),
                    min_subject_coverage_pct=float(filt_cfg["min_subject_coverage_pct"]),
                    max_evalue=float(filt_cfg["max_evalue"]),
                    min_bitscore=float(filt_cfg["min_bitscore"]),
                    overlap_threshold=float(filt_cfg["overlap_jaccard_threshold"]),
                )
                if not dedup.empty:
                    homolog_frames.append(dedup.drop(columns=["qseq", "sseq"]))
                done += 1
                if done % 5 == 0 or done == len(batches):
                    logger.info("Homolog BLAST batches completed: %d/%d", done, len(batches))

    homolog_hits = pd.concat(homolog_frames, ignore_index=True) if homolog_frames else pd.DataFrame()
    logger.info("Filtered non-overlapping homolog hits: %d", len(homolog_hits))

    # Map sseqid -> ARO metadata
    sseq_meta = aro_meta.drop_duplicates(subset=["sseqid"]).set_index("sseqid")
    if not homolog_hits.empty:
        homolog_hits["aro_accession"] = homolog_hits["sseqid"].map(sseq_meta["aro_accession"]).fillna("")
        homolog_hits["card_short_name"] = homolog_hits["sseqid"].map(sseq_meta["card_short_name"]).fillna("")
        homolog_hits["aro_name"] = homolog_hits["sseqid"].map(sseq_meta["aro_name"]).fillna("")
        homolog_hits["amr_gene_family"] = homolog_hits["sseqid"].map(sseq_meta["amr_gene_family"]).fillna("")
        homolog_hits["drug_class"] = homolog_hits["sseqid"].map(sseq_meta["drug_class"]).fillna("")
        homolog_hits["feature_name"] = [
            f"homolog__{sanitize_feature_token(aro)}__{sanitize_feature_token(short or name)}"
            for aro, short, name in zip(
                homolog_hits["aro_accession"], homolog_hits["card_short_name"], homolog_hits["aro_name"]
            )
        ]

    hits_audit_path = Path(outputs["amr_hits_audit_parquet"])
    hits_audit_path.parent.mkdir(parents=True, exist_ok=True)
    homolog_hits.to_parquet(hits_audit_path, index=False)

    # 2. Resistance-conferring SNPs (protein_variant_model + snps.txt verification)
    variant_snps_rows: list[dict[str, Any]] = []
    if filt_cfg.get("include_verified_variant_snps", True):
        snps_by_aro = load_single_resistance_snps(snps_path)
        logger.info("Running variant-model BLAST & codon SNP verification across %d batches...", len(batches))
        with ThreadPoolExecutor(max_workers=batch_workers) as pool:
            futs = {
                pool.submit(
                    _run_blastn_batch,
                    b,
                    blastn_exe,
                    variant_db,
                    85.0,  # Cross-species Enterobacterales housekeeping threshold; exact codon verified below
                    float(filt_cfg["max_evalue"]),
                    10,
                    threads_per_worker,
                ): idx
                for idx, b in enumerate(batches)
            }
            for fut in as_completed(futs):
                tsv = fut.result()
                parsed = parse_blast_tabular(tsv)
                dedup = filter_and_dedup_blast_hits(
                    parsed,
                    min_pident=85.0,
                    min_subject_coverage_pct=float(filt_cfg["min_subject_coverage_pct"]),
                    max_evalue=float(filt_cfg["max_evalue"]),
                    min_bitscore=float(filt_cfg["min_bitscore"]),
                    overlap_threshold=float(filt_cfg["overlap_jaccard_threshold"]),
                )
                for _, row in dedup.iterrows():
                    aro = str(sseq_meta.loc[row["sseqid"], "aro_accession"]) if row["sseqid"] in sseq_meta.index else ""
                    short = str(sseq_meta.loc[row["sseqid"], "card_short_name"]) if row["sseqid"] in sseq_meta.index else ""
                    cand_snps = snps_by_aro.get(aro, [])
                    if not cand_snps:
                        continue
                    verified = verify_variant_snps_in_alignment(
                        int(row["sstart"]),
                        int(row["send"]),
                        str(row["qseq"]),
                        str(row["sseq"]),
                        cand_snps,
                    )
                    for v in verified:
                        feat = f"variant__{sanitize_feature_token(aro)}__{sanitize_feature_token(short)}__{v['mutation']}"
                        variant_snps_rows.append(
                            {
                                "genome_id": row["genome_id"],
                                "contig_id": row["contig_id"],
                                "sseqid": row["sseqid"],
                                "aro_accession": aro,
                                "card_short_name": short,
                                "pident": float(row["pident"]),
                                "subject_coverage_pct": float(row["subject_coverage_pct"]),
                                **v,
                                "feature_name": feat,
                            }
                        )

    variant_snps_df = pd.DataFrame(variant_snps_rows)
    variant_audit_path = Path(outputs["variant_snps_audit_parquet"])
    variant_audit_path.parent.mkdir(parents=True, exist_ok=True)
    variant_snps_df.to_parquet(variant_audit_path, index=False)
    logger.info("Verified resistance-conferring SNP calls: %d", len(variant_snps_df))

    min_prev = int(filt_cfg.get("min_feature_prevalence_count", 1))
    return build_amr_matrix_and_save(
        genomes_df=genomes_df,
        homolog_hits=homolog_hits,
        variant_snps_df=variant_snps_df,
        min_prev=min_prev,
        out_path=Path(outputs["features_amr_genes_parquet"]),
        logger=logger,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract CARD AMR gene & SNP features via Windows BLAST+.")
    parser.add_argument("--config", default="configs/m2_features.yaml", help="Path to M2 YAML config.")
    parser.add_argument(
        "--from-cached-audits",
        action="store_true",
        help="Rebuild features_amr_genes.parquet from existing m2_card_blast_hits_filtered.parquet and m2_card_variant_snps_audit.parquet.",
    )
    args = parser.parse_args()
    summary = (
        rebuild_amr_features_from_cached_audits(args.config)
        if args.from_cached_audits
        else extract_amr_features(args.config)
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
