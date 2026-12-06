"""Unit tests for Milestone 1 phenotype curation, metadata QC, and Biopython sequence QC."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from src.m1_curate_phenotypes import (
    apply_genome_metadata_qc,
    audit_other_or_missing_phenotypes,
    extract_mlst_st,
    normalize_testing_standard,
    normalize_typing_method,
    resolve_isolate_phenotypes,
)
from src.m1_fetch_assemblies import (
    compute_n50,
    download_and_qc_one_genome,
    evaluate_sequence_qc,
    inspect_fasta_with_biopython,
    stratified_subsample_genomes,
)


PHENOTYPE_MAP = {
    "resistant": "R",
    "susceptible": "S",
    "intermediate": "I",
    "nonsusceptible": "I",
}


def test_normalize_testing_standard_and_mlst_st() -> None:
    stds = pd.Series(["clsi", "CLSI", "eucast", "EUCAST,CLSI", None, ""])
    assert list(normalize_testing_standard(stds)) == [
        "CLSI",
        "CLSI",
        "EUCAST",
        "CLSI+EUCAST",
        "<missing>",
        "<missing>",
    ]

    methods = pd.Series(["Vitek 2 Compact", "VITEK2", "broth_microplate_dilution", None])
    assert list(normalize_typing_method(methods)) == [
        "VITEK 2",
        "VITEK 2",
        "Broth dilution",
        "<missing>",
    ]

    mlsts = pd.Series(["MLST.klebsiella.258", "MLST.klebsiella.307", None, ""])
    assert list(extract_mlst_st(mlsts)) == ["ST258", "ST307", "<missing>", "<missing>"]


def test_audit_other_or_missing_preserves_mic_without_inference() -> None:
    measured = pd.DataFrame(
        [
            {
                "genome_id": "573.1",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Resistant",
                "measurement": "16",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
            {
                "genome_id": "573.2",
                "antibiotic": "meropenem",
                "resistant_phenotype": None,
                "measurement": "0.25",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "Broth dilution",
            },
            {
                "genome_id": "573.3",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "",
                "measurement": None,
                "testing_standard": None,
                "laboratory_typing_method": "",
            },
        ]
    )
    other_df, summary = audit_other_or_missing_phenotypes(measured, PHENOTYPE_MAP)
    assert summary["total_other_or_missing_records"] == 2
    assert summary["with_mic_measurement"] == 1
    assert summary["with_mic_and_testing_standard"] == 1
    assert summary["without_mic_measurement"] == 1
    assert summary["raw_value_breakdown"] == {"<NaN/None>": 1, "<empty_string>": 1}
    assert set(other_df["genome_id"]) == {"573.2", "573.3"}


def test_apply_genome_metadata_qc_filters_deprecated_and_bad_checkm() -> None:
    genomes = pd.DataFrame(
        [
            {
                "genome_id": "573.1",
                "genome_status": "WGS",
                "checkm_completeness": 99.5,
                "checkm_contamination": 0.2,
                "contigs": 80,
                "genome_length": 5500000,
                "mlst": "MLST.klebsiella.258",
            },
            {
                "genome_id": "573.2",
                "genome_status": "Deprecated",
                "checkm_completeness": 100.0,
                "checkm_contamination": 0.0,
                "contigs": 50,
                "genome_length": 5500000,
                "mlst": "MLST.klebsiella.258",
            },
            {
                "genome_id": "573.3",
                "genome_status": "WGS",
                "checkm_completeness": 92.0,
                "checkm_contamination": 7.5,
                "contigs": 620,
                "genome_length": 5500000,
                "mlst": None,
            },
        ]
    )
    qc_cfg = {
        "exclude_genome_statuses": ["Deprecated"],
        "min_checkm_completeness": 95.0,
        "max_checkm_contamination": 5.0,
        "max_contigs": 500,
        "min_genome_length": 4500000,
        "max_genome_length": 6800000,
    }
    passed, failed, summary = apply_genome_metadata_qc(genomes, qc_cfg)
    assert summary["passed_genomes"] == 1
    assert summary["failed_genomes"] == 2
    assert list(passed["genome_id"]) == ["573.1"]
    assert list(passed["mlst_st"]) == ["ST258"]
    assert summary["individual_failure_flags"]["excluded_status_deprecated"] == 1
    assert summary["individual_failure_flags"]["contigs_above_threshold"] == 1


def test_resolve_isolate_phenotypes_deterministic_dedup_intermediate_conflict() -> None:
    qc_genomes = pd.DataFrame(
        [
            {
                "genome_id": "573.10",
                "biosample_accession": "SAMN010",
                "bioproject_accession": "PRJ1",
                "assembly_accession": "GCA_1",
                "strain": "K1",
                "mlst": "MLST.klebsiella.258",
                "mlst_st": "ST258",
                "genome_status": "WGS",
                "checkm_completeness": 99.0,
                "checkm_contamination": 0.5,
                "contigs": 120,
                "isolation_country": "USA",
                "collection_year": 2020,
            },
            {
                "genome_id": "573.11",
                "biosample_accession": "SAMN010",
                "bioproject_accession": "PRJ1",
                "assembly_accession": "GCA_2",
                "strain": "K1",
                "mlst": "MLST.klebsiella.258",
                "mlst_st": "ST258",
                "genome_status": "Complete",
                "checkm_completeness": 100.0,
                "checkm_contamination": 0.0,
                "contigs": 5,
                "isolation_country": "USA",
                "collection_year": 2020,
            },
            {
                "genome_id": "573.20",
                "biosample_accession": "SAMN020",
                "bioproject_accession": "PRJ1",
                "assembly_accession": "",
                "strain": "K2",
                "mlst": "MLST.klebsiella.307",
                "mlst_st": "ST307",
                "genome_status": "WGS",
                "checkm_completeness": 99.8,
                "checkm_contamination": 0.1,
                "contigs": 70,
                "isolation_country": "UK",
                "collection_year": 2021,
            },
        ]
    )

    amr_valid = pd.DataFrame(
        [
            {
                "id": "1",
                "genome_id": "573.10",
                "antibiotic": "ciprofloxacin",
                "phenotype_norm": "R",
                "measurement": "4",
                "measurement_sign": ">=",
                "measurement_unit": "mg/L",
                "testing_standard": "clsi",
                "laboratory_typing_method": "MIC",
            },
            {
                "id": "2",
                "genome_id": "573.11",
                "antibiotic": "ciprofloxacin",
                "phenotype_norm": "R",
                "measurement": None,
                "measurement_sign": None,
                "measurement_unit": None,
                "testing_standard": "CLSI",
                "laboratory_typing_method": "Broth dilution",
            },
            {
                "id": "3",
                "genome_id": "573.20",
                "antibiotic": "meropenem",
                "phenotype_norm": "R",
                "measurement": "8",
                "measurement_sign": "=",
                "measurement_unit": "mg/L",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
            {
                "id": "4",
                "genome_id": "573.20",
                "antibiotic": "meropenem",
                "phenotype_norm": "S",
                "measurement": "0.5",
                "measurement_sign": "=",
                "measurement_unit": "mg/L",
                "testing_standard": "EUCAST",
                "laboratory_typing_method": "Disk diffusion",
            },
            {
                "id": "5",
                "genome_id": "573.20",
                "antibiotic": "gentamicin",
                "phenotype_norm": "I",
                "measurement": "8",
                "measurement_sign": "=",
                "measurement_unit": "mg/L",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
        ]
    )

    binary_df, inter_df, conflict_df, sel_genomes_df, summary = resolve_isolate_phenotypes(amr_valid, qc_genomes)

    assert len(binary_df) == 1
    assert binary_df.iloc[0]["representative_genome_id"] == "573.11"  # Complete beats WGS
    assert binary_df.iloc[0]["y"] == 1
    assert binary_df.iloc[0]["n_source_records"] == 2
    assert binary_df.iloc[0]["testing_standard_std"] == "CLSI"
    assert len(inter_df) == 1
    assert inter_df.iloc[0]["antibiotic"] == "gentamicin"
    assert len(conflict_df) == 1
    assert conflict_df.iloc[0]["observed_phenotypes"] == "R,S"
    assert set(sel_genomes_df["genome_id"]) == {"573.11", "573.20"}
    assert summary["duplicate_genomes_collapsed_by_biosample"] == 1


def test_biopython_fasta_qc_metrics_and_corrupt_file(tmp_path: Path) -> None:
    assert compute_n50([100, 300, 200]) == 300  # total=600, half=300: 300>=300 -> 300
    assert compute_n50([400, 300, 200, 100]) == 300  # total=1000, half=500: 400+300=700>=500 -> 300

    fasta_gz = tmp_path / "573.999.fna.gz"
    seq1 = "G" * 57 + "A" * 43  # 100 bp, 57% GC
    seq2 = "C" * 57 + "T" * 33 + "N" * 10  # 100 bp, 10 N
    fasta_text = f">contig1\n{seq1}\n>contig2\n{seq2}\n"
    with gzip.open(fasta_gz, "wt", encoding="utf-8") as handle:
        handle.write(fasta_text)

    metrics = inspect_fasta_with_biopython(fasta_gz)
    assert metrics["parse_ok"] is True
    assert metrics["seq_contig_count"] == 2
    assert metrics["seq_total_length"] == 200
    assert metrics["seq_n50"] == 100
    assert metrics["seq_gc_pct"] == pytest.approx(57.0, abs=0.01)
    assert metrics["seq_ambiguous_n_frac"] == pytest.approx(0.05, abs=1e-6)

    seq_qc_cfg = {
        "min_contigs": 1,
        "max_contigs": 500,
        "min_genome_length": 100,
        "max_genome_length": 1000,
        "min_n50": 50,
        "max_ambiguous_n_frac": 0.02,
        "min_gc_pct": 54.0,
        "max_gc_pct": 60.0,
    }
    status, reasons = evaluate_sequence_qc(metrics, seq_qc_cfg)
    assert status == "FAIL"
    assert "high_n_frac" in reasons

    bad_path = tmp_path / "corrupt.fna.gz"
    bad_path.write_bytes(b"not-gzip-data")
    bad_metrics = inspect_fasta_with_biopython(bad_path)
    assert bad_metrics["parse_ok"] is False


def test_download_and_qc_one_genome_with_mock_fetcher(tmp_path: Path) -> None:
    fake_fasta = (">c1\n" + ("GCAT" * 150) + "\n").encode("utf-8")

    def mock_fetch(gid: str, base: str, timeout: int, retries: int) -> bytes:
        return fake_fasta

    seq_qc_cfg = {
        "min_contigs": 1,
        "max_contigs": 500,
        "min_genome_length": 500,
        "max_genome_length": 1000,
        "min_n50": 500,
        "max_ambiguous_n_frac": 0.02,
        "min_gc_pct": 45.0,
        "max_gc_pct": 55.0,
    }
    res = download_and_qc_one_genome(
        genome_id="573.888",
        assemblies_dir=tmp_path,
        api_base_url="https://www.bv-brc.org/api",
        timeout_seconds=10,
        max_retries=1,
        request_delay_seconds=0.0,
        seq_qc_cfg=seq_qc_cfg,
        fetcher=mock_fetch,
    )
    assert res["download_status"] == "downloaded"
    assert res["sequence_qc_status"] == "PASS"
    assert res["seq_total_length"] == 600
    assert (tmp_path / "573.888.fna.gz").exists()

    # Second call should resume without calling fetcher
    def fail_if_called(gid: str, base: str, timeout: int, retries: int) -> bytes:
        raise AssertionError("Should not re-download cached valid file")

    res2 = download_and_qc_one_genome(
        genome_id="573.888",
        assemblies_dir=tmp_path,
        api_base_url="https://www.bv-brc.org/api",
        timeout_seconds=10,
        max_retries=1,
        request_delay_seconds=0.0,
        seq_qc_cfg=seq_qc_cfg,
        fetcher=fail_if_called,
    )
    assert res2["download_status"] == "resumed"
    assert res2["sequence_qc_status"] == "PASS"


def test_stratified_subsample_genomes_deterministic_and_proportional() -> None:
    rows = (
        [{"genome_id": f"573.{i:03d}", "mlst": "MLST.klebsiella.258"} for i in range(60)]
        + [{"genome_id": f"573.{100 + i:03d}", "mlst": "MLST.klebsiella.307"} for i in range(30)]
        + [{"genome_id": f"573.{200 + i:03d}", "mlst": f"MLST.klebsiella.{400 + i}"} for i in range(10)]
    )
    df = pd.DataFrame(rows)

    sub1, meta1 = stratified_subsample_genomes(df, max_genomes=20, stratify_by=["mlst"], random_seed=42)
    sub2, _ = stratified_subsample_genomes(df, max_genomes=20, stratify_by=["mlst"], random_seed=42)

    assert len(sub1) == 20
    assert list(sub1["genome_id"]) == list(sub2["genome_id"])
    assert meta1["applied"] is True
    counts = sub1["mlst"].value_counts().to_dict()
    assert counts["MLST.klebsiella.258"] == 12  # 60% of 20
    assert counts["MLST.klebsiella.307"] == 6   # 30% of 20
    assert sum(v for k, v in counts.items() if k not in {"MLST.klebsiella.258", "MLST.klebsiella.307"}) == 2
