"""Unit tests for Milestone 0 feasibility audit logic."""

from __future__ import annotations

import pandas as pd
import pytest

from src.m0_feasibility_audit import (
    GateConfig,
    audit_genome_lineage_metadata,
    build_isolate_level_labels,
    evaluate_m0_gate,
    fetch_bvbrc_amr_records,
    filter_measured_ast,
    normalize_phenotype_series,
    render_feasibility_markdown,
    summarize_per_antibiotic,
)


PHENOTYPE_MAP = {
    "resistant": "R",
    "susceptible": "S",
    "intermediate": "I",
    "nonsusceptible": "I",
    "non-susceptible": "I",
}


def test_filter_measured_ast_excludes_computational_predictions() -> None:
    raw_df = pd.DataFrame(
        [
            {
                "genome_id": "573.1",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Resistant",
                "evidence": "Laboratory Method",
                "laboratory_typing_method": "Broth microdilution",
                "computational_method": None,
            },
            {
                "genome_id": "573.2",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Resistant",
                "evidence": "Computational Method",
                "laboratory_typing_method": "Computational Prediction",
                "computational_method": "AdaBoost",
            },
            {
                "genome_id": "573.3",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Susceptible",
                "evidence": "Laboratory Method",
                "laboratory_typing_method": "Computational Prediction",
                "computational_method": None,
            },
            {
                "genome_id": "573.4",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Susceptible",
                "evidence": "Laboratory Method",
                "laboratory_typing_method": "Disk diffusion",
                "computational_method": "AdaBoost",
            },
            {
                "genome_id": "573.5",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Intermediate",
                "evidence": "Laboratory Method",
                "laboratory_typing_method": "MIC",
                "computational_method": "",
            },
        ]
    )

    filtered, prov = filter_measured_ast(
        raw_df,
        allowed_evidence=["Laboratory Method"],
        excluded_typing_methods=["Computational Prediction"],
    )

    assert prov["total_raw_records"] == 5
    assert prov["measured_records"] == 2
    assert prov["excluded_records"] == 3
    assert list(filtered["genome_id"]) == ["573.1", "573.5"]


def test_normalize_phenotype_series_handles_variants() -> None:
    s = pd.Series(["Resistant", " susceptible ", "Intermediate", "Nonsusceptible", None, "Unknown"])
    norm = normalize_phenotype_series(s, PHENOTYPE_MAP)
    assert list(norm) == ["R", "S", "I", "I", "OTHER_OR_MISSING", "OTHER_OR_MISSING"]


def test_build_isolate_level_labels_deduplicates_and_flags_conflicts() -> None:
    measured = pd.DataFrame(
        [
            {
                "genome_id": "573.10",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Resistant",
                "measurement": "16",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "Broth microdilution",
            },
            {
                "genome_id": "573.11",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Resistant",
                "measurement": None,
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
            {
                "genome_id": "573.20",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Resistant",
                "measurement": "8",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
            {
                "genome_id": "573.21",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Susceptible",
                "measurement": "0.5",
                "testing_standard": "EUCAST",
                "laboratory_typing_method": "Disk diffusion",
            },
            {
                "genome_id": "573.30",
                "antibiotic": "meropenem",
                "resistant_phenotype": "Intermediate",
                "measurement": "2",
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            },
        ]
    )
    genomes = pd.DataFrame(
        [
            {"genome_id": "573.10", "biosample_accession": "SAMN001"},
            {"genome_id": "573.11", "biosample_accession": "SAMN001"},  # same BioSample, concordant R
            {"genome_id": "573.20", "biosample_accession": "SAMN002"},
            {"genome_id": "573.21", "biosample_accession": "SAMN002"},  # same BioSample, discordant R vs S
            {"genome_id": "573.30", "biosample_accession": None},  # fallback to genome_id
        ]
    )

    iso_df, grp_meta = build_isolate_level_labels(measured, genomes, PHENOTYPE_MAP)

    assert grp_meta["unique_genomes_in_measured_ast"] == 5
    assert grp_meta["unique_isolates_in_measured_ast"] == 3
    assert grp_meta["biosample_backed_records"] == 4
    assert grp_meta["genome_id_fallback_records"] == 1

    by_key = iso_df.set_index("isolate_key")["resolved_phenotype"].to_dict()
    assert by_key["SAMN001"] == "R"
    assert by_key["SAMN002"] == "CONFLICT"
    assert by_key["573.30"] == "I"


def test_summarize_and_gate_evaluation() -> None:
    measured = pd.DataFrame(
        [
            {
                "genome_id": f"573.{i}",
                "antibiotic": "ciprofloxacin",
                "resistant_phenotype": "Resistant" if i < 6 else "Susceptible",
                "measurement": "4" if i % 2 == 0 else None,
                "testing_standard": "CLSI",
                "laboratory_typing_method": "MIC",
            }
            for i in range(10)
        ]
        + [
            {
                "genome_id": f"573.{i}",
                "antibiotic": "gentamicin",
                "resistant_phenotype": "Resistant" if i < 1 else "Susceptible",
                "measurement": None,
                "testing_standard": "",
                "laboratory_typing_method": "Disk diffusion",
            }
            for i in range(5)
        ]
    )
    genomes = pd.DataFrame(
        [
            {
                "genome_id": f"573.{i}",
                "biosample_accession": f"SAMN{i:03d}",
                "mlst": "ST258" if i < 6 else None,
                "genome_status": "WGS",
                "contigs": 45 + i,
                "genome_length": 5400000,
                "checkm_completeness": 99.5,
                "checkm_contamination": 0.4,
            }
            for i in range(10)
        ]
    )
    iso_df, grp_meta = build_isolate_level_labels(measured, genomes, PHENOTYPE_MAP)
    gate_cfg = GateConfig(
        min_measured_isolates_per_drug=8,
        min_minority_class_isolates_per_drug=3,
        min_drugs_passing_gate=1,
        min_lineage_metadata_coverage_pct=80.0,
    )
    drug_summaries = summarize_per_antibiotic(measured, iso_df, ["ciprofloxacin", "gentamicin"], gate_cfg)
    lineage_audit = audit_genome_lineage_metadata(genomes)
    gate = evaluate_m0_gate(drug_summaries, lineage_audit, gate_cfg)

    assert drug_summaries[0]["passes_drug_gate"] is True
    assert drug_summaries[0]["resistant_R"] == 6
    assert drug_summaries[0]["susceptible_S"] == 4
    assert drug_summaries[1]["passes_drug_gate"] is False
    assert lineage_audit["field_coverage_pct"]["biosample_accession"] == 100.0
    assert lineage_audit["field_coverage_pct"]["mlst"] == 60.0
    assert gate["gate_passed"] is True
    assert gate["passing_drugs"] == ["ciprofloxacin"]

    summary_doc = {
        "milestone": "M0",
        "generated_utc": "2026-12-05T00:00:00Z",
        "organism": {"species_name": "Klebsiella pneumoniae", "taxon_id": 573},
        "data_source": "BV-BRC",
        "provenance": {
            "total_raw_records": 15,
            "measured_records": 15,
            "excluded_records": 0,
            "evidence_counts": {"Laboratory Method": 15},
            "excluded_reasons": {},
        },
        "grouping": grp_meta,
        "per_antibiotic": drug_summaries,
        "lineage_metadata": lineage_audit,
        "acceptance_gate": gate,
    }
    md = render_feasibility_markdown(summary_doc)
    assert "PASS" in md
    assert "ciprofloxacin" in md


def test_fetch_bvbrc_amr_records_paginates_cleanly() -> None:
    calls: list[str] = []

    def fake_fetcher(url: str, timeout: int, retries: int) -> tuple[list[dict], str | None]:
        calls.append(url)
        if "limit(2,0)" in url:
            return (
                [
                    {"id": "1", "genome_id": "573.1", "antibiotic": "ciprofloxacin"},
                    {"id": "2", "genome_id": "573.2", "antibiotic": "ciprofloxacin"},
                ],
                "items 0-1/3",
            )
        return (
            [{"id": "3", "genome_id": "573.3", "antibiotic": "ciprofloxacin"}],
            "items 2-2/3",
        )

    df = fetch_bvbrc_amr_records(
        api_base_url="https://www.bv-brc.org/api",
        taxon_id=573,
        antibiotics=["ciprofloxacin"],
        page_size=2,
        fetcher=fake_fetcher,
    )
    assert len(df) == 3
    assert len(calls) == 2
