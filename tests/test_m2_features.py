"""Unit tests for Milestone 2 CARD parsing, BLAST filtering, SNP verification, and k-mers."""

from __future__ import annotations

import gzip
from pathlib import Path

from Bio.Seq import Seq
import numpy as np
import pandas as pd
import pytest

from src.m2_extract_amr_features import (
    filter_and_dedup_blast_hits,
    load_single_resistance_snps,
    parse_blast_tabular,
    verify_variant_snps_in_alignment,
)
from src.m2_extract_kmer_features import (
    build_canonical_kmer_lut,
    count_canonical_kmers_in_sequence,
    extract_kmer_profile_for_fasta,
    filter_kmers_by_doc_freq,
)
from src.m2_setup_card_and_blast import build_card_aro_metadata, parse_card_fasta_headers


def test_parse_card_fasta_and_metadata_with_snps(tmp_path: Path) -> None:
    homolog_fa = tmp_path / "homolog.fasta"
    homolog_fa.write_text(">gb|AF297554|+|0-882|ARO:3002312|KPC-2\n" + ("ATG" * 10) + "\n", encoding="utf-8")

    variant_fa = tmp_path / "variant.fasta"
    variant_fa.write_text(">gb|U00096.3|-|2336792-2339420|ARO:3003294|Ecol_gyrA_FLO\n" + ("ATG" * 10) + "\n", encoding="utf-8")

    aro_tsv = tmp_path / "aro_index.tsv"
    aro_tsv.write_text(
        "ARO Accession\tCVTERM ID\tModel Sequence ID\tModel ID\tModel Name\tARO Name\tProtein Accession\tDNA Accession\tAMR Gene Family\tDrug Class\tResistance Mechanism\tCARD Short Name\n"
        "ARO:3002312\t1\t10\t100\tKPC-2\tKPC-2\tP1\tAF297554\tKPC beta-lactamase\tcarbapenem\tantibiotic inactivation\tKPC-2\n"
        "ARO:3003294\t2\t20\t200\tEcol_gyrA_FLO\tEcol_gyrA_FLO\tP2\tU00096.3\tfluoroquinolone resistant gyrA\tfluoroquinolone antibiotic\tantibiotic target alteration\tEcol_gyrA_FLO\n",
        encoding="utf-8",
    )

    snps_tsv = tmp_path / "snps.txt"
    snps_tsv.write_text(
        "Accession\tName\tModel Type\tParameter Type\tMutations\tCARD Short Name\tsource\tcitation\n"
        "3003294\tEcol_gyrA_FLO\tprotein variant model\tsingle resistance variant\tS83I\tEcol_gyrA_FLO\tCurated-R\t12345\n"
        "3003294\tEcol_gyrA_FLO\tprotein variant model\tsingle resistance variant\tD87N\tEcol_gyrA_FLO\tCurated-R\t12345\n",
        encoding="utf-8",
    )

    meta = build_card_aro_metadata(tmp_path, "aro_index.tsv", "homolog.fasta", "variant.fasta", "snps.txt")
    assert len(meta) == 2
    row_var = meta[meta["aro_accession"] == "ARO:3003294"].iloc[0]
    assert row_var["known_snps_count"] == 2
    assert "S83I" in row_var["known_snps_sample"]

    snps_map = load_single_resistance_snps(snps_tsv)
    assert ("S83I", "S", 83, "I") in snps_map["ARO:3003294"]


def test_parse_and_dedup_overlapping_blast_hits() -> None:
    tsv = "\n".join(
        [
            "573.1||contig1\tsseq_kpc2\t100.0\t882\t50000\t882\t100\t981\t1\t882\t0.0\t1629\tATG\tATG",
            "573.1||contig1\tsseq_kpc3\t99.8\t882\t50000\t882\t100\t981\t1\t882\t0.0\t1624\tATG\tATG",
            "573.1||contig1\tsseq_ctxm15\t99.5\t876\t50000\t876\t5000\t5875\t1\t876\t0.0\t1600\tATG\tATG",
            "573.2||contig2\tsseq_lowcov\t99.0\t300\t50000\t882\t1\t300\t1\t300\t1e-50\t550\tATG\tATG",
        ]
    )
    parsed = parse_blast_tabular(tsv)
    dedup = filter_and_dedup_blast_hits(
        parsed,
        min_pident=90.0,
        min_subject_coverage_pct=80.0,
        max_evalue=1e-10,
        min_bitscore=100.0,
        overlap_threshold=0.50,
    )
    # KPC-3 overlaps KPC-2 at 100-981 and loses on bitscore; lowcov fails 80% coverage (300/882=34%)
    assert list(dedup["sseqid"]) == ["sseq_kpc2", "sseq_ctxm15"]
    assert list(dedup["genome_id"]) == ["573.1", "573.1"]
    assert list(dedup["contig_id"]) == ["contig1", "contig1"]


def test_verify_variant_snps_plus_and_minus_strand() -> None:
    # Build a 4-codon CDS: codon1=ATG(M), codon2=TCC(S), codon3=GAC(D), codon4=AAA(K)
    ref_cds = "ATGTCCGACAAA"
    # Mutant query: codon2=ATC(I) -> S2I, codon3=GAC(D) -> wild-type
    qry_cds = "ATGATCGACAAA"

    # Case 1: plus strand alignment
    verified_plus = verify_variant_snps_in_alignment(
        sstart=1,
        send=12,
        qseq=qry_cds,
        sseq=ref_cds,
        candidate_snps=[("S2I", "S", 2, "I"), ("D3N", "D", 3, "N")],
    )
    assert [v["mutation"] for v in verified_plus] == ["S2I"]

    # Case 2: minus strand alignment (BLAST reports sstart=12, send=1, reverse-complemented sequences)
    ref_rc = str(Seq(ref_cds).reverse_complement())
    qry_rc = str(Seq(qry_cds).reverse_complement())
    verified_minus = verify_variant_snps_in_alignment(
        sstart=12,
        send=1,
        qseq=qry_rc,
        sseq=ref_rc,
        candidate_snps=[("S2I", "S", 2, "I"), ("D3N", "D", 3, "N")],
    )
    assert [v["mutation"] for v in verified_minus] == ["S2I"]


def test_canonical_kmer_reverse_complement_equivalence_and_filtering(tmp_path: Path) -> None:
    k = 6
    raw_to_dense, labels = build_canonical_kmer_lut(k)
    assert len(labels) == 2080  # (4^6 + 4^3) / 2 = 2080 canonical 6-mers

    seq_fwd = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
    seq_rc = str(Seq(seq_fwd).reverse_complement())

    counts_fwd = count_canonical_kmers_in_sequence(seq_fwd, k, raw_to_dense, len(labels))
    counts_rc = count_canonical_kmers_in_sequence(seq_rc, k, raw_to_dense, len(labels))
    assert np.array_equal(counts_fwd, counts_rc)
    assert counts_fwd.sum() == len(seq_fwd) - k + 1

    # Ambiguous N skips overlapping k-mers
    counts_n = count_canonical_kmers_in_sequence("AAAAAAANCCCCCCC", k, raw_to_dense, len(labels))
    assert counts_n.sum() == 4  # 2 from AAAAAAA + 2 from CCCCCCC

    fa_gz = tmp_path / "test_genome.fna.gz"
    with gzip.open(fa_gz, "wt", encoding="utf-8") as handle:
        handle.write(f">c1\n{seq_fwd}\n>c2\n{seq_rc}\n")

    freqs, total_kmers = extract_kmer_profile_for_fasta(fa_gz, k, raw_to_dense, len(labels))
    assert total_kmers == 2 * (len(seq_fwd) - k + 1)
    assert freqs.sum() == pytest.approx(1.0, abs=1e-5)

    # Doc frequency filter test
    mat = np.array([[0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.5, 0.0, 0.5]], dtype=np.float32)
    f_mat, f_labels, _ = filter_kmers_by_doc_freq(mat, ["k1", "k2", "k3"], min_doc_freq=0.5, max_doc_freq=0.9)
    assert f_labels == ["k3"]
    assert f_mat.shape == (3, 1)
