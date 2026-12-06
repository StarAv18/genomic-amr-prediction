"""Milestone 2: Download/Pin CARD Reference Database & Native Windows NCBI BLAST+.

Downloads the official CARD data archive and Windows NCBI BLAST+ binaries (if
not already present), verifies checksums and tool versions, extracts CARD ARO
and SNP metadata, builds separate protein_homolog_model and protein_variant_model
BLAST nucleotide databases, and exports data/processed/card_aro_metadata.parquet.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
from typing import Any
from urllib.request import Request, urlopen

from Bio import SeqIO
import pandas as pd
import yaml

from src.m0_feasibility_audit import compute_sha256


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load YAML configuration for M2 feature engineering."""
    with Path(config_path).open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def _download_file(url: str, dest_path: Path, timeout_seconds: int = 180) -> Path:
    """Stream-download a URL to dest_path atomically via a .tmp suffix."""
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_suffix(dest_path.suffix + ".tmp")
    headers = {"User-Agent": "Project01-LineageAMR-M2Setup/1.0"}
    req = Request(url, headers=headers, method="GET")
    with urlopen(req, timeout=timeout_seconds) as resp, tmp_path.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 256)
    tmp_path.replace(dest_path)
    return dest_path


def _find_local_blast_bin(tools_dir: Path) -> Path | None:
    """Locate bin/ directory containing blastn.exe and makeblastdb.exe."""
    sys_blastn = shutil.which("blastn")
    sys_mkdb = shutil.which("makeblastdb")
    if sys_blastn and sys_mkdb:
        return Path(sys_blastn).parent

    if tools_dir.exists():
        for exe in tools_dir.rglob("blastn.exe"):
            if (exe.parent / "makeblastdb.exe").exists():
                return exe.parent
    return None


def resolve_latest_win64_blast_filename(latest_index_url: str, timeout_seconds: int = 60) -> str:
    """Fetch NCBI BLAST+ LATEST index page and return the x64-win64.tar.gz filename."""
    req = Request(latest_index_url, headers={"User-Agent": "Project01-LineageAMR-M2Setup/1.0"})
    with urlopen(req, timeout=timeout_seconds) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    matches = re.findall(r'href=["\'](ncbi-blast-[0-9.]+\+-x64-win64\.tar\.gz)["\']', html)
    if not matches:
        matches = re.findall(r'(ncbi-blast-[0-9.]+\+-x64-win64\.tar\.gz)', html)
    if not matches:
        raise RuntimeError(f"Could not find ncbi-blast-*-x64-win64.tar.gz at {latest_index_url}")
    return sorted(set(matches))[-1]


def setup_windows_blast(
    ftp_latest_url: str,
    tools_dir: Path,
    logger: logging.Logger,
) -> dict[str, Any]:
    """Ensure native Windows blastn.exe and makeblastdb.exe are installed and verified."""
    bin_dir = _find_local_blast_bin(tools_dir)
    archive_path: Path | None = None
    archive_sha256 = ""

    if bin_dir is None:
        tools_dir.mkdir(parents=True, exist_ok=True)
        fname = resolve_latest_win64_blast_filename(ftp_latest_url)
        archive_url = ftp_latest_url.rstrip("/") + "/" + fname
        archive_path = tools_dir / fname
        if not archive_path.exists() or archive_path.stat().st_size == 0:
            logger.info("Downloading native Windows NCBI BLAST+ from %s ...", archive_url)
            _download_file(archive_url, archive_path, timeout_seconds=300)
        archive_sha256 = compute_sha256(archive_path)
        logger.info("Extracting %s into %s ...", archive_path, tools_dir)
        with tarfile.open(archive_path, "r:gz") as tar:
            tar.extractall(path=tools_dir, filter="data")
        bin_dir = _find_local_blast_bin(tools_dir)
        if bin_dir is None:
            raise RuntimeError(f"BLAST+ extraction succeeded but blastn.exe not found under {tools_dir}")
    else:
        for tgz in tools_dir.glob("ncbi-blast-*-x64-win64.tar.gz"):
            archive_path = tgz
            archive_sha256 = compute_sha256(tgz)
            break

    blastn_exe = bin_dir / ("blastn.exe" if (bin_dir / "blastn.exe").exists() else "blastn")
    makeblastdb_exe = bin_dir / ("makeblastdb.exe" if (bin_dir / "makeblastdb.exe").exists() else "makeblastdb")

    v_blastn = subprocess.run([str(blastn_exe), "-version"], capture_output=True, text=True, check=True).stdout.strip()
    v_mkdb = subprocess.run([str(makeblastdb_exe), "-version"], capture_output=True, text=True, check=True).stdout.strip()

    version_match = re.search(r"([0-9]+\.[0-9]+\.[0-9]+\+?)", v_blastn)
    pinned_ver = version_match.group(1) if version_match else v_blastn.splitlines()[0]

    return {
        "bin_dir": str(bin_dir),
        "blastn_exe": str(blastn_exe),
        "makeblastdb_exe": str(makeblastdb_exe),
        "blastn_version_output": v_blastn,
        "makeblastdb_version_output": v_mkdb,
        "pinned_version": pinned_ver,
        "archive_path": str(archive_path) if archive_path else "",
        "archive_sha256": archive_sha256,
    }


def parse_card_fasta_headers(fasta_path: Path, model_type: str) -> pd.DataFrame:
    """Parse CARD nucleotide FASTA headers into a structured table keyed by sequence ID."""
    rows: list[dict[str, Any]] = []
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        header = rec.description
        parts = [p.strip() for p in rec.id.split("|")]
        aro_acc = ""
        gene_symbol = ""
        for p in parts:
            if p.startswith("ARO:"):
                aro_acc = p
        if len(parts) >= 4:
            gene_symbol = parts[3]
        elif "[" in header and "]" in header:
            gene_symbol = header.split("[")[0].strip().split()[-1]

        if not aro_acc:
            m = re.search(r"(ARO:[0-9]+)", header)
            if m:
                aro_acc = m.group(1)

        rows.append(
            {
                "sseqid": rec.id,
                "aro_accession": aro_acc,
                "fasta_gene_name": gene_symbol,
                "model_type": model_type,
                "seq_length_nt": len(rec.seq),
                "description": header,
            }
        )
    return pd.DataFrame(rows)


def extract_card_version(extract_dir: Path, card_json_name: str = "card.json") -> str:
    """Extract CARD release version from card.json metadata."""
    card_json = extract_dir / card_json_name
    if card_json.exists():
        with card_json.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
        if isinstance(data, dict):
            ver = data.get("_version") or data.get("version")
            if ver:
                return str(ver).strip()
    return "unknown"


def build_card_aro_metadata(
    extract_dir: Path,
    aro_index_name: str,
    homolog_fasta_name: str,
    variant_fasta_name: str,
    snps_file_name: str,
) -> pd.DataFrame:
    """Merge CARD aro_index.tsv, FASTA model sequence lengths, and snps.txt variant info."""
    aro_path = extract_dir / aro_index_name
    aro_df = pd.read_csv(aro_path, sep="\t", dtype=str).fillna("")

    homolog_df = parse_card_fasta_headers(extract_dir / homolog_fasta_name, "protein homolog model")
    variant_df = parse_card_fasta_headers(extract_dir / variant_fasta_name, "protein variant model")
    seq_df = pd.concat([homolog_df, variant_df], ignore_index=True)

    # Normalize column names from aro_index.tsv
    aro_col_map = {
        "ARO Accession": "aro_accession",
        "CVTERM ID": "cvterm_id",
        "Model Sequence ID": "model_sequence_id",
        "Model ID": "model_id",
        "Model Name": "model_name",
        "ARO Name": "aro_name",
        "Protein Accession": "protein_accession",
        "DNA Accession": "dna_accession",
        "AMR Gene Family": "amr_gene_family",
        "Drug Class": "drug_class",
        "Resistance Mechanism": "resistance_mechanism",
        "CARD Short Name": "card_short_name",
    }
    aro_norm = aro_df.rename(columns={k: v for k, v in aro_col_map.items() if k in aro_df.columns})

    snps_path = extract_dir / snps_file_name
    snps_by_acc: dict[str, list[str]] = {}
    if snps_path.exists():
        snps_df = pd.read_csv(snps_path, sep="\t", dtype=str).fillna("")
        mut_col = (
            "Mutations"
            if "Mutations" in snps_df.columns
            else ("Single Nucleotide Polymorphism" if "Single Nucleotide Polymorphism" in snps_df.columns else "")
        )
        if "Accession" in snps_df.columns and mut_col:
            for acc, grp in snps_df.groupby("Accession"):
                acc_clean = str(acc).strip()
                aro_key = acc_clean if acc_clean.startswith("ARO:") else f"ARO:{acc_clean}"
                snps_by_acc[aro_key] = sorted(
                    {str(m).strip() for m in grp[mut_col].tolist() if str(m).strip()}
                )
        elif "Model ID" in snps_df.columns and mut_col:
            mid_to_aro = aro_norm.set_index("model_id")["aro_accession"].to_dict() if "model_id" in aro_norm.columns else {}
            for mid, grp in snps_df.groupby("Model ID"):
                aro_key = mid_to_aro.get(str(mid).strip(), str(mid).strip())
                snps_by_acc[aro_key] = sorted(
                    {str(m).strip() for m in grp[mut_col].tolist() if str(m).strip()}
                )

    # Join FASTA sequences with aro_index by aro_accession (keeping distinct sseqid entries)
    aro_dedup = aro_norm.drop_duplicates(subset=["aro_accession"]).copy()
    merged = seq_df.merge(aro_dedup, on="aro_accession", how="left").fillna("")
    merged["known_snps_count"] = merged["aro_accession"].map(lambda a: len(snps_by_acc.get(a, [])))
    merged["known_snps_sample"] = merged["aro_accession"].map(lambda a: ";".join(snps_by_acc.get(a, [])[:15]))
    return merged


def build_blast_db(makeblastdb_exe: str, fasta_path: Path, db_prefix: Path) -> None:
    """Build a nucleotide BLAST database from a CARD FASTA file."""
    db_prefix = db_prefix.resolve()
    fasta_path = fasta_path.resolve()
    db_prefix.parent.mkdir(parents=True, exist_ok=True)
    for stale in db_prefix.parent.glob(f"{db_prefix.name}.*"):
        stale.unlink(missing_ok=True)
    cmd = [
        str(Path(makeblastdb_exe).resolve()),
        "-in",
        str(fasta_path),
        "-dbtype",
        "nucl",
        "-out",
        str(db_prefix),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"makeblastdb failed (rc={proc.returncode}): stdout={proc.stdout!r}, stderr={proc.stderr!r}"
        )


def run_setup(config_path: str | Path) -> dict[str, Any]:
    """Execute Milestone 2 setup: CARD download/extract/DB build + Windows BLAST+ setup."""
    cfg = load_config(config_path)
    log_path = Path(cfg["outputs"]["setup_log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger("m2_setup_card_and_blast")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)

    card_cfg = cfg["card"]
    archive_path = Path(card_cfg["archive_path"])
    extract_dir = Path(card_cfg["extract_dir"])
    blast_db_dir = Path(card_cfg["blast_db_dir"])

    if not archive_path.exists() or archive_path.stat().st_size == 0:
        logger.info("Downloading official CARD archive from %s ...", card_cfg["download_url"])
        _download_file(card_cfg["download_url"], archive_path, timeout_seconds=240)
    card_sha256 = compute_sha256(archive_path)
    logger.info("CARD archive SHA-256: %s", card_sha256)

    if not (extract_dir / card_cfg["aro_index_name"]).exists():
        extract_dir.mkdir(parents=True, exist_ok=True)
        logger.info("Extracting CARD archive to %s ...", extract_dir)
        with tarfile.open(archive_path, "r:bz2") as tar:
            tar.extractall(path=extract_dir, filter="data")

    card_version = extract_card_version(extract_dir, card_cfg["card_json_name"])
    logger.info("Detected CARD release version: %s", card_version)

    blast_info = setup_windows_blast(
        ftp_latest_url=cfg["blast"]["ftp_latest_url"],
        tools_dir=Path(cfg["blast"]["tools_dir"]),
        logger=logger,
    )
    logger.info("Verified BLAST+: %s", blast_info["pinned_version"])

    homolog_fasta = extract_dir / card_cfg["homolog_fasta_name"]
    variant_fasta = extract_dir / card_cfg["variant_fasta_name"]
    homolog_db = blast_db_dir / "card_protein_homolog"
    variant_db = blast_db_dir / "card_protein_variant"

    logger.info("Building CARD nucleotide BLAST databases...")
    build_blast_db(blast_info["makeblastdb_exe"], homolog_fasta, homolog_db)
    build_blast_db(blast_info["makeblastdb_exe"], variant_fasta, variant_db)

    aro_meta_df = build_card_aro_metadata(
        extract_dir=extract_dir,
        aro_index_name=card_cfg["aro_index_name"],
        homolog_fasta_name=card_cfg["homolog_fasta_name"],
        variant_fasta_name=card_cfg["variant_fasta_name"],
        snps_file_name=card_cfg["snps_file_name"],
    )
    aro_meta_path = Path(cfg["outputs"]["card_aro_metadata_parquet"])
    aro_meta_path.parent.mkdir(parents=True, exist_ok=True)
    aro_meta_df.to_parquet(aro_meta_path, index=False)

    manifest = {
        "milestone": cfg["milestone"],
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "card": {
            "version": card_version,
            "archive_path": str(archive_path),
            "archive_sha256": card_sha256,
            "extract_dir": str(extract_dir),
            "homolog_db_prefix": str(homolog_db),
            "variant_db_prefix": str(variant_db),
            "homolog_sequences": int((aro_meta_df["model_type"] == "protein homolog model").sum()),
            "variant_sequences": int((aro_meta_df["model_type"] == "protein variant model").sum()),
            "aro_metadata_rows": int(len(aro_meta_df)),
            "aro_metadata_sha256": compute_sha256(aro_meta_path),
            "extracted_files": sorted(p.name for p in extract_dir.iterdir() if p.is_file()),
        },
        "blast": blast_info,
    }
    manifest_path = Path(cfg["outputs"]["setup_manifest_json"])
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)

    logger.info("M2 setup complete. Manifest saved to %s", manifest_path)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Setup versioned CARD DB and Windows NCBI BLAST+.")
    parser.add_argument("--config", default="configs/m2_features.yaml", help="Path to M2 YAML config.")
    args = parser.parse_args()
    manifest = run_setup(args.config)
    print(json.dumps({
        "card_version": manifest["card"]["version"],
        "card_sha256": manifest["card"]["archive_sha256"],
        "homolog_sequences": manifest["card"]["homolog_sequences"],
        "variant_sequences": manifest["card"]["variant_sequences"],
        "blast_version": manifest["blast"]["pinned_version"],
        "blast_sha256": manifest["blast"]["archive_sha256"],
    }, indent=2))


if __name__ == "__main__":
    main()
