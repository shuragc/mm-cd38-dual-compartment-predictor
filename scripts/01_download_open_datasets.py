#!/usr/bin/env python3
"""
Phase 1 Open-Access Dataset Downloader for Multiple Myeloma CD38 mAb Efficacy Prediction.

Supports selective, resumable downloads of:
  - GEO series supplementary files via NCBI HTTPS FTP:
      GSE161195 (KYDAR Dara-KRd scRNA-seq, Nature Medicine 2021)
      GSE181277 (CD38 surface regulation CRISPR/RNA-seq, Wiita Lab)
      GSE279782 (Isatuximab 1q+/FOXM1 ChIP-seq, Haematologica 2025/2026)
      GSE161801 (RRMM scRNA-seq, Tirier/Rippe Nature Communications 2021)
      GSE223060 (MM target discovery scRNA-seq)
      GSE223061 (MM target discovery bulk RNA-seq)
      GSE305971 (MM Blueprint SuperSeries metadata/files, Nature Genetics 2026)
      GSE24080, GSE9782, GSE19784 (Pre-CD38 negative control bulk cohorts)
  - BioStudies metadata & file listing:
      S-BSST2098 (IFM2017-03 Dara-Len CR vs NR, Biomarker Research 2026)
  - Zenodo record metadata & optional large .rds download:
      ZENODO_MMRF_ATLAS (Zenodo 14624955, MMRF Immune Atlas, Nature Cancer 2025)

Usage examples:
  python scripts/01_download_open_datasets.py --list
  python scripts/01_download_open_datasets.py --datasets GSE161195 GSE181277 GSE279782 S-BSST2098
  python scripts/01_download_open_datasets.py --datasets ZENODO_MMRF_ATLAS --allow-large
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Dict, List

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_RAW = ROOT_DIR / "data" / "raw"

GEO_DATASETS: Dict[str, str] = {
    "GSE161195": "KYDAR Dara-KRd longitudinal scRNA-seq (Cohen et al., Nat Med 2021)",
    "GSE181277": "CD38 genetic & pharmacologic regulators (Wiita Lab)",
    "GSE279782": "Isatuximab FOXM1/1q+ direct cell death ChIP-seq (Haematologica)",
    "GSE161801": "RRMM subclone & BME scRNA-seq (Tirier/Rippe, Nat Commun 2021)",
    "GSE223060": "MM therapeutic target discovery scRNA-seq",
    "GSE223061": "MM therapeutic target discovery bulk RNA-seq",
    "GSE305971": "MM Blueprint single-cell atlas SuperSeries (Zada/Amit, Nat Genet 2026)",
    "GSE24080": "Pre-CD38 negative control bulk microarray (UAMS, n=559)",
    "GSE9782": "Pre-CD38 negative control bulk microarray (APEX bortezomib, n=264)",
    "GSE19784": "Pre-CD38 negative control bulk microarray (HOVON-65/GMMG-HD4, n=328)",
}

LARGE_SIZE_THRESHOLD_BYTES = 1 * 1024 * 1024 * 1024  # 1 GB safety guard


def ensure_project_dirs() -> None:
    for rel in [
        "data/raw/geo",
        "data/raw/mendeley_nk",
        "data/raw/zenodo_mmrf_atlas",
        "data/raw/gdc_commpass",
        "data/raw/synapse_moffitt",
        "data/raw/biostudies_ifm",
        "data/processed",
        "data/metadata",
        "results/qc",
        "results/features",
        "results/models",
        "results/figures",
    ]:
        (ROOT_DIR / rel).mkdir(parents=True, exist_ok=True)


def fetch_text(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "CD38-MM-Research-Downloader/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def download_file(url: str, dest: Path, allow_large: bool = False) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "CD38-MM-Research-Downloader/1.0"})
    total_size = None
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            cl = resp.headers.get("Content-Length")
            if cl and cl.isdigit():
                total_size = int(cl)
    except Exception:
        total_size = None

    if total_size is not None and total_size > LARGE_SIZE_THRESHOLD_BYTES and not allow_large:
        gb = total_size / (1024**3)
        print(f"  [SKIP LARGE] {dest.name} ({gb:.2f} GB) - re-run with --allow-large to download.")
        return

    existing_size = dest.stat().st_size if dest.exists() else 0
    if total_size is not None and existing_size == total_size and total_size > 0:
        print(f"  [OK EXISTS] {dest.name} ({existing_size / (1024**2):.1f} MB)")
        return

    headers = {"User-Agent": "CD38-MM-Research-Downloader/1.0"}
    mode = "wb"
    if existing_size > 0 and total_size is not None and existing_size < total_size:
        headers["Range"] = f"bytes={existing_size}-"
        mode = "ab"
        print(f"  [RESUME] {dest.name} from {existing_size / (1024**2):.1f} MB ...")
    else:
        existing_size = 0
        print(f"  [DOWNLOAD] {dest.name} ...")

    req_get = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req_get, timeout=120) as resp, open(dest, mode) as fh:
        downloaded = existing_size
        chunk_size = 1024 * 1024  # 1 MB
        while True:
            chunk = resp.read(chunk_size)
            if not chunk:
                break
            fh.write(chunk)
            downloaded += len(chunk)
            if total_size:
                pct = downloaded * 100.0 / total_size
                sys.stdout.write(f"\r    {downloaded / (1024**2):.1f} / {total_size / (1024**2):.1f} MB ({pct:.1f}%)")
            else:
                sys.stdout.write(f"\r    {downloaded / (1024**2):.1f} MB")
            sys.stdout.flush()
    print("\n  [DONE]", dest)


def geo_series_prefix(gse: str) -> str:
    num = gse.replace("GSE", "")
    if len(num) <= 3:
        return "GSEnnn"
    return f"GSE{num[:-3]}nnn"


def download_geo(gse: str, allow_large: bool, metadata_only: bool) -> None:
    print(f"\n=== GEO: {gse} ({GEO_DATASETS.get(gse, 'Custom GEO Series')}) ===")
    prefix = geo_series_prefix(gse)
    base_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}"
    out_dir = DATA_RAW / "geo" / gse
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Series Matrix (metadata & processed microarray matrices if present)
    matrix_url = f"{base_url}/matrix/"
    try:
        html = fetch_text(matrix_url)
        files = sorted(set(re.findall(r'href="([^"]+\.txt\.gz)"', html)))
        for fname in files:
            download_file(urllib.parse.urljoin(matrix_url, fname), out_dir / "matrix" / fname, allow_large=True)
    except Exception as exc:
        print(f"  [WARN] Could not list matrix files at {matrix_url}: {exc}")

    if metadata_only:
        print("  [INFO] --metadata-only enabled; skipping suppl/ directory.")
        return

    # 2. Supplementary files (scRNA-seq matrices, count tables, BED/BigWig, etc.)
    suppl_url = f"{base_url}/suppl/"
    try:
        html = fetch_text(suppl_url)
        hrefs = sorted(set(re.findall(r'href="([^"]+)"', html)))
        files = [h for h in hrefs if not h.startswith("/") and not h.startswith("?") and not h.endswith("/")]
        if not files:
            print(f"  [INFO] No files found under {suppl_url}")
        for fname in files:
            download_file(urllib.parse.urljoin(suppl_url, fname), out_dir / "suppl" / fname, allow_large=allow_large)
    except Exception as exc:
        print(f"  [WARN] Could not list suppl files at {suppl_url}: {exc}")


def download_biostudies(accession: str, allow_large: bool, metadata_only: bool) -> None:
    print(f"\n=== BioStudies: {accession} ===")
    out_dir = DATA_RAW / "biostudies_ifm" / accession
    out_dir.mkdir(parents=True, exist_ok=True)
    api_url = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accession}"
    try:
        meta_txt = fetch_text(api_url)
        meta_path = out_dir / f"{accession}_metadata.json"
        meta_path.write_text(meta_txt, encoding="utf-8")
        print(f"  [SAVED] Metadata -> {meta_path}")
        meta = json.loads(meta_txt)
        ftp_info_url = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accession}/info"
        info = json.loads(fetch_text(ftp_info_url))
        ftp_link = info.get("ftpLink", "")
        print(f"  [INFO] BioStudies FTP/HTTPS root: {ftp_link}")
        if metadata_only:
            return
        # Parse any file references in study section
        files_found: List[str] = []
        def walk_files(obj):
            if isinstance(obj, dict):
                if "path" in obj and isinstance(obj["path"], str):
                    files_found.append(obj["path"])
                for v in obj.values():
                    walk_files(v)
            elif isinstance(obj, list):
                for item in obj:
                    walk_files(item)
        walk_files(meta.get("section", {}))
        unique_files = sorted(set(files_found))
        print(f"  [INFO] Found {len(unique_files)} referenced files in {accession}.")
        if ftp_link and unique_files:
            https_root = ftp_link.replace("ftp://ftp.ebi.ac.uk", "https://ftp.ebi.ac.uk").rstrip("/") + "/Files/"
            for rel_path in unique_files:
                file_url = urllib.parse.urljoin(https_root, urllib.parse.quote(rel_path))
                try:
                    download_file(file_url, out_dir / "files" / rel_path, allow_large=allow_large)
                except Exception as exc:
                    print(f"  [WARN] Could not download {rel_path}: {exc}")
    except Exception as exc:
        print(f"  [WARN] BioStudies query failed for {accession}: {exc}")


def download_zenodo_mmrf(allow_large: bool, metadata_only: bool) -> None:
    record_id = "14624955"
    print(f"\n=== Zenodo Record {record_id} (MMRF Immune Atlas, Nature Cancer 2025) ===")
    out_dir = DATA_RAW / "zenodo_mmrf_atlas"
    out_dir.mkdir(parents=True, exist_ok=True)
    api_url = f"https://zenodo.org/api/records/{record_id}"
    try:
        meta_txt = fetch_text(api_url)
        meta_path = out_dir / f"zenodo_{record_id}_metadata.json"
        meta_path.write_text(meta_txt, encoding="utf-8")
        meta = json.loads(meta_txt)
        files = meta.get("files", [])
        print(f"  [INFO] Record title: {meta.get('metadata', {}).get('title')}")
        for f in files:
            key = f.get("key", "unknown")
            size_gb = f.get("size", 0) / (1024**3)
            print(f"    - {key} ({size_gb:.2f} GB)")
        if metadata_only:
            return
        for f in files:
            key = f["key"]
            link = f["links"]["self"]
            download_file(link, out_dir / key, allow_large=allow_large)
    except Exception as exc:
        print(f"  [WARN] Zenodo API query failed: {exc}")


def print_manual_reminders() -> None:
    print("\n=== Manual / Free-Registration Datasets (Recommended to fetch alongside) ===")
    print("1. Mendeley Data (Korst/Tahri Blood 2025, 24,664 BM NK cells):")
    print("   URL:  https://data.mendeley.com/datasets/vgcn99jrdh/1 -> save to data/raw/mendeley_nk/")
    print("   Code: https://github.com/MyelomaRotterdam/Tahri-et-al.2025")
    print("2. Synapse (Moffitt Sudalagunta/Shain Cancer Res 2025, FPKM + MAF + EMMA Dara):")
    print("   URL:  https://doi.org/10.7303/syn53254572 -> save to data/raw/synapse_moffitt/")
    print("3. KYDAR Clinical Response Table (Cohen et al. Nat Med 2021):")
    print("   DOI:  10.1038/s41591-021-01232-w (Supplementary Table 1) -> save to data/metadata/")
    print("4. IFM2017-03 Companion Code (Cheng et al. Biomarker Res 2026):")
    print("   Code: https://github.com/Chengwenwen1/MM-France")
    print("5. GDC MMRF-COMMPASS Open Access RNA-seq + Treatment Tables:")
    print("   Run:  Rscript scripts/02_download_commpass_gdc.R")


def main() -> None:
    parser = argparse.ArgumentParser(description="Download Phase 1 open datasets for CD38 MM efficacy prediction.")
    parser.add_argument("--list", action="store_true", help="List all supported datasets and exit.")
    parser.add_argument(
        "--datasets",
        nargs="+",
        default=[],
        help="Dataset IDs to download (e.g., GSE161195 GSE181277 GSE279782 S-BSST2098 ZENODO_MMRF_ATLAS).",
    )
    parser.add_argument(
        "--allow-large",
        action="store_true",
        help="Allow downloading files > 1 GB (required for large .rds / _RAW.tar single-cell archives).",
    )
    parser.add_argument(
        "--metadata-only",
        action="store_true",
        help="Only download series matrix / API metadata JSON without large supplementary archives.",
    )
    args = parser.parse_args()

    ensure_project_dirs()

    if args.list or not args.datasets:
        print("Supported GEO datasets:")
        for k, v in GEO_DATASETS.items():
            print(f"  - {k:10s}: {v}")
        print("\nOther open repositories:")
        print("  - S-BSST2098       : BioStudies IFM2017-03 Dara-Len metadata & public attachments")
        print("  - ZENODO_MMRF_ATLAS: Zenodo 14624955 MMRF Immune Atlas Seurat .rds objects")
        print_manual_reminders()
        return

    for ds in args.datasets:
        ds_upper = ds.upper()
        if ds_upper.startswith("GSE"):
            download_geo(ds_upper, allow_large=args.allow_large, metadata_only=args.metadata_only)
        elif ds_upper.startswith("S-BSST"):
            download_biostudies(ds_upper, allow_large=args.allow_large, metadata_only=args.metadata_only)
        elif ds_upper == "ZENODO_MMRF_ATLAS":
            download_zenodo_mmrf(allow_large=args.allow_large, metadata_only=args.metadata_only)
        else:
            print(f"[WARN] Unknown dataset identifier: {ds}")

    print_manual_reminders()


if __name__ == "__main__":
    main()
