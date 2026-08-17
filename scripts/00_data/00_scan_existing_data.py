#!/usr/bin/env python3
"""
Data Scanner — Auto-discover existing datasets

Scans known directories for files matching expected patterns
(given the exFAT directory size limitation, uses targeted stat()
rather than directory listing).

Usage:
  python scripts/00_scan_existing_data.py
  python scripts/00_scan_existing_data.py --data_root {DATA_ROOT}/data/
"""

import os
import sys
import json
from pathlib import Path
from typing import Dict, List, Optional
from datetime import datetime
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))


PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_DATA_ROOTS = [
    f"{DATA_ROOT}/data/",
    str(PROJECT_ROOT / "data" / "raw"),
    str(PROJECT_ROOT / "data" / "external"),
]

# File patterns to search for
PATTERNS = {
    "scRNA_h5ad": {
        "extensions": [".h5ad"],
        "description": "scRNA-seq AnnData files",
        "category": "scRNA-seq",
    },
    "scRNA_10x_h5": {
        "extensions": [".h5"],
        "check_func": "_is_10x_h5",
        "description": "10x Genomics HDF5 files",
        "category": "scRNA-seq",
    },
    "tcga_expression": {
        "filename_patterns": ["*TCGA*expression*", "*TCGA*FPKM*",
                              "*TCGA*TPM*", "*tcga*expr*"],
        "extensions": [".tsv", ".csv", ".txt", ".gz", ".rds"],
        "description": "TCGA expression matrices",
        "category": "TCGA",
    },
    "tcga_clinical": {
        "filename_patterns": ["*TCGA*clinical*", "*tcga*clin*",
                              "*survival*"],
        "extensions": [".tsv", ".csv", ".txt"],
        "description": "TCGA clinical data",
        "category": "TCGA",
    },
    "tcga_mutation": {
        "filename_patterns": ["*TCGA*mutation*", "*TCGA*MAF*",
                              "*mc3*", "*mutation*maf*"],
        "extensions": [".maf", ".tsv", ".txt"],
        "description": "TCGA mutation data (MAF)",
        "category": "TCGA",
    },
    "cistarget_db": {
        "filename_patterns": ["motifs-v10nr_clust-hg38.feat",
                              "motifs-v9*.feat"],
        "description": "cisTarget motif ranking database",
        "category": "reference",
    },
    "tf_list": {
        "filename_patterns": ["allTFs_hg38.txt", "*tf_list*"],
        "description": "Transcription factor list",
        "category": "reference",
    },
    "depmap": {
        "filename_patterns": ["*CRISPR*" ,"*dependency*", "*gene_effect*"],
        "extensions": [".csv", ".tsv"],
        "description": "DepMap CRISPR screening data",
        "category": "reference",
    },
    "gdsc": {
        "filename_patterns": ["*GDSC*", "*drug_sensitivity*"],
        "extensions": [".csv", ".tsv", ".rds"],
        "description": "GDSC drug sensitivity data",
        "category": "reference",
    },
}


def _is_10x_h5(filepath: str) -> bool:
    """Check if an HDF5 file is a 10x Genomics formatted file."""
    try:
        import h5py
        with h5py.File(filepath, "r") as f:
            return "matrix" in f or "mm10" in filepath.lower()
    except Exception:
        return False


def scan_known_subdirs(data_root: str, pattern_name: str,
                       pattern_config: dict) -> List[Dict]:
    """Scan known subdirectories for files matching a pattern.

    Uses targeted stat() calls on likely paths rather than full readdir(),
    avoiding the exFAT large-directory timeout problem.
    """
    found = []

    subdirs_to_check = [
        data_root,
        os.path.join(data_root, "GEO"),
        os.path.join(data_root, "geo"),
        os.path.join(data_root, "processed"),
        os.path.join(data_root, "raw"),
        os.path.join(data_root, "tcga"),
        os.path.join(data_root, "TCGA"),
        os.path.join(data_root, "cistarget"),
        os.path.join(data_root, "scenic"),
        os.path.join(data_root, "depmap"),
        os.path.join(data_root, "gdsc"),
        os.path.join(data_root, "GEO", "tcga"),
        os.path.join(data_root, "GEO", "TCGA"),
        os.path.join(data_root, "netentropy"),
    ]

    extensions = pattern_config.get("extensions", [])
    filename_patterns = pattern_config.get("filename_patterns", [])

    # Strategy 1: Check known cancer-specific subdirectories
    cancer_types = ["LUAD", "LUSC", "SKCM", "GBM", "BRCA", "COAD",
                    "READ", "PAAD", "luad", "skcm", "gbm", "brca", "coad"]

    # For each subdir, check if cancer-type subsubdirs exist
    for subdir in subdirs_to_check:
        if not os.path.isdir(subdir):
            continue

        for cancer in cancer_types:
            cancer_dir = os.path.join(subdir, cancer)
            if os.path.isdir(cancer_dir):
                for ext in extensions:
                    candidate = os.path.join(cancer_dir, f"*{ext}")
                    # Can't glob — try specific names
                    for name in [f"{cancer}{ext}", f"{cancer.lower()}{ext}",
                                 f"adata{ext}", f"processed{ext}",
                                 f"{cancer}_processed{ext}",
                                 f"{cancer}_tisch2{ext}"]:
                        full_path = os.path.join(cancer_dir, name)
                        if os.path.isfile(full_path):
                            found.append({
                                "path": full_path,
                                "pattern": pattern_name,
                                "cancer": cancer.upper(),
                                "size_mb": os.path.getsize(full_path) / 1e6,
                            })

    # Strategy 2: Check common flat filenames in subdirs
    common_names = set()
    for pattern in filename_patterns:
        # Generate likely concrete filenames from glob patterns
        for cancer in cancer_types:
            common_names.add(pattern.replace("*", cancer))
            common_names.add(pattern.replace("*", cancer.lower()))
        common_names.add(pattern.replace("*", ""))

    for subdir in subdirs_to_check:
        if not os.path.isdir(subdir):
            continue
        for name in common_names:
            full_path = os.path.join(subdir, name)
            if os.path.isfile(full_path):
                found.append({
                    "path": full_path,
                    "pattern": pattern_name,
                    "size_mb": os.path.getsize(full_path) / 1e6,
                })

    return found


def scan_all(data_roots: List[str] = None) -> Dict:
    """Scan all configured data roots for relevant files.

    Returns:
        Dict with scan results organized by category.
    """
    if data_roots is None:
        data_roots = [r for r in DEFAULT_DATA_ROOTS if os.path.isdir(r)]

    results = {
        "scan_time": datetime.now().isoformat(),
        "data_roots": data_roots,
        "by_category": {},
        "all_found": [],
    }

    for pattern_name, pattern_config in PATTERNS.items():
        category = pattern_config["category"]
        if category not in results["by_category"]:
            results["by_category"][category] = []

        for data_root in data_roots:
            found = scan_known_subdirs(data_root, pattern_name, pattern_config)
            results["by_category"][category].extend(found)
            results["all_found"].extend(found)

    # De-duplicate
    seen_paths = set()
    deduped = []
    for item in results["all_found"]:
        if item["path"] not in seen_paths:
            seen_paths.add(item["path"])
            deduped.append(item)
    results["all_found"] = deduped

    return results


def generate_report(results: Dict) -> str:
    """Generate a human-readable report."""
    lines = []
    lines.append("=" * 60)
    lines.append("DATA SCAN REPORT")
    lines.append(f"Scan time: {results['scan_time']}")
    lines.append(f"Data roots: {', '.join(results['data_roots'])}")
    lines.append("=" * 60)

    total = 0
    for category, items in results["by_category"].items():
        lines.append(f"\n[{category}] — {len(items)} file(s) found")
        for item in items:
            cancer_str = f" [{item.get('cancer', 'N/A')}]" if "cancer" in item else ""
            lines.append(f"  {item['path']}{cancer_str} "
                         f"({item.get('size_mb', 0):.1f} MB)")
        total += len(items)

    lines.append(f"\n{'─' * 60}")
    lines.append(f"TOTAL: {total} files found across {len(results['by_category'])} categories")
    lines.append(f"{'─' * 60}")

    # Missing categories
    missing = []
    for pattern_name, pattern_config in PATTERNS.items():
        category = pattern_config["category"]
        if not results["by_category"].get(category):
            missing.append(f"  - {pattern_config['description']} ({pattern_name})")

    if missing:
        lines.append("\n[MISSING — need to download]")
        lines.extend(missing)

    return "\n".join(lines)


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Scan for existing datasets")
    parser.add_argument("--data_root", type=str, nargs="+",
                        help="Data root directories to scan")
    parser.add_argument("--output", type=str,
                        default=str(PROJECT_ROOT / "data" / "dataset_registry.json"),
                        help="Output JSON path")
    args = parser.parse_args()

    data_roots = args.data_root if args.data_root else None

    print("Scanning data directories...")
    print("(This may take a few minutes for each targeted path check)\n")

    results = scan_all(data_roots)
    report = generate_report(results)

    print(report)

    # Save registry
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\nRegistry saved to: {args.output}")

    return results


if __name__ == "__main__":
    main()
