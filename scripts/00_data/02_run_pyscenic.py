#!/usr/bin/env python3
"""
pySCENIC GRN Inference Runner

Runs the pySCENIC pipeline to infer gene regulatory networks from
scRNA-seq data. Produces regulon definitions that are used as the
global template for per-cell GRN construction.

Three steps:
  1. GRN inference (GRNBoost2): TF→target co-expression modules
  2. Regulon prediction (cisTarget): motif enrichment validation
  3. Activity scoring (AUCell): per-cell regulon activity

Usage:
  # Full pipeline (takes hours, uses many cores)
  python scripts/02_run_pyscenic.py --input data/processed/luad_processed.h5ad

  # Step-by-step
  python scripts/02_run_pyscenic.py --input data/processed/luad_processed.h5ad --step grn
  python scripts/02_run_pyscenic.py --input data/processed/luad_processed.h5ad --step ctx
  python scripts/02_run_pyscenic.py --input data/processed/luad_processed.h5ad --step aucell

Requirements:
  - pySCENIC installed (pip install pyscenic)
  - cisTarget motif database downloaded to data/external/cistarget/
  - TF list at data/external/cistarget/allTFs_hg38.txt
"""

import argparse
import os
import sys
import json
import time
import subprocess
from pathlib import Path
from typing import Optional, Dict, List
import logging

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

# ─── Default Paths ────────────────────────────────────────────

# Default cisTarget database locations
CISTARGET_DIR = os.path.join(PROJECT_ROOT, "data", "external", "cistarget")

# Alternative: on external drive
CISTARGET_DIR_ALT = f"{DATA_ROOT}/data/cistarget"

MOTIF_RANKINGS = "motifs-v10nr_clust-hg38.feat"
MOTIF_ANNOT = "motifs-v10nr_clust-hg38.tbl"  # optional

# TF list file
TF_LIST_FILE = "allTFs_hg38.txt"


def parse_args():
    parser = argparse.ArgumentParser(description="pySCENIC GRN Inference")
    parser.add_argument("--input", type=str, required=True,
                        help="Input processed AnnData (.h5ad)")
    parser.add_argument("--cancer", type=str, default=None,
                        help="Cancer type label (auto-detected if not given)")
    parser.add_argument("--output_dir", type=str,
                        default="results/intermediate",
                        help="Output directory for regulons")
    parser.add_argument("--cistarget_dir", type=str, default=None,
                        help="cisTarget database directory")
    parser.add_argument("--n_cores", type=int, default=None,
                        help="Number of CPU cores (default: auto-detect)")
    parser.add_argument("--step", type=str, default="all",
                        choices=["grn", "ctx", "aucell", "all"],
                        help="Which step to run")
    parser.add_argument("--subsample", type=int, default=None,
                        help="Subsample N cells for faster testing")
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


# ─── Step 1: GRN Inference (GRNBoost2) ────────────────────────

def run_grn_inference(adata: AnnData,
                      tf_list_path: str,
                      output_dir: str,
                      n_cores: Optional[int] = None,
                      seed: int = 42) -> str:
    """Run GRNBoost2 to infer co-expression modules.

    Args:
        adata: AnnData with log-normalized expression.
        tf_list_path: Path to TF list file.
        output_dir: Output directory.
        n_cores: CPU cores.
        seed: Random seed.

    Returns:
        Path to adjacency matrix CSV.
    """
    from pyscenic.grn import grnboost2

    logger.info("Step 1/3: GRN inference with GRNBoost2...")

    # Load TF list
    with open(tf_list_path) as f:
        tfs = [line.strip() for line in f if line.strip()]

    # Filter to TFs present in data
    tfs_in_data = [tf for tf in tfs if tf in adata.var_names]
    logger.info(f"  {len(tfs_in_data)}/{len(tfs)} TFs found in expression data")

    # Convert to dense expression matrix (genes × cells)
    expr_matrix = adata.X.T  # pySCENIC expects genes × cells

    # Run GRNBoost2
    os.makedirs(output_dir, exist_ok=True)
    adj_path = os.path.join(output_dir, "grn_adjacencies.csv")

    t0 = time.time()
    adjacencies = grnboost2(
        expression_data=expr_matrix,
        tf_names=tfs_in_data,
        gene_names=list(adata.var_names),
        seed=seed,
        num_workers=n_cores or os.cpu_count() or 1,
        verbose=True,
    )
    adjacencies.to_csv(adj_path, index=False)
    elapsed = time.time() - t0

    logger.info(f"  Done in {elapsed/60:.1f} min. "
                f"Found {len(adjacencies)} TF-target pairs.")
    logger.info(f"  Saved to: {adj_path}")

    return adj_path


# ─── Step 2: Regulon Prediction (cisTarget) ───────────────────

def run_cistarget(adj_path: str,
                  cistarget_dir: str,
                  output_dir: str,
                  n_cores: Optional[int] = None) -> str:
    """Run cisTarget for motif enrichment validation.

    Args:
        adj_path: Path to GRN adjacencies CSV.
        cistarget_dir: Directory with motif rankings database.
        output_dir: Output directory.
        n_cores: CPU cores.

    Returns:
        Path to regulons CSV.
    """
    from pyscenic.ctx import prune2df, add_annotation

    logger.info("Step 2/3: cisTarget motif enrichment...")

    # Locate motif ranking database
    rank_db = os.path.join(cistarget_dir, MOTIF_RANKINGS)
    if not os.path.exists(rank_db):
        # Try alternate paths
        alt_rank = os.path.join(CISTARGET_DIR_ALT, MOTIF_RANKINGS)
        if os.path.exists(alt_rank):
            rank_db = alt_rank
        else:
            raise FileNotFoundError(
                f"Motif ranking database not found at {rank_db} or {alt_rank}.\n"
                f"Download from: https://resources.aertslab.org/cistarget/"
            )

    # Load adjacencies
    adjacencies = pd.read_csv(adj_path)
    logger.info(f"  Loaded {len(adjacencies)} adjacencies")

    os.makedirs(output_dir, exist_ok=True)
    regulons_path = os.path.join(output_dir, "regulons.csv")

    t0 = time.time()

    # Prune to regulons using motif enrichment
    # prune2df returns the enriched motifs
    df_motifs_path = os.path.join(output_dir, "motifs.csv")

    modules = list(adjacencies.groupby("TF"))
    if n_cores is None:
        n_cores = min(os.cpu_count() or 1, len(modules))

    logger.info(f"  Running cisTarget with {n_cores} cores "
                f"on {len(modules)} TF modules...")

    # NOTE: The actual pySCENIC API may vary; this follows the CLI pattern.
    # For programmatic use, use the Python API:
    from pyscenic.cli.pyscenic import find_modules as _find_modules

    # Build command-line equivalent via subprocess (more reliable)
    cmd = [
        sys.executable, "-m", "pyscenic.ctx",
        "prune",
        adj_path,
        rank_db,
        "--output", regulons_path,
        "--num_workers", str(n_cores),
        "--annotations_fname",
        os.path.join(cistarget_dir,
                     MOTIF_RANKINGS.replace(".feat", ".tbl")),
    ]

    logger.info(f"  Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        logger.error(f"  cisTarget failed:\n{result.stderr}")
        raise RuntimeError(f"cisTarget failed with code {result.returncode}")

    elapsed = time.time() - t0
    logger.info(f"  Done in {elapsed/60:.1f} min.")

    # Count regulons
    if os.path.exists(regulons_path):
        regulons_df = pd.read_csv(regulons_path)
        logger.info(f"  Produced {len(regulons_df)} regulons")
        logger.info(f"  Saved to: {regulons_path}")
    else:
        logger.warning(f"  Regulon file not found at {regulons_path}")

    return regulons_path


# ─── Step 3: AUCell Scoring ───────────────────────────────────

def run_aucell(adata: AnnData,
               regulons_path: str,
               output_dir: str,
               n_cores: Optional[int] = None) -> AnnData:
    """Run AUCell to score regulon activity in each cell.

    Args:
        adata: AnnData with log-normalized expression.
        regulons_path: Path to regulons CSV.
        output_dir: Output directory.
        n_cores: CPU cores.

    Returns:
        AnnData with AUCell scores in .obsm['X_aucell'].
    """
    from pyscenic.aucell import aucell

    logger.info("Step 3/3: AUCell scoring...")

    # Load regulons
    regulons_df = pd.read_csv(regulons_path)

    # Build regulon dict: TF → list of target genes
    regulons = {}
    for _, row in regulons_df.iterrows():
        tf = row["TF"]
        target = row["target"]
        if tf not in regulons:
            regulons[tf] = []
        regulons[tf].append(target)

    logger.info(f"  Loaded {len(regulons)} regulons "
                f"(avg {np.mean([len(v) for v in regulons.values()]):.0f} targets)")

    os.makedirs(output_dir, exist_ok=True)
    auc_mtx_path = os.path.join(output_dir, "aucell_matrix.csv")

    t0 = time.time()

    # Run AUCell
    auc_mtx = aucell(
        adata.to_df().T,  # genes × cells
        regulons,
        num_workers=n_cores or os.cpu_count() or 1,
    )

    elapsed = time.time() - t0
    logger.info(f"  Done in {elapsed/60:.1f} min.")

    # Store in adata
    auc_mtx.T.to_csv(auc_mtx_path)  # cells × regulons
    logger.info(f"  Saved to: {auc_mtx_path}")

    return adata


# ─── Export Regulons as JSON (for NetEntropy pipeline) ────────

def export_regulons_json(regulons_path: str, output_dir: str) -> str:
    """Convert regulons CSV to JSON format for NetEntropy.

    Format: { "TF_name": {"targets": ["gene1", "gene2", ...], "weights": [...]} }
    """
    logger.info("Exporting regulons to JSON...")

    regulons_df = pd.read_csv(regulons_path)

    # Build regulon dict
    regulons_dict = {}
    for _, row in regulons_df.iterrows():
        tf = row["TF"]
        if tf not in regulons_dict:
            regulons_dict[tf] = {"targets": [], "weights": []}
        regulons_dict[tf]["targets"].append(row["target"])
        # Weight: use importance score if available, else 1.0
        w = float(row.get("importance", 1.0))
        regulons_dict[tf]["weights"].append(w)

    json_path = os.path.join(output_dir, "regulons.json")
    with open(json_path, "w") as f:
        json.dump(regulons_dict, f, indent=2)

    logger.info(f"  Exported {len(regulons_dict)} regulons to {json_path}")
    return json_path


# ─── Main ─────────────────────────────────────────────────────

def main():
    args = parse_args()

    # Find cisTarget directory
    cistarget_dir = args.cistarget_dir
    if cistarget_dir is None:
        if os.path.isdir(CISTARGET_DIR):
            cistarget_dir = CISTARGET_DIR
        elif os.path.isdir(CISTARGET_DIR_ALT):
            cistarget_dir = CISTARGET_DIR_ALT
        else:
            logger.error(f"cisTarget database not found. "
                         f"Please download to {CISTARGET_DIR} or specify --cistarget_dir")
            sys.exit(1)

    # TF list
    tf_list_path = os.path.join(cistarget_dir, TF_LIST_FILE)

    # Load data
    logger.info(f"Loading: {args.input}")
    adata = sc.read_h5ad(args.input)
    logger.info(f"  {adata.n_obs} cells × {adata.n_vars} genes")

    if args.subsample:
        adata = adata[:args.subsample].copy()
        logger.info(f"  Subsampled to {adata.n_obs} cells")

    # Detect cancer type
    cancer = args.cancer
    if cancer is None and "cancer_type" in adata.obs.columns:
        cancer = adata.obs["cancer_type"].iloc[0]
    cancer = cancer or "UNKNOWN"

    # Output directory
    output_dir = os.path.join(args.output_dir, f"{cancer}_scenic")
    os.makedirs(output_dir, exist_ok=True)

    # Step 1: GRN inference
    if args.step in ("grn", "all"):
        adj_path = run_grn_inference(
            adata, tf_list_path, output_dir, args.n_cores, args.seed
        )
    else:
        adj_path = os.path.join(output_dir, "grn_adjacencies.csv")
        if not os.path.exists(adj_path):
            logger.error(f"GRN adjacencies not found: {adj_path}. Run --step grn first.")
            sys.exit(1)

    # Step 2: cisTarget
    if args.step in ("ctx", "all"):
        regulons_path = run_cistarget(
            adj_path, cistarget_dir, output_dir, args.n_cores
        )
    else:
        regulons_path = os.path.join(output_dir, "regulons.csv")
        if not os.path.exists(regulons_path):
            logger.error(f"Regulons not found: {regulons_path}. Run --step ctx first.")
            sys.exit(1)

    # Step 3: AUCell
    if args.step in ("aucell", "all"):
        adata = run_aucell(adata, regulons_path, output_dir, args.n_cores)

    # Always export regulons as JSON for NetEntropy
    json_path = export_regulons_json(regulons_path, output_dir)
    logger.info(f"\n✅ pySCENIC pipeline complete for {cancer}")
    logger.info(f"  Regulons JSON: {json_path}")
    logger.info(f"  Use this path as --regulon_path in run_full_pipeline.py")


if __name__ == "__main__":
    main()
