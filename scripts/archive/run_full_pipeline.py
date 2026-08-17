#!/usr/bin/env python3
"""
Full NetEntropy Pipeline Runner

Usage:
    python scripts/run_full_pipeline.py --cancer LUAD --data_path data/processed/
    python scripts/run_full_pipeline.py --all --n_jobs 8

Stages:
    1. Preprocess scRNA-seq data (if not already done)
    2. Run pySCENIC GRN inference (if not already done)
    3. Build per-cell GRNs
    4. Compute network entropies (von Neumann, spectral, structural)
    5. Compute NetITH scores per sample
    6. Benchmark against traditional ITH metrics
    7. Survival analysis
    8. Therapy optimization
"""

import argparse
import os
import sys
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

# Add project root to path
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from src.network_entropy.von_neumann import batch_von_neumann_entropy
from src.network_entropy.spectral import batch_spectral_entropy
from src.network_entropy.structural import batch_structural_entropy
from src.network_entropy.netith import compute_netith_per_sample
from src.grn_inference.per_cell_grn import batch_build_grns


CANCER_TYPES = ["LUAD", "SKCM", "GBM", "BRCA", "COAD"]


def parse_args():
    parser = argparse.ArgumentParser(description="NetEntropy Pipeline")
    parser.add_argument(
        "--cancer", type=str, default=None, help="Cancer type (e.g., LUAD)"
    )
    parser.add_argument(
        "--all", action="store_true", help="Run on all cancer types"
    )
    parser.add_argument(
        "--data_path",
        type=str,
        default="data/processed/",
        help="Path to processed scRNA-seq data",
    )
    parser.add_argument(
        "--output_path",
        type=str,
        default="results/",
        help="Path for output files",
    )
    parser.add_argument(
        "--n_jobs", type=int, default=1, help="Number of parallel jobs"
    )
    parser.add_argument(
        "--n_cells_max",
        type=int,
        default=None,
        help="Max cells to process (for testing)",
    )
    parser.add_argument(
        "--regulon_path",
        type=str,
        default="results/intermediate/regulons.json",
        help="Path to precomputed regulons",
    )
    parser.add_argument(
        "--skip_grn", action="store_true", help="Skip GRN inference"
    )
    parser.add_argument(
        "--skip_entropy",
        action="store_true",
        help="Skip entropy computation (use cached)",
    )
    return parser.parse_args()


def stage1_load_data(data_path, cancer_type):
    """Load and validate processed scRNA-seq data."""
    adata_path = os.path.join(
        data_path, f"{cancer_type.lower()}_processed.h5ad"
    )
    if not os.path.exists(adata_path):
        raise FileNotFoundError(
            f"Processed data not found: {adata_path}\n"
            f"Run preprocessing first: scripts/00_download_data.sh"
        )

    print(f"[Stage 1] Loading {cancer_type} data from {adata_path}...")
    adata = sc.read_h5ad(adata_path)
    print(f"  Cells: {adata.n_obs}, Genes: {adata.n_vars}")

    return adata


def stage2_load_regulons(regulon_path):
    """Load precomputed pySCENIC regulons."""
    if not os.path.exists(regulon_path):
        raise FileNotFoundError(
            f"Regulon file not found: {regulon_path}\n"
            f"Run pySCENIC first: scripts/02_run_pyscenic.py"
        )

    print(f"[Stage 2] Loading regulons from {regulon_path}...")
    with open(regulon_path, "r") as f:
        regulons = json.load(f)
    print(f"  Regulons: {len(regulons)} TFs")
    return regulons


def stage3_build_grns(
    adata, regulons, gene_list, n_cells_max, n_jobs
):
    """Build per-cell GRN adjacency matrices."""
    print(f"[Stage 3] Building per-cell GRNs...")
    n_cells = adata.n_obs
    if n_cells_max:
        n_cells = min(n_cells, n_cells_max)
        print(f"  Subsampling to {n_cells} cells")

    cell_indices = list(range(n_cells))

    t0 = time.time()
    grns = batch_build_grns(
        regulons=regulons,
        expr_matrix=adata.X,
        gene_list=gene_list,
        cell_indices=cell_indices,
        k_neighbors=30,
        n_jobs=n_jobs,
    )
    elapsed = time.time() - t0
    print(f"  Built {len(grns)} GRNs in {elapsed:.1f}s "
          f"({elapsed/len(grns):.2f}s/cell)")

    return np.array(grns), cell_indices


def stage4_compute_entropies(
    grns, cell_indices, adata, n_jobs
):
    """Compute network entropies for all cells."""
    print(f"[Stage 4] Computing network entropies...")

    # von Neumann entropy
    t0 = time.time()
    vn_entropies = batch_von_neumann_entropy(grns, n_jobs=n_jobs)
    print(f"  von Neumann: {time.time()-t0:.1f}s")

    # Spectral entropy
    t0 = time.time()
    spec_entropies = batch_spectral_entropy(grns, n_jobs=n_jobs)
    print(f"  Spectral:    {time.time()-t0:.1f}s")

    # Structural entropy (slower, may subset)
    t0 = time.time()
    struct_entropies = batch_structural_entropy(
        grns[: min(1000, len(grns))], n_jobs=n_jobs
    )
    print(f"  Structural:  {time.time()-t0:.1f}s (sampled)")

    return {
        "von_neumann": vn_entropies,
        "spectral": spec_entropies,
        "structural": struct_entropies,
    }


def stage5_compute_netith(entropies, adata, cell_indices):
    """Compute NetITH scores per sample."""
    print(f"[Stage 5] Computing NetITH scores...")

    # Get sample labels
    if "sample_id" in adata.obs.columns:
        sample_labels = adata.obs["sample_id"].values[cell_indices]
    elif "patient" in adata.obs.columns:
        sample_labels = adata.obs["patient"].values[cell_indices]
    else:
        print("  Warning: No sample_id column, using 'all' as sample")
        sample_labels = ["all"] * len(cell_indices)

    netith_results = compute_netith_per_sample(
        entropies["von_neumann"], list(sample_labels)
    )

    return netith_results


def main():
    args = parse_args()

    cancer_types = CANCER_TYPES if args.all else [args.cancer]
    if not args.cancer and not args.all:
        raise ValueError("Specify --cancer or --all")

    all_results = {}

    for cancer_type in cancer_types:
        print(f"\n{'='*60}")
        print(f"Processing: {cancer_type}")
        print(f"{'='*60}")

        # Stage 1: Load data
        adata = stage1_load_data(args.data_path, cancer_type)
        gene_list = list(adata.var_names)

        # Stage 2: Load regulons
        regulons = stage2_load_regulons(args.regulon_path)

        # Stage 3: Build per-cell GRNs
        grns, cell_indices = stage3_build_grns(
            adata, regulons, gene_list, args.n_cells_max, args.n_jobs
        )

        # Stage 4: Compute entropies
        entropies = stage4_compute_entropies(
            grns, cell_indices, adata, args.n_jobs
        )

        # Stage 5: Compute NetITH
        netith = stage5_compute_netith(entropies, adata, cell_indices)

        # Save results
        os.makedirs(args.output_path, exist_ok=True)

        # Save per-cell entropies
        entropy_df = pd.DataFrame(
            {
                "cell_index": cell_indices,
                "vn_entropy": entropies["von_neumann"],
                "spec_entropy": entropies["spectral"],
            }
        )
        entropy_path = os.path.join(
            args.output_path, "intermediate",
            f"{cancer_type}_cell_entropies.csv"
        )
        os.makedirs(os.path.dirname(entropy_path), exist_ok=True)
        entropy_df.to_csv(entropy_path, index=False)

        # Save NetITH
        netith_df = pd.DataFrame(netith_results).T
        netith_path = os.path.join(
            args.output_path, "tables",
            f"{cancer_type}_netith.csv"
        )
        os.makedirs(os.path.dirname(netith_path), exist_ok=True)
        netith_df.to_csv(netith_path)

        all_results[cancer_type] = {
            "n_cells": len(cell_indices),
            "netith": netith,
        }

        print(f"  Results saved to {args.output_path}")

    # Final summary
    print(f"\n{'='*60}")
    print("Pipeline Complete!")
    print(f"{'='*60}")
    for ct, res in all_results.items():
        n_samples = len(res["netith"])
        print(f"  {ct}: {res['n_cells']} cells, {n_samples} samples")

    print("\nNext steps:")
    print("  1. Explore in notebooks/exploratory/")
    print("  2. Run benchmarking: scripts/03_benchmark_ith.py")
    print("  3. Run survival analysis: scripts/04_survival_analysis.py")
    print("  4. Run therapy optimization: scripts/05_therapy_optimization.py")


if __name__ == "__main__":
    main()
