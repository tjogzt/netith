"""
Full Analysis Pipeline: NetEntropy on Real scRNA-seq Cancer Data

Pipeline:
  1. Load cancer scRNA-seq compendium
  2. Preprocess (QC, normalize, select HVGs)
  3. Infer GRN (pySCENIC or correlation-based)
  4. Build per-cell personalized GRNs
  5. Compute per-cell von Neumann entropy
  6. Compute NetITH per patient
  7. Clinical validation (NetITH vs outcome, cancer type comparison)

Usage:
    python scripts/run_full_analysis.py [--subset N] [--method {correlation,pyscenic}]
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import scanpy as sc
import numpy as np
import pandas as pd
import os
import sys
import argparse
import warnings
from pathlib import Path
from typing import Dict, List, Tuple, Optional

warnings.filterwarnings("ignore")

# Add project root
sys.path.insert(0, str(Path(__file__).parent.parent))

from src.network_entropy.von_neumann import batch_von_neumann_entropy
from src.network_entropy.netith import compute_netith, compute_netith_distance
from src.network_entropy.spectral import batch_spectral_entropy


# ─── Configuration ────────────────────────────────────────────

DATA_PATH = str(DATA_ROOT / "scrnaseq_reference/134d34af-cbcd-4837-9310-3d1f83ec6f18.h5ad")
OUTPUT_DIR = Path(str(REPO_ROOT / "results"))
N_HVGS = 2000  # Number of highly variable genes
N_CELLS_MAX = 50000  # Max cells to process (subsample)
MIN_CELLS_PER_PATIENT = 10  # Min cells for patient-level NetITH
MIN_GENES_PER_CELL = 200
MAX_MITO_FRAC = 0.25


# ─── Step 1: Load & Preprocess ────────────────────────────────

def load_and_preprocess(
    data_path: str = DATA_PATH,
    n_cells_max: int = N_CELLS_MAX,
    n_hvgs: int = N_HVGS,
    seed: int = 42,
) -> sc.AnnData:
    """Load the cancer compendium, QC, normalize, select HVGs.

    Returns a preprocessed AnnData ready for GRN inference.
    """
    print("=" * 60)
    print("[Step 1] Loading and preprocessing scRNA-seq data")
    print("=" * 60)

    # Load
    print(f"\nLoading: {data_path}")
    adata = sc.read_h5ad(data_path)
    print(f"  Full shape: {adata.shape}")

    # Use gene symbols if available (the dataset uses Ensembl IDs as var_names)
    if 'feature_name' in adata.var.columns:
        # Create a mapping: Ensembl ID → gene symbol
        adata.var['gene_symbol'] = adata.var['feature_name'].astype(str)
        # Make symbols unique
        dup_mask = adata.var['gene_symbol'].duplicated()
        if dup_mask.any():
            adata.var.loc[dup_mask, 'gene_symbol'] = (
                adata.var.loc[dup_mask, 'gene_symbol'] + '_' +
                adata.var_names[dup_mask].astype(str).str[:8]
            )
        # Set var_names to gene symbols
        adata.var_names = adata.var['gene_symbol'].values
        print(f"  Set gene symbols as var_names. Examples: {list(adata.var_names[:10])}")

    # Ensure gene names are unique
    if not adata.var_names.is_unique:
        adata.var_names_make_unique()

    # Store raw counts if available
    if "counts" in adata.layers:
        adata.raw = adata.copy()
        adata.X = adata.layers["counts"].copy()
    else:
        # Assume X is already counts
        adata.raw = adata.copy()

    # Basic metadata summary
    print(f"\n  Cancer types: {adata.obs['Cancer_type_update'].nunique()}")
    print(f"  Studies: {adata.obs['Study_name'].nunique()}")
    print(f"  Patients (donors): {adata.obs['donor_id'].nunique()}")

    # Filter to cancer types with sufficient cells and outcome data
    print("\n  Filtering to cancer types with outcome data...")
    valid_outcomes = adata.obs['Combined_outcome'].isin(['Favourable', 'Unfavourable'])
    adata = adata[valid_outcomes].copy()
    print(f"  After outcome filter: {adata.shape}")

    # Keep cancer types with at least 500 cells
    ct_counts = adata.obs['Cancer_type_update'].value_counts()
    keep_ct = ct_counts[ct_counts >= 500].index
    adata = adata[adata.obs['Cancer_type_update'].isin(keep_ct)].copy()
    print(f"  After cancer type filter: {adata.shape}")
    print(f"  Remaining cancer types: {list(keep_ct)}")

    # Subsample cells for computational efficiency
    if adata.n_obs > n_cells_max:
        rng = np.random.RandomState(seed)
        # Focus on top donors (most cells) to ensure MIN_CELLS_PER_PATIENT
        donor_counts = adata.obs['donor_id'].value_counts()
        # Filter donors with at least MIN_CELLS_PER_PATIENT cells
        eligible_donors = donor_counts[donor_counts >= MIN_CELLS_PER_PATIENT].index
        adata = adata[adata.obs['donor_id'].isin(eligible_donors)].copy()
        print(f"  After donor filter (≥{MIN_CELLS_PER_PATIENT} cells): {adata.shape}")

        # Stratified by cancer type
        indices = []
        cells_per_ct = n_cells_max // len(keep_ct) if len(keep_ct) > 0 else n_cells_max
        for ct in keep_ct:
            ct_mask = adata.obs['Cancer_type_update'] == ct
            ct_idx = np.where(ct_mask)[0]
            if len(ct_idx) == 0:
                continue
            n_sample = min(len(ct_idx), cells_per_ct)
            sampled = rng.choice(ct_idx, size=n_sample, replace=False)
            indices.extend(sampled.tolist())

        if len(indices) > n_cells_max:
            indices = rng.choice(indices, size=n_cells_max, replace=False)
        adata = adata[indices].copy()
        print(f"  After subsampling: {adata.shape}")
        print(f"  Donors retained: {adata.obs['donor_id'].nunique()}")
        print(f"  Cancer types: {list(adata.obs['Cancer_type_update'].unique())}")

    # QC metrics
    print("\n  Computing QC metrics...")
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True
    )

    # QC filtering
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    adata = adata[adata.obs.pct_counts_mt < MAX_MITO_FRAC * 100, :].copy()
    print(f"  After QC filtering: {adata.shape}")

    # Normalize
    print("\n  Normalizing...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Select HVGs
    print(f"  Selecting {n_hvgs} HVGs...")
    sc.pp.highly_variable_genes(
        adata, n_top_genes=n_hvgs, flavor='seurat_v3',
        batch_key='Study_name',
    )
    adata = adata[:, adata.var.highly_variable].copy()
    print(f"  After HVG selection: {adata.shape}")

    return adata


# ─── Step 2: Correlation-based GRN Inference ──────────────────

def infer_grn_correlation(
    adata: sc.AnnData,
    tf_list: Optional[List[str]] = None,
    min_correlation: float = 0.1,
    max_edges_per_tf: int = 50,
) -> Tuple[pd.DataFrame, List[str]]:
    """Infer GRN using Spearman correlation between TFs and targets.

    Args:
        adata: Preprocessed AnnData (log-normalized, HVGs only).
        tf_list: List of TF gene names. If None, uses a built-in human TF list.
        min_correlation: Minimum absolute correlation for an edge.
        max_edges_per_tf: Maximum number of targets per TF.

    Returns:
        grn_df: DataFrame with columns [TF, target, importance].
        tf_genes: List of TF genes actually used.
    """
    print("\n" + "=" * 60)
    print("[Step 2] Inferring GRN (correlation-based)")
    print("=" * 60)

    # Get or load TF list
    if tf_list is None:
        tf_list = _get_human_tf_list()

    # Intersect with adata genes
    tf_genes = [t for t in tf_list if t in adata.var_names]
    target_genes = list(adata.var_names)
    print(f"  TFs: {len(tf_genes)}, Targets: {len(target_genes)}")

    # Sort: only TFs in HVG set
    tf_indices = [list(adata.var_names).index(t) for t in tf_genes]

    # Compute TF-target correlations
    print("  Computing correlations...")
    expr = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
    if hasattr(expr, 'toarray'):
        expr = expr.toarray()

    tf_expr = expr[:, tf_indices]

    edges = []
    for i, tf_gene in enumerate(tf_genes):
        tf_vec = tf_expr[:, i]
        # Correlate with all genes
        corrs = np.array([
            _spearman_corr(tf_vec, expr[:, j])
            for j in range(len(target_genes))
        ])

        # Top targets by absolute correlation
        abs_corrs = np.abs(corrs)
        top_idx = np.argsort(abs_corrs)[::-1][:max_edges_per_tf]

        for j in top_idx:
            if abs_corrs[j] >= min_correlation and target_genes[j] != tf_gene:
                edges.append({
                    'TF': tf_gene,
                    'target': target_genes[j],
                    'importance': float(np.abs(corrs[j])),
                })

    grn_df = pd.DataFrame(edges)
    if len(grn_df) == 0:
        print("  WARNING: No GRN edges inferred! Check TF list vs gene names.")
        print(f"  TF list sample: {tf_list[:10]}")
        print(f"  Dataset gene sample: {list(target_genes[:10])}")
        return grn_df, tf_genes

    print(f"  Inferred {len(grn_df)} edges")
    print(f"  Unique TFs: {grn_df['TF'].nunique()}")
    print(f"  Unique targets: {grn_df['target'].nunique()}")

    return grn_df, tf_genes


# ─── Step 3: Build Per-cell GRNs ──────────────────────────────

def build_per_cell_grns(
    adata: sc.AnnData,
    grn_df: pd.DataFrame,
    n_neighbors: int = 30,
    n_jobs: int = 1,
) -> np.ndarray:
    """Build personalized GRN for each cell.

    Fast approach: Use global GRN edge weights with per-cell perturbation
    based on the cell's deviation from the mean expression of each TF.

    The perturbation reflects how active each TF is in that specific cell
    compared to the population average.

    Args:
        adata: Preprocessed AnnData.
        grn_df: Global GRN (TF, target, importance).
        n_neighbors: Not used in fast mode (kept for API compatibility).
        n_jobs: Not used.

    Returns:
        adj_matrices: (n_cells, n_genes, n_genes) per-cell GRN adjacency.
    """
    print("\n" + "=" * 60)
    print("[Step 3] Building per-cell GRNs (expression-weighted)")
    print("=" * 60)

    n_cells = adata.n_obs
    n_genes = adata.n_vars
    gene_to_idx = {g: i for i, g in enumerate(adata.var_names)}

    # Build TF → targets mapping from GRN
    tf_to_targets = {}
    for _, row in grn_df.iterrows():
        tf = row['TF']
        target = row['target']
        if tf in gene_to_idx and target in gene_to_idx:
            if tf not in tf_to_targets:
                tf_to_targets[tf] = []
            tf_to_targets[tf].append((
                gene_to_idx[target],
                row['importance'],
            ))

    n_edges = sum(len(v) for v in tf_to_targets.values())
    print(f"  TFs with targets: {len(tf_to_targets)}")
    print(f"  Total edges: {n_edges}")

    # Extract expression matrix
    expr = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
    if hasattr(expr, 'toarray'):
        expr = expr.toarray()

    # Compute mean expression per gene
    mean_expr = expr.mean(axis=0)
    std_expr = expr.std(axis=0) + 1e-10

    # For each cell, weight edges by TF expression relative to mean
    print(f"  Building per-cell GRNs for {n_cells} cells...")
    adj_matrices = np.zeros((n_cells, n_genes, n_genes))

    for c in range(n_cells):
        if (c + 1) % 2000 == 0:
            print(f"    Cell {c + 1}/{n_cells}")

        for tf_gene, targets in tf_to_targets.items():
            tf_idx = gene_to_idx[tf_gene]
            # TF activity score: how over/under-expressed this TF is in this cell
            tf_zscore = (expr[c, tf_idx] - mean_expr[tf_idx]) / std_expr[tf_idx]
            tf_activity = np.clip(1.0 + 0.5 * tf_zscore, 0.1, 3.0)

            for target_idx, base_weight in targets:
                adj_matrices[c, tf_idx, target_idx] = base_weight * tf_activity

    adj_matrices = adj_matrices + adj_matrices.transpose(0, 2, 1)  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
    print(f"  Done. Shape: {adj_matrices.shape}")
    return adj_matrices


# ─── Step 4: Compute Entropy and NetITH ────────────────────────

def compute_entropy_and_netith(
    adj_matrices: np.ndarray,
    adata: sc.AnnData,
    patient_col: str = "donor_id",
    cancer_col: str = "Cancer_type_update",
    outcome_col: str = "Combined_outcome",
) -> pd.DataFrame:
    """Compute per-cell entropy, NetITH per patient, and clinical correlations.

    Args:
        adj_matrices: (n_cells, n_genes, n_genes).
        adata: AnnData with metadata.
        patient_col: Column for patient/sample grouping.
        cancer_col: Column for cancer type.
        outcome_col: Column for clinical outcome.

    Returns:
        DataFrame with per-patient NetITH and metadata.
    """
    print("\n" + "=" * 60)
    print("[Step 4] Computing per-cell entropy and NetITH")
    print("=" * 60)

    n_cells = adj_matrices.shape[0]

    # Compute per-cell entropy (unnormalized Laplacian for better sensitivity)
    print("  Computing per-cell von Neumann entropy...")
    cell_entropies = batch_von_neumann_entropy(
        adj_matrices, normalize_laplacian=False
    )

    # Compute per-cell spectral entropy
    print("  Computing per-cell spectral entropy...")
    cell_spectral = batch_spectral_entropy(
        adj_matrices, normalize_laplacian=False
    )

    # Add to adata
    adata.obs['vn_entropy'] = cell_entropies
    adata.obs['spectral_entropy'] = cell_spectral

    # Per-patient NetITH
    print("  Computing per-patient NetITH...")
    patients = adata.obs[patient_col].unique()
    patient_results = []

    for patient in patients:
        mask = adata.obs[patient_col] == patient
        n_cells_patient = mask.sum()

        if n_cells_patient < MIN_CELLS_PER_PATIENT:
            continue

        patient_entropies = cell_entropies[mask]
        patient_spectral = cell_spectral[mask]
        patient_adjs = adj_matrices[mask]

        # Entropy-based NetITH
        netith_e = compute_netith(patient_entropies)

        # Distance-based NetITH
        netith_d = compute_netith_distance(patient_adjs)

        # Metadata
        cancer_type = adata.obs.loc[mask, cancer_col].mode().iloc[0]
        outcome = adata.obs.loc[mask, outcome_col].mode().iloc[0]

        patient_results.append({
            'patient': patient,
            'cancer_type': cancer_type,
            'outcome': outcome,
            'n_cells': n_cells_patient,
            'netith_e': netith_e['netith'],
            'netith_e_norm': netith_e['netith_normalized'],
            'mean_vn': netith_e['mean_entropy'],
            'var_vn': netith_e['var_entropy'],
            'skew_vn': netith_e['skewness'],
            'netith_d': netith_d['netith_d'],
            'netith_d_entropy': netith_d['netith_d_entropy'],
            'mean_dist': netith_d['mean_distance'],
            'std_dist': netith_d['std_distance'],
        })

    results_df = pd.DataFrame(patient_results)
    print(f"  Computed NetITH for {len(results_df)} patients")

    return results_df


# ─── Step 5: Clinical Validation ──────────────────────────────

def clinical_validation(results_df: pd.DataFrame):
    """Analyze NetITH vs. clinical outcomes.

    Tests:
      1. NetITH difference between Favourable vs Unfavourable outcome
      2. NetITH variation across cancer types
      3. NetITH correlation with outcome (logistic regression)
    """
    print("\n" + "=" * 60)
    print("[Step 5] Clinical Validation")
    print("=" * 60)

    from scipy.stats import mannwhitneyu, kruskal
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler

    df = results_df.copy()

    if len(df) == 0:
        print("\n  No patients with sufficient cells for NetITH computation.")
        print("  Consider increasing --subset or reducing MIN_CELLS_PER_PATIENT.")
        return df

    # Only patients with clear outcome
    df_valid = df[df['outcome'].isin(['Favourable', 'Unfavourable'])].copy()
    df_valid['outcome_binary'] = (df_valid['outcome'] == 'Unfavourable').astype(int)

    print(f"\n  Patients with outcome data: {len(df_valid)}")
    print(f"    Favourable:   {(df_valid['outcome'] == 'Favourable').sum()}")
    print(f"    Unfavourable: {(df_valid['outcome'] == 'Unfavourable').sum()}")

    # Test 1: NetITH_E by outcome
    print("\n  [Test 1] NetITH_E vs Outcome")
    fav = df_valid[df_valid['outcome'] == 'Favourable']['netith_e']
    unfav = df_valid[df_valid['outcome'] == 'Unfavourable']['netith_e']

    stat, p = mannwhitneyu(fav, unfav, alternative='two-sided')
    print(f"    Favourable:   mean={fav.mean():.4f}, std={fav.std():.4f}")
    print(f"    Unfavourable: mean={unfav.mean():.4f}, std={unfav.std():.4f}")
    print(f"    Mann-Whitney U: stat={stat:.2f}, p={p:.4f}")

    # Test 2: NetITH_D by outcome
    print("\n  [Test 2] NetITH_D vs Outcome")
    fav_d = df_valid[df_valid['outcome'] == 'Favourable']['netith_d']
    unfav_d = df_valid[df_valid['outcome'] == 'Unfavourable']['netith_d']

    stat_d, p_d = mannwhitneyu(fav_d, unfav_d, alternative='two-sided')
    print(f"    Favourable:   mean={fav_d.mean():.4f}, std={fav_d.std():.4f}")
    print(f"    Unfavourable: mean={unfav_d.mean():.4f}, std={unfav_d.std():.4f}")
    print(f"    Mann-Whitney U: stat={stat_d:.2f}, p={p_d:.4f}")

    # Test 3: NetITH by cancer type
    print("\n  [Test 3] NetITH_E across cancer types")
    ct_groups = [g['netith_e'].values for _, g in df_valid.groupby('cancer_type')
                 if len(g) >= 3]
    if len(ct_groups) >= 2:
        h_stat, h_p = kruskal(*ct_groups)
        print(f"    Kruskal-Wallis: H={h_stat:.2f}, p={h_p:.4f}")
        for ct in df_valid['cancer_type'].unique():
            ct_df = df_valid[df_valid['cancer_type'] == ct]
            if len(ct_df) >= 3:
                print(f"    {ct}: mean={ct_df['netith_e'].mean():.4f}, "
                      f"n={len(ct_df)}")

    # Test 4: Logistic regression
    print("\n  [Test 4] Logistic regression: NetITH predicting outcome")
    if len(df_valid) >= 10:
        features = ['netith_e', 'netith_d', 'mean_vn', 'var_vn']
        X = df_valid[features].values
        y = df_valid['outcome_binary'].values

        # Standardize
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(X)

        lr = LogisticRegression(penalty='l2', C=1.0, random_state=42)
        lr.fit(X_scaled, y)

        print(f"    Features: {features}")
        for i, feat in enumerate(features):
            print(f"    {feat}: coef={lr.coef_[0][i]:.4f}")
        print(f"    Intercept: {lr.intercept_[0]:.4f}")
        print(f"    Training accuracy: {lr.score(X_scaled, y):.4f}")

    return df_valid


# ─── Helpers ──────────────────────────────────────────────────

def _spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Compute Spearman correlation between two vectors."""
    from scipy.stats import spearmanr
    # Handle constant vectors
    if np.std(x) < 1e-10 or np.std(y) < 1e-10:
        return 0.0
    corr, _ = spearmanr(x, y)
    return float(corr) if np.isfinite(corr) else 0.0


def _get_human_tf_list() -> List[str]:
    """Get a list of human transcription factors.

    Uses the Lambert et al. (2018) TF census and other databases.
    Falls back to a curated short list if full list unavailable.
    """
    # Try to load from file first
    tf_file = Path(str(REPO_ROOT / "data/external/human_tfs.txt"))
    if tf_file.exists():
        with open(tf_file) as f:
            return [line.strip() for line in f if line.strip()]

    # Built-in curated list of well-known human TFs with high confidence
    return [
        "AR", "ARNT", "ARNT2", "ATF1", "ATF2", "ATF3", "ATF4", "ATF5",
        "ATF6", "BACH1", "BACH2", "BATF", "BATF2", "BCL6", "BHLHE40",
        "BHLHE41", "CDX1", "CDX2", "CEBPA", "CEBPB", "CEBPD", "CEBPG",
        "CREB1", "CREB3", "CREB5", "CTCF", "CTCFL", "DBP", "DDIT3",
        "DLX1", "DLX2", "E2F1", "E2F2", "E2F3", "E2F4", "E2F5", "E2F6",
        "E2F7", "E2F8", "EGR1", "EGR2", "EGR3", "ELF1", "ELF3", "ELF4",
        "ELF5", "ELK1", "ELK3", "ELK4", "EPAS1", "ERG", "ESR1", "ESR2",
        "ETS1", "ETS2", "ETV1", "ETV4", "ETV5", "ETV6", "ETV7", "FOS",
        "FOSB", "FOSL1", "FOSL2", "FOXA1", "FOXA2", "FOXA3", "FOXC1",
        "FOXC2", "FOXD3", "FOXF1", "FOXF2", "FOXG1", "FOXH1", "FOXJ3",
        "FOXK1", "FOXK2", "FOXL1", "FOXM1", "FOXO1", "FOXO3", "FOXO4",
        "FOXP1", "FOXP2", "FOXP3", "FOXP4", "GABPA", "GATA1", "GATA2",
        "GATA3", "GATA4", "GATA5", "GATA6", "GFI1", "GFI1B", "GLI1",
        "GLI2", "GLI3", "GRHL1", "GRHL2", "GRHL3", "HAND1", "HAND2",
        "HES1", "HES2", "HES3", "HES4", "HES5", "HES6", "HES7",
        "HEY1", "HEY2", "HIF1A", "HINFP", "HLF", "HMGA1", "HMGA2",
        "HNF1A", "HNF1B", "HNF4A", "HNF4G", "HOXA1", "HOXA10", "HOXA13",
        "HOXA2", "HOXA5", "HOXA7", "HOXA9", "HOXB13", "HOXB2", "HOXB4",
        "HOXB7", "HOXC4", "HOXC6", "HOXD9", "HSF1", "HSF2", "HSF4",
        "ID1", "ID2", "ID3", "ID4", "IRF1", "IRF2", "IRF3", "IRF4",
        "IRF5", "IRF6", "IRF7", "IRF8", "IRF9", "JUN", "JUNB", "JUND",
        "KLF1", "KLF10", "KLF11", "KLF12", "KLF13", "KLF2", "KLF3",
        "KLF4", "KLF5", "KLF6", "KLF7", "KLF8", "KLF9", "LEF1", "MAF",
        "MAFA", "MAFB", "MAFF", "MAFG", "MAFK", "MAX", "MECOM", "MEF2A",
        "MEF2B", "MEF2C", "MEF2D", "MITF", "MLX", "MLXIPL", "MNT",
        "MSC", "MXD1", "MXD3", "MXD4", "MXI1", "MYB", "MYBL2", "MYC",
        "MYCN", "MYF5", "MYF6", "MYOD1", "MYOG", "MZF1", "NANOG",
        "NEUROD1", "NEUROD2", "NEUROG2", "NFAT5", "NFATC1", "NFATC2",
        "NFATC3", "NFE2", "NFE2L1", "NFE2L2", "NFE2L3", "NFIA", "NFIB",
        "NFIC", "NFIL3", "NFIX", "NFKB1", "NFKB2", "NFYA", "NFYB",
        "NFYC", "NKX2-1", "NKX3-1", "NKX6-1", "NOTCH1", "NOTCH2",
        "NOTCH3", "NOTCH4", "NPAS2", "NR0B1", "NR1D1", "NR1D2",
        "NR1H2", "NR1H3", "NR1H4", "NR1I2", "NR2C2", "NR2F1", "NR2F2",
        "NR2F6", "NR3C1", "NR4A1", "NR4A2", "NR5A1", "NR5A2", "NRF1",
        "OLIG1", "OLIG2", "P53", "PAX2", "PAX5", "PAX6", "PAX8",
        "PBX1", "PBX2", "PBX3", "PDX1", "PEX2", "PLAG1", "PLAGL1",
        "PLAGL2", "POU2F1", "POU2F2", "POU3F1", "POU3F2", "POU5F1",
        "PPARA", "PPARD", "PPARG", "PRDM1", "PRDM14", "PRDM2", "PROX1",
        "RARA", "RARB", "RARG", "RB1", "RBL1", "RBL2", "REL", "RELA",
        "RELB", "REST", "RFX1", "RFX2", "RFX3", "RFX5", "RFX7",
        "RORA", "RORC", "RUNX1", "RUNX2", "RUNX3", "RXRA", "RXRB",
        "RXRG", "SALL1", "SALL4", "SATB1", "SMAD1", "SMAD2", "SMAD3",
        "SMAD4", "SMAD5", "SMAD7", "SMAD9", "SNAI1", "SNAI2", "SOX10",
        "SOX17", "SOX2", "SOX4", "SOX5", "SOX6", "SOX8", "SOX9",
        "SP1", "SP2", "SP3", "SP4", "SPI1", "SPIB", "SREBF1", "SREBF2",
        "SRF", "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B",
        "STAT6", "TAF1", "TAL1", "TBP", "TBX21", "TBX3", "TBX5",
        "TCF3", "TCF4", "TCF7", "TCF7L1", "TCF7L2", "TEAD1", "TEAD2",
        "TEAD3", "TEAD4", "TFAP2A", "TFAP2C", "TFAP4", "TFCP2",
        "TFDP1", "TFE3", "TFEB", "TFEC", "TGIF1", "THAP1", "THRA",
        "THRB", "TP53", "TP63", "TP73", "TWIST1", "TWIST2", "USF1",
        "USF2", "USF3", "VDR", "WT1", "XBP1", "YBX1", "YY1", "YY2",
        "ZBTB14", "ZBTB16", "ZBTB17", "ZBTB33", "ZBTB7A", "ZBTB7B",
        "ZEB1", "ZEB2", "ZFX", "ZKSCAN1", "ZNF143", "ZNF217", "ZNF263",
        "ZNF274", "ZNF281", "ZNF384", "ZNF423", "ZNF444", "ZNF639",
        "ZNF652", "ZNF750", "ZNF76", "ZNF83", "ZSCAN4",
    ]


# ─── Main Pipeline ────────────────────────────────────────────

def run_full_pipeline(
    data_path: str = DATA_PATH,
    output_dir: str = None,
    n_cells_max: int = N_CELLS_MAX,
    n_hvgs: int = N_HVGS,
    method: str = "correlation",
    seed: int = 42,
):
    """Run the complete NetEntropy analysis pipeline."""
    if output_dir is None:
        output_dir = str(OUTPUT_DIR)
    os.makedirs(output_dir, exist_ok=True)

    print("╔══════════════════════════════════════════════════════════╗")
    print("║     NetEntropy: Full Analysis Pipeline                   ║")
    print("║     Tumor Heterogeneity via Network Entropy              ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print(f"\nData: {data_path}")
    print(f"Output: {output_dir}")
    print(f"Method: {method}")
    print(f"Max cells: {n_cells_max}, HVGs: {n_hvgs}")

    # Step 1: Load & Preprocess
    adata = load_and_preprocess(
        data_path=data_path,
        n_cells_max=n_cells_max,
        n_hvgs=n_hvgs,
        seed=seed,
    )
    adata.write_h5ad(os.path.join(output_dir, "01_preprocessed.h5ad"))
    print(f"\n  Saved: {output_dir}/01_preprocessed.h5ad")

    # Step 2: Infer GRN
    grn_df, tf_genes = infer_grn_correlation(adata)
    grn_df.to_csv(os.path.join(output_dir, "02_grn_edges.csv"), index=False)
    print(f"\n  Saved: {output_dir}/02_grn_edges.csv")

    # Step 3: Build per-cell GRNs
    if len(grn_df) == 0:
        print("\n⚠️  No GRN edges — skipping per-cell GRN construction.")
        print("Pipeline cannot proceed without a valid GRN.")
        return None
    adj_matrices = build_per_cell_grns(adata, grn_df)

    # Save a subset of adjacency matrices
    np.savez_compressed(
        os.path.join(output_dir, "03_per_cell_grns.npz"),
        adj_matrices=adj_matrices[:min(1000, adj_matrices.shape[0])],
    )
    print(f"\n  Saved (subset): {output_dir}/03_per_cell_grns.npz")

    # Step 4: Compute NetITH
    results_df = compute_entropy_and_netith(adj_matrices, adata)
    results_df.to_csv(os.path.join(output_dir, "04_netith_results.csv"), index=False)
    print(f"\n  Saved: {output_dir}/04_netith_results.csv")

    # Step 5: Clinical Validation
    valid_df = clinical_validation(results_df)

    # Save validation results
    summary = {
        'n_patients': len(results_df),
        'n_valid_outcome': len(valid_df),
        'cancer_types': list(results_df['cancer_type'].unique()),
        'method': method,
        'n_hvgs': n_hvgs,
        'n_cells_max': n_cells_max,
    }

    import json
    with open(os.path.join(output_dir, "05_summary.json"), 'w') as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"\n  Saved: {output_dir}/05_summary.json")

    print("\n" + "=" * 60)
    print("Pipeline complete!")
    print("=" * 60)

    return adata, grn_df, adj_matrices, results_df, valid_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="NetEntropy Full Pipeline")
    parser.add_argument("--subset", type=int, default=N_CELLS_MAX,
                        help="Max cells to process")
    parser.add_argument("--hvgs", type=int, default=N_HVGS,
                        help="Number of HVGs")
    parser.add_argument("--method", type=str, default="correlation",
                        choices=["correlation", "pyscenic"])
    parser.add_argument("--output", type=str, default=None,
                        help="Output directory")
    parser.add_argument("--seed", type=int, default=42)

    args = parser.parse_args()

    run_full_pipeline(
        data_path=DATA_PATH,
        output_dir=args.output,
        n_cells_max=args.subset,
        n_hvgs=args.hvgs,
        method=args.method,
        seed=args.seed,
    )
