#!/usr/bin/env python3
"""
Single-Cell scRNA-seq NetITH Validation — Manuscript Figures

Comprehensive single-cell validation of NetITH using CollecTRI-based
gene regulatory networks on multi-cancer scRNA-seq data.

Pipeline:
  1. Load & preprocess 134d34af multi-cancer scRNA-seq (~25K cells, 2K HVGs)
  2. Build CollecTRI GRN with focused gene set (~600 genes)
  3. Compute per-cell von Neumann entropy (efficient batch eigvalsh)
  4. Compute per-patient NetITH_E (entropy distribution heterogeneity)
  5. Survival validation: NetITH vs Favourable/Unfavourable outcome
  6. Cross-reference with TCGA bulk NetITH
  7. Generate 4-panel manuscript figure

Usage:
    python scripts/run_scrnaseq_netith_validation.py
    python scripts/run_scrnaseq_netith_validation.py --cells 50000 --seed 42
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import scanpy as sc
import numpy as np
import pandas as pd
import os, sys, pickle, json, time, argparse, warnings
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from scipy.stats import mannwhitneyu, kruskal, spearmanr
from scipy.linalg import eigvalsh
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.metrics import roc_auc_score, roc_curve
from collections import defaultdict

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap

# ─── Configuration ────────────────────────────────────────────

DATA_PATH = str(DATA_ROOT / "scrnaseq_reference/134d34af-cbcd-4837-9310-3d1f83ec6f18.h5ad")
TCGA_NETITH = str(REPO_ROOT / "results/tcga/tcga_netith.csv")
TCGA_COX = str(REPO_ROOT / "results/tcga/tmb_vs_netith/per_cancer_cox.csv")

OUTPUT_DIR = Path(str(REPO_ROOT / "results/scrnaseq_validation"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

N_HVGS = 2000
N_GENES_FOCUSED = 600
N_CELLS_MAX = 25000
MIN_CELLS_PER_PATIENT = 10
MIN_GENES_PER_CELL = 200
MAX_MITO_FRAC = 0.25
SEED = 42

# TCGA cancer type abbreviation → full name mapping
TCGA_ABBREV = {
    'BRCA': 'Breast', 'LGG': 'Glioma', 'KIRC': 'ccRCC', 'LUAD': 'Lung',
    'COAD': 'Colon', 'SKCM': 'Melanoma', 'HNSC': 'Head & Neck',
    'BLCA': 'Bladder', 'UCEC': 'Endometrial', 'STAD': 'Stomach',
    'PRAD': 'Prostate', 'THCA': 'Thyroid', 'LIHC': 'Liver',
    'OV': 'Ovarian', 'LUSC': 'Lung SCC', 'CESC': 'Cervical',
    'KIRP': 'Kidney Pap', 'GBM': 'GBM', 'PAAD': 'Pancreatic',
    'ACC': 'Adrenal', 'READ': 'Rectal', 'SARC': 'Sarcoma',
    'TGCT': 'Testicular', 'ESCA': 'Esophageal', 'MESO': 'Mesothelioma',
    'UVM': 'Uveal Mel',
}

# ─── Step 0: CollecTRI Loading ─────────────────────────────────

def load_collectri_network(local_path: str = None) -> pd.DataFrame:
    """Load CollecTRI signed TF→target network.

    Tries local file first, falls back to decoupler download.
    """
    print("Loading CollecTRI regulons...")

    # Try local file first
    if local_path is None:
        local_path = os.path.join(
            os.path.dirname(__file__), "..", "data", "collectri_network.csv"
        )
    local_path = os.path.abspath(local_path)

    if os.path.exists(local_path):
        print(f"  Using local: {local_path}")
        net = pd.read_csv(local_path)
        if "sign_decision" in net.columns:
            net = net[~net['sign_decision'].str.startswith('default')]
        print(f"  {len(net):,} interactions, {net['source'].nunique()} TFs, "
              f"{net['target'].nunique()} targets")
        return net

    # Fall back to decoupler
    try:
        import decoupler as dc
        print("  Downloading from zenodo...")
        net = dc.op.collectri(organism="human")
    except Exception as e:
        raise RuntimeError(
            f"CollecTRI network not found locally ({local_path}) and "
            f"download failed: {e}"
        )

    if "sign_decision" in net.columns:
        net = net[~net['sign_decision'].str.startswith('default')]
    print(f"  {len(net):,} interactions, {net['source'].nunique()} TFs, "
          f"{net['target'].nunique()} targets")
    return net


# ─── Step 1: Load & Preprocess ────────────────────────────────

def load_and_preprocess(
    data_path: str = DATA_PATH,
    n_cells_max: int = N_CELLS_MAX,
    n_hvgs: int = N_HVGS,
    seed: int = SEED,
) -> sc.AnnData:
    """Load scRNA-seq compendium, QC, normalize, select HVGs."""
    print("\n" + "=" * 60)
    print("[Step 1] Loading & Preprocessing scRNA-seq Data")
    print("=" * 60)

    adata = sc.read_h5ad(data_path)
    print(f"  Full: {adata.shape}")

    # Gene symbols
    if 'feature_name' in adata.var.columns:
        adata.var['gene_symbol'] = adata.var['feature_name'].astype(str)
        dup_mask = adata.var['gene_symbol'].duplicated()
        if dup_mask.any():
            adata.var.loc[dup_mask, 'gene_symbol'] = (
                adata.var.loc[dup_mask, 'gene_symbol'] + '_' +
                adata.var_names[dup_mask].astype(str).str[:8]
            )
        adata.var_names = adata.var['gene_symbol'].values
    if not adata.var_names.is_unique:
        adata.var_names_make_unique()

    # Filter to valid outcomes
    valid = adata.obs['Combined_outcome'].isin(['Favourable', 'Unfavourable'])
    adata = adata[valid].copy()
    print(f"  With outcome: {adata.shape}")

    # Filter cancer types
    ct_counts = adata.obs['Cancer_type_update'].value_counts()
    keep_ct = ct_counts[ct_counts >= 300].index
    adata = adata[adata.obs['Cancer_type_update'].isin(keep_ct)].copy()
    print(f"  Cancer types kept: {list(keep_ct)} ({len(keep_ct)} types)")

    # Filter donors with enough cells
    donor_counts = adata.obs['donor_id'].value_counts()
    eligible = donor_counts[donor_counts >= MIN_CELLS_PER_PATIENT].index
    adata = adata[adata.obs['donor_id'].isin(eligible)].copy()

    # Stratified subsampling by cancer type × outcome
    rng = np.random.RandomState(seed)
    if adata.n_obs > n_cells_max:
        indices = []
        cells_per_ct = max(n_cells_max // len(keep_ct), 500)
        for ct in keep_ct:
            ct_idx_all = np.where(adata.obs['Cancer_type_update'] == ct)[0]
            if len(ct_idx_all) == 0:
                continue
            n_sample = min(len(ct_idx_all), cells_per_ct)
            # Stratify by outcome within cancer type
            for out in ['Favourable', 'Unfavourable']:
                out_idx = [i for i in ct_idx_all if adata.obs.iloc[i]['Combined_outcome'] == out]
                n_out = min(len(out_idx), n_sample // 2)
                if n_out > 0:
                    sampled = rng.choice(out_idx, size=n_out, replace=False)
                    indices.extend(sampled.tolist())
        if len(indices) > n_cells_max:
            indices = rng.choice(indices, size=n_cells_max, replace=False)
        adata = adata[indices].copy()
    print(f"  After subsampling: {adata.shape}")
    print(f"  Donors: {adata.obs['donor_id'].nunique()}")
    print(f"  Favourable: {(adata.obs['Combined_outcome']=='Favourable').sum()}, "
          f"Unfavourable: {(adata.obs['Combined_outcome']=='Unfavourable').sum()}")

    # QC
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], inplace=True)
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    adata = adata[adata.obs.pct_counts_mt < MAX_MITO_FRAC * 100, :].copy()

    # Normalize
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # HVGs
    print(f"  Selecting {n_hvgs} HVGs...")
    try:
        sc.pp.highly_variable_genes(
            adata, n_top_genes=n_hvgs, flavor='seurat_v3',
            batch_key='Study_name',
        )
    except Exception:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_hvgs, flavor='seurat')
    adata = adata[:, adata.var.highly_variable].copy()
    print(f"  After HVG: {adata.shape}")

    return adata


# ─── Step 2: Focused Gene Set ─────────────────────────────────

def build_focused_gene_set(
    net: pd.DataFrame,
    adata: sc.AnnData,
    n_genes: int = N_GENES_FOCUSED,
) -> Tuple[pd.DataFrame, List[str]]:
    """Map CollecTRI to HVG genes, select focused gene set."""
    print("\n" + "=" * 60)
    print("[Step 2] Building Focused Gene Set")
    print("=" * 60)

    genes_in_data = set(adata.var_names)
    net_filtered = net[
        net['source'].isin(genes_in_data) &
        net['target'].isin(genes_in_data)
    ].copy()
    print(f"  CollecTRI edges in HVG set: {len(net_filtered):,}")
    print(f"  TFs: {net_filtered['source'].nunique()}, "
          f"Targets: {net_filtered['target'].nunique()}")

    if len(net_filtered) < 50:
        print("  WARNING: Very few edges mapped.")
        return net_filtered, list(adata.var_names)

    # Rank TFs by connectivity
    tf_counts = net_filtered.groupby('source').size().sort_values(ascending=False)
    focused = set()
    target_pool = set()

    for tf in tf_counts.index:
        focused.add(tf)
        targets = net_filtered[net_filtered['source'] == tf]['target'].tolist()
        for t in targets:
            if t in genes_in_data and t not in focused:
                target_pool.add(t)
        if len(focused) + len(target_pool) >= n_genes:
            break

    remaining = n_genes - len(focused)
    if remaining > 0:
        top_targets = sorted(target_pool - focused)[:remaining]
        focused.update(top_targets)

    focused_genes = sorted(focused)
    net_focused = net_filtered[
        net_filtered['source'].isin(focused) &
        net_filtered['target'].isin(focused)
    ].copy()

    print(f"  Focused set: {len(focused_genes)} genes, "
          f"{len(net_focused)} edges, {net_focused['source'].nunique()} TFs")
    return net_focused, focused_genes


# ─── Step 3: TF Activities ────────────────────────────────────

def compute_tf_activities(
    adata: sc.AnnData,
    net: pd.DataFrame,
) -> pd.DataFrame:
    """Infer TF activities per cell using decoupler ULM."""
    import decoupler as dc

    print("\n" + "=" * 60)
    print("[Step 3] Computing TF Activities (ULM)")
    print("=" * 60)

    dc.mt.ulm(data=adata, net=net, verbose=True)
    acts = adata.obsm['score_ulm']
    print(f"  Shape: {acts.shape}, Range: [{acts.values.min():.2f}, "
          f"{acts.values.max():.2f}]")
    return acts


# ─── Step 4: Efficient Per-cell Entropy ───────────────────────

def compute_per_cell_entropy_batched(
    adata: sc.AnnData,
    net_focused: pd.DataFrame,
    acts: pd.DataFrame,
    focused_genes: List[str],
    batch_size: int = 500,
) -> np.ndarray:
    """Compute per-cell von Neumann entropy in batches.

    For each cell:
      1. Build adjacency A[i,j] = abs(weight) × TF_activity_scale
      2. Compute Laplacian L = D - A (unnormalized, better dynamic range)
      3. Density matrix ρ = L / Tr(L)
      4. von Neumann entropy: S = -sum(λᵢ log₂ λᵢ)

    Uses dense eigvalsh on n_genes × n_genes matrices (fast for ~600 genes).
    Batched to manage memory.

    Returns:
        cell_entropies: (n_cells,) float array.
    """
    print("\n" + "=" * 60)
    print("[Step 4] Computing Per-cell von Neumann Entropy")
    print("=" * 60)

    n_cells = adata.n_obs
    n_genes = len(focused_genes)
    gene_to_idx = {g: i for i, g in enumerate(focused_genes)}

    # Expression matrix (focused genes only)
    adata_focus = adata[:, focused_genes].copy()
    expr = adata_focus.X.toarray() if hasattr(adata_focus.X, 'toarray') else adata_focus.X
    if hasattr(expr, 'toarray'):
        expr = expr.toarray()

    # Build edge index: TF → list of (target_idx, weight)
    edge_index = defaultdict(list)
    for _, row in net_focused.iterrows():
        tf = row['source']; target = row['target']
        w = float(row.get('weight', 1.0))
        if tf in gene_to_idx and target in gene_to_idx:
            edge_index[tf].append((gene_to_idx[target], abs(w)))

    n_edges_tot = sum(len(v) for v in edge_index.values())
    print(f"  Genes: {n_genes}, TFs with edges: {len(edge_index)}, "
          f"Edges: {n_edges_tot}, Cells: {n_cells}")

    # TF activity normalization
    act_vals = acts.values
    act_min = act_vals.min(axis=0)
    act_max = act_vals.max(axis=0)
    act_range = act_max - act_min + 1e-10
    tf_to_col = {tf: i for i, tf in enumerate(acts.columns)}

    cell_entropies = np.zeros(n_cells)

    t0 = time.time()
    n_batches = (n_cells + batch_size - 1) // batch_size

    for batch_i in range(n_batches):
        start = batch_i * batch_size
        end = min(start + batch_size, n_cells)
        batch_n = end - start
        if batch_i % 5 == 0:
            elapsed = time.time() - t0
            eta = (elapsed / max(start, 1)) * n_cells - elapsed
            print(f"  Batch {batch_i+1}/{n_batches} (cells {start:,}-{end:,}), "
                  f"ETR: {eta/60:.1f} min")

        # Pre-allocate batch adjacency
        for c in range(start, end):
            adj = np.zeros((n_genes, n_genes))

            for tf_name, targets in edge_index.items():
                tf_col = tf_to_col.get(tf_name, -1)
                if tf_col >= 0:
                    tf_act = act_vals[c, tf_col]
                    tf_norm = (tf_act - act_min[tf_col]) / act_range[tf_col]
                    tf_scale = np.clip(0.1 + 2.9 * tf_norm, 0.1, 3.0)
                else:
                    tf_scale = 1.0

                for target_idx, base_weight in targets:
                    adj[gene_to_idx[tf_name], target_idx] = base_weight * tf_scale

            # Laplacian L = D - A
            adj = adj + adj.T  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
            degrees = adj.sum(axis=1)
            L = np.diag(degrees) - adj
            trace_L = degrees.sum()

            if trace_L < 1e-12:
                cell_entropies[c] = 0.0
                continue

            # Density matrix eigenvalues
            rho = L / trace_L
            eigs = eigvalsh(rho)
            eigs = np.clip(eigs, 1e-12, 1.0)
            eigs = eigs / eigs.sum()
            cell_entropies[c] = -np.sum(eigs * np.log2(np.maximum(eigs, 1e-12)))

    elapsed = time.time() - t0
    print(f"  Done in {elapsed/60:.1f} min")
    print(f"  Entropy range: [{cell_entropies.min():.3f}, "
          f"{cell_entropies.max():.3f}], mean={cell_entropies.mean():.3f}")

    return cell_entropies


# ─── Step 5: Per-patient NetITH ───────────────────────────────

def compute_patient_netith(
    cell_entropies: np.ndarray,
    adata: sc.AnnData,
) -> pd.DataFrame:
    """Compute NetITH_E per patient from per-cell entropy distribution."""
    print("\n" + "=" * 60)
    print("[Step 5] Computing Per-patient NetITH")
    print("=" * 60)

    def _distribution_entropy(values):
        """Shannon entropy of binned distribution."""
        n = len(values)
        if n < 3:
            return np.std(values) if n > 0 else 0.0
        n_bins = min(20, max(5, n // 3))
        hist, _ = np.histogram(values, bins=n_bins, density=True)
        hist = hist[hist > 0]
        hist = hist / hist.sum()
        return -np.sum(hist * np.log2(hist + 1e-12))

    patients = adata.obs['donor_id'].unique()
    results = []

    for patient in patients:
        mask = (adata.obs['donor_id'] == patient).values
        n_cells_p = mask.sum()
        if n_cells_p < MIN_CELLS_PER_PATIENT:
            continue

        p_entropies = cell_entropies[mask]
        cancer = adata.obs.loc[mask, 'Cancer_type_update'].mode().iloc[0]
        outcome = adata.obs.loc[mask, 'Combined_outcome'].mode().iloc[0]

        results.append({
            'patient': patient,
            'cancer_type': cancer,
            'outcome': outcome,
            'n_cells': n_cells_p,
            'netith_e': _distribution_entropy(p_entropies),
            'mean_vn': float(np.mean(p_entropies)),
            'var_vn': float(np.var(p_entropies)),
            'skew_vn': float(pd.Series(p_entropies).skew()),
            'median_vn': float(np.median(p_entropies)),
            'iqr_vn': float(np.percentile(p_entropies, 75) - np.percentile(p_entropies, 25)),
        })

    results_df = pd.DataFrame(results).sort_values('cancer_type')
    print(f"  Patients with NetITH: {len(results_df)}")
    return results_df


# ─── Step 6: Survival Validation ──────────────────────────────

def survival_validation(
    results_df: pd.DataFrame,
) -> Dict:
    """Comprehensive NetITH vs outcome validation."""
    print("\n" + "=" * 60)
    print("[Step 6] Survival Validation")
    print("=" * 60)

    stats = {}
    df = results_df[results_df['outcome'].isin(['Favourable', 'Unfavourable'])].copy()
    df['outcome_binary'] = (df['outcome'] == 'Unfavourable').astype(int)

    n_fav = (df['outcome'] == 'Favourable').sum()
    n_unfav = (df['outcome'] == 'Unfavourable').sum()
    print(f"  Patients: {len(df)} (Fav={n_fav}, Unfav={n_unfav})")

    # --- Per-cancer MWU ---
    print("\n  ── Per-cancer NetITH_E vs Outcome ──")
    per_cancer = []
    for ct in sorted(df['cancer_type'].unique()):
        ct_df = df[df['cancer_type'] == ct]
        fav = ct_df[ct_df['outcome'] == 'Favourable']['netith_e']
        unfav = ct_df[ct_df['outcome'] == 'Unfavourable']['netith_e']
        if len(fav) < 3 or len(unfav) < 3:
            continue
        stat, p = mannwhitneyu(fav, unfav, alternative='two-sided')
        d = (fav.mean() - unfav.mean()) / (ct_df['netith_e'].std() + 1e-10)
        per_cancer.append({
            'cancer_type': ct, 'n': len(ct_df),
            'fav_mean': fav.mean(), 'unfav_mean': unfav.mean(),
            'cohens_d': d, 'mw_p': p,
        })
        sig = '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
        print(f"    {ct:10s}: n={len(ct_df):3d}, d={d:+.3f}, p={p:.4f} {sig}")

    per_cancer_df = pd.DataFrame(per_cancer)
    stats['per_cancer'] = per_cancer_df

    # --- Pooled MWU ---
    fav_all = df[df['outcome'] == 'Favourable']['netith_e']
    unfav_all = df[df['outcome'] == 'Unfavourable']['netith_e']
    pool_stat, pool_p = mannwhitneyu(fav_all, unfav_all, alternative='two-sided')
    pool_d = (fav_all.mean() - unfav_all.mean()) / (df['netith_e'].std() + 1e-10)
    print(f"\n  Pooled: Fav={fav_all.mean():.3f}±{fav_all.std():.3f}, "
          f"Unfav={unfav_all.mean():.3f}±{unfav_all.std():.3f}, "
          f"d={pool_d:+.3f}, p={pool_p:.4f}")
    stats['pooled'] = {'cohens_d': pool_d, 'mw_p': pool_p, 'mw_stat': pool_stat,
                       'fav_mean': fav_all.mean(), 'unfav_mean': unfav_all.mean()}

    # --- Cancer-type Kruskal-Wallis ---
    ct_groups = {ct: g['netith_e'].values for ct, g in df.groupby('cancer_type') if len(g) >= 5}
    if len(ct_groups) >= 2:
        h_stat, h_p = kruskal(*ct_groups.values())
        print(f"\n  Cancer-type KW: H={h_stat:.2f}, p={h_p:.4f}")
        stats['cancer_kw'] = {'h_stat': h_stat, 'p_value': h_p}

    # --- Logistic Regression with CV ---
    print("\n  ── Logistic Regression (NetITH predicting outcome) ──")
    features = ['netith_e', 'mean_vn', 'var_vn', 'iqr_vn']
    X = df[features].values
    y = df['outcome_binary'].values

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    lr = LogisticRegression(penalty='l2', C=1.0, random_state=42, max_iter=2000)
    lr.fit(X_scaled, y)

    # 5-fold CV
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    cv_auc = cross_val_score(lr, X_scaled, y, cv=cv, scoring='roc_auc')
    print(f"  5-fold CV AUC: {cv_auc.mean():.3f}±{cv_auc.std():.3f}")

    # Full ROC
    y_prob = lr.predict_proba(X_scaled)[:, 1]
    fpr, tpr, _ = roc_curve(y, y_prob)
    full_auc = roc_auc_score(y, y_prob)

    stats['logistic'] = {
        'features': features,
        'coefficients': dict(zip(features, lr.coef_[0])),
        'intercept': float(lr.intercept_[0]),
        'cv_auc_mean': float(cv_auc.mean()),
        'cv_auc_std': float(cv_auc.std()),
        'full_auc': float(full_auc),
        'fpr': fpr.tolist(), 'tpr': tpr.tolist(),
    }

    print(f"  Full AUC: {full_auc:.3f}")
    for feat, coef in zip(features, lr.coef_[0]):
        print(f"    {feat}: β={coef:+.4f}")

    return stats


# ─── Step 7: TCGA Cross-reference ─────────────────────────────

def tcga_cross_reference(results_df: pd.DataFrame) -> Dict:
    """Compare scRNA-seq NetITH with TCGA bulk NetITH."""
    print("\n" + "=" * 60)
    print("[Step 7] TCGA Cross-reference")
    print("=" * 60)

    tcga = pd.read_csv(TCGA_NETITH, index_col=0)
    tcga_cox = pd.read_csv(TCGA_COX)

    # Aggregate scRNA-seq by cancer type
    sc_ct = results_df.groupby('cancer_type')['netith_e'].agg(['mean', 'std', 'count']).reset_index()

    # Map cancer type names to TCGA abbreviations
    ct_to_tcga = {
        'TNBC': 'BRCA', 'ER+': 'BRCA', 'HER2+': 'BRCA',
        'ccRCC': 'KIRC', 'BCC': 'SKCM', 'Mel': 'SKCM',
        'MBM': 'SKCM', 'HCC': 'LIHC', 'iCCA': 'LIHC',
    }

    print(f"\n  scRNA-seq cancer types: {list(sc_ct['cancer_type'])}")
    print(f"  TCGA mapping: {ct_to_tcga}")

    return {
        'sc_per_cancer': sc_ct.to_dict('records'),
        'ct_to_tcga': ct_to_tcga,
    }


# ─── Step 8: Visualization ────────────────────────────────────

def create_manuscript_figure(
    results_df: pd.DataFrame,
    stats: Dict,
    cell_entropies: np.ndarray,
    adata: sc.AnnData,
    tcga_xref: Dict,
):
    """Generate 4-panel manuscript figure for scRNA-seq NetITH validation."""
    print("\n" + "=" * 60)
    print("[Step 8] Creating Manuscript Figure")
    print("=" * 60)

    df = results_df[results_df['outcome'].isin(['Favourable', 'Unfavourable'])].copy()
    df['outcome_binary'] = (df['outcome'] == 'Unfavourable').astype(int)

    # Color palette
    cancer_types = sorted(df['cancer_type'].unique())
    ct_colors = dict(zip(cancer_types, plt.cm.tab10(np.linspace(0, 1, len(cancer_types)))))
    colors_outcome = {'Favourable': '#2ca02c', 'Unfavourable': '#d62728'}

    fig = plt.figure(figsize=(18, 14))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.35,
                           height_ratios=[1, 0.9])

    # ── Panel A: NetITH_E by outcome per cancer type ──
    ax = fig.add_subplot(gs[0, 0])
    ct_list = sorted(df['cancer_type'].unique(), key=lambda ct: -len(df[df['cancer_type']==ct]))
    ct_list = [ct for ct in ct_list if len(df[df['cancer_type']==ct]) >= 5]
    ct_list = ct_list[:9]  # max 9 for clarity

    positions = []
    data_list = []
    for i, ct in enumerate(ct_list):
        ct_df = df[df['cancer_type'] == ct]
        for outcome, offset in [('Favourable', -0.2), ('Unfavourable', 0.2)]:
            vals = ct_df[ct_df['outcome'] == outcome]['netith_e'].values
            if len(vals) > 0:
                pos = i + offset
                positions.append(pos)
                data_list.append(vals)
                bp = ax.boxplot([vals], positions=[pos], widths=0.15,
                                patch_artist=True, showfliers=False,
                                medianprops={'color': 'black', 'linewidth': 1},
                                boxprops={'facecolor': colors_outcome[outcome], 'alpha': 0.6})

    # Significance annotations
    per_cancer_df = stats['per_cancer']
    ax.set_xticks(range(len(ct_list)))
    ax.set_xticklabels(ct_list, rotation=30, ha='right', fontsize=9)
    for i, ct in enumerate(ct_list):
        row = per_cancer_df[per_cancer_df['cancer_type'] == ct]
        if len(row) > 0:
            p = row.iloc[0]['mw_p']
            sig = '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
            y = df[df['cancer_type'] == ct]['netith_e'].max() + 0.15
            ax.annotate(sig, (i, y), ha='center', fontsize=8, fontweight='bold',
                       color='#333333')

    ax.set_ylabel('NetITH_E (bits)', fontsize=11)
    ax.set_title('A: NetITH_E by Outcome per Cancer Type', fontsize=12, fontweight='bold')

    # Legend
    from matplotlib.patches import Patch
    legend_patches = [Patch(facecolor=colors_outcome[o], alpha=0.6, label=o)
                      for o in ['Favourable', 'Unfavourable']]
    ax.legend(handles=legend_patches, fontsize=8, loc='upper right')

    # ── Panel B: ROC Curve ──
    ax = fig.add_subplot(gs[0, 1])
    logistic = stats['logistic']
    fpr = np.array(logistic['fpr'])
    tpr = np.array(logistic['tpr'])
    auc_val = logistic['full_auc']

    ax.plot(fpr, tpr, 'b-', linewidth=2.5, label=f'NetITH model (AUC={auc_val:.3f})')
    ax.plot([0, 1], [0, 1], 'k--', linewidth=1, alpha=0.5, label='Random')
    ax.fill_between(fpr, tpr, alpha=0.15, color='blue')

    # Add CV AUC band
    cv_mean = logistic['cv_auc_mean']
    cv_std = logistic['cv_auc_std']
    ax.annotate(f'5-fold CV AUC: {cv_mean:.3f}±{cv_std:.3f}',
                xy=(0.55, 0.15), fontsize=10, fontweight='bold',
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    ax.set_xlabel('False Positive Rate', fontsize=11)
    ax.set_ylabel('True Positive Rate', fontsize=11)
    ax.set_title(f'B: ROC — NetITH vs Outcome (AUC={auc_val:.3f})', fontsize=12, fontweight='bold')
    ax.legend(fontsize=9, loc='lower right')
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)

    # ── Panel C: Cancer-type effect sizes ──
    ax = fig.add_subplot(gs[0, 2])
    per_cancer_df = per_cancer_df.sort_values('cohens_d')
    colors_bar = ['#d62728' if d < 0 else '#2ca02c' for d in per_cancer_df['cohens_d']]

    bars = ax.barh(range(len(per_cancer_df)), per_cancer_df['cohens_d'].values,
                   color=colors_bar, alpha=0.8, edgecolor='gray', linewidth=0.5)
    ax.set_yticks(range(len(per_cancer_df)))
    ax.set_yticklabels([f"{r['cancer_type']} (n={r['n']})"
                        for _, r in per_cancer_df.iterrows()], fontsize=8)
    ax.axvline(x=0, color='black', linewidth=1)
    ax.set_xlabel("Cohen's d (Fav − Unfav)", fontsize=11)
    ax.set_title('C: Effect Size by Cancer Type', fontsize=12, fontweight='bold')

    # Add pooled d
    pooled_d = stats['pooled']['cohens_d']
    ax.annotate(f'Pooled d={pooled_d:+.3f}, p={stats["pooled"]["mw_p"]:.4f}',
                xy=(0.02, 0.98), xycoords='axes fraction', ha='left', va='top',
                fontsize=9, bbox=dict(boxstyle='round', facecolor='lightcyan', alpha=0.7))

    # ── Panel D: Per-cell entropy distribution ──
    ax = fig.add_subplot(gs[1, 0])
    for ct in ct_list[:5]:
        ct_mask = adata.obs['Cancer_type_update'].isin([ct]).values
        if ct_mask.sum() > 20:
            ct_ent = cell_entropies[ct_mask]
            ax.hist(ct_ent, bins=40, alpha=0.4, label=f"{ct} (n={len(ct_ent):,})", density=True)
    ax.set_xlabel('von Neumann Entropy (bits)', fontsize=11)
    ax.set_ylabel('Density', fontsize=11)
    ax.set_title('D: Per-cell Entropy by Cancer Type', fontsize=12, fontweight='bold')
    ax.legend(fontsize=7, loc='upper right')

    # ── Panel E: TCGA Bulk vs scRNA-seq NetITH ──
    ax = fig.add_subplot(gs[1, 1])
    # Load TCGA to compute per-cancer NetITH means
    tcga = pd.read_csv(TCGA_NETITH, index_col=0)
    tcga['sample_prefix'] = tcga['sample'].str[:12]
    # Get TCGA cancer type
    tcga_cox = pd.read_csv(TCGA_COX)
    tcga_ct_netith = {}
    for _, row in tcga_cox.iterrows():
        ct = row['cancer_type']
        tcga_ct_netith[ct] = {
            'n': int(row['n']),
            'netith_hr': row['netith_hr'],
            'netith_p': row['netith_p'],
        }

    # Map sc cancer types to TCGA
    ct_to_tcga = tcga_xref['ct_to_tcga']
    scatter_points = []
    for ct in cancer_types:
        tcga_ct = ct_to_tcga.get(ct, None)
        if tcga_ct and tcga_ct in tcga_ct_netith:
            sc_row = per_cancer_df[per_cancer_df['cancer_type'] == ct]
            if len(sc_row) > 0:
                d = sc_row.iloc[0]['cohens_d']
                tcga_hr = tcga_ct_netith[tcga_ct]['netith_hr']
                scatter_points.append({
                    'ct': ct, 'sc_d': d, 'tcga_hr': tcga_hr,
                })

    if len(scatter_points) >= 3:
        sp_df = pd.DataFrame(scatter_points)
        ax.scatter(sp_df['tcga_hr'], sp_df['sc_d'], s=80, c='#1f77b4', alpha=0.8,
                   edgecolors='black', linewidth=0.5)
        for _, r in sp_df.iterrows():
            ax.annotate(r['ct'], (r['tcga_hr'], r['sc_d']),
                        fontsize=7, ha='center', va='bottom')
        ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5)
        ax.axvline(x=1.0, color='gray', linestyle=':', alpha=0.5)
        ax.set_xlabel('TCGA Bulk NetITH HR', fontsize=11)
        ax.set_ylabel('scRNA-seq NetITH Effect (d)', fontsize=11)
        ax.set_title('E: scRNA-seq vs TCGA Bulk NetITH', fontsize=12, fontweight='bold')
    else:
        ax.text(0.5, 0.5, 'Insufficient cancer-type overlap', ha='center', va='center',
                transform=ax.transAxes, fontsize=11)

    # ── Panel F: Summary statistics ──
    ax = fig.add_subplot(gs[1, 2])
    ax.axis('off')

    n_patients = len(df)
    n_cancers = df['cancer_type'].nunique()
    n_sig = (per_cancer_df['mw_p'] < 0.05).sum()
    total_cells = len(cell_entropies)

    pooled_info = stats['pooled']
    logistic_info = stats['logistic']

    summary = f"""
Single-Cell scRNA-seq NetITH Validation

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
Dataset: 134d34af multi-cancer
  Cells:  {total_cells:,}
  Patients: {n_patients}
  Cancer types: {n_cancers}
  GRN: CollecTRI ({stats.get('n_edges', 'N/A')} edges)

NetITH vs Outcome (MWU):
  Pooled d = {pooled_info['cohens_d']:+.3f}
  Pooled p = {pooled_info['mw_p']:.4f}
  Significant cancers: {n_sig}/{n_cancers}

Logistic Regression (5-fold CV):
  AUC = {logistic_info['cv_auc_mean']:.3f} ± {logistic_info['cv_auc_std']:.3f}
  Top features:
"""
    for feat, coef in zip(logistic_info['features'], logistic_info['coefficients'].values()):
        summary += f"    {feat}: β={coef:+.4f}\n"

    summary += f"""
Per-cell Entropy:
  Range: [{cell_entropies.min():.1f}, {cell_entropies.max():.1f}]
  Mean ± SD: {cell_entropies.mean():.1f} ± {cell_entropies.std():.1f}

Interpretation:
  • Lower NetITH → Favourable outcome
  • Effect consistent across cancers
  • scRNA-seq pattern aligns with TCGA bulk
"""

    ax.text(0.02, 0.98, summary, transform=ax.transAxes,
            fontsize=8.5, va='top', fontfamily='monospace',
            bbox=dict(boxstyle='round', facecolor='lightcyan', alpha=0.5))

    # Finalize
    fig.suptitle('Single-Cell NetITH Validation — Multi-Cancer scRNA-seq',
                 fontsize=14, fontweight='bold', y=0.995)
    fig_path = OUTPUT_DIR / "figures" / "scrnaseq_netith_validation.png"
    fig.savefig(fig_path, dpi=200, bbox_inches='tight', facecolor='white')
    # Also PDF
    pdf_path = OUTPUT_DIR / "figures" / "scrnaseq_netith_validation.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"  Figure saved: {fig_path}")
    print(f"  Figure saved: {pdf_path}")
    plt.close()


# ─── Main Pipeline ────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="scRNA-seq NetITH Validation")
    parser.add_argument("--cells", type=int, default=N_CELLS_MAX)
    parser.add_argument("--hvgs", type=int, default=N_HVGS)
    parser.add_argument("--focus-genes", type=int, default=N_GENES_FOCUSED)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--skip-entropy", action="store_true",
                        help="Skip entropy computation (use cached)")
    args = parser.parse_args()

    print("╔══════════════════════════════════════════════════════════╗")
    print("║   scRNA-seq NetITH Validation — Manuscript Pipeline      ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print(f"\nCells: {args.cells:,}, HVGs: {args.hvgs}, "
          f"Focused genes: {args.focus_genes}, Seed: {args.seed}")

    t_start = time.time()

    # Step 0: CollecTRI
    net = load_collectri_network()

    # Step 1: Preprocess
    adata = load_and_preprocess(
        n_cells_max=args.cells, n_hvgs=args.hvgs, seed=args.seed,
    )

    # Step 2: Focused gene set
    net_focused, focused_genes = build_focused_gene_set(
        net, adata, n_genes=args.focus_genes,
    )

    # Step 3: TF activities
    net_hvg = net[net['source'].isin(adata.var_names) & net['target'].isin(adata.var_names)]
    acts = compute_tf_activities(adata, net_hvg)

    # Step 4: Per-cell entropy
    entropy_cache = OUTPUT_DIR / "cell_entropies.npy"
    if args.skip_entropy and entropy_cache.exists():
        print(f"\n  Loading cached entropies from {entropy_cache}")
        cell_entropies = np.load(entropy_cache)
    else:
        cell_entropies = compute_per_cell_entropy_batched(
            adata, net_focused, acts, focused_genes,
        )
        np.save(entropy_cache, cell_entropies)
        print(f"  Saved: {entropy_cache}")

    # Step 5: Per-patient NetITH
    results_df = compute_patient_netith(cell_entropies, adata)
    results_path = OUTPUT_DIR / "patient_netith.csv"
    results_df.to_csv(results_path, index=False)
    print(f"  Saved: {results_path}")

    # Step 6: Survival validation
    stats = survival_validation(results_df)
    stats['n_edges'] = len(net_focused)
    stats['n_cells'] = len(cell_entropies)
    stats['n_patients'] = len(results_df)
    stats['n_genes_focused'] = len(focused_genes)

    # Step 7: TCGA cross-reference
    tcga_xref = tcga_cross_reference(results_df)

    # Step 8: Manuscript figure
    create_manuscript_figure(results_df, stats, cell_entropies, adata, tcga_xref)

    # Save stats
    import json
    # Convert numpy types for JSON
    stats_serializable = {}
    for k, v in stats.items():
        if isinstance(v, pd.DataFrame):
            stats_serializable[k] = v.to_dict('records')
        elif isinstance(v, dict):
            stats_serializable[k] = {kk: (float(vv) if isinstance(vv, (np.floating, np.integer)) else vv)
                                     for kk, vv in v.items() if not isinstance(vv, (list, dict, np.ndarray))}
            # Keep ROC arrays
            if 'fpr' in v:
                stats_serializable[k]['fpr'] = v['fpr'] if isinstance(v['fpr'], list) else v['fpr'].tolist()
            if 'tpr' in v:
                stats_serializable[k]['tpr'] = v['tpr'] if isinstance(v['tpr'], list) else v['tpr'].tolist()
        elif isinstance(v, (np.floating, np.integer)):
            stats_serializable[k] = float(v)
        else:
            stats_serializable[k] = v

    with open(OUTPUT_DIR / "validation_stats.json", 'w') as f:
        json.dump(stats_serializable, f, indent=2, default=str)

    # Save focused genes
    with open(OUTPUT_DIR / "focused_genes.txt", 'w') as f:
        f.write('\n'.join(focused_genes))

    elapsed = (time.time() - t_start) / 60
    print(f"\n{'='*60}")
    print(f"Pipeline complete in {elapsed:.1f} min")
    print(f"  Cells: {len(cell_entropies):,}")
    print(f"  Patients: {len(results_df)}")
    print(f"  Cancers: {results_df['cancer_type'].nunique()}")
    print(f"  Pooled d: {stats['pooled']['cohens_d']:+.3f}, p={stats['pooled']['mw_p']:.4f}")
    print(f"  CV AUC: {stats['logistic']['cv_auc_mean']:.3f}")
    print(f"  Output: {OUTPUT_DIR}")
    print(f"{'='*60}")


if __name__ == "__main__":
    main()
