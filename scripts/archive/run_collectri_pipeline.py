"""
Improved NetEntropy Pipeline using CollecTRI Regulons (v2)

CollecTRI provides curated, signed TF→target interactions with
literature support. This replaces pySCENIC's cisTarget step
(which requires large motif databases) while providing higher
biological confidence.

Strategy for memory efficiency:
  - Select a focused gene set (TFs + top targets, ~600 genes)
  - Build per-cell GRNs as sparse matrices
  - Compute von Neumann entropy per cell immediately (no 3D array)

Pipeline:
  1. Load CollecTRI regulons from decoupler
  2. Load & preprocess scRNA-seq (more HVGs, more cells)
  3. Compute TF activities per cell with decoupler ULM
  4. Select top CollecTRI-connected genes (TFs + top targets)
  5. Build per-cell GRNs → compute entropy → discard
  6. Compute NetITH per patient
  7. Clinical validation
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
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.linalg import eigsh
import scipy.linalg

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

# ─── Config ───────────────────────────────────────────────────

DATA_PATH = str(DATA_ROOT / "scrnaseq_reference/134d34af-cbcd-4837-9310-3d1f83ec6f18.h5ad")
OUTPUT_DIR = Path(str(REPO_ROOT / "results"))
N_HVGS = 2000          # Initial HVG selection (broad)
N_GENES_FOCUSED = 600  # Final focused gene set for GRN
N_CELLS_MAX = 8000
MIN_CELLS_PER_PATIENT = 10
MIN_GENES_PER_CELL = 200
MAX_MITO_FRAC = 0.25


# ─── Step 0: Load CollecTRI ───────────────────────────────────

def load_collectri_network(organism: str = "human") -> pd.DataFrame:
    """Load the CollecTRI gene regulatory network.

    CollecTRI contains signed TF→target interactions with
    literature support (PMID references).

    Returns:
        DataFrame with columns: source (TF), target, weight (+1/-1).
    """
    import decoupler as dc

    print("Loading CollecTRI regulons...")
    net = dc.op.collectri(organism=organism)

    # Filter to only PMID-backed interactions (remove default sign decisions)
    if "sign_decision" in net.columns:
        before = len(net)
        net = net[~net['sign_decision'].str.startswith('default')]
        print(f"  Filtered (PMID-backed only): {before} → {len(net)}")

    print(f"  CollecTRI network: {len(net)} interactions")
    print(f"  Unique TFs: {net['source'].nunique()}")
    print(f"  Unique targets: {net['target'].nunique()}")
    print(f"  Weight distribution: +1={sum(net['weight']==1)}, -1={sum(net['weight']==-1)}")

    return net


# ─── Step 1: Load & Preprocess ────────────────────────────────

def load_and_preprocess(
    data_path: str = DATA_PATH,
    n_cells_max: int = N_CELLS_MAX,
    n_hvgs: int = N_HVGS,
    seed: int = 42,
) -> sc.AnnData:
    """Load scRNA-seq, QC, normalize, select HVGs."""
    print("\n" + "=" * 60)
    print("[Step 1] Loading & Preprocessing")
    print("=" * 60)

    print(f"Loading: {data_path}")
    adata = sc.read_h5ad(data_path)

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

    print(f"  Full shape: {adata.shape}")

    # Filter to outcome
    valid_outcomes = adata.obs['Combined_outcome'].isin(['Favourable', 'Unfavourable'])
    adata = adata[valid_outcomes].copy()

    # Filter cancer types with sufficient cells
    ct_counts = adata.obs['Cancer_type_update'].value_counts()
    keep_ct = ct_counts[ct_counts >= 300].index
    adata = adata[adata.obs['Cancer_type_update'].isin(keep_ct)].copy()
    print(f"  Cancer types: {list(keep_ct)} ({len(keep_ct)} types)")

    # Subsample: focus on donors with enough cells
    donor_counts = adata.obs['donor_id'].value_counts()
    eligible = donor_counts[donor_counts >= MIN_CELLS_PER_PATIENT].index
    adata = adata[adata.obs['donor_id'].isin(eligible)].copy()

    # Stratified subsample
    rng = np.random.RandomState(seed)
    if adata.n_obs > n_cells_max:
        indices = []
        cells_per_ct = n_cells_max // len(keep_ct)
        for ct in keep_ct:
            ct_idx = np.where(adata.obs['Cancer_type_update'] == ct)[0]
            n_sample = min(len(ct_idx), cells_per_ct)
            if n_sample > 0:
                sampled = rng.choice(ct_idx, size=n_sample, replace=False)
                indices.extend(sampled.tolist())
        if len(indices) > n_cells_max:
            indices = rng.choice(indices, size=n_cells_max, replace=False)
        adata = adata[indices].copy()

    print(f"  After subsampling: {adata.shape}")
    print(f"  Donors: {adata.obs['donor_id'].nunique()}")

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
        sc.pp.highly_variable_genes(
            adata, n_top_genes=n_hvgs, flavor='seurat'
        )
    adata = adata[:, adata.var.highly_variable].copy()
    print(f"  After HVG: {adata.shape}")

    return adata


# ─── Step 2: Map regulons + Select Focused Gene Set ───────────

def build_focused_gene_set(
    net: pd.DataFrame,
    adata: sc.AnnData,
    n_genes: int = N_GENES_FOCUSED,
) -> Tuple[pd.DataFrame, List[str]]:
    """Map CollecTRI to HVG genes and select a focused gene set.

    Strategy:
    1. Filter CollecTRI to TFs and targets present in HVGs
    2. Rank TFs by number of targets in data
    3. For each top TF, include its top targets
    4. Assemble focused gene set: all selected TFs + their targets

    Returns:
        net_focused: Filtered CollecTRI for focused genes.
        focused_genes: List of gene names in the focused set.
    """
    print("\n" + "=" * 60)
    print("[Step 2] Building Focused Gene Set")
    print("=" * 60)

    genes_in_data = set(adata.var_names)

    # Filter to genes present in data
    net_filtered = net[
        net['source'].isin(genes_in_data) &
        net['target'].isin(genes_in_data)
    ].copy()

    print(f"  CollecTRI edges in HVG set: {len(net_filtered)}")
    print(f"  TFs in data: {net_filtered['source'].nunique()}")
    print(f"  Targets in data: {net_filtered['target'].nunique()}")

    if len(net_filtered) < 50:
        print("  WARNING: Very few edges mapped. Try increasing N_HVGS.")
        return net_filtered, list(adata.var_names)

    # Rank TFs by edge count
    tf_edge_counts = net_filtered.groupby('source').size().sort_values(ascending=False)

    # Select focused genes: iterate top TFs, collect their targets
    focused_set = set()
    target_pool = set()

    for tf, count in tf_edge_counts.items():
        focused_set.add(tf)
        tf_targets = net_filtered[net_filtered['source'] == tf]['target'].tolist()
        for t in tf_targets:
            if t in genes_in_data:
                target_pool.add(t)
        if len(focused_set) + len(target_pool) >= n_genes:
            break

    # If we haven't filled the budget, add more from target pool
    remaining = n_genes - len(focused_set)
    if remaining > 0:
        top_targets = sorted(target_pool - focused_set)[:remaining]
        focused_set.update(top_targets)

    focused_genes = sorted(focused_set)

    # Filter net to focused genes only
    net_focused = net_filtered[
        net_filtered['source'].isin(focused_set) &
        net_filtered['target'].isin(focused_set)
    ].copy()

    print(f"  Focused gene set: {len(focused_genes)} genes")
    print(f"    TFs: {len(set(net_focused['source']))}")
    print(f"    Targets: {len(set(net_focused['target']))}")
    print(f"    Edges: {len(net_focused)}")

    return net_focused, focused_genes


# ─── Step 3: TF Activity Inference ────────────────────────────

def compute_tf_activities(
    adata: sc.AnnData,
    net: pd.DataFrame,
) -> pd.DataFrame:
    """Infer TF activities per cell using decoupler ULM.

    In decoupler v2.2.0, dc.mt.ulm stores results in
    adata.obsm['score_ulm'] and returns None for AnnData input.

    Returns:
        acts: (n_cells, n_tfs) DataFrame of TF activities.
    """
    import decoupler as dc

    print("\n" + "=" * 60)
    print("[Step 3] Computing TF Activities (ULM)")
    print("=" * 60)

    dc.mt.ulm(data=adata, net=net, verbose=True)

    # Extract scores from obsm (already has correct cell index)
    acts = adata.obsm['score_ulm']

    print(f"  TF activities: {acts.shape}")
    print(f"  Range: [{acts.values.min():.2f}, {acts.values.max():.2f}]")

    return acts


# ─── Step 4: Build per-cell GRNs & Compute Entropy ────────────

def _von_neumann_entropy_sparse(
    adj: csr_matrix,
    eps: float = 1e-10,
) -> float:
    """Compute von Neumann entropy from a sparse adjacency matrix.

    Uses unnormalized Laplacian L = D - A for better dynamic range.
    """
    n = adj.shape[0]
    if n <= 1:
        return 0.0

    # Degree vector
    degrees = np.array(adj.sum(axis=1)).flatten()
    # Laplacian: L = D - A
    L_data = -adj.data
    L_rows = adj.nonzero()[0]
    L_cols = adj.nonzero()[1]
    # Add degrees to diagonal
    diag_rows = np.arange(n)
    diag_cols = np.arange(n)
    L_all_rows = np.concatenate([L_rows, diag_rows])
    L_all_cols = np.concatenate([L_cols, diag_cols])
    L_all_data = np.concatenate([L_data, degrees])
    L = csr_matrix((L_all_data, (L_all_rows, L_all_cols)), shape=(n, n))

    trace_L = degrees.sum()
    if trace_L < eps:
        return 0.0

    # For N up to ~600, full eigensolve is fast
    # Use dense for reliability
    L_dense = L.toarray()
    eigenvalues = scipy.linalg.eigvalsh(L_dense)
    eigenvalues = np.clip(eigenvalues, 0, None)  # non-negative

    # Density matrix eigenvalues
    rho_eigs = eigenvalues / (trace_L + eps)
    rho_eigs = np.clip(rho_eigs, eps, 1.0)

    # S = -sum(λ log2 λ)
    entropy = -np.sum(rho_eigs * np.log2(rho_eigs))

    return float(entropy)


def build_grns_and_compute_entropy(
    adata: sc.AnnData,
    net_focused: pd.DataFrame,
    acts: pd.DataFrame,
    focused_genes: List[str],
) -> Tuple[np.ndarray, List[csr_matrix]]:
    """Build per-cell GRNs and compute von Neumann entropy.

    Memory-efficient: builds one cell at a time, computes entropy,
    stores sparse matrix optionally, discards dense intermediates.

    Returns:
        cell_entropies: (n_cells,) von Neumann entropy per cell.
        cell_grns: List of sparse adjacency matrices (kept for NetITH_D).
    """
    print("\n" + "=" * 60)
    print("[Step 4] Building Per-cell GRNs & Computing Entropy")
    print("=" * 60)

    # Subset adata to focused genes
    adata_focus = adata[:, focused_genes].copy()
    expr = adata_focus.X.toarray() if hasattr(adata_focus.X, 'toarray') else adata_focus.X
    if hasattr(expr, 'toarray'):
        expr = expr.toarray()

    n_cells = adata_focus.n_obs
    n_genes_focus = len(focused_genes)
    gene_to_idx = {g: i for i, g in enumerate(focused_genes)}

    # Build TF→targets mapping
    tf_to_targets = {}
    for _, row in net_focused.iterrows():
        tf = row['source']
        target = row['target']
        weight = float(row.get('weight', 1.0))
        if tf in gene_to_idx and target in gene_to_idx:
            tf_to_targets.setdefault(tf, []).append({
                'tf_idx': gene_to_idx[tf],
                'target_idx': gene_to_idx[target],
                'weight': weight,
            })

    n_edges = sum(len(v) for v in tf_to_targets.values())
    print(f"  Focused genes: {n_genes_focus}")
    print(f"  TFs with regulons: {len(tf_to_targets)}")
    print(f"  Total edges: {n_edges}")
    print(f"  Cells: {n_cells}")

    # Normalize TF activities for edge weight scaling
    act_values = acts.values
    act_min = act_values.min(axis=0)
    act_max = act_values.max(axis=0)
    act_range = act_max - act_min + 1e-10

    cell_entropies = np.zeros(n_cells)
    cell_grns = []

    print(f"  Processing cells...")
    for c in range(n_cells):
        if (c + 1) % 2000 == 0:
            print(f"    Cell {c + 1}/{n_cells}")

        # Build sparse adjacency for this cell
        adj = lil_matrix((n_genes_focus, n_genes_focus))

        for tf_name, targets in tf_to_targets.items():
            # TF activity for this cell
            tf_act = acts.loc[adata.obs_names[c], tf_name] if tf_name in acts.columns else 0.0
            # Scale to [0.1, 3.0]
            tf_idx_col = list(acts.columns).index(tf_name) if tf_name in acts.columns else -1
            if tf_idx_col >= 0:
                tf_norm = (tf_act - act_min[tf_idx_col]) / act_range[tf_idx_col]
                tf_scale = np.clip(0.1 + 2.9 * tf_norm, 0.1, 3.0)
            else:
                tf_scale = 1.0

            for t in targets:
                edge_weight = t['weight'] * tf_scale
                adj[t['tf_idx'], t['target_idx']] = edge_weight

        adj_csr = adj.tocsr()
        adj_csr = adj_csr + adj_csr.T  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
        cell_grns.append(adj_csr)

        # Compute entropy
        cell_entropies[c] = _von_neumann_entropy_sparse(adj_csr)

    print(f"  Done. Entropy range: [{cell_entropies.min():.3f}, {cell_entropies.max():.3f}]")
    print(f"  Mean entropy: {cell_entropies.mean():.3f}")

    return cell_entropies, cell_grns


# ─── Step 5: NetITH Computation ───────────────────────────────

def compute_netith_from_entropies(
    cell_entropies: np.ndarray,
    cell_grns: List[csr_matrix],
    adata: sc.AnnData,
) -> pd.DataFrame:
    """Compute NetITH per patient from per-cell entropies and GRNs."""
    print("\n" + "=" * 60)
    print("[Step 5] Computing NetITH")
    print("=" * 60)

    def _distribution_entropy(entropies):
        """Entropy of the entropy distribution (NetITH_E)."""
        if len(entropies) < 3:
            return np.std(entropies)
        hist, _ = np.histogram(entropies, bins=min(20, len(entropies)//3), density=True)
        hist = hist[hist > 0]
        hist = hist / hist.sum()
        return -np.sum(hist * np.log2(hist + 1e-10))

    def _pairwise_grn_distance(grns):
        """Mean pairwise Frobenius distance between GRNs (NetITH_P)."""
        if len(grns) < 2:
            return 0.0
        n = len(grns)
        # Sample pairs if too many
        max_pairs = 50
        if n * (n - 1) // 2 > max_pairs:
            rng = np.random.RandomState(42)
            pairs = []
            for _ in range(max_pairs):
                i, j = rng.choice(n, 2, replace=False)
                pairs.append((i, j))
        else:
            pairs = [(i, j) for i in range(n) for j in range(i+1, n)]

        dists = []
        for i, j in pairs:
            diff = cell_grns[i] - cell_grns[j]
            frob = np.sqrt((diff.data ** 2).sum())
            dists.append(frob)
        return np.mean(dists)

    patients = adata.obs['donor_id'].unique()
    results = []

    for patient in patients:
        mask = (adata.obs['donor_id'] == patient).values
        n_cells_p = mask.sum()
        if n_cells_p < MIN_CELLS_PER_PATIENT:
            continue

        p_entropies = cell_entropies[mask]
        p_grns = [cell_grns[i] for i in range(len(cell_grns)) if mask[i]]

        netith_e = _distribution_entropy(p_entropies)
        netith_p = _pairwise_grn_distance(p_grns)

        cancer = adata.obs.loc[mask, 'Cancer_type_update'].mode().iloc[0]
        outcome = adata.obs.loc[mask, 'Combined_outcome'].mode().iloc[0]

        results.append({
            'patient': patient,
            'cancer_type': cancer,
            'outcome': outcome,
            'n_cells': n_cells_p,
            'netith_e': netith_e,
            'netith_p': netith_p,
            'mean_vn': np.mean(p_entropies),
            'var_vn': np.var(p_entropies),
            'skew_vn': float(pd.Series(p_entropies).skew()),
        })

    results_df = pd.DataFrame(results)
    print(f"  Computed NetITH for {len(results_df)} patients")
    return results_df


# ─── Step 6: Clinical Validation ──────────────────────────────

def clinical_validation(results_df: pd.DataFrame, output_dir: str):
    """Statistical analysis of NetITH vs outcome."""
    from scipy.stats import mannwhitneyu, kruskal
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import cross_val_score

    print("\n" + "=" * 60)
    print("[Step 6] Clinical Validation")
    print("=" * 60)

    df = results_df[results_df['outcome'].isin(['Favourable', 'Unfavourable'])]
    print(f"\n  Patients: {len(df)} (Fav={sum(df['outcome']=='Favourable')}, "
          f"Unfav={sum(df['outcome']=='Unfavourable')})")

    # NetITH_E by outcome
    for metric in ['netith_e', 'netith_p', 'mean_vn', 'var_vn', 'skew_vn']:
        if metric not in df.columns:
            continue
        fav = df[df['outcome'] == 'Favourable'][metric]
        unfav = df[df['outcome'] == 'Unfavourable'][metric]
        if len(fav) > 1 and len(unfav) > 1:
            stat, p = mannwhitneyu(fav, unfav, alternative='two-sided')
            eff = (fav.mean() - unfav.mean()) / (df[metric].std() + 1e-10)
            print(f"  {metric}: Fav={fav.mean():.3f}±{fav.std():.3f}, "
                  f"Unfav={unfav.mean():.3f}±{unfav.std():.3f}, "
                  f"Cohen's d={eff:.3f}, p={p:.4f}")

    # By cancer type
    ct_groups = {ct: g['netith_e'].values for ct, g in df.groupby('cancer_type') if len(g) >= 5}
    if len(ct_groups) >= 2:
        h_stat, h_p = kruskal(*ct_groups.values())
        print(f"\n  Cancer-type Kruskal-Wallis: H={h_stat:.2f}, p={h_p:.4f}")
        for ct, vals in ct_groups.items():
            print(f"    {ct}: n={len(vals)}, mean={vals.mean():.3f}±{vals.std():.3f}")

    # Logistic regression
    features = ['netith_e', 'netith_p', 'mean_vn', 'var_vn']
    available = [f for f in features if f in df.columns]
    if len(available) >= 2:
        X = df[available].values
        y = (df['outcome'] == 'Unfavourable').astype(int).values
        X = StandardScaler().fit_transform(X)

        lr = LogisticRegression(penalty='l2', C=1.0, random_state=42, max_iter=1000)
        try:
            cv_scores = cross_val_score(lr, X, y, cv=5, scoring='roc_auc')
            print(f"\n  Logistic Regression CV AUC: {cv_scores.mean():.3f}±{cv_scores.std():.3f}")
        except Exception:
            lr.fit(X, y)
            from sklearn.metrics import roc_auc_score
            try:
                auc = roc_auc_score(y, lr.predict_proba(X)[:, 1])
                print(f"\n  Logistic Regression Train AUC: {auc:.3f}")
            except Exception:
                print(f"  Logistic Regression Train Acc: {lr.score(X, y):.3f}")

    return df


# ─── Main ─────────────────────────────────────────────────────

def run_collectri_pipeline(
    data_path: str = DATA_PATH,
    output_dir: str = None,
    n_cells_max: int = N_CELLS_MAX,
    n_hvgs: int = N_HVGS,
    n_genes_focused: int = N_GENES_FOCUSED,
    seed: int = 42,
):
    if output_dir is None:
        output_dir = str(OUTPUT_DIR)
    os.makedirs(output_dir, exist_ok=True)

    print("╔══════════════════════════════════════════════════════════╗")
    print("║   NetEntropy + CollecTRI Pipeline v2                    ║")
    print("║   Memory-efficient sparse GRN approach                 ║")
    print("╚══════════════════════════════════════════════════════════╝")

    # Step 0: CollecTRI
    net = load_collectri_network()

    # Step 1: Preprocess
    adata = load_and_preprocess(
        data_path=data_path, n_cells_max=n_cells_max,
        n_hvgs=n_hvgs, seed=seed,
    )

    # Step 2: Focused gene set
    net_focused, focused_genes = build_focused_gene_set(
        net, adata, n_genes=n_genes_focused,
    )
    if len(net_focused) < 50:
        print("ERROR: Too few CollecTRI interactions. Increase N_HVGS.")
        return

    # Step 3: TF activities (on full HVG set)
    net_hvg = net[
        net['source'].isin(adata.var_names) &
        net['target'].isin(adata.var_names)
    ]
    acts = compute_tf_activities(adata, net_hvg)

    # Step 4: Build GRNs & compute entropy
    cell_entropies, cell_grns = build_grns_and_compute_entropy(
        adata, net_focused, acts, focused_genes,
    )

    # Save
    adata.obs['vn_entropy'] = cell_entropies
    np.save(os.path.join(output_dir, "cell_entropies_collectri.npy"), cell_entropies)

    # Step 5: NetITH
    results_df = compute_netith_from_entropies(cell_entropies, cell_grns, adata)
    results_df.to_csv(
        os.path.join(output_dir, "netith_collectri_results.csv"), index=False
    )

    # Step 6: Clinical validation
    clinical_validation(results_df, output_dir)

    # Save adata
    adata.write_h5ad(os.path.join(output_dir, "adata_collectri.h5ad"))

    # Save focused gene list
    with open(os.path.join(output_dir, "focused_genes_collectri.txt"), 'w') as f:
        f.write('\n'.join(focused_genes))

    # Summary
    summary = {
        'n_cells_processed': len(cell_entropies),
        'n_patients': len(results_df),
        'n_genes_focused': len(focused_genes),
        'n_edges_collectri': len(net_focused),
        'n_tfs': len(set(net_focused['source'])),
        'mean_entropy': float(np.mean(cell_entropies)),
        'std_entropy': float(np.std(cell_entropies)),
    }
    import json
    with open(os.path.join(output_dir, "summary_collectri.json"), 'w') as f:
        json.dump(summary, f, indent=2)

    print("\n" + "=" * 60)
    print("Pipeline complete!")
    print(f"  Cells processed: {len(cell_entropies)}")
    print(f"  Patients with NetITH: {len(results_df)}")
    print("=" * 60)

    return adata, net_focused, acts, cell_entropies, results_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cells", type=int, default=N_CELLS_MAX)
    parser.add_argument("--hvgs", type=int, default=N_HVGS)
    parser.add_argument("--focus-genes", type=int, default=N_GENES_FOCUSED)
    parser.add_argument("--output", type=str, default=None)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    run_collectri_pipeline(
        n_cells_max=args.cells,
        n_hvgs=args.hvgs,
        n_genes_focused=args.focus_genes,
        output_dir=args.output,
        seed=args.seed,
    )
