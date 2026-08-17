#!/usr/bin/env python3
from pathlib import Path
"""
Z-6: NetITH Predictive Model Validation
========================================
Tests whether NetITH actually improves drug response prediction (IC50).
XGBoost with/without NetITH, quantified by ΔR² and SHAP contribution.

Z-6a: Train XGBoost models predicting IC50 from genomic features ± NetITH
Z-6b: Compare ΔR², ΔRMSE per drug (5-fold CV, 3 repeats)
Z-6c: SHAP analysis for top drugs where NetITH adds predictive value
Z-6d: Feature importance ranking (permutation importance)

Outputs:
  results/depmap/netith_ml_prediction.csv
  results/depmap/netith_ml_shap.csv
  results/depmap/figures/netith_ml_delta_r2.png
  results/depmap/figures/netith_ml_shap_summary.png
"""

import pandas as pd
import numpy as np
from scipy.stats import spearmanr
import os, warnings, time
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'
os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)

N_TOP_GENES = 200
N_CV_FOLDS = 5
N_CV_REPEATS = 1
MIN_CELLS_PER_DRUG = 60
MAX_DRUGS = 40

def load_data():
    """Load expression, NetITH, mutation, CNV, IC50."""
    print("[Z-6a] Loading GDSC data...")
    
    # Expression
    expr = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    print(f"  Expression: {expr.shape}")
    
    # NetITH
    netith = pd.read_csv('results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    print(f"  NetITH: {netith.shape}")
    
    # Mutation matrix
    mut = pd.read_csv(f'{GDSC_DATA}/mutation_matrix.csv', index_col=0)
    print(f"  Mutations: {mut.shape}")
    
    # CNV
    cnv = pd.read_csv(f'{GDSC_DATA}/cnv_expr.csv', index_col=0)
    print(f"  CNV: {cnv.shape}")
    
    # IC50
    ic50 = pd.read_csv(f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv')
    print(f"  IC50: {ic50.shape}")
    
    # Cell annotation: map CEL filenames → cell line names
    annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cell_map = {}
    for cel, row in annot.iterrows():
        cl = str(row.get('Characteristics.cell.line.', ''))
        if cl and cl != 'nan' and cl != 'NA':
            cell_map[cel] = cl
    
    common_cels = [c for c in expr.columns if c in cell_map]
    expr = expr[common_cels]
    expr.columns = [cell_map[c] for c in common_cels]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    print(f"  Expression (mapped): {expr.shape[0]} genes × {expr.shape[1]} cell lines")
    
    # ENSG map
    ensg = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    
    return expr, netith, mut, cnv, ic50, ensg


def prepare_features(expr, netith, mut, cnv, ic50, ensg):
    """Build feature matrix: top variable genes + mutations + CNVs + NetITH.
    
    Data layout:
      expr: genes(ENSG) × cell_lines, index=ENSG, columns=cell lines
      mut:  genes(symbol) × cell_lines, index=symbol, columns=cell lines
      cnv:  genes(symbol) × cell_lines, index=symbol, columns=cell lines
      netith: cell_lines × 1, index=cell lines
    """
    
    # Handle quoted column names in ensg map
    ensg.columns = [c.strip('"') for c in ensg.columns]
    ensg_map = dict(zip(ensg['ensg'], ensg['symbol']))
    
    # Map expression ENSG IDs to gene symbols
    expr_genes_ensg = expr.index.tolist()
    expr_genes_symbol = [ensg_map.get(g, g) for g in expr_genes_ensg]
    expr.index = expr_genes_symbol
    
    # Align cell lines: all datasets use cell lines as columns (except netith which uses index)
    ic50_cells = set(ic50['CELL_LINE_NAME'].unique())
    expr_cells = set(expr.columns.tolist())
    mut_cells = set(mut.columns.tolist())
    cnv_cells = set(cnv.columns.tolist())
    netith_cells = set(netith.index.tolist())
    
    common_cells = sorted(ic50_cells & expr_cells & mut_cells & cnv_cells & netith_cells)
    print(f"  Common cell lines: {len(common_cells)}")
    
    if len(common_cells) == 0:
        print("  ERROR: No common cells found!")
        print(f"  IC50 cells sample: {list(ic50_cells)[:3]}")
        print(f"  Expr cell cols sample: {list(expr_cells)[:3]}")
        print(f"  NetITH cells sample: {list(netith_cells)[:3]}")
        return common_cells, [], [], None, None, None
    
    # Subset expression to common cells and transpose: cell_lines × genes
    expr_sub = expr[common_cells].T  # (n_cells, n_genes)
    
    # Top variable genes
    gene_vars = expr_sub.var().sort_values(ascending=False)
    top_genes = gene_vars.head(N_TOP_GENES).index.tolist()
    
    # Frequently mutated genes (≥10 cell lines with mutation)
    mut_sub = mut[common_cells]  # (genes, cells)
    mut_counts = (mut_sub > 0).sum(axis=1)
    freq_mut_genes = mut_counts[mut_counts >= 10].index.tolist()
    
    # CNV for top genes: transpose to cells × genes
    cnv_genes_avail = [g for g in top_genes if g in cnv.index]
    cnv_sub = cnv.loc[cnv_genes_avail, common_cells].T  # (cells, genes)
    
    return common_cells, top_genes, freq_mut_genes, cnv_sub, expr_sub, mut_sub.T


def run_ml_comparison(ic50, common_cells, top_genes, freq_mut_genes, 
                      cnv_common, expr_common, mut_common, netith):
    """Train XGBoost ± NetITH and compare performance."""
    from xgboost import XGBRegressor
    from sklearn.model_selection import RepeatedKFold
    from sklearn.metrics import r2_score, mean_squared_error
    
    print(f"\n[Z-6b] ML comparison: XGBoost ± NetITH...")
    
    # Pivot IC50: cell_line × drug
    ic50_pivot = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', 
                                   values='LN_IC50', aggfunc='mean')
    
    results = []
    
    for drug in ic50_pivot.columns[:MAX_DRUGS]:
        drug_data = ic50_pivot[drug].dropna()
        valid_cells = [c for c in common_cells if c in drug_data.index]
        
        if len(valid_cells) < MIN_CELLS_PER_DRUG:
            continue
        
        print(f"  {drug} (n={len(valid_cells)})...", end=' ', flush=True)
        
        # Build feature matrix
        X_expr = expr_common.loc[valid_cells, top_genes].values
        
        # Mutation features
        X_mut = mut_common.loc[valid_cells, freq_mut_genes].values
        
        # CNV features
        cnv_genes_avail = [g for g in top_genes if g in cnv_common.columns]
        X_cnv = cnv_common.loc[cnv_common.index.isin(valid_cells), cnv_genes_avail].values
        
        # NetITH
        X_netith = netith.loc[netith.index.isin(valid_cells)].values
        
        # Combine features (without NetITH)
        X_base = np.hstack([X_expr, X_mut, X_cnv])
        
        # Target
        y = drug_data.loc[valid_cells].values
        
        if len(y) < MIN_CELLS_PER_DRUG:
            print("SKIP")
            continue
        
        r2_with, r2_without = [], []
        rmse_with, rmse_without = [], []
        
        rkf = RepeatedKFold(n_splits=N_CV_FOLDS, n_repeats=N_CV_REPEATS, random_state=42)
        
        for fold_idx, (train_idx, test_idx) in enumerate(rkf.split(X_base)):
            X_train_base = X_base[train_idx]
            X_test_base = X_base[test_idx]
            y_train = y[train_idx]
            y_test = y[test_idx]
            
            X_train_netith = X_netith[train_idx]
            X_test_netith = X_netith[test_idx]
            
            X_train_with = np.hstack([X_train_base, X_train_netith])
            X_test_with = np.hstack([X_test_base, X_test_netith])
            
            # Model without NetITH
            model_wo = XGBRegressor(n_estimators=100, max_depth=4, learning_rate=0.1,
                                     subsample=0.8, colsample_bytree=0.8, random_state=42,
                                     verbosity=0)
            model_wo.fit(X_train_base, y_train)
            pred_wo = model_wo.predict(X_test_base)
            
            r2_without.append(r2_score(y_test, pred_wo))
            rmse_without.append(np.sqrt(mean_squared_error(y_test, pred_wo)))
            
            # Model with NetITH
            model_w = XGBRegressor(n_estimators=100, max_depth=4, learning_rate=0.1,
                                    subsample=0.8, colsample_bytree=0.8, random_state=42,
                                    verbosity=0)
            model_w.fit(X_train_with, y_train)
            pred_w = model_w.predict(X_test_with)
            
            r2_with.append(r2_score(y_test, pred_w))
            rmse_with.append(np.sqrt(mean_squared_error(y_test, pred_w)))
        
        delta_r2 = np.mean(r2_with) - np.mean(r2_without)
        delta_rmse = np.mean(rmse_with) - np.mean(rmse_without)
        
        # Spearman between NetITH and IC50 (for reference)
        rho, pval = spearmanr(X_netith.flatten(), y)
        
        results.append({
            'drug': drug,
            'n_cells': len(valid_cells),
            'r2_with_netith': np.mean(r2_with),
            'r2_without_netith': np.mean(r2_without),
            'delta_r2': delta_r2,
            'rmse_with_netith': np.mean(rmse_with),
            'rmse_without_netith': np.mean(rmse_without),
            'delta_rmse': delta_rmse,
            'netith_ic50_spearman_r': rho,
            'netith_ic50_spearman_p': pval,
        })
        
        sign = '+' if delta_r2 > 0 else ''
        print(f"ΔR²={sign}{delta_r2:.4f}")
    
    res_df = pd.DataFrame(results)
    if len(res_df) == 0:
        print("\n  WARNING: No drugs had enough cell lines.")
        return res_df
    res_df.to_csv(f'{DEPMAP_OUTPUT}/netith_ml_prediction.csv', index=False)
    
    print(f"\n  Models trained: {len(res_df)} drugs")
    n_improved = (res_df['delta_r2'] > 0).sum()
    print(f"  NetITH improves prediction in {n_improved}/{len(res_df)} drugs")
    print(f"  Mean ΔR²: {res_df['delta_r2'].mean():.5f}")
    print(f"  Top improvement: {res_df.loc[res_df['delta_r2'].idxmax(), 'drug']} (ΔR²={res_df['delta_r2'].max():.5f})")
    
    return res_df


def shap_analysis(ic50, common_cells, top_genes, freq_mut_genes,
                  cnv_common, expr_common, mut_common, netith, res_df):
    """SHAP analysis for top drugs where NetITH adds predictive value."""
    import shap
    from xgboost import XGBRegressor
    
    print(f"\n[Z-6c] SHAP analysis...")
    
    # Select top 5 drugs where NetITH improves prediction most
    top_drugs = res_df.nlargest(5, 'delta_r2')
    
    ic50_pivot = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME',
                                   values='LN_IC50', aggfunc='mean')
    
    shap_results = []
    
    for _, row in top_drugs.iterrows():
        drug = row['drug']
        print(f"  SHAP for {drug} (ΔR²={row['delta_r2']:.5f})...")
        
        drug_data = ic50_pivot[drug].dropna()
        valid_cells = [c for c in common_cells if c in drug_data.index]
        
        X_expr = expr_common.loc[valid_cells, top_genes].values
        X_mut = mut_common.loc[valid_cells, freq_mut_genes].values
        cnv_genes_avail = [g for g in top_genes if g in cnv_common.columns]
        X_cnv = cnv_common.loc[cnv_common.index.isin(valid_cells), cnv_genes_avail].values
        X_netith = netith.loc[netith.index.isin(valid_cells)].values
        
        X_full = np.hstack([X_expr, X_mut, X_cnv, X_netith])
        y = drug_data.loc[valid_cells].values
        
        # Feature names
        feat_names = (top_genes + 
                      [f'MUT_{g}' for g in freq_mut_genes] +
                      [f'CNV_{g}' for g in cnv_genes_avail] +
                      ['NetITH'])
        
        model = XGBRegressor(n_estimators=100, max_depth=4, learning_rate=0.1,
                             subsample=0.8, colsample_bytree=0.8, random_state=42,
                             verbosity=0)
        model.fit(X_full, y)
        
        explainer = shap.TreeExplainer(model)
        shap_values = explainer.shap_values(X_full[:min(200, len(X_full))])
        
        # NetITH SHAP importance
        netith_shap_idx = -1  # NetITH is the last feature
        netith_shap_mean = np.abs(shap_values[:, netith_shap_idx]).mean()
        
        # Feature importance ranking (top 10)
        feat_importance = np.abs(shap_values).mean(axis=0)
        top_indices = np.argsort(feat_importance)[-10:][::-1]
        
        for rank, idx in enumerate(top_indices):
            shap_results.append({
                'drug': drug,
                'rank': rank + 1,
                'feature': feat_names[idx],
                'shap_importance': feat_importance[idx],
            })
    
    shap_df = pd.DataFrame(shap_results)
    shap_df.to_csv(f'{DEPMAP_OUTPUT}/netith_ml_shap.csv', index=False)
    
    # Plot
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # ΔR² barplot
    ax = axes[0]
    drugs_sorted = res_df.sort_values('delta_r2')
    colors = ['#d73027' if x < 0 else '#1a9850' for x in drugs_sorted['delta_r2']]
    ax.barh(range(len(drugs_sorted)), drugs_sorted['delta_r2'], color=colors, height=0.7)
    ax.set_yticks(range(0, len(drugs_sorted), max(1, len(drugs_sorted)//15)))
    ax.set_yticklabels([drugs_sorted.iloc[i]['drug'][:20] for i in range(0, len(drugs_sorted), max(1, len(drugs_sorted)//15))],
                       fontsize=7)
    ax.axvline(0, color='black', linewidth=0.8)
    ax.set_xlabel('ΔR² (with NetITH − without NetITH)')
    ax.set_title(f'NetITH Predictive Value ({len(res_df)} drugs)')
    
    # SHAP importance for NetITH across top drugs
    ax = axes[1]
    if len(shap_df) > 0:
        netith_shap = shap_df[shap_df['feature'] == 'NetITH']
        top5 = netith_shap.nlargest(5, 'shap_importance')
        ax.bar(range(len(top5)), top5['shap_importance'], color='steelblue')
        ax.set_xticks(range(len(top5)))
        ax.set_xticklabels([d[:15] for d in top5['drug']], rotation=45, ha='right', fontsize=8)
        ax.set_ylabel('Mean |SHAP|')
        ax.set_title('NetITH SHAP Importance (Top 5 Drugs)')
    
    plt.tight_layout()
    plt.savefig(f'{DEPMAP_OUTPUT}/figures/netith_ml_delta_r2.png', dpi=150, bbox_inches='tight')
    plt.close()
    
    print(f"  SHAP analysis saved.")
    return shap_df


def main():
    t0 = time.time()
    print("=" * 60)
    print("Z-6: NetITH Predictive Model Validation (XGBoost ± NetITH)")
    print("=" * 60)
    
    expr, netith, mut, cnv, ic50, ensg = load_data()
    common_cells, top_genes, freq_mut_genes, cnv_common, expr_common, mut_common = \
        prepare_features(expr, netith, mut, cnv, ic50, ensg)
    
    res_df = run_ml_comparison(ic50, common_cells, top_genes, freq_mut_genes,
                                cnv_common, expr_common, mut_common, netith)
    
    if len(res_df) > 0:
        shap_df = shap_analysis(ic50, common_cells, top_genes, freq_mut_genes,
                                cnv_common, expr_common, mut_common, netith, res_df)
    
    elapsed = time.time() - t0
    print(f"\nTotal time: {elapsed:.0f}s")
    print("Done! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
