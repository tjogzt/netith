"""
方向3: 增殖速率中介分析 (Proliferation Mediation Analysis)

量化 NetITH→IC50 关联中有多少是通过增殖速率中介的。

方法:
1. 从GDSC表达数据提取增殖标志物 (MKI67, PCNA, MCM2, TOP2A等)
2. 计算增殖metagene评分 (PC1)
3. 中介分析: NetITH → Proliferation → IC50
   - Baron-Kenny逐步法
   - Sobel检验
   - Bootstrap置信区间
   - 直接效应 vs 间接效应分解
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
from scipy import stats
from pathlib import Path
import warnings
warnings.filterwarnings("ignore")

GDSC_DIR = str(DATA_ROOT / "gdsc_download")
DATA_DIR = str(REPO_ROOT / "data/gdsc")
RESULTS_DIR = Path(str(REPO_ROOT / "results/depmap"))
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
np.random.seed(SEED)
N_BOOTSTRAP = 5000

print("=" * 70)
print("方向3: 增殖速率中介分析")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# 1. Load Data
# ═══════════════════════════════════════════════════════════
print("\n[1] Loading data...", flush=True)

# Expression
expr_raw = pd.read_csv(f"{DATA_DIR}/rna_expr.csv", index_col=0)
annot = pd.read_csv(f"{DATA_DIR}/cell_annot.csv", index_col=0)
gene_map = pd.read_csv(f"{DATA_DIR}/ensg_symbol_map.csv")
ensg_to_sym = dict(zip(gene_map['ensg'].astype(str), gene_map['symbol']))

cell_line_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        cell_line_map[cel] = cl

common_cels = [c for c in expr_raw.columns if c in cell_line_map]
expr_named = expr_raw[common_cels].copy()
expr_named.columns = [cell_line_map[c] for c in common_cels]
expr_named = expr_named.loc[:, ~expr_named.columns.duplicated()]
expr_named.index = expr_named.index.astype(str)

matched = expr_named.index.isin(ensg_to_sym.keys())
expr_sym = expr_named.loc[matched].copy()
expr_sym.index = [ensg_to_sym[g] for g in expr_sym.index]
expr_sym = expr_sym[~expr_sym.index.duplicated(keep='first')]

# Drug IC50
print("  Loading IC50...", flush=True)
ic50_raw = pd.read_csv(f"{GDSC_DIR}/GDSC2_IC50_all.csv")
ic50_mat = ic50_raw.pivot_table(
    index='CELL_LINE_NAME', columns='DRUG_NAME',
    values='LN_IC50', aggfunc='mean'
)
print(f"  IC50 matrix: {ic50_mat.shape[0]} cells × {ic50_mat.shape[1]} drugs", flush=True)

# NetITH
netith = pd.read_csv(str(REPO_ROOT / "results/gdsc/gdsc_netith_cell_lines.csv"), index_col=0)

# ═══════════════════════════════════════════════════════════
# 2. Proliferation Metagene Score
# ═══════════════════════════════════════════════════════════
print("\n[2] Computing proliferation metagene score...", flush=True)

PROLIF_GENES = ['MKI67', 'PCNA', 'MCM2', 'TOP2A',
                'CCNB1', 'CCNB2', 'CDK1', 'BIRC5', 'CDC20',
                'AURKA', 'AURKB', 'MCM3', 'MCM4', 'MCM5', 'MCM6', 'MCM7',
                'TYMS', 'RRM2']
available_prolif = [g for g in PROLIF_GENES if g in expr_sym.index]
missing = [g for g in PROLIF_GENES if g not in expr_sym.index]
print(f"  Available: {len(available_prolif)}/{len(PROLIF_GENES)}")
if missing:
    print(f"  Missing: {missing}")

prolif_expr = expr_sym.loc[available_prolif].astype(float)
prolif_z = prolif_expr.subtract(prolif_expr.mean(axis=1), axis=0).divide(
    prolif_expr.std(axis=1) + 1e-10, axis=0)

from sklearn.decomposition import PCA
pca = PCA(n_components=1)
prolif_pc1 = pca.fit_transform(prolif_z.T.values).flatten()
prolif_score = pd.Series(prolif_pc1, index=prolif_z.columns)
prolif_score = (prolif_score - prolif_score.mean()) / prolif_score.std()

print(f"  PC1 variance explained: {pca.explained_variance_ratio_[0]:.3f}")

# ═══════════════════════════════════════════════════════════
# 3. Align Data
# ═══════════════════════════════════════════════════════════
print("\n[3] Aligning datasets...", flush=True)

common_all = sorted(set(netith.index) & set(prolif_score.index) & set(ic50_mat.index))
print(f"  Common cell lines (expr+NetITH+IC50): {len(common_all)}")

n_all = netith.loc[common_all, 'NetITH'].values
p_all = prolif_score.loc[common_all].values

# ═══════════════════════════════════════════════════════════
# 4. Mediation Analysis Functions
# ═══════════════════════════════════════════════════════════
print("\n[4] Running mediation for all drugs...", flush=True)

def mediation_bootstrap(X, M, Y, n_boot=N_BOOTSTRAP):
    """Bootstrap mediation"""
    n = len(X)
    boot = {'a': [], 'b': [], 'c': [], 'c_prime': [], 'indirect': []}
    for _ in range(n_boot):
        idx = np.random.choice(n, n, replace=True)
        Xb, Mb, Yb = X[idx], M[idx], Y[idx]
        a = np.cov(Xb, Mb)[0, 1] / (np.var(Xb) + 1e-10)
        c = np.cov(Xb, Yb)[0, 1] / (np.var(Xb) + 1e-10)
        Xmat = np.column_stack([np.ones(n), Xb, Mb])
        try:
            beta = np.linalg.lstsq(Xmat, Yb, rcond=None)[0]
            c_prime, b_val = beta[1], beta[2]
        except:
            c_prime, b_val = 0, 0
        boot['a'].append(a); boot['b'].append(b_val)
        boot['c'].append(c); boot['c_prime'].append(c_prime)
        boot['indirect'].append(a * b_val)
    return {k: np.array(v) for k, v in boot.items()}

def mediation_analysis(X, M, Y):
    """Full mediation for one drug"""
    valid = ~(np.isnan(X) | np.isnan(M) | np.isnan(Y))
    Xv, Mv, Yv = X[valid], M[valid], Y[valid]
    if len(Xv) < 50:
        return None
    
    # Standardize
    Xs = (Xv - Xv.mean()) / Xv.std()
    Ms = (Mv - Mv.mean()) / Mv.std()
    Ys = (Yv - Yv.mean()) / Yv.std()
    
    # Path a: X → M
    slope_a, _, _, _, _ = stats.linregress(Xs, Ms)
    # Path c: X → Y (total)
    slope_c, _, _, _, _ = stats.linregress(Xs, Ys)
    # Path c', b: Y ~ X + M
    Xmat = np.column_stack([np.ones(len(Xs)), Xs, Ms])
    beta = np.linalg.lstsq(Xmat, Ys, rcond=None)[0]
    c_prime, b_path = beta[1], beta[2]
    
    # SE via residuals
    resid = Ys - Xmat @ beta
    XX_inv = np.linalg.inv(Xmat.T @ Xmat)
    se_all = np.sqrt(np.diag(XX_inv * (resid @ resid) / (len(Xs) - 3)))
    se_cprime, se_b = se_all[1], se_all[2]
    # SE for path a
    se_a = np.sqrt((1 - slope_a**2) / (len(Xs) - 2))
    
    indirect = slope_a * b_path
    se_indirect = np.sqrt(slope_a**2 * se_b**2 + b_path**2 * se_a**2)
    z_sobel = indirect / se_indirect if se_indirect > 0 else 0
    p_sobel = 2 * (1 - stats.norm.cdf(abs(z_sobel)))
    
    boot = mediation_bootstrap(Xs, Ms, Ys, N_BOOTSTRAP)
    ci_95 = np.percentile(boot['indirect'], [2.5, 97.5])
    prop = indirect / slope_c if abs(slope_c) > 1e-10 else 0
    
    return {
        'n': len(Xs), 'total_c': slope_c, 'direct_cprime': c_prime,
        'indirect_ab': indirect, 'path_a': slope_a, 'path_b': b_path,
        'sobel_z': z_sobel, 'sobel_p': p_sobel,
        'ci95_low': ci_95[0], 'ci95_high': ci_95[1],
        'prop_mediated': prop
    }

# ═══════════════════════════════════════════════════════════
# 5. Run
# ═══════════════════════════════════════════════════════════
results_all = []
n_done = 0

# Use top 200 drugs with most cell lines
drug_n = ic50_mat.loc[common_all].notna().sum()
drug_n = drug_n.sort_values(ascending=False)
top_drugs = drug_n.head(200).index

for drug in top_drugs:
    ic50_vals = ic50_mat.loc[common_all, drug].values.astype(float)
    res = mediation_analysis(n_all, p_all, ic50_vals)
    if res:
        res['drug'] = drug
        results_all.append(res)
        n_done += 1

results_df = pd.DataFrame(results_all)
results_df = results_df.sort_values('sobel_z', key=abs, ascending=False)

print(f"  Drugs analyzed: {n_done}", flush=True)

# ═══════════════════════════════════════════════════════════
# 6. Report
# ═══════════════════════════════════════════════════════════
print(f"\n[6] Results\n{'='*70}")

# NetITH-Proliferation (path a)
a_val = results_df['path_a'].iloc[0] if len(results_df) > 0 else np.nan
rho_np, p_np = stats.spearmanr(n_all, p_all)
print(f"\n  NetITH → Proliferation:")
print(f"    Spearman ρ = {rho_np:.4f} (p={p_np:.2e})")
print(f"    Path a (standardized β) = {a_val:.4f}")

# Summary stats
sig_med = results_df[results_df['sobel_p'] < 0.05]
print(f"\n  Drugs with significant mediation (Sobel p<0.05): {len(sig_med)}/{len(results_df)}")

prop_vals = results_df['prop_mediated'].clip(-1, 1)
print(f"  Proportion mediated:")
print(f"    Mean   = {prop_vals.mean():.4f}")
print(f"    Median = {prop_vals.median():.4f}")
print(f"    IQR    = [{prop_vals.quantile(0.25):.4f}, {prop_vals.quantile(0.75):.4f}]")

# Key NER drugs
key_drugs_lower = ['gemcitabine', 'oxaliplatin', 'temozolomide', 'cytarabine',
                   'fludarabine']
print(f"\n  Key NER drugs:")
for kd in key_drugs_lower:
    match = results_df[results_df['drug'].str.lower().str.contains(kd, na=False)]
    if len(match) > 0:
        row = match.iloc[0]
        sig = "*" if row['sobel_p'] < 0.05 else ""
        print(f"    {row['drug']:<30} total_c={row['total_c']:+.4f}  "
              f"direct={row['direct_cprime']:+.4f}  indirect={row['indirect_ab']:+.4f}  "
              f"%med={row['prop_mediated']:.3f}  p={row['sobel_p']:.4f} {sig}")

# Top 15 most mediated
print(f"\n  Top 15 drugs by mediation proportion:")
top15 = results_df.head(15)
for _, row in top15.iterrows():
    sig = "*" if row['sobel_p'] < 0.05 else ""
    print(f"    {row['drug']:<35} c={row['total_c']:+.4f}  "
          f"c'={row['direct_cprime']:+.4f}  ab={row['indirect_ab']:+.4f}  "
          f"%={row['prop_mediated']:.3f}  p={row['sobel_p']:.4f} {sig}")

# Save
out = RESULTS_DIR / "ext_d3_proliferation_mediation.csv"
results_df.to_csv(out, index=False)
print(f"\n  → {out}")

# Aggregate for manuscript
print(f"\n{'='*70}")
print(f"MANUSCRIPT SUMMARY")
print(f"{'='*70}")
print(f"  NetITH-proliferation Spearman ρ = {rho_np:.4f}")
print(f"  Mean proportion mediated across 200 drugs = {prop_vals.mean():.3f}")
print(f"  Median proportion mediated = {prop_vals.median():.3f}")
print(f"  % drugs with significant mediation = {100*len(sig_med)/len(results_df):.1f}%")

# Check: if median proportion < 0.5, NetITH has substantial direct effect
if prop_vals.median() < 0.5:
    print(f"  CONCLUSION: Proliferation mediates only {prop_vals.median():.1%} of NetITH-drug")
    print(f"  association on average. NetITH retains substantial direct/independent")
    print(f"  contribution beyond proliferation. This supports NetITH as a distinct")
    print(f"  functional heterogeneity dimension, not merely a proliferation proxy.")
else:
    print(f"  CAUTION: Proliferation mediates >50% of NetITH-drug association.")
    print(f"  NetITH's independent contribution requires careful interpretation.")

print(f"\nDone.")
