from pathlib import Path
import os
"""Control 3 (depth): sequencing-depth confounding (pan-cancer).

Depth proxy: per-sample total RSEM expected counts (Xena tcga_expected_count,
sample IDs are TCGA barcodes). Spearman rho(NetITH, log10 total counts) is
reported overall and per cancer type.
"""
import numpy as np, pandas as pd, gzip, time, json, os
from scipy.stats import spearmanr
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
OUT = 'results/control'
os.makedirs(OUT, exist_ok=True)

t0 = time.time()
expr = pd.read_csv(f'{DATA_ROOT}/data/xena/tcgapancan/tcga_expected_count.gz',
                   sep='\t', compression='gzip', index_col=0)
print(f"counts {expr.shape} ({time.time()-t0:.0f}s)")
total = expr.sum(axis=0)
total.name = 'total_expected_counts'
total.index = total.index.astype(str).str[:15]
total = total[~total.index.duplicated(keep='first')]
total = total[total > 0]

nt = pd.read_csv('results/tcga/tcga_netith.csv', index_col=0)['netith_bulk']
nt.index = nt.index.astype(str).str[:15]
nt = nt[~nt.index.duplicated(keep='first')]

c = nt.dropna().index.intersection(total.index)
r, p = spearmanr(nt.loc[c], np.log10(total.loc[c]))
print(f"ALL: NetITH vs log10 total counts: rho={r:.3f} p={p:.2g} n={len(c)}")

per_cancer = {}
cancer = pd.Series([i[5:7] for i in c], index=c)
for ct, idx in cancer.groupby(cancer).groups.items():
    if len(idx) < 30: continue
    rr, pp = spearmanr(nt.loc[idx], np.log10(total.loc[idx]))
    per_cancer[ct] = {'n': int(len(idx)), 'rho': float(rr), 'p': float(pp)}
    print(f"  {ct}: rho={rr:.3f} p={pp:.2g} n={len(idx)}")

summary = {
    'all_rho': float(r), 'all_p': float(p), 'n': int(len(c)),
    'n_cancer_types': len(per_cancer),
    'per_cancer': per_cancer,
    'depth_note': 'proxy = total RSEM expected counts per sample (Xena tcga_expected_count)',
}
pd.Series({'total_expected_counts': total}).to_csv(f'{OUT}/tcga_depth_total_counts.csv', header=True)
with open(f'{OUT}/depth_summary.json', 'w') as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
