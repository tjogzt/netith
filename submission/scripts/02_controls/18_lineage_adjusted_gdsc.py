#!/usr/bin/env python3
"""Lineage-adjusted sensitivity analysis for the GDSC NetITH-IC50 association.

For each GDSC2 drug, the Spearman correlation between NetITH and ln(IC50) is compared
with a within-lineage (cancer-type) rank-residualized partial correlation. Ranks of both
variables are centred within cancer type, and the Pearson correlation of the centred ranks
is the partial Spearman correlation; p-values use the t approximation with
df = n - k - 1 (k = number of cancer-type groups for that drug), and BH FDR is applied at
the drug level. Output: results/gdsc/lineage_adjusted_drug_rho.csv.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t as tdist

ROOT = Path(__file__).resolve().parents[2]
IC50 = Path(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"))
NET = ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv'
OUT = ROOT / 'results/gdsc/lineage_adjusted_drug_rho.csv'


def bh(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); q = np.empty(m); prev = 1.0
    for i in range(m - 1, -1, -1):
        prev = min(prev, p[o[i]] * m / (i + 1)); q[o[i]] = prev
    return q


def p_from_r(r, df):
    r = np.clip(r, -0.999999, 0.999999)
    t = r * np.sqrt(df / (1 - r * r))
    return 2 * tdist.sf(abs(t), df)


def main():
    ic = pd.read_csv(IC50)
    ic = ic[ic.DATASET == 'GDSC2'][['CELL_LINE_NAME', 'CANCER_TYPE', 'DRUG_NAME', 'LN_IC50']].dropna()
    net = pd.read_csv(NET)
    df = ic.merge(net, left_on='CELL_LINE_NAME', right_on='cell_line')
    rows = []
    for drug, g in df.groupby('DRUG_NAME'):
        g = g.dropna(subset=['NetITH', 'LN_IC50'])
        if len(g) < 30:
            continue
        n = len(g); grp = g.CANCER_TYPE.astype('category').cat.codes; k = grp.nunique()
        raw = spearmanr(g.NetITH, g.LN_IC50).statistic
        d1 = pd.Series(g.NetITH).rank().to_numpy(float)
        d2 = pd.Series(g.LN_IC50).rank().to_numpy(float)
        for code in np.unique(grp):
            m = grp == code
            d1[m] -= d1[m].mean(); d2[m] -= d2[m].mean()
        adj = np.corrcoef(d1, d2)[0, 1]
        dfree = max(n - k - 1, 1)
        rows.append(dict(drug=drug, n=n, n_lineages=k, rho_raw=raw, rho_lineage_adj=adj,
                         p_raw=p_from_r(raw, n - 2), p_lineage_adj=p_from_r(adj, dfree)))
    r = pd.DataFrame(rows)
    r['fdr_raw'] = bh(r.p_raw); r['fdr_lineage_adj'] = bh(r.p_lineage_adj)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    r.to_csv(OUT, index=False)
    print(f'{len(r)} drugs; raw median rho={r.rho_raw.median():.4f}, FDR<0.05={(r.fdr_raw < 0.05).sum()}; '
          f'lineage-adjusted median partial rho={r.rho_lineage_adj.median():.4f}, '
          f'positive={(r.rho_lineage_adj > 0).sum()}, FDR<0.05={(r.fdr_lineage_adj < 0.05).sum()}')


if __name__ == '__main__':
    main()
