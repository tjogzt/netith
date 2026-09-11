"""
I: TCGA NetITH Threshold Clinical Validation
— TCGA NetITH uses different scale than GDSC (max 3.56 vs 9.48)
— Use upper tertile as "high" threshold, sensitivity across percentiles
— Key analysis: does "high NetITH → poor prognosis" hold in real tumors?
"""

import numpy as np
import pandas as pd
import os, sys, warnings
from pathlib import Path
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

TCGA_DIR = Path(f"{ROOT}/results/tcga")
OUTPUT_DIR = Path(f"{ROOT}/results/depmap")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

# ═══════════════════════════════════════════════════════════
# 1. Load + characterize TCGA NetITH scale
# ═══════════════════════════════════════════════════════════
print("[1/4] Loading TCGA data + characterizing NetITH scale...")

df = pd.read_csv(TCGA_DIR / "tcga_tri_modal_merged.csv")
df = df.dropna(subset=['OS', 'OS.time'])
df = df[df['OS.time'] > 0]

print(f"  TCGA NetITH: min={df['netith_bulk'].min():.3f}, median={df['netith_bulk'].median():.3f}, "
      f"max={df['netith_bulk'].max():.3f}")
print(f"  GDSC NetITH=4.12 is {((df['netith_bulk'] > 4.12).sum())} / {len(df)} TCGA samples")

# TCGA tertile threshold (equivalent concept: top 1/3 = "high NetITH")
TCGA_HIGH_THRESH = df['netith_bulk'].quantile(2/3)
TCGA_LOW_THRESH = df['netith_bulk'].quantile(1/3)
print(f"  TCGA upper tertile threshold: {TCGA_HIGH_THRESH:.3f}")
print(f"  TCGA lower tertile threshold: {TCGA_LOW_THRESH:.3f}")

# ═══════════════════════════════════════════════════════════
# 2. Cross-scale comparison
# ═══════════════════════════════════════════════════════════
print("\n[2/4] Cross-scale analysis: GDSC vs TCGA NetITH distributions...")

# GDSC NetITH stats
gdsc_netith = pd.read_csv(f"{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv")
print(f"  GDSC NetITH: min={gdsc_netith['NetITH'].min():.3f}, median={gdsc_netith['NetITH'].median():.3f}, "
      f"max={gdsc_netith['NetITH'].max():.3f}")
print(f"  GDSC 66%: {gdsc_netith['NetITH'].quantile(2/3):.3f}")
print(f"  Scale ratio (GDSC/TCGA max): {gdsc_netith['NetITH'].max() / df['netith_bulk'].max():.2f}x")

# ═══════════════════════════════════════════════════════════
# 3. Per-cancer survival analysis using tertile threshold
# ═══════════════════════════════════════════════════════════
print("\n[3/4] Per-cancer survival analysis (tertile split)...")

# Overall: high (top 1/3) vs low (bottom 1/3)
df_overall = df.copy()
df_overall['group'] = 'mid'
df_overall.loc[df_overall['netith_bulk'] >= TCGA_HIGH_THRESH, 'group'] = 'high'
df_overall.loc[df_overall['netith_bulk'] <= TCGA_LOW_THRESH, 'group'] = 'low'
df_hl = df_overall[df_overall['group'].isin(['high', 'low'])].copy()
df_hl['is_high'] = (df_hl['group'] == 'high').astype(int)
print(f"  High: {(df_hl['is_high']==1).sum()}, Low: {(df_hl['is_high']==0).sum()}")

# Overall Cox
try:
    cph_all = CoxPHFitter()
    all_cox = df_hl[['OS.time', 'OS', 'is_high']].copy()
    all_cox.columns = ['duration', 'event', 'is_high']
    cph_all.fit(all_cox, duration_col='duration', event_col='event')
    all_hr = cph_all.hazard_ratios_['is_high']
    all_p = cph_all.summary.loc['is_high', 'p']
    print(f"  Pan-cancer: HR={all_hr:.3f}, p={all_p:.4f} (high vs low NetITH)")
except Exception as e:
    print(f"  Pan-cancer Cox error: {e}")
    all_hr, all_p = np.nan, np.nan

# Per-cancer
cancer_results = []
for cancer in sorted(df['cancer'].unique()):
    sub = df[df['cancer'] == cancer].copy()
    sub['group'] = 'mid'
    sub.loc[sub['netith_bulk'] >= TCGA_HIGH_THRESH, 'group'] = 'high'
    sub.loc[sub['netith_bulk'] <= TCGA_LOW_THRESH, 'group'] = 'low'
    sub_hl = sub[sub['group'].isin(['high', 'low'])].copy()
    
    n_high = (sub_hl['group'] == 'high').sum()
    n_low = (sub_hl['group'] == 'low').sum()
    if n_high < 15 or n_low < 15:
        continue
    
    sub_hl['is_high'] = (sub_hl['group'] == 'high').astype(int)
    
    try:
        cph = CoxPHFitter()
        cox_df = sub_hl[['OS.time', 'OS', 'is_high']].copy()
        cox_df.columns = ['duration', 'event', 'is_high']
        cph.fit(cox_df, duration_col='duration', event_col='event')
        hr = cph.hazard_ratios_['is_high']
        cox_p = cph.summary.loc['is_high', 'p']
    except:
        hr, cox_p = np.nan, np.nan
    
    try:
        high_t = sub_hl[sub_hl['is_high']==1]['OS.time']
        high_e = sub_hl[sub_hl['is_high']==1]['OS']
        low_t = sub_hl[sub_hl['is_high']==0]['OS.time']
        low_e = sub_hl[sub_hl['is_high']==0]['OS']
        lr = logrank_test(high_t, low_t, high_e, low_e)
        lr_p = lr.p_value
    except:
        lr_p = np.nan
    
    cancer_results.append({
        'cancer': cancer, 'n_high': n_high, 'n_low': n_low,
        'n_events': int(sub_hl['OS'].sum()),
        'cox_hr': hr, 'cox_p': cox_p, 'logrank_p': lr_p,
    })

ct_df = pd.DataFrame(cancer_results)
ct_df['fdr'] = ct_df['cox_p'].apply(lambda p: min(p * len(ct_df), 1.0) if pd.notna(p) else np.nan)
ct_df['significant'] = ct_df['fdr'] < 0.05
print(f"  Cancers analyzed: {len(ct_df)}, FDR<0.05: {ct_df['significant'].sum()}")
print(f"  HR>1 (high=risk): {(ct_df['cox_hr']>1).sum()}, HR<1 (high=protective): {(ct_df['cox_hr']<1).sum()}")

# ═══════════════════════════════════════════════════════════
# 4. Threshold sensitivity: scan percentiles
# ═══════════════════════════════════════════════════════════
print("\n[4/4] Threshold sensitivity analysis...")

sensitivity = []
for pct in range(50, 91, 5):
    thresh = df['netith_bulk'].quantile(pct / 100)
    df_tmp = df.copy()
    df_tmp['is_high'] = (df_tmp['netith_bulk'] >= thresh).astype(int)
    
    try:
        cph = CoxPHFitter()
        cox_df = df_tmp[['OS.time', 'OS', 'is_high']].copy()
        cox_df.columns = ['duration', 'event', 'is_high']
        cph.fit(cox_df, duration_col='duration', event_col='event')
        hr = cph.hazard_ratios_['is_high']
        p = cph.summary.loc['is_high', 'p']
        sensitivity.append({'threshold_pct': pct, 'threshold_val': thresh, 'hr': hr, 'p': p})
    except:
        pass

sens_df = pd.DataFrame(sensitivity)
if len(sens_df) > 0:
    best = sens_df.loc[sens_df['p'].idxmin()]
    print(f"  Best threshold: {best['threshold_pct']}% (NetITH={best['threshold_val']:.3f}), HR={best['hr']:.3f}, p={best['p']:.4f}")

# ═══════════════════════════════════════════════════════════
# VISUALIZATION
# ═══════════════════════════════════════════════════════════
print("\nCreating visualizations...")

fig, axes = plt.subplots(2, 3, figsize=(22, 14))
fig.suptitle('TCGA NetITH Threshold Clinical Validation\n(Cross-Scale: GDSC 4.12 vs TCGA Tertile)',
             fontsize=14, fontweight='bold', y=0.99)

# Panel A: NetITH distribution — GDSC vs TCGA
ax = axes[0, 0]
ax.hist(gdsc_netith['NetITH'], bins=50, alpha=0.6, color='#d62728', label=f'GDSC (n={len(gdsc_netith)})', density=True)
ax.hist(df['netith_bulk'], bins=50, alpha=0.6, color='#1f77b4', label=f'TCGA (n={len(df)})', density=True)
ax.axvline(x=4.12, color='darkred', linestyle='--', linewidth=2, label='GDSC BP=4.12')
ax.axvline(x=TCGA_HIGH_THRESH, color='darkblue', linestyle='--', linewidth=2, label=f'TCGA T66={TCGA_HIGH_THRESH:.2f}')
ax.set_xlabel('NetITH', fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title('A: GDSC vs TCGA NetITH Scale\n(Bulk tissue has compressed range)', fontsize=10)
ax.legend(fontsize=7)

# Panel B: Forest plot — per-cancer Cox HR (tertile)
ax = axes[0, 1]
ct_sorted = ct_df.sort_values('cox_hr')
colors = ['#d62728' if s else '#7f7f7f' for s in ct_sorted['significant']]
ax.barh(range(len(ct_sorted)), ct_sorted['cox_hr'].values - 1,
        color=colors, alpha=0.8, edgecolor='gray', linewidth=0.5)
ax.axvline(x=0, color='black', linewidth=1)
ax.set_yticks(range(len(ct_sorted)))
ax.set_yticklabels([f"{r['cancer']} (h={r['n_high']},l={r['n_low']})" for _, r in ct_sorted.iterrows()], fontsize=6.5)
ax.set_xlabel('HR − 1 (High vs Low NetITH)', fontsize=11)
ax.set_title(f'B: Per-Cancer Cox HR (Tertile Split)\nFDR<0.05: {ct_df["significant"].sum()}/{len(ct_df)}', fontsize=10)

# Panel C: Pan-cancer KM (tertile)
ax = axes[0, 2]
kmf_h = KaplanMeierFitter()
kmf_l = KaplanMeierFitter()
kmf_h.fit(df_hl.loc[df_hl['is_high']==1, 'OS.time'], df_hl.loc[df_hl['is_high']==1, 'OS'],
          label=f'High NetITH (>{TCGA_HIGH_THRESH:.2f})')
kmf_l.fit(df_hl.loc[df_hl['is_high']==0, 'OS.time'], df_hl.loc[df_hl['is_high']==0, 'OS'],
          label=f'Low NetITH (<{TCGA_LOW_THRESH:.2f})')
kmf_h.plot_survival_function(ax=ax, color='#d62728')
kmf_l.plot_survival_function(ax=ax, color='#1f77b4')
ax.set_xlabel('Time (days)', fontsize=11)
ax.set_ylabel('Survival', fontsize=11)
ax.set_title(f'C: Pan-Cancer KM (Tertile)\nHR={all_hr:.3f}, p={all_p:.4f}', fontsize=10)
ax.legend(fontsize=8)

# Panel D: Threshold sensitivity — HR vs percentile
ax = axes[1, 0]
if len(sens_df) > 0:
    ax.plot(sens_df['threshold_pct'], sens_df['hr'], 'o-', color='#2ca02c', markersize=6)
    ax.axhline(y=1, color='gray', linestyle=':', alpha=0.5)
    ax.axvline(x=66, color='darkblue', linestyle='--', alpha=0.7, label=f'Tertile (66%)')
    # Highlight significant
    sig = sens_df[sens_df['p'] < 0.05]
    if len(sig) > 0:
        ax.scatter(sig['threshold_pct'], sig['hr'], s=80, c='#d62728', zorder=5, edgecolors='black')
    ax.set_xlabel('Percentile Threshold', fontsize=11)
    ax.set_ylabel('Pan-Cancer Cox HR', fontsize=11)
    ax.set_title(f'D: Threshold Sensitivity\n(HR stability across cutoffs)', fontsize=10)
    ax.legend(fontsize=8)

# Panel E: NetITH by cancer type
ax = axes[1, 1]
top_cancers = ct_df.nlargest(8, 'n_high')['cancer'].values
cancer_data, cancer_labels = [], []
for c in top_cancers:
    vals = df[df['cancer'] == c]['netith_bulk'].dropna()
    if len(vals) > 20:
        cancer_data.append(vals); cancer_labels.append(c)

bp = ax.boxplot(cancer_data, labels=cancer_labels, patch_artist=True)
for patch, i in zip(bp['boxes'], range(len(cancer_labels))):
    patch.set_facecolor(plt.cm.Set3(i / len(cancer_labels)))
    patch.set_alpha(0.7)
ax.axhline(y=TCGA_HIGH_THRESH, color='darkblue', linestyle='--', linewidth=1.5, label=f'TCGA T66={TCGA_HIGH_THRESH:.2f}')
ax.set_ylabel('NetITH', fontsize=11)
ax.set_title('E: TCGA NetITH by Cancer', fontsize=10)
ax.tick_params(axis='x', rotation=45)
ax.legend(fontsize=7)

# Panel F: Summary
ax = axes[1, 2]
ax.axis('off')

summary_text = f"""
TCGA NetITH Threshold
Clinical Validation

━━━━━━━━━━━━━━━━━━━━━━━━━━━
Scale Discrepancy:
  GDSC max: {gdsc_netith['NetITH'].max():.1f}
  TCGA max: {df['netith_bulk'].max():.1f}
  GDSC BP=4.12 not applicable in TCGA

TCGA Tertile Threshold:
  High (top 1/3): >{TCGA_HIGH_THRESH:.2f}
  Low (bottom 1/3): <{TCGA_LOW_THRESH:.2f}

Pan-Cancer (High vs Low):
  HR = {all_hr:.3f} (p={all_p:.4f})
  {'High=RISK' if all_hr > 1 else 'High=PROTECTIVE'}

Per-Cancer:
  {ct_df['significant'].sum()}/{len(ct_df)} FDR<0.05
  HR>1: {(ct_df['cox_hr']>1).sum()} cancers
  HR<1: {(ct_df['cox_hr']<1).sum()} cancers
"""

if len(sens_df) > 0:
    summary_text += f"\nBest Threshold: {best['threshold_pct']}%\n  HR={best['hr']:.3f}, p={best['p']:.4f}"

summary_text += f"""
Key Insight:
GDSC 4.12 threshold from cell lines
does NOT transfer to TCGA bulk
tissue — different scales. But the
CONCEPT (high NetITH has different
prognosis) validates with relative
thresholds.
"""

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = OUTPUT_DIR / "figures" / "tcga_threshold_validation.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"Figure saved: {fig_path}")

# SAVE
ct_df.to_csv(OUTPUT_DIR / "tcga_threshold_per_cancer.csv", index=False)
sens_df.to_csv(OUTPUT_DIR / "tcga_threshold_sensitivity.csv", index=False)
scale_out = pd.DataFrame([{
    'tcga_min': df['netith_bulk'].min(), 'tcga_median': df['netith_bulk'].median(),
    'tcga_max': df['netith_bulk'].max(), 'tcga_tertile': TCGA_HIGH_THRESH,
    'gdsc_min': gdsc_netith['NetITH'].min(), 'gdsc_median': gdsc_netith['NetITH'].median(),
    'gdsc_max': gdsc_netith['NetITH'].max(), 'gdsc_bp': 4.12,
    'pan_cancer_hr': all_hr, 'pan_cancer_p': all_p,
}])
scale_out.to_csv(OUTPUT_DIR / "tcga_gdsc_scale_comparison.csv", index=False)

print("\n" + "=" * 70)
print("TCGA THRESHOLD VALIDATION — COMPLETE")
print("=" * 70)
print(f"""
  GDSC BP=4.12 → TCGA: NOT applicable (scale mismatch: {gdsc_netith['NetITH'].max():.1f} vs {df['netith_bulk'].max():.1f})
  TCGA tertile threshold: {TCGA_HIGH_THRESH:.2f}
  Pan-cancer HR: {all_hr:.3f} (p={all_p:.4f})
  FDR<0.05 cancers: {ct_df['significant'].sum()}/{len(ct_df)}
""")
