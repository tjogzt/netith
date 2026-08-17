from pathlib import Path
import os
"""D-06: bootstrap optimism-corrected C-index for nomogram models (B=1000).
Reuses run_nomogram.py data-loading logic. Outputs:
results/control/nomogram_bootstrap_summary.csv + .json
"""
import numpy as np, pandas as pd, sys, os, json, time
sys.path.insert(0, 'scripts')
from run_nomogram import load_tri_modal, load_clinical_data, parse_ajcc_stage, parse_ajcc_t, parse_ajcc_n, parse_grade
from lifelines import CoxPHFitter
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

ROOT = Path(__file__).resolve().parent.parent.parent
CLINICAL_DIR = f'{DATA_ROOT}/data/GraphHMM/clinical_real_tcga'
TRI_MODAL = f'{ROOT}/results/tcga/tcga_tri_modal_merged.csv'
CANCERS = ['BLCA','BRCA','CRC','HNSC','KIRC','LIHC','LUAD']
B = 1000
RNG = np.random.default_rng(42)

tri = load_tri_modal(TRI_MODAL)
out = []
t0 = time.time()
CANCER_MAP = {'CRC': ['COAD', 'READ']}
for cancer in CANCERS:
    clin = load_clinical_data(cancer, CLINICAL_DIR)
    if clin is None:
        continue
    clin['stage_numeric'] = clin['ajcc_pathologic_stage'].apply(parse_ajcc_stage)
    clin['t_numeric'] = clin['ajcc_pathologic_t'].apply(parse_ajcc_t)
    clin['n_numeric'] = clin['ajcc_pathologic_n'].apply(parse_ajcc_n)
    clin['grade_numeric'] = clin['tumor_grade'].apply(parse_grade)
    clin['age'] = clin['age_at_diagnosis'] / 365.25 if 'age_at_diagnosis' in clin.columns else np.nan
    clin['gender_male'] = (clin['gender'].str.lower() == 'male').astype(float)
    tri_labels = CANCER_MAP.get(cancer, [cancer])
    tri_cancer = tri[tri['cancer'].isin(tri_labels)].copy()
    merged = tri_cancer.merge(clin, on='patient', how='inner')
    if len(merged) < 30:
        out.append({'cancer': cancer, 'status': 'insufficient_merged'})
        continue

    clinical_vars = []
    for col in ['age','stage_numeric','t_numeric','n_numeric','grade_numeric','gender_male']:
        if col in merged.columns and merged[col].notna().sum() >= 20:
            clinical_vars.append(col)

    mv_cols = ['OS.time','OS','netith_bulk'] + clinical_vars
    mv = merged[mv_cols].dropna()
    mv = mv[mv['OS.time'] > 0].copy()
    if len(mv) < 30 or mv['OS'].sum() < 5:
        out.append({'cancer': cancer, 'status': 'insufficient'})
        continue

    # apparent C-index (full data)
    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(mv, duration_col='OS.time', event_col='OS')
    c_app = cph.concordance_index_
    n_events = int(mv['OS'].sum())

    # bootstrap .632 correction (out-of-bag testing avoids tied-time artefact
    # from duplicated rows in the bootstrap sample)
    oob_cs = []
    for b in range(B):
        idx = RNG.integers(0, len(mv), len(mv))
        bs = mv.iloc[idx]
        oob_mask = ~np.isin(np.arange(len(mv)), np.unique(idx))
        oob = mv.iloc[oob_mask]
        if bs['OS'].sum() < 5 or len(oob) < 30 or oob['OS'].sum() < 5:
            continue
        try:
            cph_b = CoxPHFitter(penalizer=0.1)
            cph_b.fit(bs, duration_col='OS.time', event_col='OS')
            oob_cs.append(cph_b.score(oob, scoring_method='concordance_index'))
        except Exception:
            continue
    if len(oob_cs) < 50:
        out.append({'cancer': cancer, 'status': 'bootstrap_failed', 'n_boot': len(oob_cs)})
        continue
    c_oob = np.mean(oob_cs)
    c_632 = 0.368 * c_app + 0.632 * c_oob
    out.append({'cancer': cancer, 'n': len(mv), 'n_events': n_events,
                'c_apparent': c_app, 'c_oob': c_oob,
                'c_632_corrected': c_632, 'n_boot': len(oob_cs)})
    print(f"[{cancer}] n={len(mv)} events={n_events} C_app={c_app:.3f} C_oob={c_oob:.3f} C_632={c_632:.3f} ({time.time()-t0:.0f}s)")

df = pd.DataFrame(out)
os.makedirs(f'{ROOT}/results/control', exist_ok=True)
df.to_csv(f'{ROOT}/results/control/nomogram_bootstrap_summary.csv', index=False)
json.dump(df.to_dict('records'), open(f'{ROOT}/results/control/nomogram_bootstrap_summary.json','w'), indent=2)
print("saved", len(df))
