"""Debug DepMap ↔ GDSC cell line matching."""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import pandas as pd, re

def normalize_name(s):
    if not isinstance(s, str): return ''
    return re.sub(r'[^A-Z0-9]', '', s.upper().strip())

# GDSC cell lines
annot = pd.read_csv('data/gdsc/cell_annot.csv', index_col=0)
cel_to_cl = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        cel_to_cl[cel] = cl

expr_raw = pd.read_csv('data/gdsc/rna_expr.csv', index_col=0)
common_cels = [c for c in expr_raw.columns if c in cel_to_cl]
cell_lines = sorted({cel_to_cl[c] for c in common_cels})

# DepMap metadata
meta = pd.read_csv('data/external/depmap_metadata.csv')
meta['name_key'] = meta['stripped_cell_line_name'].apply(normalize_name)
meta['name_key2'] = meta['cell_line_name'].apply(normalize_name)

name_to_ach = dict(zip(meta['name_key'], meta['depmap_id']))
name_to_ach2 = dict(zip(meta['name_key2'], meta['depmap_id']))
name_to_ach = {**name_to_ach, **name_to_ach2}

gdsc_norm = {normalize_name(n): n for n in cell_lines if isinstance(n, str)}

print('Sample GDSC names:')
for n in cell_lines[:20]:
    print(f'  "{n}" -> "{normalize_name(n)}"')

print('\nSample DepMap names:')
for _, r in meta.head(20).iterrows():
    print(f'  "{r["stripped_cell_line_name"]}" -> "{normalize_name(r["stripped_cell_line_name"])}"')
    print(f'  "{r["cell_line_name"]}" -> "{normalize_name(r["cell_line_name"])}"')

# Test matches
matches = {}
for norm_name, orig_name in list(gdsc_norm.items())[:20]:
    ach1 = name_to_ach.get(norm_name)
    ach2 = name_to_ach2.get(norm_name)
    print(f'  {orig_name} -> {norm_name} -> ach1={ach1}, ach2={ach2}')

# Overall
matches_all = {}
for norm_name, orig_name in gdsc_norm.items():
    if not norm_name: continue
    ach = name_to_ach.get(norm_name)
    if ach: matches_all[ach] = orig_name

print(f'\nGDSC: {len(cell_lines)} lines')
print(f'DepMap matches: {len(matches_all)}')

crispr_raw = pd.read_csv(str(DATA_ROOT / "CRISPRGeneEffect.csv"), index_col=0)
crispr_ids = set(crispr_raw.index.tolist())
matched_in_crispr = [ach for ach in matches_all if ach in crispr_ids]
print(f'In CRISPR data: {len(matched_in_crispr)} / {len(matches_all)}')

# If no matches, try fuzzy
if len(matched_in_crispr) == 0:
    print('\nNo matches found. Checking for partial overlaps...')
    # Check if any ACH- ids from matches are in crispr at all
    ach_sample = list(matches_all.keys())[:10]
    print(f'First 10 ACH from matches: {ach_sample}')
    print(f'First 10 ACH from CRISPR: {list(crispr_ids)[:10]}')
    # Any overlap at all?
    overlap = set(matches_all.keys()) & crispr_ids
    print(f'Overlap: {len(overlap)}')
