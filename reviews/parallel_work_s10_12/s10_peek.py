import pandas as pd

vp = pd.read_csv('/Volumes/Mac DS/subject10/results/depmap/perturbation/virtual_perturbation_genome_wide.csv')
print(vp.columns.tolist(), len(vp))
print(vp.head(3).to_string())
vp = vp[vp.cohens_d.notna() & vp.fdr.notna() & (vp.fdr > 0)]
print('n', len(vp))
print('d range', vp.cohens_d.min(), vp.cohens_d.max())
print('|d|>0.5', (vp.cohens_d.abs() > 0.5).sum())
top = vp.sort_values('fdr').head(8)
top['nlp'] = -__import__('numpy').log10(top.fdr.clip(lower=1e-50))
print(top[['gene', 'cohens_d', 'fdr', 'nlp']].to_string())
print('max nlp', (-__import__('numpy').log10(vp.fdr.clip(lower=1e-50))).max())
