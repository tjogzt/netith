import pandas as pd

sr = pd.read_csv('/Volumes/Mac DS/subject10/results/gdsc/teschendorff/signaling_entropy_gdsc.csv')
print(sr.columns.tolist(), sr.shape)
print(sr.head())
print(sr.describe().to_string())
print('n zero:', (sr.iloc[:, 1] == 0).sum())
print('n unique:', sr.iloc[:, 1].nunique())
print(sr.iloc[:, 1].value_counts().head(10))
ni = pd.read_csv('/Volumes/Mac DS/subject10/results/gdsc/gdsc_netith_cell_lines.csv')
print(ni.columns.tolist(), ni.shape)
print(ni.describe().to_string())
