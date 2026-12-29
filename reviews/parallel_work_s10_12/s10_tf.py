import pandas as pd

tf = pd.read_csv('/Volumes/Mac DS/subject10/results/depmap/ext_d5_tf_perturb_mediation.csv')
print(tf.columns.tolist(), len(tf))
top = tf.sort_values('prop_mediated', ascending=False).head(12)
print(top[['tf', 'indirect_ab', 'ci95_low', 'ci95_high', 'prop_mediated', 'total_c']].to_string())
print()
print('sorted by indirect_ab:')
print(top.sort_values('indirect_ab')[['tf', 'indirect_ab', 'ci95_low', 'ci95_high', 'prop_mediated']].to_string())
