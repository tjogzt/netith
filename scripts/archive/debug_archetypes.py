"""Debug: check entropy variation across archetypes."""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import numpy as np
import sys
sys.path.insert(0, str(REPO_ROOT))
from src.network_entropy.simulate import generate_archetype_set
from src.network_entropy.von_neumann import von_neumann_entropy

archetypes = generate_archetype_set(
    n_archetypes=10, n_genes=80, n_tfs=20,
    base_target_ratio=0.10, base_seed=42
)

print('Archetype entropies (unnormalized Laplacian):')
for k, grn in enumerate(archetypes):
    n_edges = int(np.sum(grn > 0))
    svn_norm = von_neumann_entropy(grn, normalize_laplacian=True)
    svn_unnorm = von_neumann_entropy(grn, normalize_laplacian=False)
    print(f'  A{k}: edges={n_edges:4d}, S_norm={svn_norm:.4f}, S_unnorm={svn_unnorm:.4f}')

print()
print('Pairwise entropy diffs (unnorm):')
all_s = [von_neumann_entropy(g, normalize_laplacian=False) for g in archetypes]
diffs = []
for i in range(len(all_s)):
    for j in range(i + 1, len(all_s)):
        d = abs(all_s[i] - all_s[j])
        diffs.append(d)
        if d > 0.1:
            print(f'  A{i} vs A{j}: diff={d:.4f} *** SIGNIFICANT')
diffs = np.array(diffs)
print(f'Min diff: {diffs.min():.4f}, Max diff: {diffs.max():.4f}, Mean diff: {diffs.mean():.4f}')
