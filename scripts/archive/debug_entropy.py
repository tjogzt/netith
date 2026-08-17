"""Debug script: compare entropy measures across graph types."""
import numpy as np
import math
from src.network_entropy.von_neumann import von_neumann_entropy, laplacian_matrix
from src.network_entropy.spectral import spectral_entropy
from scipy.linalg import eigvalsh

n = 80

graphs = {}

# Complete graph
adj_complete = np.ones((n, n)) - np.eye(n)
graphs['Complete'] = adj_complete

# Star graph
adj_star = np.zeros((n, n))
adj_star[0, 1:] = 1
adj_star[1:, 0] = 1
graphs['Star'] = adj_star

# Path graph
adj_path = np.zeros((n, n))
for i in range(n - 1):
    adj_path[i, i + 1] = 1
    adj_path[i + 1, i] = 1
graphs['Path'] = adj_path

# Empty graph
adj_empty = np.zeros((n, n))
graphs['Empty'] = adj_empty

# Random sparse (like our simulation)
rng = np.random.RandomState(42)
adj_rand = np.zeros((n, n))
for i in range(20):
    targets = rng.choice(n, size=max(3, int(n * 0.1)), replace=False)
    for t in targets:
        adj_rand[i, t] = rng.uniform(0.3, 1.0)
graphs['Sim-like'] = adj_rand

# Two different random graphs with different seed
rng2 = np.random.RandomState(99)
adj_rand2 = np.zeros((n, n))
for i in range(20):
    targets = rng2.choice(n, size=max(3, int(n * 0.12)), replace=False)
    for t in targets:
        adj_rand2[i, t] = rng2.uniform(0.3, 1.0)
graphs['Sim-like2'] = adj_rand2

# Bipartite-like
adj_bip = np.zeros((n, n))
adj_bip[:40, 40:] = 1
graphs['Bipartite'] = adj_bip

# Erdos-Renyi dense
adj_er = (rng.rand(n, n) < 0.3).astype(float)
np.fill_diagonal(adj_er, 0)
graphs['ER-dense'] = adj_er

print(f'log2(80) = {math.log2(80):.4f}')
print()
header = f'{"Graph":<15} {"S_VN(norm)":<12} {"S_VN(unnorm)":<12} {"S_spec(norm)":<12} {"S_spec(unnorm)":<12}'
print(header)
print('-' * len(header))

for name, adj in graphs.items():
    svn_norm = von_neumann_entropy(adj, normalize_laplacian=True)
    svn_unnorm = von_neumann_entropy(adj, normalize_laplacian=False)
    sspec_norm = spectral_entropy(adj, normalize_laplacian=True)
    sspec_unnorm = spectral_entropy(adj, normalize_laplacian=False)
    print(f'{name:<15} {svn_norm:<12.4f} {svn_unnorm:<12.4f} {sspec_norm:<12.4f} {sspec_unnorm:<12.4f}')

# Also check: what if we use the adjacency matrix directly as density matrix?
print()
print("--- Adjacency matrix as density matrix ---")
for name, adj in graphs.items():
    trace_a = np.trace(adj)
    if trace_a > 0:
        rho = adj / trace_a
        eigs = eigvalsh(rho)
        eigs = np.clip(eigs, 1e-12, None)
        eigs = eigs / np.sum(eigs)
        svn_adj = -np.sum(eigs * np.log2(eigs))
        print(f'{name:<15} S_VN(A): {svn_adj:.4f}')
    else:
        print(f'{name:<15} S_VN(A): 0.0000')
