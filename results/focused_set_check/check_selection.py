#!/usr/bin/env python3
"""Verify the documented 239-gene focused-set selection rule.

Replicates run_collectri_pipeline.py steps 0-2 (load, QC, subsample, HVGs,
CollecTRI intersect) and tests two candidate rules against the archived
results/focused_genes_collectri.txt:
  H1: all endpoints of CollecTRI edges with both endpoints among the HVGs
  H2: build_focused_gene_set(net, adata, n_genes=600) output
"""
import sys, importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("/Volumes/thinkplus/network/subject10")
spec = importlib.util.spec_from_file_location(
    "rcp", ROOT / "scripts/archive/run_collectri_pipeline.py")
rcp = importlib.util.module_from_spec(spec)
sys.modules["rcp"] = rcp
spec.loader.exec_module(rcp)

import pandas as pd
net = pd.read_csv(ROOT / "data/collectri_network.csv")
# normalize column names to decoupler schema (source/target[/weight])
net.columns = [c.lower() for c in net.columns]
print("[net]", net.shape, list(net.columns))
adata = rcp.load_and_preprocess(rcp.DATA_PATH, n_cells_max=8000, n_hvgs=2000, seed=42)

# H1: both-endpoint edge endpoints
nd = net[net.get('sign_decision', pd.Series('', index=net.index)) != 'default activation'] if 'sign_decision' in net.columns else net
nf_nd = nd[nd['source'].isin(adata.var_names) & nd['target'].isin(adata.var_names)]
h1b = set(nf_nd['source']) | set(nf_nd['target'])
print(f"[H1b] non-default edges only: {len(nf_nd)} edges, {len(h1b)} endpoint genes, {nf_nd['source'].nunique()} TFs")
net_filtered = net[net['source'].isin(adata.var_names) & net['target'].isin(adata.var_names)]
h1 = set(net_filtered['source']) | set(net_filtered['target'])
print(f"[H1] both-endpoint endpoints: {len(h1)} genes, {len(net_filtered)} edges")

# H2: script's own selector at n_genes=600
net_f2, h2_list = rcp.build_focused_gene_set(net, adata, n_genes=600)
h2 = set(h2_list)
print(f"[H2] top-TF fill to 600: {len(h2)} genes")

arch = set((ROOT / "results/focused_genes_collectri.txt").read_text().split())
print(f"[archive] {len(arch)} genes")
for name, s in [("H1", h1), ("H1b", h1b), ("H2", h2)]:
    inter = len(arch & s)
    print(f"{name}: size={len(s)}  overlap_with_archive={inter}  "
          f"only_in_archive={len(arch - s)}  only_in_rule={len(s - arch)}")
    if arch != s:
        only_a = sorted(arch - s)[:15]; only_s = sorted(s - arch)[:15]
        print(f"   archive-only (first 15): {only_a}")
        print(f"   rule-only    (first 15): {only_s}")

out = {"h1_size": len(h1), "h2_size": len(h2), "archive_size": len(arch),
       "h1_overlap": len(arch & h1), "h2_overlap": len(arch & h2),
       "h1_only_archive": sorted(arch - h1), "h1_only_rule": sorted(h1 - arch)}
import json
(ROOT / "results/focused_set_check/summary.json").write_text(json.dumps(out, indent=2))
print("done")
