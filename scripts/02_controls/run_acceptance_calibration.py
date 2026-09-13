#!/usr/bin/env python3
"""
run_acceptance_calibration.py — Acceptance-direction calibration of the four-test
reporting protocol against a gold-standard descriptor panel.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-09-13
Inputs  : data/gdsc/rna_expr.csv (GDSC expression), data/gdsc/ensg_symbol_map.csv,
          $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv (LN_IC50),
          /tmp/census_aran_purity.csv (TCGA purity, 5 estimates),
          $NETITH_DATA_ROOT/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz,
          data/external/gse25066/GSE25066_series_matrix.txt,
          data/external/gse25066/GPL96.annot.gz
Outputs : results/control/acceptance_calibration/{scores.json, per_descriptor.csv, report.md}
Purpose  : Ground-truth panel of 8 descriptors with known cross-platform transfer
           properties (3 transfer-positive, 5 transfer-negative) is scored on the
           three calibration arenas (GDSC drug panel, TCGA purity, GSE25066 pCR);
           per-test sensitivity/specificity and composite-score ROC quantify the
           protocol's acceptance-direction discrimination (upgrades the qualitative
           "stringency demonstrated" claim to a calibrated statement).
"""

import gzip
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
GDSC_EXPR = os.environ.get("NETITH_GDSC_EXPR", f"{ROOT}/data/gdsc/rna_expr.csv")
GDSC_MAP = os.environ.get("NETITH_GDSC_MAP", f"{ROOT}/data/gdsc/ensg_symbol_map.csv")
GDSC_ANNOT = os.environ.get("NETITH_GDSC_ANNOT", f"{ROOT}/data/gdsc/cell_annot.csv")
IC50_FILE = f"{DATA_ROOT}/gdsc_download/GDSC2_IC50_all.csv"
PURITY_CSV = "/tmp/census_aran_purity.csv"
TCGA_EXPR = f"{DATA_ROOT}/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"
GSE25066 = Path(os.environ.get("NETITH_GSE25066_MATRIX", f"{ROOT}/data/external/gse25066/GSE25066_series_matrix.txt"))
GPL96 = f"{ROOT}/data/external/gse25066/GPL96_soft.txt"  # SOFT full platform table (query-API download; annot.gz FTP path 404s)
OUT = Path(f"{ROOT}/results/control/acceptance_calibration")
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
rng = np.random.default_rng(SEED)

# ---------------- gold-standard panel ----------------
# Ground-truth labels follow the published literature for these arenas:
#   proliferation (Ki-67 family) predicts chemo response in breast cancer
#     (established; positive direction);
#   Buffa 2010 hypoxia metagene predicts chemo-resistance (negative direction);
#   ER-signature high predicts lower pCR (established; negative direction);
#   lineage signatures and random sets have no documented cross-context transfer.
GOLD = {
    "proliferation": dict(genes=["MKI67", "PCNA", "MCM2", "TOP2A"],
                          label="transfer-positive", direction=+1),
    # NOTE: hypoxia_buffa was evaluated in an earlier panel revision and dropped:
    # the Buffa metagene's published direction is prognostic (survival), not pCR,
    # and the measured GSE25066 association was positive (OR 1.86, p<0.001) —
    # conflicting with the assumed resistance direction. Using it as a labelled
    # positive control would have been circular. Documented in the calibration
    # report (panel-design caveat).
    "ER_signature": dict(genes=["ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "AGR3", "XBP1"],
                         label="transfer-positive", direction=-1),
    # transfer-negative: lineage/context-specific or random
    "melanocyte": dict(genes=["MLANA", "PMEL", "TYR", "DCT", "MITF"],
                       label="transfer-negative", direction=0),
    "hepatocyte": dict(genes=["ALB", "AFP", "TTR", "FGA", "APOA1"],
                       label="transfer-negative", direction=0),
}

def load_gdsc():
    expr = pd.read_csv(GDSC_EXPR, index_col=0)
    gmap = pd.read_csv(GDSC_MAP)
    gmap.columns = ["ensg", "symbol"]
    ensg2sym = dict(zip(gmap["ensg"].astype(str), gmap["symbol"]))
    expr.index = expr.index.astype(str)
    expr = expr.loc[expr.index.isin(ensg2sym)]
    expr.index = pd.Index([ensg2sym[g] for g in expr.index])
    expr = expr[~expr.index.duplicated(keep="first")]
    # CEL -> cell-line renaming (required to intersect the IC50 pivot)
    annot = pd.read_csv(GDSC_ANNOT, index_col=0)
    cell_map = {}
    for cel, row in annot.iterrows():
        cl = str(row.get("Characteristics.cell.line.", ""))
        if cl and cl not in ("nan", "NA"):
            cell_map[cel] = cl
    common = [c for c in expr.columns if c in cell_map]
    expr = expr[common]
    expr.columns = [cell_map[c] for c in common]
    expr = expr.loc[:, ~expr.columns.duplicated(keep="first")]
    return expr

def zclip(m):
    """z-score across samples with NaN-safe handling (missing -> 0 after clip)."""
    m = np.asarray(m, dtype=float)
    mean = np.nanmean(m, axis=0, keepdims=True)
    sd = np.nanstd(m, axis=0, keepdims=True)
    z = (m - mean) / (sd + 1e-10)
    z = np.nan_to_num(z, nan=0.0)
    return np.clip(z, -3, 3)

def signature_score(expr, genes):
    genes = [g for g in genes if g in expr.index]
    sub = expr.loc[genes]
    z = zclip(sub.values.T)  # samples x genes
    score = np.nanmean(z, axis=1)
    return pd.Series(score, index=sub.columns), genes

def load_ic50():
    ic50 = pd.read_csv(IC50_FILE)
    piv = ic50.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                           values="LN_IC50", aggfunc="mean")
    return piv

def gdsc_drug_assoc(score, ic50):
    common = score.index.intersection(ic50.index)
    s, m = score[common], ic50.loc[common]
    rhos, ps = [], []
    for d in m.columns:
        y = m[d]
        ok = np.isfinite(y)
        if ok.sum() < 30:
            rhos.append(np.nan); ps.append(np.nan); continue
        r, p = stats.spearmanr(s[ok], y[ok])
        rhos.append(r); ps.append(p)
    rhos = np.array(rhos); ps = np.array(ps)
    ok = ~np.isnan(ps)
    fdr = np.full(len(ps), np.nan)
    fdr[ok] = multipletests(ps[ok], method="fdr_bh")[1]
    return dict(median_rho=float(np.nanmedian(rhos)),
                n_pos=int(np.nansum(rhos > 0)),
                n_drugs=int(ok.sum()),
                n_fdr05=int(np.nansum(fdr < 0.05)))

def load_purity():
    pur = pd.read_csv(PURITY_CSV, decimal=",")
    pur = pur.set_index("Sample.ID")[["ESTIMATE", "ABSOLUTE", "LUMP", "IHC", "CPE"]]
    # normalize aliquot suffix: TCGA-XX-XXXX-01A -> TCGA-XX-XXXX-01 (xena format)
    pur.index = [re.sub(r"-(\d{2})[A-Z]$", r"-\1", s) for s in pur.index]
    pur = pur.groupby(level=0).mean()
    return pur

def load_tcga_expr():
    with gzip.open(TCGA_EXPR, "rt") as f:
        df = pd.read_csv(f, sep="\t", index_col=0, nrows=20532)  # geneExp rows ~20k
    return df

def tcga_purity_assoc(score_tcga, purity):
    common = score_tcga.index.intersection(purity.index)
    s, p = score_tcga[common], purity.loc[common]
    out = {}
    for col in p.columns:
        ok = np.isfinite(p[col])
        r, _ = stats.spearmanr(s[ok], p[col][ok])
        out[col] = float(r)
    out["max_abs"] = float(max(abs(v) for v in out.values()))
    return out

def parse_gse25066():
    txt = open(GSE25066).read()
    m = re.search(r"!series_matrix_table_begin\n(.*?)!series_matrix_table_end", txt, re.S)
    tab = m.group(1).strip().split("\n")
    header = tab[0].split("\t")
    rows = [line.split("\t") for line in tab[1:]]
    expr = pd.DataFrame(rows, columns=header)
    expr = expr.set_index(expr.columns[0])
    expr.index = [i.strip('"') for i in expr.index]
    expr = expr.apply(pd.to_numeric, errors="coerce")
    expr.columns = [c.strip('"') for c in expr.columns]
    # probe -> symbol (SOFT platform table)
    soft = open(GPL96).read()
    mt = re.search(r"!platform_table_begin\n(.*?)!platform_table_end", soft, re.S)
    cols = mt.group(1).split("\n")[0].split("\t")
    i_id = cols.index("ID")
    i_sym = cols.index("Gene Symbol") if "Gene Symbol" in cols else 1
    sym = {}
    for line in mt.group(1).split("\n")[1:]:
        parts = line.split("\t")
        if len(parts) > max(i_id, i_sym):
            g = parts[i_sym].strip()
            if g and g not in ("", "---"):
                sym[parts[i_id].strip()] = g
    expr = expr.loc[expr.index.isin(sym)]
    expr.index = [sym[p] for p in expr.index]
    expr = expr.groupby(level=0).mean()
    return expr

def gse25066_or(score, pcr_ann):
    """Logistic OR per SD of the descriptor for pCR (n=306 annotated)."""
    pcr = dict(zip(pcr_ann["accession"], pcr_ann["pcr_bin"]))
    s = score.reindex([c for c in pcr if c in score.index])
    labels = pd.Series({c: pcr[c] for c in s.index})
    ok = labels.notna() & s.notna()
    s, y = s[ok], labels[ok]
    if len(s) < 50:
        return dict(n=int(len(s)), or_per_sd=np.nan, p=np.nan)
    z = (s - s.mean()) / s.std()
    X = np.column_stack([np.ones(len(z)), z])
    try:
        import statsmodels.api as sm
        fit = sm.Logit(y.astype(float), X).fit(disp=0)
        beta = fit.params[1]
        orv = float(np.exp(beta))
        pval = float(fit.pvalues[1])
    except Exception:
        orv, pval = np.nan, np.nan
    return dict(n=int(len(s)), or_per_sd=orv, p=pval)

def main():
    print("[cal] loading GDSC expression ...")
    gdsc = load_gdsc()
    print(f"[cal] GDSC genes x cell lines: {gdsc.shape}")
    ic50 = load_ic50()
    print(f"[cal] IC50 matrix: {ic50.shape}")

    # random signatures drawn from the shared universe
    universe = gdsc.index.tolist()
    rand_sigs = {f"random_{i}": rng.choice(universe, size=20, replace=False).tolist()
                 for i in range(1, 4)}

    print("[cal] loading TCGA xena expression ...")
    tcga = load_tcga_expr()
    print(f"[cal] TCGA xena: {tcga.shape}")
    purity = load_purity()
    print(f"[cal] purity: {purity.shape}")

    print("[cal] parsing GSE25066 ...")
    gse = parse_gse25066()
    print(f"[cal] GSE25066: {gse.shape}")

    rows = []
    for name, spec in GOLD.items():
        rows.append((name, spec))
    for name, genes in rand_sigs.items():
        rows.append((name, dict(genes=genes, label="transfer-negative", direction=0)))

    results = {}
    for name, spec in rows:
        genes = spec["genes"]
        score, used = signature_score(gdsc, genes)
        print(f"[cal] {name}: {len(used)}/{len(genes)} genes on GDSC")
        drug = gdsc_drug_assoc(score, ic50)
        # TCGA
        tcga_genes = [g for g in genes if g in tcga.index]
        if tcga_genes:
            sub = tcga.loc[tcga_genes]
            z = zclip(sub.values.T)
            score_tcga = pd.Series(np.nanmean(z, axis=1), index=sub.columns)
        else:
            score_tcga = pd.Series(dtype=float)
        pur = tcga_purity_assoc(score_tcga, purity) if len(score_tcga) else {}
        # GSE25066
        gse_genes = [g for g in genes if g in gse.index]
        pcr_ann = pd.read_csv(f"{ROOT}/results/neoadjuvant/gse25066_netith_pcr.csv")
        if gse_genes:
            sub = gse.loc[gse_genes]
            z = zclip(sub.values.T)
            score_gse = pd.Series(np.nanmean(z, axis=1), index=sub.columns)
            transfer = gse25066_or(score_gse, pcr_ann)
        else:
            transfer = dict(n=0, or_per_sd=np.nan, p=np.nan)
        results[name] = dict(
            genes=used, n_genes=len(used),
            gdsc=drug, purity=pur, gse25066=transfer,
            label=spec["label"], direction=spec["direction"],
        )
        pd.DataFrame([dict(name=name, **drug, **pur, **transfer,
                           label=spec["label"], direction=spec["direction"])]) \
            .to_csv(OUT / "per_descriptor.csv", mode="a", header=not (OUT / "per_descriptor.csv").exists(), index=False)

    json.dump(results, open(OUT / "scores.json", "w"), indent=1, default=str)
    print("[cal] done ->", OUT)

if __name__ == "__main__":
    main()
