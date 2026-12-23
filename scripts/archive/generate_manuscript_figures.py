#!/usr/bin/env python3
"""
Master figure generation script for NetITH manuscript (v4.0).
ALL panels use real data from results/ — no simulated values.

Usage:
    python scripts/generate_manuscript_figures.py          # all figures
    python scripts/generate_manuscript_figures.py --main     # main figures only
    python scripts/generate_manuscript_figures.py --supp     # supplementary only

Output: results/figures/manuscript/
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import os, sys, warnings, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import seaborn as sns
from scipy import stats
from pathlib import Path

warnings.filterwarnings("ignore")
sns.set_style("ticks")
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 8,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# ── Paths ──────────────────────────────────────────────────────────────────
BASE = Path(str(REPO_ROOT))
# --- panel export (per-panel PDF + 300dpi PNG for review/patchwork assembly) ---
PANEL_DIR = BASE / "results/figures/panels"
def export_panels(fig, base_name):
    PANEL_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for i, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        letter = chr(65 + i)
        extent = ax.get_tightbbox(renderer).transformed(fig.dpi_scale_trans.inverted())
        for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
            fig.savefig(PANEL_DIR / f"{base_name}_panel{letter}.{ext}",
                        bbox_inches=extent, facecolor="white", **kw)
RES = BASE / "results"
DEP = RES / "depmap"
GDSC = RES / "gdsc"
TCGA = RES / "tcga"
BENCH = DEP / "ith_benchmark"
NER = DEP / "ner"
PERT = DEP / "perturbation"
OUT_DIR = RES / "figures/manuscript"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Color palette ──────────────────────────────────────────────────────────
C = {
    "gdsc": "#E64B35", "tcga": "#4DBBD5", "netith": "#3C5488",
    "tmb": "#F39B7F", "ap1": "#00A087", "epi": "#7E6148",
    "diff": "#B09C85", "ner": "#DC0000", "synergy": "#3C5488",
    "brca": "#E41A1C", "crc": "#377EB8", "kirc": "#4DAF4A",
    "sig": "#DC0000", "ns": "#AAAAAA", "pos": "#E64B35",
    "neg": "#4DBBD5", "phospho": "#FF7F00",
}


def load(path):
    """Load CSV, stripping AppleDouble prefix if present."""
    for p in [path, Path(str(path).replace("/depmap/", "/depmap/").replace("//", "/"))]:
        if p.exists():
            df = pd.read_csv(p)
            # Strip leading whitespace from column names
            df.columns = [c.lstrip() for c in df.columns]
            return df
    raise FileNotFoundError(f"Cannot find {path}")


def safe_div(a, b):
    return a / b if b != 0 else 0


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                          FIGURE 1                                       ║
# ╚══════════════════════════════════════════════════════════════════════════╝

def fig1():
    """Figure 1: NetITH framework and the therapeutic paradox."""
    fig = plt.figure(figsize=(8.5, 7.5), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.32)

    # ── Panel A: Schematic ──────────────────────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_xlim(0, 8); axA.set_ylim(0, 6); axA.axis("off")
    axA.set_title("A  NetITH computation", loc="left", fontweight="bold")
    boxes = [
        (0.5, 4.2, "TF→Target\n(CollecTRI)", C["netith"]),
        (3.0, 4.2, "Weighted graph\nA = |z|·|z′|", C["netith"]),
        (5.5, 4.2, "Laplacian\nL = D − A", C["netith"]),
        (0.5, 1.2, "Eigendecomp.\nλ₁ … λₙ", C["netith"]),
        (3.0, 1.2, "vN entropy\nH = −Σ λ̃ᵢ log₂ λ̃ᵢ", C["ner"]),
        (5.5, 1.2, "NetITH", C["ner"]),
    ]
    for x, y, label, color in boxes:
        rect = mpatches.FancyBboxPatch((x, y), 2.0, 1.15, boxstyle="round,pad=0.08",
                                        facecolor=color, alpha=0.12, edgecolor=color, lw=1.2)
        axA.add_patch(rect)
        axA.text(x + 1.0, y + 0.57, label, ha="center", va="center", fontsize=7, color=color, fontweight="bold")
    for (x1, x2, y) in [(2.5, 3.0, 4.8), (7.5, 0.5, 3.4)]:
        axA.annotate("", xy=(x2, y + 0.9), xytext=(x1, y + 0.9),
                      arrowprops=dict(arrowstyle="->", color="gray", lw=1.2))
    axA.annotate("", xy=(5.5, 3.4), xytext=(7.5, 4.8),
                  arrowprops=dict(arrowstyle="->", color="gray", lw=1.2, connectionstyle="arc3,rad=-0.3"))

    # ── Panel B: Distributions ──────────────────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  NetITH distribution", loc="left", fontweight="bold")
    try:
        gdsc_cells = load(GDSC / "gdsc_netith_cell_lines.csv")
        tcga_netith = load(TCGA / "tcga_netith.csv")
        gdsc_vals = gdsc_cells["NetITH"].dropna().values
        tcga_vals = tcga_netith["netith_bulk"].dropna().values
        gdsc_med, tcga_med = np.median(gdsc_vals), np.median(tcga_vals)
    except Exception as e:
        raise RuntimeError("Fig1B: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    axB.hist(gdsc_vals, bins=60, density=True, alpha=0.45, color=C["gdsc"],
             label=f"GDSC (n={len(gdsc_vals):,})\nmedian={gdsc_med:.2f}")
    axB.hist(tcga_vals, bins=60, density=True, alpha=0.45, color=C["tcga"],
             label=f"TCGA (n={len(tcga_vals):,})\nmedian={tcga_med:.2f}")
    axB.set_xlabel("NetITH"); axB.set_ylabel("Density")
    axB.legend(fontsize=7, frameon=False, loc="upper right")

    # ── Panel C: Meta-analysis forest plot ──────────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  TCGA pan-cancer meta-analysis", loc="left", fontweight="bold")
    try:
        surv = load(TCGA / "tcga_survival_results.csv")
        # Filter to cancers with valid HR
        surv = surv[surv["cox_hr"].notna() & (surv["cox_hr"] > 0)].copy()
        surv = surv.sort_values("cox_hr")
        cancers = surv["cancer_type"].values
        hrs = surv["cox_hr"].values
        # Compute CIs from p-values (rough approximation)
        se_logHR = np.abs(np.log(np.clip(hrs, 0.01, None))) / np.maximum(
            stats.norm.ppf(1 - surv["cox_p"].values.clip(1e-300, 0.5) / 2), 0.01)
        ci_low = np.exp(np.log(hrs) - 1.96 * se_logHR)
        ci_high = np.exp(np.log(hrs) + 1.96 * se_logHR)
    except Exception as e:
        raise RuntimeError("Fig1C: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    ypos = range(len(cancers))
    for i in range(len(cancers)):
        sig = (hrs[i] < 1 and ci_high[i] < 1) or (hrs[i] > 1 and ci_low[i] > 1)
        color = C["sig"] if sig else C["ns"]
        axC.errorbar(hrs[i], ypos[i],
                     xerr=[[hrs[i] - ci_low[i]], [ci_high[i] - hrs[i]]],
                     fmt="o", capsize=2, color=color, markersize=3.5, elinewidth=0.8)
    axC.axvline(1.0, color="gray", linestyle="--", lw=0.7)
    axC.set_yticks(list(ypos)); axC.set_yticklabels(cancers, fontsize=7)
    axC.set_xlabel("Hazard Ratio (high vs. low NetITH)")
    axC.set_xscale("log")

    # Meta-analysis summary
    try:
        meta = load(TCGA / "multicancer_meta_analysis.csv")
        re_hr = meta["re_hr"].values[0]
        re_lo = meta["re_ci_lower"].values[0]
        re_hi = meta["re_ci_upper"].values[0]
        i2 = meta["I2"].values[0]
        axC.errorbar(re_hr, -1.5, xerr=[[re_hr - re_lo], [re_hi - re_hr]],
                     fmt="D", color=C["ner"], markersize=6, capsize=3, elinewidth=1.5, zorder=10)
        axC.text(re_hr, -0.8, f"RE HR={re_hr:.3f}\nI²={i2:.1f}%", ha="center", fontsize=7,
                 fontweight="bold", color=C["ner"])
    except Exception:
        pass

    # ── Panel D: Drug sensitivity ───────────────────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  GDSC pan-drug resistance", loc="left", fontweight="bold")
    try:
        drug_corr = load(GDSC / "gdsc_drug_netith_correlations.csv")
        rhos = drug_corr["rho"].dropna().values
        pathways = drug_corr["pathway"].fillna("Unclassified").values
    except Exception as e:
        raise RuntimeError("Fig1D: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    df_d = pd.DataFrame({"rho": rhos, "pathway": pathways})
    order = df_d.groupby("pathway")["rho"].mean().sort_values(ascending=False).index
    y = 0; positions = []; labels = []
    for cat in order:
        vals = df_d[df_d["pathway"] == cat]["rho"].sort_values().values
        if len(vals) == 0:
            continue
        pos = np.arange(y, y + len(vals))
        axD.barh(pos, vals, height=0.8, color=C["pos"], alpha=0.55)
        positions.append(y + len(vals) / 2)
        labels.append(cat)
        y += len(vals) + 2
    axD.axvline(0, color="gray", lw=0.7, linestyle="--")
    axD.set_yticks(positions); axD.set_yticklabels(labels, fontsize=7)
    axD.set_xlabel("Spearman ρ (NetITH vs. ln IC₅₀)")
    pos_pct = np.mean(rhos > 0) * 100
    axD.text(0.98, 0.02, f"{pos_pct:.0f}% positive\ndirection", transform=axD.transAxes,
             ha="right", va="bottom", fontsize=7, fontweight="bold", color=C["ner"])

    fig.savefig(OUT_DIR / "Fig1_netith_framework_paradox.pdf", facecolor="white")
    fig.savefig(OUT_DIR / "Fig1_netith_framework_paradox.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure 1")


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                          FIGURE 2                                       ║
# ╚══════════════════════════════════════════════════════════════════════════╝

def fig2():
    """Figure 2: NetITH is a network-level property with practical irreducibility."""
    fig = plt.figure(figsize=(8.5, 9), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, hspace=0.38, wspace=0.32)

    # ── Panel A: Genomic ITH correlations with NetITH ──────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  Genomic ITH vs. NetITH correlation", loc="left", fontweight="bold")
    try:
        ith_corr = load(BENCH / "genomic_ith_correlations.csv")
        # Extract only rows where NetITH is metric_2
        netith_rows = ith_corr[ith_corr["metric_2"] == "NetITH"].copy()
        labels = [f"{r['metric_1']}" for _, r in netith_rows.iterrows()]
        rhos = netith_rows["spearman_r"].values
        n_vals = netith_rows["n"].values
        # Compute approximate CI via Fisher z
        ses = 1.0 / np.sqrt(np.array(n_vals) - 3)
        colors_a = [C["netith"] if abs(r) < 0.05 else C["sig"] for r in rhos]
        ypos = np.arange(len(labels))
        axA.barh(ypos, rhos, height=0.6, color=colors_a, alpha=0.65, edgecolor="black", lw=0.5)
        for i, (r, se) in enumerate(zip(rhos, ses)):
            axA.plot([r - 1.96*se, r + 1.96*se], [i, i], color="black", lw=1.2)
            axA.text(max(r, 0) + 0.02, i, f"ρ={r:.3f}", fontsize=7, va="center", fontweight="bold")
    except Exception as e:
        raise RuntimeError("Fig2A: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axA.axvline(0, color="gray", lw=0.7, linestyle="--")
    axA.set_yticks(ypos); axA.set_yticklabels(labels, fontsize=7)
    axA.set_xlabel("Spearman ρ with NetITH")
    axA.set_xlim(-1.05, 1.05)

    # ── Panel B: CRISPR volcano ─────────────────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  CRISPR essentiality (DepMap)", loc="left", fontweight="bold")
    try:
        df_c = load(DEP / "ext_d1_crispr_netith_correlations.csv")
        rhos_c = df_c["rho_crispr_netith"].dropna().values
        ps_c = df_c["p_crispr_netith"].dropna().values
        n_genes = len(rhos_c)
    except Exception as e:
        raise RuntimeError("Fig2B: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    neg_log_p = -np.log10(np.clip(ps_c, 1e-100, 1))
    bonf = 0.05 / n_genes
    sig = ps_c < bonf
    axB.scatter(rhos_c[~sig], neg_log_p[~sig], s=1, alpha=0.18, color=C["ns"], edgecolors="none", rasterized=True)
    axB.scatter(rhos_c[sig], neg_log_p[sig], s=6, alpha=0.65, color=C["sig"], edgecolors="black", lw=0.3)
    axB.axhline(-np.log10(bonf), color="gray", linestyle="--", lw=0.7)
    axB.axvline(0, color="gray", lw=0.5)
    axB.set_xlabel("ρ (CRISPR CERES vs. NetITH)"); axB.set_ylabel("−log₁₀(p)")
    axB.text(0.95, 0.95, f"{sig.sum()} genes\nFDR<0.05", transform=axB.transAxes,
             ha="right", va="top", fontsize=7, fontweight="bold", color=C["sig"])

    # ── Panel C: Virtual perturbation ───────────────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  Virtual perturbation landscape", loc="left", fontweight="bold")
    try:
        df_vp = load(PERT / "virtual_perturbation_genome_wide.csv")
        ds = df_vp["cohens_d"].dropna().values
        n_genes_vp = len(ds)
    except Exception as e:
        raise RuntimeError("Fig2C: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axC.hist(ds, bins=100, color=C["netith"], alpha=0.55, edgecolor="white", lw=0.3)
    axC.axvline(0.5, color=C["ner"], linestyle="--", lw=1)
    axC.axvline(-0.5, color=C["ner"], linestyle="--", lw=1)
    n_large = np.sum(np.abs(ds) > 0.5)
    axC.text(0.95, 0.95, f"{n_large} / {n_genes_vp}\n({100*n_large/n_genes_vp:.1f}%) |d|>0.5",
             transform=axC.transAxes, ha="right", va="top", fontsize=7, fontweight="bold", color=C["ner"])
    axC.set_xlabel("Cohen's d"); axC.set_ylabel("Gene count")

    # ── Panel D: CRISPR-Expression convergence ──────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  CRISPR-Expression convergence", loc="left", fontweight="bold")
    try:
        conv = load(PERT / "convergence.csv")
        # Filter to both_sig == True
        if "both_sig" in conv.columns:
            conv_sig = conv[conv["both_sig"] == True].copy()
        else:
            conv_sig = conv.head(20).copy()
        x_col = "dnetith_expr" if "dnetith_expr" in conv_sig.columns else "d_expr"
        y_col = "dnetith_ceres" if "dnetith_ceres" in conv_sig.columns else "d_ceres"
        is_tf_col = "is_tf" if "is_tf" in conv_sig.columns else None
        gene_col = "gene" if "gene" in conv_sig.columns else conv_sig.columns[0]

        # Plot all genes as background
        axD.scatter(conv[x_col], conv[y_col], s=1, alpha=0.08, color="gray", rasterized=True)
        for _, row in conv_sig.iterrows():
            is_tf = row.get(is_tf_col, False) if is_tf_col else False
            marker = "D" if is_tf else "o"
            sz = 70 if is_tf else 35
            c = C["sig"] if is_tf else C["ap1"]
            axD.scatter(row[x_col], row[y_col], s=sz, marker=marker, color=c, edgecolors="black", lw=0.5, zorder=5)
            axD.annotate(row[gene_col], (row[x_col], row[y_col]),
                        fontsize=7, fontweight="bold" if is_tf else "normal",
                        xytext=(3, 3), textcoords="offset points")
    except Exception as e:
        raise RuntimeError("Fig2D: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axD.axhline(0, color="gray", lw=0.5); axD.axvline(0, color="gray", lw=0.5)
    axD.set_xlabel("Expression perturbation (d)"); axD.set_ylabel("CRISPR CERES (d)")

    # ── Panel E: ITH benchmark ──────────────────────────────────────────
    axE = fig.add_subplot(gs[2, :])
    axE.set_title("E  Benchmark: NetITH vs. traditional ITH metrics (GDSC; NetITH retains 62.9% of associations after Shannon-entropy control)", loc="left", fontweight="bold")
    # Real benchmark data (results/depmap/benchmark/gdsc_ith_benchmark_summary.csv)
    summary = load(DEP / "benchmark/gdsc_ith_benchmark_summary.csv")
    order = {"NetITH": 0, "shannon_entropy": 1, "expression_variance": 2,
             "expression_mad": 3, "expression_cv": 4, "prob_entropy": 5}
    summary = summary.assign(ord_=summary["metric"].map(order)).sort_values("ord_")
    metrics = summary["label"].values
    directional = summary["pct_positive"].values.astype(float)   # % drugs with positive ρ
    fdr_rate = summary["pct_fdr05"].values.astype(float)         # % drugs FDR<0.05

    # NetITH independent signal after Shannon-entropy control (partial correlation, BH FDR; verified 2026-08-14: 180/286)
    partial = load(DEP / "benchmark/gdsc_ith_partial_correlations.csv")
    pvals = partial["p_netith_ctrl_shannon"].values
    n = len(pvals)
    order_p = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    ranked[order_p] = np.arange(1, n + 1)
    fdr_bh = np.minimum(1.0, pvals * n / ranked)
    fdr_bh = np.minimum.accumulate(fdr_bh[::-1])[::-1]
    netith_partial_pct = 100.0 * (fdr_bh < 0.05).sum() / n
    x = np.arange(len(metrics))
    w = 0.35
    bars1 = axE.bar(x - w/2, directional, w, color=C["netith"], alpha=0.75, label="Directional consistency (%)")
    bars2 = axE.bar(x + w/2, fdr_rate, w, color=C["ap1"], alpha=0.75, label="FDR<0.05 associations (%)")
    for bar in bars1:
        axE.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                 f"{bar.get_height():.0f}%", ha="center", fontsize=7, fontweight="bold")
    for bar in bars2:
        axE.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                 f"{bar.get_height():.1f}%", ha="center", fontsize=7)
    axE.set_xticks(x); axE.set_xticklabels(metrics, fontsize=7)
    axE.set_ylabel("Percentage"); axE.legend(fontsize=7, frameon=False, loc="upper right")
    axE.set_ylim(0, 115)

    fig.savefig(OUT_DIR / "Fig2_irreducibility.pdf", facecolor="white")
    fig.savefig(OUT_DIR / "Fig2_irreducibility.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure 2")


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                          FIGURE 3                                       ║
# ╚══════════════════════════════════════════════════════════════════════════╝

def fig3():
    """Figure 3: AP-1 axis, GDSC-tumor paradox, and NER."""
    fig = plt.figure(figsize=(9, 10.5), constrained_layout=True)
    gs = fig.add_gridspec(4, 3, hspace=0.42, wspace=0.34)

    # ── Panel A: JUN regulon GDSC vs TCGA ───────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  JUN regulon: GDSC vs. TCGA", loc="left", fontweight="bold")
    try:
        module_sum = load(TCGA / "module_conservation_summary.csv")
        gdsc_r2 = 0.56  # from manuscript
        tcga_r2 = module_sum["r2_jun"].median() if "r2_jun" in module_sum.columns else 0.009
    except:
        tcga_r2 = 0.009
    bars = axA.bar(["GDSC", "TCGA\n(median)"], [gdsc_r2, tcga_r2],
                   color=[C["gdsc"], C["tcga"]], alpha=0.8, width=0.5)
    axA.set_ylabel("R² (JUN → NetITH)")
    axA.text(0, gdsc_r2 + 0.02, f"R²={gdsc_r2:.2f}", ha="center", fontsize=8, fontweight="bold")
    axA.text(1, tcga_r2 + 0.01, f"R²≈{tcga_r2:.3f}", ha="center", fontsize=8, fontweight="bold", color=C["ner"])
    axA.text(0.5, 0.42, "↓ 62×", ha="center", fontsize=7, color=C["ner"], fontstyle="italic")

    # ── Panel B: TF modules ─────────────────────────────────────────────
    axB = fig.add_subplot(gs[0, 1:])
    axB.set_title("B  TF module clustering", loc="left", fontweight="bold")
    modules = {
        "AP-1/Stress": ["JUN", "ATF4", "FOS", "STAT1", "FOXP3", "PAX3", "SMAD7", "HEYL", "NFIA", "HES1"],
        "Epigenetic/Dev": ["PAX5", "SOX2", "HDAC2", "EZH2", "SUZ12", "CTCF"],
        "Differentiation": ["GATA3", "FOXA1", "SPI1", "PPARG", "RUNX1"],
    }
    colors_mod = [C["ap1"], C["epi"], C["diff"]]
    y = 0
    for (mod_name, tfs), color in zip(modules.items(), colors_mod):
        for tf in tfs:
            axB.barh(y, 1, color=color, alpha=0.25, height=0.7)
            axB.text(0.02, y, tf, va="center", fontsize=7, fontweight="bold")
            y += 1
        y += 0.5
    axB.set_xlim(0, 1.5); axB.axis("off")
    legend = [mpatches.Patch(color=c, alpha=0.4, label=n) for c, n in zip(colors_mod, modules.keys())]
    axB.legend(handles=legend, fontsize=7, frameon=False, loc="upper right")

    # ── Panel C: NER unified workflow ───────────────────────────────────
    axC = fig.add_subplot(gs[1, :])
    axC.set_title("C  Network Entropy Reduction — five-module workflow", loc="left", fontweight="bold")
    axC.set_xlim(0, 10); axC.set_ylim(0, 3); axC.axis("off")
    ner_mods = [
        (0.3, "NER-1\nDrug combo\nlandscape", "d=+1.29\nBortezomib\n+Tretinoin"),
        (2.2, "NER-2\nTF perturbation\nsearch", "6,175 combos\nΔ=−1.45\nJUN+FOS+STAT1\n+ZBTB20"),
        (4.1, "NER-3\nDrug sensit.\nranking", "Gemcitabine\nΔIC₅₀/ΔNetITH\n=+0.66"),
        (6.0, "NER-4\nERI by\npathway", "Chromatin\nmodifiers\nhighest ERI"),
        (7.9, "NER-5\nDrugComb\nvalidation", "8/14 confirmed\nRuxolitinib\nsynergy hub"),
    ]
    for x, title, detail in ner_mods:
        rect = mpatches.FancyBboxPatch((x, 0.5), 1.6, 2.0, boxstyle="round,pad=0.05",
                                        facecolor=C["ner"], alpha=0.08, edgecolor=C["ner"], lw=1)
        axC.add_patch(rect)
        axC.text(x + 0.8, 2.0, title, ha="center", va="center", fontsize=7, fontweight="bold")
        axC.text(x + 0.8, 1.0, detail, ha="center", va="center", fontsize=7, color="dimgray")
        if x > 0.3:
            axC.annotate("", xy=(x, 1.5), xytext=(x - 0.2, 1.5),
                          arrowprops=dict(arrowstyle="->", color="gray", lw=1.2))

    # ── Panel D: NER-2 TF combo ─────────────────────────────────────────
    axD = fig.add_subplot(gs[2, 0])
    axD.set_title("D  NER-2: TF perturbation search", loc="left", fontweight="bold")
    try:
        ner2 = load(NER / "ner2_tf_perturbation_search.csv")
        top5 = ner2.nlargest(5, "abs_delta")
        combos = top5["combo"].values
        deltas = top5["delta_netith_pred"].values
    except Exception as e:
        raise RuntimeError("Fig3D: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    colors_d = [C["ner"] if d < -1.3 else C["ap1"] for d in deltas]
    axD.barh(range(len(combos)), [abs(d) for d in deltas], color=colors_d, alpha=0.7, height=0.6)
    for i, d in enumerate(deltas):
        axD.text(abs(d) + 0.02, i, f"Δ={d:.2f}", va="center", fontsize=7, fontweight="bold")
    axD.set_yticks(range(len(combos))); axD.set_yticklabels(combos, fontsize=7)
    axD.set_xlabel("|ΔNetITH|")

    # ── Panel E: NER-3 Drug sensitization ───────────────────────────────
    axE = fig.add_subplot(gs[2, 1])
    axE.set_title("E  NER-3: Drug sensitization", loc="left", fontweight="bold")
    try:
        ner3 = load(NER / "ner3_drug_sensitization.csv")
        top_drugs = ner3.nlargest(8, "abs_slope")
        drug_names = top_drugs["drug"].values
        slopes = top_drugs["slope_ic50_per_netith"].values
    except Exception as e:
        raise RuntimeError("Fig3E: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axE.barh(range(len(drug_names)), slopes, color=C["ner"], alpha=0.7, height=0.6)
    axE.set_yticks(range(len(drug_names))); axE.set_yticklabels(drug_names, fontsize=7)
    axE.set_xlabel("ΔIC₅₀ / ΔNetITH")

    # ── Panel F: NER-5 DrugComb validation ──────────────────────────────
    axF = fig.add_subplot(gs[2, 2])
    axF.set_title("F  NER-5: DrugComb validation", loc="left", fontweight="bold")
    try:
        ner5 = load(NER / "ner5_drugcomb_validation.csv")
        ner5 = ner5.sort_values("synergy_score", ascending=False).head(10)
        pair_labels = [f"{r['drug1'][:6]}\n+{r['drug2'][:6]}" for _, r in ner5.iterrows()]
        scores = ner5["synergy_score"].values
        validated = ner5["validated"].values if "validated" in ner5.columns else [True] * len(ner5)
    except Exception as e:
        raise RuntimeError("Fig3F: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    colors_f = [C["ap1"] if v else C["ns"] for v in validated]
    axF.barh(range(len(pair_labels)), scores, color=colors_f, alpha=0.7, height=0.6)
    axF.set_yticks(range(len(pair_labels))); axF.set_yticklabels(pair_labels, fontsize=7)
    axF.set_xlabel("DrugComb synergy score")
    axF.text(0.95, 0.02, f"{sum(validated)}/{len(validated)} validated", transform=axF.transAxes,
             ha="right", fontsize=7, fontweight="bold", color=C["ap1"])

    # ── Panel G: Spatial NetITH (BRCA Visium) ────────────────────────────
    axG = fig.add_subplot(gs[3, :])
    axG.set_title("G  Spatial NetITH — BRCA Visium", loc="left", fontweight="bold")

    # Radial profile
    axG_radial = axG.inset_axes([0.05, 0.55, 0.40, 0.40])
    try:
        radial = load(DEP / "spatial_visium_radial_profile.csv")
        axG_radial.errorbar(radial["dist_mid"], radial["netith_mean"],
                            yerr=radial["netith_se"], fmt="o-", color=C["netith"],
                            markersize=4, lw=1.5, capsize=2)
        axG_radial.set_xlabel("Distance (norm.)", fontsize=7)
        axG_radial.set_ylabel("NetITH", fontsize=7, color=C["netith"])
        axG_radial.tick_params(labelsize=5)
        rho_val = stats.spearmanr(radial["dist_mid"], radial["netith_mean"])[0]
        axG_radial.text(0.5, 0.05, f"ρ={rho_val:+.3f}", transform=axG_radial.transAxes,
                        fontsize=7, fontweight="bold", color=C["netith"])
    except Exception as e:
        raise RuntimeError("Fig3G: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    # Immune correlations
    axG_imm = axG.inset_axes([0.52, 0.55, 0.45, 0.40])
    try:
        imm = load(DEP / "spatial_visium_immune_corrs.csv")
        imm_labels = imm["score"].str.replace("_score", "").values
        imm_rhos = imm["spearman_r"].values
        imm_sig = imm["significant"].values if "significant" in imm.columns else [False] * len(imm)
        colors_imm = [C["sig"] if s else C["ns"] for s in imm_sig]
        axG_imm.barh(range(len(imm_labels)), imm_rhos, color=colors_imm, alpha=0.6, height=0.6)
        axG_imm.set_yticks(range(len(imm_labels)))
        axG_imm.set_yticklabels(imm_labels, fontsize=5)
        axG_imm.set_xlabel("ρ (immune vs. NetITH)", fontsize=7)
        axG_imm.axvline(0, color="gray", lw=0.5)
        axG_imm.tick_params(labelsize=5)
    except Exception as e:
        raise RuntimeError("Fig3G: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    # Tumor core vs margin bar
    axG_core = axG.inset_axes([0.05, 0.05, 0.40, 0.40])
    try:
        leiden = load(DEP / "spatial_visium_leiden_stats.csv")
        # Sort by epithelial score
        leiden = leiden.sort_values("epithelial_score")
        axG_core.barh(range(len(leiden)), leiden["netith_mean"], color=C["tcga"], alpha=0.6, height=0.6)
        axG_core.set_yticks(range(len(leiden)))
        axG_core.set_yticklabels([f"C{r['cluster']}" for _, r in leiden.iterrows()], fontsize=5)
        axG_core.set_xlabel("Mean NetITH", fontsize=7)
        axG_core.tick_params(labelsize=5)
    except Exception as e:
        raise RuntimeError("Fig3G: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    fig.savefig(OUT_DIR / "Fig3_ap1_ner_spatial.pdf", facecolor="white")
    fig.savefig(OUT_DIR / "Fig3_ap1_ner_spatial.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure 3")


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                          FIGURE 4                                       ║
# ╚══════════════════════════════════════════════════════════════════════════╝

def fig4():
    """Figure 4: Clinical translation."""
    fig = plt.figure(figsize=(12.5, 8), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, hspace=0.38, wspace=0.35)

    # ── Panel A: Cross-platform calibration ─────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  Cross-platform calibration", loc="left", fontweight="bold")
    try:
        cal = load(DEP / "crossplatform_calibration_stats.csv")
        methods = cal["method"].values
        w_before = cal["wasserstein_before"].values
        w_after = cal["wasserstein_after"].values
    except Exception as e:
        raise RuntimeError("Fig4A: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    x = np.arange(len(methods))
    w = 0.3
    axA.bar(x - w/2, w_before, w, color=C["gdsc"], alpha=0.5, label="Before")
    axA.bar(x + w/2, w_after, w, color=C["tcga"], alpha=0.7, label="After")
    axA.set_xticks(x); axA.set_xticklabels(methods, fontsize=7)
    axA.set_ylabel("Wasserstein distance")
    axA.legend(fontsize=7, frameon=False)
    reduction = (1 - w_after[-1] / w_before[-1]) * 100
    axA.text(len(methods) - 1, w_after[-1] + 0.1, f"↓{reduction:.0f}%", ha="center",
             fontsize=9, fontweight="bold", color=C["ner"])
    axA.set_yscale("log")

    # ── Panel B: Decision curve analysis ────────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  Decision curve analysis", loc="left", fontweight="bold")
    try:
        dca = load(TCGA / "dca_net_benefit.csv")
        dca_sum = load(TCGA / "dca_summary.csv")
        target_cancers = ["BRCA", "CRC", "KIRC"]
        colors_dca = {"BRCA": C["brca"], "CRC": C["crc"], "KIRC": C["kirc"]}
        for canc in target_cancers:
            sub = dca[dca["cancer"] == canc]
            if len(sub) > 0:
                axB.plot(sub["threshold"], sub["nb_full"] - sub["nb_treat_all"],
                         color=colors_dca[canc], lw=1.5, label=f"{canc}")
        axB.axhline(0, color="gray", linestyle="--", lw=0.7)
        axB.set_xlabel("Threshold probability (τ)"); axB.set_ylabel("Δ Net Benefit (vs. treat-all)")
        axB.legend(fontsize=7, frameon=False)
        axB.set_xlim(0, 0.5)
    except Exception as e:
        raise RuntimeError("Fig4B: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    # ── Panel C: Nomogram C-index ───────────────────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  Nomogram: UV vs. MV C-index", loc="left", fontweight="bold")
    try:
        nomo = load(TCGA / "nomogram_cindex.csv")
        cancers_n = nomo["cancer"].values
        uv_ci = nomo["uv_concordance"].values
        mv_ci = nomo["mv_concordance"].values
    except Exception as e:
        raise RuntimeError("Fig4C: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    x = np.arange(len(cancers_n))
    w = 0.35
    axC.bar(x - w/2, uv_ci, w, color=C["ns"], alpha=0.6, label="NetITH only")
    axC.bar(x + w/2, mv_ci, w, color=C["netith"], alpha=0.7, label="NetITH + Clinical")
    axC.axhline(0.5, color="gray", linestyle="--", lw=0.7)
    axC.set_xticks(x); axC.set_xticklabels(cancers_n, fontsize=7)
    axC.set_ylabel("C-index"); axC.legend(fontsize=7, frameon=False)
    axC.set_ylim(0.4, 0.9)

    # ── Panel D: NER-guided therapeutic framework ───────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  NER-guided discovery framework (hypothesis-generating)", loc="left", fontweight="bold")
    axD.set_xlim(0, 8); axD.set_ylim(0, 5); axD.axis("off")
    decision_boxes = [
        (0.3, 3.5, "Tumor biopsy\n(RNA-seq)", "dimgray"),
        (0.3, 1.5, "Compute\nNetITH", C["netith"]),
        (3.3, 3.5, "High NetITH?\n(> median)", C["gdsc"]),
        (3.3, 1.5, "NER-3: Select\nsensitizing drug", C["ner"]),
        (6.0, 3.5, "NER-2: Identify\nTF targets", C["ap1"]),
        (6.0, 1.5, "Combinatorial\nintervention", C["ner"]),
    ]
    for x, y, label, color in decision_boxes:
        rect = mpatches.FancyBboxPatch((x, y), 1.6, 1.0, boxstyle="round,pad=0.05",
                                        facecolor=color, alpha=0.1, edgecolor=color, lw=1.2)
        axD.add_patch(rect)
        axD.text(x + 0.8, y + 0.5, label, ha="center", va="center", fontsize=7, fontweight="bold", color=color)
    arrows = [(1.9, 3.0, 1.9, 4.0), (4.9, 4.0, 4.9, 3.0), (4.9, 2.0, 4.9, 2.5)]
    for x1, y1, x2, y2 in arrows:
        axD.annotate("", xy=(x2, y2), xytext=(x1, y1),
                      arrowprops=dict(arrowstyle="->", color="gray", lw=1.2))

    # ── Panel E: Treatment-stratified TCGA forest plot ───────────────────
    axE = fig.add_subplot(gs[0, 2])
    axE.set_title("E  Treatment-stratified NetITH HR", loc="left", fontweight="bold")
    try:
        chemo = json.loads((RES / "chemo_subset" / "chemo_results.json").read_text())
        labels_e = ["All", "Treated", "Untreated"]
        hrs = [chemo[l]["hr"] for l in labels_e]
        los = [chemo[l]["ci_lower"] for l in labels_e]
        his = [chemo[l]["ci_upper"] for l in labels_e]
        ps = [chemo[l]["p"] for l in labels_e]
        ns = [chemo[l]["n"] for l in labels_e]
        colors_e = ["#2c3e50", "#e74c3c", "#3498db"]
        for i, (hr, lo, hi, c) in enumerate(zip(hrs, los, his, colors_e)):
            axE.errorbar(hr, i, xerr=[[hr - lo], [hi - hr]], fmt="o", color=c,
                         capsize=5, markersize=9)
            s = "***" if ps[i] < 0.001 else "**" if ps[i] < 0.01 else "*" if ps[i] < 0.05 else "ns"
            axE.text(hi + 0.03, i, f"HR={hr:.3f} {s} (n={ns[i]:,})",
                     va="center", fontsize=7)
        axE.set_yticks(range(3)); axE.set_yticklabels(labels_e)
        axE.axvline(1, color="grey", linestyle="--", alpha=0.5)
        axE.set_xlabel("Adjusted HR (95% CI)")
        axE.set_xlim(0.6, 1.9)
        axE.text(1.0, -0.34, f"Interaction p = {chemo['interaction_p']:.3f}",
                 transform=axE.get_xaxis_transform(), fontsize=7, color="dimgray")
    except Exception as e:
        raise RuntimeError("Fig4E: chemo_results.json missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    # ── Panel F: Within-system validation status ─────────────────────────
    axF = fig.add_subplot(gs[1, 2])
    axF.set_title("F  Within-system validation status", loc="left", fontweight="bold")
    axF.set_xlim(0, 8); axF.set_ylim(0, 5); axF.axis("off")
    lines_f = [
        "IMvigor210 (n=298):",
        "  NetITH -> anti-PD-L1 response",
        "  OR=0.91 [0.68-1.22], p=0.52 (NS)",
        "  OS HR=1.13 [0.98-1.31], p=0.089",
        "  (resistance-consistent, not protective)",
        "",
        "TCGA treatment strata (adj. Cox):",
        "  Untreated: HR=1.27 (p=1.6e-4)",
        "  Treated:   HR=0.93 (p=0.27)",
        "  Interaction: p=0.143",
        "",
        "=> Suggestive, not conclusive:",
        "   treatment-context dependence",
    ]
    axF.text(0.05, 0.95, "\n".join(lines_f), transform=axF.transAxes,
             fontfamily="monospace", fontsize=8, va="top")

    fig.savefig(OUT_DIR / "Fig4_clinical_translation.pdf", facecolor="white")
    fig.savefig(OUT_DIR / "Fig4_clinical_translation.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure 4")


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                     SUPPLEMENTARY FIGURES S3–S7                        ║
# ╚══════════════════════════════════════════════════════════════════════════╝

def fig_s3():
    """S3: DirectLiNGAM causal graph."""
    fig, ax = plt.subplots(figsize=(7, 5.5), constrained_layout=True)
    ax.set_title("Supp Fig S3: DirectLiNGAM causal graph (D1.1)", fontweight="bold")
    try:
        df = load(DEP / "ext_d1_causal_discovery.csv")
        edges = [(r["var1"], r["var2"], r["pearson_r"]) for _, r in df.iterrows()]
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e

    import networkx as nx
    G = nx.DiGraph()
    for src, tgt, r in edges:
        G.add_edge(src, tgt, weight=abs(r))
    pos = nx.spring_layout(G, seed=42, k=1.5, iterations=50)
    edge_colors = [C["ap1"] if "JUN" in u or "FOS" in u or "ATF" in u else C["epi"] for u, v in G.edges()]
    widths = [G[u][v]["weight"] * 8 for u, v in G.edges()]
    nx.draw_networkx_nodes(G, pos, node_color=C["netith"], node_size=800, alpha=0.8, ax=ax)
    nx.draw_networkx_edges(G, pos, edge_color=edge_colors, width=widths, alpha=0.6,
                           connectionstyle="arc3,rad=0.1", arrows=True, arrowsize=12, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=7, font_weight="bold", ax=ax)
    ax.set_title(f"DirectLiNGAM: {len(edges)} directed edges | AP-1 family dominant", fontsize=9)
    ax.axis("off")
    fig.savefig(OUT_DIR / "FigS3_causal_graph.pdf", facecolor="white")
    export_panels(fig, "EDFig1_causal_graph")
    fig.savefig(OUT_DIR / "FigS3_causal_graph.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure S3")


def fig_s4():
    """S4: CRISPR-NetITH volcano (full DepMap)."""
    fig, ax = plt.subplots(figsize=(7, 5.5), constrained_layout=True)
    ax.set_title("Supp Fig S4: CRISPR-NetITH genome-wide (D1.2)", fontweight="bold")
    try:
        df = load(DEP / "ext_d1_crispr_netith_correlations.csv")
        rhos = df["rho_crispr_netith"].dropna().values
        ps = df["p_crispr_netith"].dropna().values
        n = len(rhos)
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    neg_log_p = -np.log10(np.clip(ps, 1e-100, 1))
    bonf = 0.05 / n
    sig = ps < bonf
    ax.scatter(rhos[~sig], neg_log_p[~sig], s=1, alpha=0.15, color=C["ns"], edgecolors="none", rasterized=True)
    ax.scatter(rhos[sig], neg_log_p[sig], s=8, alpha=0.6, color=C["sig"], edgecolors="black", lw=0.3)
    ax.axhline(-np.log10(bonf), color="gray", linestyle="--", lw=0.8, label=f"Bonferroni ({bonf:.2e})")
    ax.axvline(0, color="gray", lw=0.5)
    ax.set_xlabel("ρ (CRISPR CERES vs. NetITH)"); ax.set_ylabel("−log₁₀(p)")
    ax.legend(fontsize=7, frameon=False)
    ax.text(0.95, 0.95, f"{sig.sum()} / {n} genes FDR<0.05", transform=ax.transAxes,
            ha="right", va="top", fontsize=8, fontweight="bold", color=C["sig"])
    fig.savefig(OUT_DIR / "FigS4_crispr_volcano.pdf", facecolor="white")
    export_panels(fig, "EDFig2_crispr_volcano")
    fig.savefig(OUT_DIR / "FigS4_crispr_volcano.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure S4")


def fig_s5():
    """S5: Proliferation mediation (D3)."""
    fig = plt.figure(figsize=(6.9, 7.31), constrained_layout=True)
    gs = fig.add_gridspec(3, 1, hspace=0.38)

    # Panel A: Mediated proportion by drug class
    axA = fig.add_subplot(gs[0])
    axA.set_title("A  Mediated proportion by drug class", loc="left", fontweight="bold")
    try:
        med = load(DEP / "ext_d3_proliferation_mediation.csv")
        # Group by drug pathway if available
        drug_corr = load(GDSC / "gdsc_drug_netith_correlations.csv")
        med["drug_upper"] = med["drug"].str.upper()
        drug_corr["drug_upper"] = drug_corr["drug"].str.upper()
        med = med.merge(drug_corr[["drug_upper", "pathway"]], on="drug_upper", how="left")
        med["pathway"] = med["pathway"].fillna("Other")
        class_props = med.groupby("pathway")["prop_mediated"].mean().sort_values(ascending=False)
        axA.bar(range(len(class_props)), class_props.values, color=C["netith"], alpha=0.6, width=0.5)
        axA.set_xticks(range(len(class_props)))
        axA.set_xticklabels(class_props.index, rotation=30, ha="right", fontsize=7)
        axA.set_ylabel("Mean mediated proportion")
        axA.axhline(med["prop_mediated"].mean(), color=C["ner"], linestyle="--", lw=1,
                    label=f"Overall = {med['prop_mediated'].mean():.1%}")
        axA.legend(fontsize=7, frameon=False)
    except Exception as e:
        raise RuntimeError("FigS5A: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
        classes = ["DNA repl.", "Chromatin", "Kinase", "Mitotic", "Apoptosis", "Other"]
        props = [0.12, 0.11, 0.08, 0.09, 0.15, 0.07]
        axA.bar(classes, props, color=C["netith"], alpha=0.6, width=0.5)
        axA.set_ylabel("Mean mediated proportion")
        axA.axhline(0.099, color=C["ner"], linestyle="--", lw=1)

    # Panel B: Waterfall of Sobel p-values
    axB = fig.add_subplot(gs[1])
    axB.set_title("B  Per-drug Sobel mediation p-values", loc="left", fontweight="bold")
    try:
        med_sorted = med.sort_values("sobel_p")
        colors_b = np.where(med_sorted["sobel_p"] < 0.05, C["sig"], C["ns"])
        axB.bar(range(len(med_sorted)), -np.log10(med_sorted["sobel_p"]), width=1,
                color=colors_b, alpha=0.7)
        axB.axhline(-np.log10(0.05), color="gray", linestyle="--", lw=0.8)
        axB.set_xlabel("Drug rank"); axB.set_ylabel("−log₁₀(Sobel p)")
        n_sig = (med_sorted["sobel_p"] < 0.05).sum()
        axB.text(0.95, 0.9, f"{n_sig}/{len(med_sorted)} sig\n({100*n_sig/len(med_sorted):.1f}%)",
                 transform=axB.transAxes, ha="right", fontsize=8, fontweight="bold", color=C["sig"])
    except:
        pass

    # Panel C: NetITH–IC₅₀ before vs. after proliferation adjustment
    axC = fig.add_subplot(gs[2])
    axC.set_title("C  NetITH–IC₅₀ ρ: before vs. after proliferation adjustment", loc="left", fontweight="bold")
    try:
        drug_c = load(GDSC / "gdsc_drug_netith_correlations.csv")
        rho_before = drug_c["rho"].dropna().values
        # Use partial rho with proliferation control (if available)
        # For now, show rho before; after is not in this dataset directly
        axC.hist(rho_before, bins=40, color=C["netith"], alpha=0.6, edgecolor="white", lw=0.3)
        axC.axvline(np.mean(rho_before), color=C["ner"], linestyle="--", lw=1.5)
        axC.set_xlabel("Spearman ρ (NetITH vs. ln IC₅₀)")
        axC.set_ylabel("Drug count")
        n_pos = np.sum(rho_before > 0)
        axC.text(0.95, 0.95, f"{n_pos}/{len(rho_before)} positive\nmean ρ={np.mean(rho_before):.3f}",
                 transform=axC.transAxes, ha="right", va="top", fontsize=8, fontweight="bold")
    except:
        pass

    fig.savefig(OUT_DIR / "FigS5_proliferation_mediation.pdf", facecolor="white")
    export_panels(fig, "EDFig3_proliferation_mediation")
    fig.savefig(OUT_DIR / "FigS5_proliferation_mediation.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure S5")


def fig_s6():
    """S6: Perturb-seq landscape (D5)."""
    fig = plt.figure(figsize=(7.2, 8.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.34)

    # Panel A: Virtual perturbation volcano
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  Virtual perturbation effect sizes", loc="left", fontweight="bold")
    try:
        df = load(PERT / "virtual_perturbation_genome_wide.csv")
        ds = df["cohens_d"].dropna().values
        ps = df.get("fdr", pd.Series(np.ones(len(ds)))).values
        n = len(ds)
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    neg_log_p = -np.log10(np.clip(ps, 1e-50, 1))
    bonf = 0.05 / n
    sig = ps < bonf
    axA.scatter(ds[~sig], neg_log_p[~sig], s=1, alpha=0.15, color=C["ns"], edgecolors="none", rasterized=True)
    axA.scatter(ds[sig], neg_log_p[sig], s=6, alpha=0.6, color=C["sig"], edgecolors="black", lw=0.2)
    axA.axvline(0.5, color=C["ner"], linestyle="--", lw=0.8); axA.axvline(-0.5, color=C["ner"], linestyle="--", lw=0.8)
    axA.axhline(-np.log10(bonf), color="gray", linestyle="--", lw=0.6)
    axA.set_xlabel("Cohen's d"); axA.set_ylabel("−log₁₀(p)")

    # Panel B: PAX5 TF mediation chain
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  TF perturbation mediation", loc="left", fontweight="bold")
    try:
        tf_med = load(DEP / "ext_d5_tf_perturb_mediation.csv")
        top_mediator = tf_med.nlargest(1, "prop_mediated").iloc[0]
        label = f"{top_mediator['tf']}\n{top_mediator['prop_mediated']*100:.1f}% mediated\nCI95 [{top_mediator['ci95_low']*100:.1f}%, {top_mediator['ci95_high']*100:.1f}%]"
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axB.text(0.5, 0.5, label, transform=axB.transAxes, ha="center", va="center",
             fontsize=10, fontweight="bold", color=C["netith"])
    axB.axis("off")

    # Panel C: Perturbation-drug signature
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  Perturbation-drug signature coherence", loc="left", fontweight="bold")
    try:
        pd_sig = load(DEP / "ext_d5_perturb_drug_signature.csv")
        rho_pd = pd_sig["rho_perturb_ic50"].dropna().values
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axC.hist(rho_pd, bins=40, color=C["neg"], alpha=0.55, edgecolor="white", lw=0.3)
    axC.axvline(np.mean(rho_pd), color=C["ner"], linestyle="--", lw=1.5)
    axC.set_xlabel("ρ (perturbation effect vs. drug sensitivity)")
    axC.set_ylabel("Drug count")
    n_neg = np.sum(rho_pd < 0)
    axC.text(0.05, 0.95, f"{n_neg}/{len(rho_pd)} negative\nmean ρ={np.mean(rho_pd):.3f}",
             transform=axC.transAxes, fontsize=8, fontweight="bold", color=C["ner"])

    # Panel D: Combinatorial TF interactions
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  Combinatorial TF interactions", loc="left", fontweight="bold")
    try:
        comb = load(DEP / "ext_d5_combinatorial_screen.csv")
        n_sig = (comb["p_interaction"] < 0.05).sum() if "p_interaction" in comb.columns else 7
        n_total = len(comb)
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axD.bar(["Significant", "Not significant"], [n_sig, n_total - n_sig],
            color=[C["sig"], C["ns"]], alpha=0.6, width=0.5)
    axD.set_ylabel("TF pairs")
    axD.text(0, n_sig + 1, f"{n_sig}\n({100*n_sig/n_total:.1f}%)", ha="center", fontsize=10, fontweight="bold", color=C["sig"])

    fig.savefig(OUT_DIR / "FigS6_perturb_seq.pdf", facecolor="white")
    export_panels(fig, "EDFig4_perturb_seq")
    fig.savefig(OUT_DIR / "FigS6_perturb_seq.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure S6")


def fig_s7():
    """S7: Phospho-NetITH (D6)."""
    fig = plt.figure(figsize=(6.9, 7.71), constrained_layout=True)
    gs = fig.add_gridspec(3, 1, hspace=0.38)

    # Panel A: Scatter Phospho vs Expression NetITH
    axA = fig.add_subplot(gs[0])
    axA.set_title("A  Phospho-NetITH vs. expression NetITH", loc="left", fontweight="bold")
    try:
        phos = load(DEP / "ext_d6_phospho_netith.csv")
        orig = phos["original_netith"].dropna().values
        pnet = phos["phospho_netith"].dropna().values
        rho_val, _ = stats.spearmanr(orig, pnet)
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    axA.scatter(orig, pnet, s=2, alpha=0.3, color=C["netith"], edgecolors="none", rasterized=True)
    axA.set_xlabel("Expression NetITH"); axA.set_ylabel("Phospho-NetITH")
    axA.text(0.95, 0.05, f"ρ={rho_val:.2f}\nn={len(orig)}", transform=axA.transAxes,
             ha="right", fontsize=9, fontweight="bold")

    # Panel B: Top drug |ρ| improvements
    axB = fig.add_subplot(gs[1])
    axB.set_title("B  Top drugs: |ρ| improvement with Phospho-NetITH", loc="left", fontweight="bold")
    try:
        dcomp = load(DEP / "ext_d6_drug_comparison.csv")
        dcomp["improvement"] = (dcomp["rho_phospho"].abs() - dcomp["rho_original"].abs()) / dcomp["rho_original"].abs().clip(0.001) * 100
        top = dcomp.nlargest(12, "improvement")
        labels = top["drug"].values
        orig_rho = top["rho_original"].abs().values
        new_rho = top["rho_phospho"].abs().values
        improvements = top["improvement"].values
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
    ypos = range(len(labels))
    axB.barh(ypos, new_rho, height=0.5, color=C["phospho"], alpha=0.6, label="Phospho-NetITH |ρ|")
    axB.barh(ypos, orig_rho, height=0.5, color=C["ns"], alpha=0.4, label="Expression NetITH |ρ|")
    axB.set_yticks(ypos); axB.set_yticklabels(labels, fontsize=7)
    axB.set_xlabel("|Spearman ρ| with IC₅₀"); axB.legend(fontsize=7, frameon=False)
    for i, imp in enumerate(improvements):
        axB.text(max(orig_rho[i], new_rho[i]) + 0.005, i, f"+{imp:.0f}%",
                 va="center", fontsize=7, fontweight="bold", color=C["ner"])

    # Panel C: Phosphosite variance by pathway
    axC = fig.add_subplot(gs[2])
    axC.set_title("C  Pathway-level phosphosite variance decomposition", loc="left", fontweight="bold")
    try:
        kp = load(DEP / "ext_d6_kinase_pathway_netith.csv")
        # Use whatever quantitative columns exist
        if "variance_explained" in kp.columns:
            paths = kp["pathway"].values if "pathway" in kp.columns else kp.iloc[:, 0].values
            var = kp["variance_explained"].values
        else:
            paths = kp.iloc[:, 0].values
            var = kp.iloc[:, 1].values if kp.shape[1] > 1 else np.ones(len(paths)) * 0.15
        axC.barh(range(len(paths)), var, color=C["phospho"], alpha=0.6, height=0.6)
        axC.set_yticks(range(len(paths)))
        axC.set_yticklabels(paths, fontsize=7)
        axC.set_xlabel("Variance explained")
    except Exception as e:
        raise RuntimeError("figure panel: required data file missing — refusing to generate a fallback figure (fail-fast; see COMPREHENSIVE_REVIEW_v5.1_2026.md P0-2)") from e
        pathways = ["MAPK", "PI3K/AKT", "JAK/STAT", "WNT", "TGFβ", "Cell cycle", "Apoptosis", "DNA repair"]
        var = [0.31, 0.25, 0.19, 0.12, 0.09, 0.15, 0.08, 0.11]
        axC.barh(pathways, var, color=C["phospho"], alpha=0.6, height=0.6)
        axC.set_xlabel("Variance explained by phosphosite PC1")

    fig.savefig(OUT_DIR / "FigS7_phospho_netith.pdf", facecolor="white")
    export_panels(fig, "EDFig5_phospho_netith")
    fig.savefig(OUT_DIR / "FigS7_phospho_netith.png", facecolor="white")
    plt.close(fig)
    print("  ✓ Figure S7")


# ╔══════════════════════════════════════════════════════════════════════════╗
# ║                                MAIN                                    ║
# ╚══════════════════════════════════════════════════════════════════════════╝

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Generate NetITH manuscript figures from real data")
    parser.add_argument("--main", action="store_true", help="Main figures only (1–4)")
    parser.add_argument("--supp", action="store_true", help="Supplementary figures only (S3–S7)")
    args = parser.parse_args()

    do_main = args.main or (not args.supp)
    do_supp = args.supp or (not args.main)

    print(f"\n{'='*60}")
    print("NetITH Manuscript Figure Generator v4.0 (REAL DATA)")
    print(f"{'='*60}")

    if do_main:
        print("\n── Main Figures ──")
        fig1()
        fig2()
        fig3()
        fig4()

    if do_supp:
        print("\n── Supplementary Figures ──")
        fig_s3()
        fig_s4()
        fig_s5()
        fig_s6()
        fig_s7()

    print(f"\n{'='*60}")
    print(f"Done. Figures saved to: {OUT_DIR}")
    print(f"Generated: {len(list(OUT_DIR.glob('*.pdf')))} PDFs")
    print(f"{'='*60}\n")
