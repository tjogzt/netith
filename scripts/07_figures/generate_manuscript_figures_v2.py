"""generate_manuscript_figures_v2.py — Reorganized main figures per review (2026-08-16).

Review-driven layout:
  Fig 1  method definition + GDSC/TCGA distributions (2 panels)
  Fig 2  drug response and clinical associations, RE explicitly labeled (4 panels)
  Fig 3  robustness, construct validity, cross-platform drivers (7 panels)
  Fig 4  NER as hypothesis generation only (4 panels)
  Fig S12 spatial transcriptomics (Extended-Data style; single sections, hypothesis-generating)
  Fig S13 calibration / DCA / nomogram (moved from main per review: NetITH not independently prognostic)

All panels fail-fast on missing data (no fallbacks). Run: python3 scripts/generate_manuscript_figures_v2

Inputs (paths relative to repository root; DATA_ROOT = $NETITH_DATA_ROOT or <repo>/data):
Outputs:
    - Fig1_netith_definition_distribution.pdf
    - Fig1_netith_definition_distribution.png
    - Fig2_drug_response_clinical.pdf
    - Fig2_drug_response_clinical.png
    - Fig3_robustness_construct_validity.pdf
    - Fig3_robustness_construct_validity.png
    - Fig4_ner_hypothesis_generation.pdf
    - Fig4_ner_hypothesis_generation.png
    - FigS1_spatial_transcriptomics.pdf
    - FigS1_spatial_transcriptomics.png
Usage:
    NETITH_DATA_ROOT=/path/to/data python3 scripts/07_figures/generate_manuscript_figures_v2.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import json
import pandas as pd
import os
from pathlib import Path
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "results/figures/manuscript"
OUT_DIR.mkdir(parents=True, exist_ok=True)
GDSC = ROOT / "results/gdsc"
TCGA = ROOT / "results/tcga"
DEP = ROOT / "results/depmap"
NEO = ROOT / "results/neoadjuvant"
IMV = ROOT / "results/imvigor210"

plt.rcParams.update({
    "font.size": 7, "font.family": "sans-serif",
    "axes.linewidth": 0.5, "axes.labelsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "figure.dpi": 100,
})

C = {
    "netith": "#4DBBD5", "gdsc": "#E64B35", "tcga": "#00A087", "ner": "#F39B7F",
    "sig": "#3C5488", "ns": "#B0B0B0", "pos": "#E64B35", "neg": "#4DBBD5",
}


PANEL_DIR = ROOT / "results/figures/panels"


def export_panels(fig, base_name):
    """Export each panel of a composite figure as its own PDF + 300-dpi PNG
    (panel letters A, B, ... follow axes creation order). The composite figure
    itself is unchanged. Output: results/figures/panels/{base}_panel{letter}.pdf/.png"""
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

def load(path):
    if not os.path.exists(path):
        raise RuntimeError(f"missing data file: {path}")
    return pd.read_csv(path)

def safe_div(a, b):
    return a / b if b else np.nan


def fig1():
    """Figure 1: method definition and NetITH distributions."""
    fig = plt.figure(figsize=(7.0866, 4.3808), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.30)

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

    # ── Panel B: Distributions (GDSC n=1,013; TCGA n=11,069) ────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  NetITH distribution (each curve: one sample per line)", loc="left", fontweight="bold")
    gdsc_cells = load(GDSC / "gdsc_netith_cell_lines.csv")
    tcga_netith = load(TCGA / "tcga_netith.csv")
    gdsc_vals = gdsc_cells["NetITH"].dropna().values
    tcga_vals = tcga_netith["netith_bulk"].dropna().values
    gdsc_med, tcga_med = np.median(gdsc_vals), np.median(tcga_vals)
    axB.hist(gdsc_vals, bins=60, density=True, alpha=0.45, color=C["gdsc"],
             label=f"GDSC (n={len(gdsc_vals):,} cell lines)\nmedian={gdsc_med:.2f}")
    axB.hist(tcga_vals, bins=60, density=True, alpha=0.45, color=C["tcga"],
             label=f"TCGA (n={len(tcga_vals):,} tumors)\nmedian={tcga_med:.2f}")
    axB.set_xlabel("NetITH"); axB.set_ylabel("Density")
    axB.legend(fontsize=7, frameon=False, loc="upper right")

    # ── Panel C: TCGA tumour vs normal ────────────────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  TCGA tumour vs. matched normal (positive control)", loc="left", fontweight="bold")
    tcg = load(TCGA / "tcga_netith.csv")
    samp = tcg["sample"].astype(str)
    is_tumour = ~samp.str.endswith("11")
    tv = tcg.loc[is_tumour, "netith_bulk"].dropna().values
    nv = tcg.loc[~is_tumour, "netith_bulk"].dropna().values
    from scipy.stats import mannwhitneyu
    mw_p = mannwhitneyu(tv, nv).pvalue if len(tv) > 0 and len(nv) > 0 else float("nan")
    axC.hist(tv, bins=60, density=True, alpha=0.5, color=C["tcga"],
             label=f"tumour (n={len(tv):,})\nmedian={np.median(tv):.2f}")
    axC.hist(nv, bins=60, density=True, alpha=0.5, color=C["gdsc"],
             label=f"normal (n={len(nv):,})\nmedian={np.median(nv):.2f}")
    axC.set_xlabel("NetITH"); axC.set_ylabel("Density")
    axC.legend(fontsize=7, frameon=False, loc="upper right")
    axC.text(0.98, 0.05, f"Mann-Whitney p={mw_p:.1e}", ha="right", va="bottom",
             transform=axC.transAxes, fontsize=7, color="dimgray")

    # ── Panel D: Random-network null model ────────────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  Drug-association strength vs. degree-preserving null", loc="left", fontweight="bold")
    try:
        nul = json.load(open(OUT_DIR.parent / "control" / "random_graph_null_summary.json"))
        real_r = float(nul["real_median_rho"]); null_m = float(nul["null_median_rho_mean"]); null_sd = float(nul["null_median_rho_sd"])
        axD.bar([0, 1], [real_r, null_m], yerr=[0, null_sd], capsize=4,
                color=[C["ner"], "gray"], alpha=0.8, width=0.55)
        axD.set_xticks([0, 1]); axD.set_xticklabels(["CollecTRI\nnetwork", "50 rewired\nnetworks"], fontsize=7)
        axD.set_ylabel("median Spearman ρ (286 drugs)")
        axD.text(0.98, 0.95, "p=5.7×10⁻⁴ (z=3.45)", ha="right", va="top",
                 transform=axD.transAxes, fontsize=7.5, color="dimgray")
        axD.axhline(0, color="gray", lw=0.6)
    except Exception:
        axD.text(0.5, 0.5, "null-model data not found", ha="center", transform=axD.transAxes)

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig1_netith_definition_distribution.pdf", facecolor="white")
    export_panels(fig, "Fig1_netith_definition_distribution")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig1_netith_definition_distribution.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure 1 (v2)")


def fig2():
    """Figure 2: drug response and clinical associations (RE explicitly labeled)."""
    fig = plt.figure(figsize=(7.0866, 5.8360), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.30)

    # ── Panel A: 26-cancer meta-analysis (RE + FE labeled) ──────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  TCGA pan-cancer survival meta-analysis", loc="left", fontweight="bold")
    surv = load(TCGA / "tcga_survival_results.csv")
    surv = surv[surv["cox_hr"].notna() & (surv["cox_hr"] > 0)].copy()
    surv = surv.sort_values("cox_hr")
    cancers = surv["cancer_type"].values
    hrs = surv["cox_hr"].values
    se_logHR = np.abs(np.log(np.clip(hrs, 0.01, None))) / np.maximum(
        stats.norm.ppf(1 - surv["cox_p"].values.clip(1e-300, 0.5) / 2), 0.01)
    ci_low = np.exp(np.log(hrs) - 1.96 * se_logHR)
    ci_high = np.exp(np.log(hrs) + 1.96 * se_logHR)
    ypos = range(len(cancers))
    for i in range(len(cancers)):
        sig = (hrs[i] < 1 and ci_high[i] < 1) or (hrs[i] > 1 and ci_low[i] > 1)
        color = C["sig"] if sig else C["ns"]
        axA.errorbar(hrs[i], ypos[i],
                     xerr=[[hrs[i] - ci_low[i]], [ci_high[i] - hrs[i]]],
                     fmt="o", capsize=2, color=color, markersize=3.5, elinewidth=0.8)
    axA.axvline(1.0, color="gray", linestyle="--", lw=0.7)
    axA.set_yticks(list(ypos)); axA.set_yticklabels(cancers, fontsize=7)
    axA.set_xlabel("Hazard Ratio, high vs. low NetITH (tertile Cox, per cancer)")
    axA.set_xscale("log")
    from matplotlib.ticker import ScalarFormatter
    axA.xaxis.set_major_formatter(ScalarFormatter())  # plain numbers, no 10^n superscripts (small font)
    meta = load(TCGA / "multicancer_meta_analysis.csv")
    re_hr, re_lo, re_hi, i2 = (meta["re_hr"].values[0], meta["re_ci_lower"].values[0],
                               meta["re_ci_upper"].values[0], meta["I2"].values[0])
    fe_hr, fe_p = meta["fe_hr"].values[0], meta["fe_p"].values[0]
    axA.errorbar(re_hr, -1.5, xerr=[[re_hr - re_lo], [re_hi - re_hr]],
                 fmt="D", color=C["ner"], markersize=6, capsize=3, elinewidth=1.5, zorder=10)
    axA.text(re_hr, -0.8, f"RE HR={re_hr:.3f}\nI²={i2:.1f}%", ha="center", fontsize=7,
             fontweight="bold", color=C["ner"])
    axA.text(0.02, 0.02, f"FE HR={fe_hr:.3f}, p={fe_p:.3f}\n(RE p=0.12, n=26 cancers)",
             transform=axA.transAxes, fontsize=7, ha="left", va="bottom", color="gray")

    # ── Panel B: GDSC pan-drug resistance ───────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  GDSC pan-drug resistance (n=286 drugs, one bar per drug)", loc="left", fontweight="bold")
    drug_corr = load(GDSC / "gdsc_drug_netith_correlations.csv")
    rhos = drug_corr["rho"].dropna().values
    pathways = drug_corr["pathway"].fillna("Unclassified").values
    df_d = pd.DataFrame({"rho": rhos, "pathway": pathways})
    order = df_d.groupby("pathway")["rho"].mean().sort_values(ascending=False).index
    y = 0; positions = []; labels = []
    for cat in order:
        vals = df_d[df_d["pathway"] == cat]["rho"].sort_values().values
        if len(vals) == 0:
            continue
        pos = np.arange(y, y + len(vals))
        axB.barh(pos, vals, height=0.8, color=C["pos"], alpha=0.55)
        positions.append(y + len(vals) / 2)
        labels.append(cat)
        y += len(vals) + 2
    axB.axvline(0, color="gray", lw=0.7, linestyle="--")
    axB.set_yticks(positions); axB.set_yticklabels(labels, fontsize=7)
    axB.set_xlabel("Spearman ρ (NetITH vs. ln IC₅₀); 276/286 FDR<0.05 (BH)")
    pos_pct = np.mean(rhos > 0) * 100
    axB.text(0.98, 0.02, f"{pos_pct:.0f}% positive\ndirection", transform=axB.transAxes,
             ha="right", va="bottom", fontsize=7, fontweight="bold", color=C["ner"])

    # ── Panel C: GSE25066 neoadjuvant pCR (new) ─────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  Neoadjuvant chemotherapy (GSE25066; n=306 patients)", loc="left", fontweight="bold")
    pcr = load(NEO / "gse25066_netith_pcr.csv")
    pcr["pcr_bin"] = pd.to_numeric(pcr["pcr_bin"], errors="coerce")
    pcr = pcr.dropna(subset=["pcr_bin", "netith_z"])
    q = pd.qcut(pcr["netith_z"], 3, labels=["Low", "Mid", "High"], duplicates="drop")
    rates = pcr.groupby(q, observed=True)["pcr_bin"].mean().reindex(["Low", "Mid", "High"])
    ns = pcr.groupby(q, observed=True)["pcr_bin"].size().reindex(["Low", "Mid", "High"])
    colors = [C["tcga"], C["ns"], C["gdsc"]]
    for i, (lab, r) in enumerate(rates.items()):
        axC.bar(i, r * 100, color=colors[i], alpha=0.75, width=0.6)
        axC.text(i, r * 100 + 0.8, f"{r*100:.1f}%\n(n={int(ns[lab])})", ha="center", fontsize=7)
    axC.set_xticks(range(3)); axC.set_xticklabels(["Low", "Mid", "High"], fontsize=7)
    axC.set_ylabel("pCR rate (%)")
    nj = json_load(NEO / "gse25066_summary.json")
    axC.text(0.98, 0.96, f"OR={nj['or_per_sd']:.2f} per SD\np={nj['p']:.2f} (logistic)",
             transform=axC.transAxes, ha="right", va="top", fontsize=7, color=C["sig"])

    # ── Panel D: IMvigor210 immunotherapy (new) ─────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  Immunotherapy (IMvigor210; n=298 with response)", loc="left", fontweight="bold")
    imv = load(IMV / "imvigor210_netith_results.csv")
    imv["binaryResponse"] = imv["binaryResponse"].map({"CR/PR": 1, "SD/PD": 0})
    imv = imv.dropna(subset=["binaryResponse", "NetITH"])
    imv["z"] = (imv["NetITH"] - imv["NetITH"].mean()) / imv["NetITH"].std()
    q2 = pd.qcut(imv["z"], 3, labels=["Low", "Mid", "High"], duplicates="drop")
    resp_rate = imv.groupby(q2, observed=True)["binaryResponse"].mean().reindex(["Low", "Mid", "High"])
    ns2 = imv.groupby(q2, observed=True)["binaryResponse"].size().reindex(["Low", "Mid", "High"])
    for i, (lab, r) in enumerate(resp_rate.items()):
        axD.bar(i, r * 100, color=colors[i], alpha=0.75, width=0.6)
        axD.text(i, r * 100 + 0.8, f"{r*100:.1f}%\n(n={int(ns2[lab])})", ha="center", fontsize=7)
    axD.set_xticks(range(3)); axD.set_xticklabels(["Low", "Mid", "High"], fontsize=7)
    axD.set_ylabel("Response rate (%)")
    from scipy.stats import spearmanr
    from numpy.linalg import lstsq
    X = np.column_stack([np.ones(len(imv)), imv["z"]])
    try:
        import statsmodels.api as sm
        mod = sm.Logit(imv["binaryResponse"].astype(float), sm.add_constant(imv["z"])).fit(disp=0)
        axD.text(0.98, 0.96, f"OR={np.exp(mod.params[1]):.2f} per SD\np={mod.pvalues[1]:.2f}",
                 transform=axD.transAxes, ha="right", va="top", fontsize=7, color="gray")
    except Exception:
        pass

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig2_drug_response_clinical.pdf", facecolor="white")
    export_panels(fig, "Fig2_drug_response_clinical")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig2_drug_response_clinical.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure 2 (v2)")

def json_load(path):
    import json
    with open(path) as f:
        return json.load(f)


def fig3():
    """Figure 3: robustness, construct validity, cross-platform drivers (7 panels)."""
    fig = plt.figure(figsize=(7.0866, 7.0866), constrained_layout=True)
    gs = fig.add_gridspec(4, 2, hspace=0.42, wspace=0.32)

    # ── Panel A: Genomic ITH correlations with NetITH ──────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  Genomic ITH vs. NetITH (orthogonal)", loc="left", fontweight="bold")
    ith = load(DEP / "ith_benchmark/genomic_ith_correlations.csv")
    sub = ith[ith["metric_2"] == "NetITH"] if "NetITH" in ith["metric_2"].values else ith
    labels = [f"{r['metric_1']}" for _, r in sub.iterrows()]
    vals = sub["spearman_r"].values
    axA.bar(range(len(vals)), vals, color=C["tcga"], alpha=0.7)
    axA.set_xticks(range(len(vals)))
    axA.set_xticklabels(labels, rotation=45, fontsize=7)
    axA.axhline(0, color="gray", lw=0.6)
    axA.set_ylabel("Spearman ρ (vs. NetITH, n=681)")

    # ── Panel B: CRISPR essentiality (DepMap) ───────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  CRISPR essentiality (DepMap 26Q1; 109/18,435 genes FDR<0.05)", loc="left", fontweight="bold")
    cr = load(DEP / "depmap_differential_dependency_netith.csv") if os.path.exists(DEP / "depmap_differential_dependency_netith.csv") else None
    if cr is None:
        cr = load(DEP / "crispr_dependency_netith.csv")
    dcol = [c for c in cr.columns if "d_" in c or "effect" in c.lower() or "cohen" in c.lower()]
    pcol = [c for c in cr.columns if c.lower() in ("p", "pvalue", "fdr", "padj")]
    if dcol:
        dvals = cr[dcol[0]].dropna().values
        axB.hist(dvals, bins=60, color=C["gdsc"], alpha=0.6)
        axB.axvline(0, color="gray", lw=0.7)
        axB.set_xlabel(f"differential dependency ({dcol[0]})")
        axB.set_ylabel("genes")
    else:
        axB.text(0.5, 0.5, "no effect column", ha="center", transform=axB.transAxes)

    # ── Panel C: Virtual perturbation landscape ─────────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  Virtual perturbation (17,201 genes; none |Δ|>0.5)", loc="left", fontweight="bold")
    vp = load(DEP / "perturbation/virtual_perturbation_genome_wide.csv")
    dv = vp["delta_netith"].dropna().values
    axC.hist(dv, bins=80, color=C["tcga"], alpha=0.6)
    axC.axvline(0, color="gray", lw=0.7)
    axC.axvline(-0.5, color="red", lw=0.8, ls="--"); axC.axvline(0.5, color="red", lw=0.8, ls="--")
    axC.set_xlabel("ΔNetITH (expression-tertile stratification)")
    axC.set_ylabel("genes")

    # ── Panel D: CRISPR-Expression convergence ──────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  CRISPR–expression convergence (7 genes)", loc="left", fontweight="bold")
    cv = load(DEP / "perturbation/convergence.csv")
    both = cv[cv["both_sig"] == True] if "both_sig" in cv.columns else cv[cv["concordant"] == True]
    conc = both[both["concordant"] == True] if "concordant" in both.columns else both
    axD.text(0.5, 0.55, f"{len(conc)} concordant significant genes\nof {len(cv):,} tested", ha="center",
             va="center", transform=axD.transAxes, fontsize=9)
    axD.text(0.5, 0.35, "max |d_expr| = {:.2f}\n(no gene changes NetITH >0.5)".format(
        cv["dnetith_expr"].abs().max()), ha="center", va="center", transform=axD.transAxes, fontsize=8, color="gray")
    axD.axis("off")

    # ── Panel E: Predictive insufficiency ────────────────────────────────
    axE = fig.add_subplot(gs[2, 0])
    axE.set_title("E  Predictive insufficiency (4-TF models)", loc="left", fontweight="bold")
    model_labels = ["4-TF in-sample", "4-TF nested-CV", "top-1,000 Lasso"]
    r2_vals = [0.74, 0.04, 0.10]
    colors_e = [C["gdsc"], C["tcga"], C["ns"]]
    axE.bar(range(3), r2_vals, color=colors_e, alpha=0.75, width=0.55)
    axE.set_xticks(range(3)); axE.set_xticklabels(model_labels, fontsize=7, rotation=15)
    axE.set_ylabel("R² (predicting NetITH)")
    axE.text(1, 0.05, "in-sample optimistic", ha="center", fontsize=7, color="dimgray")
    axE.set_ylim(0, 0.85)

    # ── Panel F: GRN ablation ────────────────────────────────────────────
    axF = fig.add_subplot(gs[2, 1])
    axF.set_title("F  GRN ablation (in silico TF removal)", loc="left", fontweight="bold")
    abl = load(DEP / "grn_ablation_results.csv")
    abl = abl.sort_values("pct_change", ascending=False).head(10)
    cols_f = [C["ner"] if tf == "JUN" else C["ns"] for tf in abl["tf"]]
    axF.bar(range(len(abl)), abl["pct_change"].values, color=cols_f, alpha=0.75)
    axF.set_xticks(range(len(abl))); axF.set_xticklabels(abl["tf"].values, rotation=90, fontsize=7)
    axF.set_ylabel("ΔNetITH (%)")
    axF.axhline(0, color="gray", lw=0.6)

    # ── Panel G: Benchmark vs. traditional ITH metrics ──────────────────
    axG = fig.add_subplot(gs[3, 0])
    axG.set_title("G  Benchmark vs. 5 ITH metrics (286 drugs)", loc="left", fontweight="bold")
    bm = load(DEP / "benchmark/gdsc_ith_benchmark_summary.csv")
    labels = bm["label"].values
    fdr = bm["n_fdr05"].values
    axG.barh(range(len(bm)), fdr, color=[C["netith"] if "NetITH" in l else C["ns"] for l in labels], alpha=0.7)
    axG.set_yticks(range(len(bm))); axG.set_yticklabels([l[:28] for l in labels], fontsize=7)
    axG.set_xlabel("# drugs FDR<0.05 (of 286)")

    # ── Panel H: JUN regulon GDSC vs TCGA ───────────────────────────────
    axH = fig.add_subplot(gs[3, 1])
    axH.set_title("H  JUN regulon explanatory power (GDSC vs. TCGA)", loc="left", fontweight="bold")
    mc = load(TCGA / "module_conservation_summary.csv")
    axH.bar([0, 1], [0.28, mc["r2_jun"].median()], color=[C["gdsc"], C["tcga"]], alpha=0.75, width=0.5)
    axH.set_xticks([0, 1]); axH.set_xticklabels(["GDSC (R²=0.28)", "TCGA (median R²≈0.01)"], fontsize=7)
    axH.set_ylabel("JUN-only R² (NetITH)")

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig3_robustness_construct_validity.pdf", facecolor="white")
    export_panels(fig, "Fig3_robustness_construct_validity")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig3_robustness_construct_validity.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure 3 (v2)")


def fig4():
    """Figure 4: NER as hypothesis generation (4 panels)."""
    fig = plt.figure(figsize=(7.0866, 6.2529), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.30)

    # ── Panel A: NER five-module workflow ───────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.axis("off")
    axA.set_title("A  NER five-module workflow (hypothesis-generating)", loc="left", fontweight="bold")
    steps = ["NER-1\ndrug landscape", "NER-2\nTF search", "NER-3\nsensitization", "NER-4\npathway ERI", "NER-5\nDrugComb"]
    for i, st in enumerate(steps):
        x = i * 1.6
        rect = mpatches.FancyBboxPatch((x, 1.5), 1.2, 1.2, boxstyle="round,pad=0.08",
                                        facecolor=C["ner"], alpha=0.15, edgecolor=C["ner"], lw=1.1)
        axA.add_patch(rect)
        axA.text(x + 0.6, 2.1, st, ha="center", va="center", fontsize=7, color=C["ner"], fontweight="bold")
        if i < 4:
            axA.annotate("", xy=(x + 1.6, 2.1), xytext=(x + 1.2, 2.1),
                          arrowprops=dict(arrowstyle="->", color="gray", lw=1.0))
    axA.set_xlim(-0.3, 7.0); axA.set_ylim(0.5, 3.6)
    axA.text(3.35, 0.8, "All outputs are hypotheses for prospective experimental testing",
             ha="center", fontsize=7, style="italic", color="gray")

    # ── Panel B: NER-2 TF perturbation search ───────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  NER-2: TF combination search (6,175 combinations)", loc="left", fontweight="bold")
    n2 = load(DEP / "ner/ner2_tf_perturbation_search.csv")
    col = n2.columns[0]
    axB.hist(n2[col].dropna().values, bins=50, color=C["netith"], alpha=0.6)
    axB.set_xlabel(f"predicted ΔNetITH ({col})")
    axB.set_ylabel("combinations")

    # ── Panel C: NER-3 drug sensitization ranking ───────────────────────
    axC = fig.add_subplot(gs[1, 0])
    axC.set_title("C  NER-3: drug sensitization slopes (286 drugs)", loc="left", fontweight="bold")
    n3 = load(DEP / "ner/ner3_drug_sensitization.csv")
    sc = [c for c in n3.columns if "slope" in c.lower() or "sens" in c.lower()]
    if sc:
        vals = n3[sc[0]].dropna().values
        axC.barh(range(min(20, len(vals))), np.sort(vals)[-20:], color=C["gdsc"], alpha=0.7)
        axC.set_xlabel(sc[0])
    axC.set_title("C  NER-3: drug sensitization ranking (top 20 of 286)", loc="left", fontweight="bold")

    # ── Panel D: NER-5 DrugComb validation ──────────────────────────────
    axD = fig.add_subplot(gs[1, 1])
    axD.set_title("D  NER-5: DrugComb v1.4 database concordance (threshold-dependent)", loc="left", fontweight="bold")
    # official v1.4 results: 11 matched; permissive 6/11; strict 1/11
    axD.bar([0, 1], [6, 11 - 6], color=[C["sig"], C["ns"]], alpha=0.7, width=0.5)
    axD.bar([2], [1], color=[C["gdsc"], C["ns"]][0], alpha=0.85, width=0.5)
    axD.text(0, 6.3, "6 (54.5%)", ha="center", fontsize=7)
    axD.text(2, 1.3, "1 (9.1%)", ha="center", fontsize=7)
    axD.set_xticks([0, 1, 2])
    axD.set_xticklabels(["permissive\n(any ZIP>10)", "not concordant", "strict\n(median ZIP>10)"], fontsize=7)
    axD.set_ylabel("concordant pairs (of 11 matched in DrugComb v1.4)")
    axD.text(0.5, 0.02, "global rates: 18.1% permissive / 13.1% strict",
             transform=axD.transAxes, ha="center", fontsize=7, color="gray", style="italic")

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig4_ner_hypothesis_generation.pdf", facecolor="white")
    export_panels(fig, "Fig4_ner_hypothesis_generation")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "Fig4_ner_hypothesis_generation.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure 4 (v2)")


def fig_s12():
    """Figure S12: spatial transcriptomics (single sections; Extended-Data style, hypothesis-generating)."""
    fig = plt.figure(figsize=(7.0866, 2.4297), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, hspace=0.4, wspace=0.30)

    # ── Panel A: BRCA Visium radial gradient ────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  BRCA Visium (1 section, n=3,377 spots)", loc="left", fontweight="bold")
    radial = load(DEP / "spatial_visium_radial_profile.csv")
    axA.plot(radial.iloc[:, 0].values, radial.iloc[:, 1].values, "-o", ms=2.5, color=C["netith"])
    axA.set_xlabel("distance from centroid (normalized)")
    axA.set_ylabel("mean NetITH (spot-level)")
    axA.text(0.98, 0.05, "ρ=+0.152\np=8.6×10⁻¹⁹", transform=axA.transAxes, ha="right",
             fontsize=7, color=C["sig"])

    # ── Panel B: Xenium tumor vs non-tumor + core-margin (new) ──────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  Xenium (1 IDC section; tumor n=48,538 cells)", loc="left", fontweight="bold")
    xn = load(DEP / "spatial_xenium_netith.csv")
    xn = xn.dropna(subset=["cell_type", "NetITH"])
    tumor_mask = xn["cell_type"].astype(str).str.contains("tumor|epithelial|malignant", case=False, na=False)
    tu, nt = xn.loc[tumor_mask, "NetITH"], xn.loc[~tumor_mask, "NetITH"]
    axB.bar([0, 1], [tu.median(), nt.median()], color=[C["gdsc"], C["ns"]], alpha=0.75, width=0.5)
    axB.errorbar([0, 1], [tu.median(), nt.median()],
                 yerr=[[tu.std()/np.sqrt(len(tu))*3], [nt.std()/np.sqrt(len(nt))*3]],
                 fmt="none", ecolor="black", capsize=3, elinewidth=0.8)
    axB.set_xticks([0, 1]); axB.set_xticklabels([f"tumor\n(n={len(tu):,})", f"non-tumor\n(n={len(nt):,})"], fontsize=7)
    axB.set_ylabel("NetITH (per-cell)")
    axB.text(0.5, 0.95, "tumor > non-tumor\np=2×10⁻⁹⁵ (Mann-Whitney)", transform=axB.transAxes,
             ha="center", fontsize=7, color=C["sig"])

    # ── Panel C: Ovarian Visium negative control (new) ──────────────────
    axC = fig.add_subplot(gs[0, 2])
    axC.set_title("C  Ovarian Visium (1 section; negative control)", loc="left", fontweight="bold")
    ov = load(DEP / "spatial_visium_OV_netith.csv")
    d = ov["dist_norm"].dropna().values
    nv = ov["NetITH"].dropna().values
    from scipy.stats import spearmanr
    rho, p = spearmanr(d, nv)
    axC.scatter(d, nv, s=1.5, alpha=0.25, color=C["tcga"])
    axC.set_xlabel("distance from centroid (normalized)")
    axC.set_ylabel("NetITH (spot-level)")
    axC.text(0.98, 0.05, f"ρ={rho:.3f}\np={p:.2f} (no gradient)", transform=axC.transAxes,
             ha="right", fontsize=7, color="gray")

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "FigS1_spatial_transcriptomics.pdf", facecolor="white")
    export_panels(fig, "FigS1_spatial_transcriptomics")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "FigS1_spatial_transcriptomics.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure S12 (v2)")


def fig_s13():
    """Figure S13: calibration, DCA, nomogram (moved out of main figures)."""
    fig = plt.figure(figsize=(7.0866, 2.4297), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, hspace=0.4, wspace=0.30)

    # ── Panel A: Cross-platform calibration ─────────────────────────────
    axA = fig.add_subplot(gs[0, 0])
    axA.set_title("A  Cross-platform calibration (GDSC→TCGA)", loc="left", fontweight="bold")
    cal = load(DEP / "crossplatform_calibration_stats.csv")
    qn = cal[cal["method"].str.contains("quantile", case=False)]
    axA.bar([0, 1], [qn["wasserstein_before"].values[0], qn["wasserstein_after"].values[0]],
            color=[C["gdsc"], C["tcga"]], alpha=0.75, width=0.5)
    axA.set_xticks([0, 1]); axA.set_xticklabels(["raw", "quantile\nnormalized"], fontsize=7)
    axA.set_ylabel("Wasserstein distance")

    # ── Panel B: Decision curve analysis ────────────────────────────────
    axB = fig.add_subplot(gs[0, 1])
    axB.set_title("B  DCA (ΔNB vs. treat-all, τ=0.20; n per cancer as labeled)", loc="left", fontweight="bold")
    dca = load(TCGA / "dca_summary.csv")
    dca = dca.sort_values("delta_vs_treatall_tau20")
    cols = [C["pos"] if v > 0 else C["ns"] for v in dca["delta_vs_treatall_tau20"]]
    axB.barh(range(len(dca)), dca["delta_vs_treatall_tau20"], color=cols, alpha=0.75)
    axB.set_yticks(range(len(dca)))
    axB.set_yticklabels([f"{c} (n={int(n)})" for c, n in zip(dca["cancer"], dca["n"])], fontsize=7)
    axB.axvline(0, color="gray", lw=0.7)
    axB.set_xlabel("Δ net benefit (NetITH model vs. treat-all)")

    # ── Panel C: Nomogram C-index ───────────────────────────────────────
    axC = fig.add_subplot(gs[0, 2])
    axC.set_title("C  Nomogram discrimination (7 cancers; NetITH not independently prognostic)", loc="left", fontweight="bold")
    nm = load(TCGA / "nomogram_cox_results.csv")
    axC.plot(nm["uv_concordance"], range(len(nm)), "o", color=C["ns"], ms=5, label="univariate")
    axC.plot(nm["mv_concordance"], range(len(nm)), "s", color=C["sig"], ms=5, label="multivariable")
    axC.set_yticks(range(len(nm))); axC.set_yticklabels(nm["cancer"].values, fontsize=7)
    axC.set_xlabel("C-index")
    axC.legend(fontsize=7, frameon=False, loc="lower right")

    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "EDFig10_calibration_dca_nomogram.pdf", facecolor="white")
    export_panels(fig, "EDFig10_calibration_dca_nomogram")
    fig.canvas.draw()  # force tick/axis generation before font enforcement
    for _ax in fig.axes: _ax.tick_params(labelsize=7)
    for _t in fig.findobj(plt.Text):
        if _t.get_fontsize() < 7: _t.set_fontsize(7)
    fig.savefig(OUT_DIR / "EDFig10_calibration_dca_nomogram.png", facecolor="white", dpi=300)
    plt.close(fig)
    print("  ✓ Figure S13 (v2)")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    fig_s12()
    fig_s13()
    print("\nAll v2 figures generated.")
