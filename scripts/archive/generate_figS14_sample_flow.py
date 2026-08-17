"""generate_figS14_sample_flow.py — sample-flow diagram per dataset (review-driven, 2026-08-16)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

flows = {
    "GDSC cell lines": [
        ("RNA expression", "1,018 profiled samples"),
        ("Mapped cell lines", "1,013 with expression + NetITH"),
        ("Drug screening", "286 drugs; 969 cell lines with IC50; median 900+ per drug"),
        ("Analysis", "1,013 lines, 286 drugs (per-drug n reported)"),
    ],
    "TCGA tumours": [
        ("RNA expression", "10,535 tumour samples (TOIL)"),
        ("NetITH computed", "11,069 samples (9,710 tumours + 744 normal)"),
        ("Survival annotation", "9,633 tumour samples with OS"),
        ("Meta-analysis", "26 cancer types, 3,073 events"),
    ],
    "GSE25066": [
        ("Profiled", "508 patients (Affymetrix HG-U133A)"),
        ("NetITH + pCR annotation", "306 patients"),
        ("pCR events", "57 pCR (18.6%)"),
    ],
    "IMvigor210": [
        ("RNA-seq", "348 patients"),
        ("Response annotation", "298 (68 CR/PR)"),
        ("Multivariable model", "205 complete cases"),
    ],
    "Single-cell compendium": [
        ("Raw", "355,941 cells / 167 patients / 9 cancer types"),
        ("Post-QC", "24,943 cells / 113 patients / 7 types"),
        ("+ GSE131907", "6,834 cells / 58 patients (lung)"),
        ("Total", "31,777 cells reported"),
    ],
}

fig, axes = plt.subplots(1, len(flows), figsize=(16, 4.5))
for ax, (title, stages) in zip(axes, flows.items()):
    ax.axis("off")
    ax.set_title(title, fontsize=8, fontweight="bold")
    y = 1.0
    for i, (label, n) in enumerate(stages):
        box = mpatches.FancyBboxPatch((0.02, y - 0.16), 0.96, 0.20,
                                      boxstyle="round,pad=0.01",
                                      facecolor="#E8F1F5", edgecolor="#4DBBD5", lw=0.8)
        ax.add_patch(box)
        ax.text(0.5, y - 0.06, f"{label}", ha="center", va="center", fontsize=6.2, fontweight="bold")
        ax.text(0.5, y - 0.155, f"{n}", ha="center", va="center", fontsize=5.6, color="#3C5488")
        if i < len(stages) - 1:
            ax.annotate("", xy=(0.5, y - 0.22), xytext=(0.5, y - 0.16),
                        arrowprops=dict(arrowstyle="->", color="gray", lw=0.8))
        y -= 0.24
    ax.set_xlim(0, 1); ax.set_ylim(0.05, 1.05)

import os
OUT = "results/figures/manuscript"
fig.savefig(f"{OUT}/FigS14_sample_flow.pdf", facecolor="white")
fig.savefig(f"{OUT}/FigS14_sample_flow.png", facecolor="white", dpi=300)
print("FigS14 written")
