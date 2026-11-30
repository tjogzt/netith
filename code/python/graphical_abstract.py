#!/usr/bin/env python3
"""graphical_abstract.py — Cell Press graphical abstract for the NetITH paper.

Three-block schematic on a 16:9 canvas:
  left   : NetITH construction pipeline (CollecTRI prior -> weighted graph ->
           signed Laplacian -> spectrum -> spectral entropy)
  middle : the headline result — drug-association median rho per readout,
           raw vs lineage-adjusted (real numbers from SI-N25)
  right  : the four-test audit list with NetITH outcomes (Table 2)

Outputs: results/submission/graphical_abstract.png (300 dpi) and .pdf
Run    : /opt/anaconda3/bin/python code/python/graphical_abstract.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle
import numpy as np
from pathlib import Path

ROOT = Path("/Volumes/thinkplus/network/subject10")
OUT = ROOT / "results" / "submission"

# ---- palette (matches manuscript figures: steel blue + amber) ---------------
BLUE   = "#3b6ea5"
BLUE_L = "#dbe7f3"
AMBER  = "#d9943b"
AMBER_L= "#f5e3c8"
GREEN  = "#4e8a5a"
RED    = "#b0492f"
GREY   = "#555555"
INK    = "#222222"

fig = plt.figure(figsize=(16, 9), dpi=300)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 16); ax.set_ylim(0, 9); ax.axis("off")

def box(x, y, w, h, text, fc=BLUE_L, ec=BLUE, fs=15, weight="bold", tc=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.12",
                                fc=fc, ec=ec, lw=1.6))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center",
            fontsize=fs, fontweight=weight, color=tc)

def arrow(x1, y1, x2, y2, lw=2.4, color=GREY):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=22, lw=lw, color=color))

# ============================ LEFT: construction =============================
ax.text(2.55, 8.55, "The score", ha="center", fontsize=17, fontweight="bold", color=INK)

# mini network: 2 TFs (squares) -> 3 targets (circles), signed edges
tf_pos  = [(0.9, 7.6), (0.9, 6.7)]
tg_pos  = [(2.9, 7.9), (2.9, 7.2), (2.9, 6.5)]
edges   = [(0, 0, "+"), (0, 1, "+"), (1, 1, "−"), (1, 2, "+")]
for i, (x, y) in enumerate(tf_pos):
    ax.add_patch(Rectangle((x-0.28, y-0.28), 0.56, 0.56, fc=BLUE_L, ec=BLUE, lw=1.4))
    ax.text(x, y, "TF", ha="center", va="center", fontsize=9.5, fontweight="bold", color=BLUE)
for j, (x, y) in enumerate(tg_pos):
    ax.add_patch(Circle((x, y), 0.26, fc="white", ec=GREY, lw=1.3))
for i, j, sgn in edges:
    ax.add_patch(FancyArrowPatch(tf_pos[i], tg_pos[j], arrowstyle="-",
                                 lw=1.4, color=BLUE if sgn == "+" else RED,
                                 shrinkA=12, shrinkB=12))
    mx, my = (tf_pos[i][0]+tg_pos[j][0])/2, (tf_pos[i][1]+tg_pos[j][1])/2
    ax.text(mx + 0.05, my + 0.12, sgn, fontsize=11, fontweight="bold",
            color=BLUE if sgn == "+" else RED)
ax.text(1.9, 8.25, "CollecTRI prior\n(239 genes, ± edges)", ha="center",
        fontsize=10.5, color=GREY)

box(0.55, 5.35, 4.0, 0.78, "per-sample weighted graph\n$A = w\\cdot|z_{TF}|\\cdot|z_{target}|$", fs=12)
arrow(2.55, 6.45, 2.55, 6.2)
box(0.55, 4.35, 4.0, 0.62, "signed Laplacian  $L = D - A$", fs=13)
arrow(2.55, 5.33, 2.55, 5.0)

# eigenvalue spectrum icon
ev = np.array([0.45, 0.30, 0.18, 0.10, 0.06, 0.04, 0.02])
for k, h in enumerate(ev):
    ax.add_patch(Rectangle((1.15 + k*0.42, 2.9), 0.3, h*3.0, fc=BLUE_L, ec=BLUE, lw=1.0))
ax.plot([0.95, 4.35], [2.9, 2.9], color=GREY, lw=1.2)
ax.text(2.55, 2.62, "eigenvalue spectrum", ha="center", fontsize=10, color=GREY)
arrow(2.55, 4.33, 2.55, 4.1)

box(0.55, 1.35, 4.0, 0.9, "NetITH = $-\\sum\\tilde{\\lambda}_i\\log_2\\tilde{\\lambda}_i$\n(bits, clipped spectrum)",
    fc=AMBER_L, ec=AMBER, fs=13)
arrow(2.55, 2.5, 2.55, 2.28)

# ========================= MIDDLE: what it predicts ==========================
ax.text(8.35, 8.55, "The finding", ha="center", fontsize=17, fontweight="bold", color=INK)
ax.text(8.35, 8.05, "drug-response association recurs across panels\nbut sits largely between cell lineages",
        ha="center", fontsize=12.5, color=GREY)

rows = [   # label, raw, adjusted (None = not computed)
    ("GDSC   ln IC$_{50}$", 0.231, 0.051),
    ("GDSC   AUC",          0.019, -0.015),
    ("CTRPv2 ln IC$_{50}$", 0.194, 0.061),
    ("CTRPv2 AAC",          0.133, 0.043),
    ("CTRPv2 GR$_{AOC}$",   0.063, 0.026),
    ("PRISM  log$_2$ AUC",  0.002, None),
]
x0, wmax, y_top, rh, gap = 7.5, 2.6, 7.15, 0.42, 0.62
x_lab = 7.05
ax.plot([x0, x0 + wmax], [y_top - rh, y_top - rh], color=GREY, lw=1.4)
ax.text(x0 - 0.1, y_top + 0.28, "median Spearman $\\rho$ (286–1,482 drugs)", fontsize=11, color=GREY, ha="left")
for k, (lab, raw, adj) in enumerate(rows):
    y = y_top - (k + 1) * gap
    ax.text(x_lab, y + rh/2, lab, ha="right", va="center", fontsize=12.5, family="monospace", color=INK)
    ax.add_patch(Rectangle((x0, y), raw * wmax / 0.24, rh, fc=BLUE, ec="none"))
    if adj is not None:
        ax.add_patch(Rectangle((x0, y), max(adj, 0) * wmax / 0.24, rh, fc=AMBER, ec="none", alpha=0.95))
        ax.text(x0 + 0.06, y + rh/2, f"{adj:.2f}" if adj >= 0 else f"$-${abs(adj):.2f}",
                va="center", fontsize=9.5, color="white", fontweight="bold")
    ax.text(x0 + raw * wmax / 0.24 + 0.08, y + rh/2, f"{raw:.2f}" if raw >= 0.1 else f"{raw:.3f}",
            va="center", fontsize=11, color=INK)
    if adj is None:
        ax.text(x0 + raw * wmax / 0.24 + 0.68, y + rh/2, "(not computed)",
                va="center", fontsize=9.5, color=GREY, style="italic")
# legend
ax.add_patch(Rectangle((x0, 1.55), 0.45, 0.32, fc=BLUE))
ax.text(x0 + 0.58, 1.71, "raw", fontsize=11.5, va="center")
ax.add_patch(Rectangle((x0 + 1.75, 1.55), 0.45, 0.32, fc=AMBER))
ax.text(x0 + 2.33, 1.71, "after lineage adjustment", fontsize=11.5, va="center")
ax.text(8.35, 1.0, "orthogonality checks: doubling time $\\rho$=0.05, purity $|\\rho|\\leq$0.09\n"
                   "survival meta-analysis null (HR 0.95, p=0.12)",
        ha="center", fontsize=11.5, color=GREY)

# ========================== RIGHT: the audit list ============================
ax.text(13.2, 8.55, "The product", ha="center", fontsize=17, fontweight="bold", color=INK)
ax.text(13.2, 8.05, "a four-test audit list for\nnetwork-state descriptors", ha="center",
        fontsize=12.5, color=GREY)

tests = [
    ("1", "topology+sign vs null",  "PASS",        "0.232 vs null 0.140",  GREEN),
    ("2", "scalar baseline (MAD)",  "not superior","0.232 vs 0.274",       AMBER),
    ("3", "confounding (purity)",   "PASS",        "|ρ| ≤ 0.09",           GREEN),
    ("4", "external-system transfer","FAIL",       "pCR OR 0.86, p=0.29",  RED),
]
ty = 6.85
for n, name, verdict, num, col in tests:
    ax.add_patch(FancyBboxPatch((10.75, ty - 0.3), 4.95, 1.18,
                                boxstyle="round,pad=0.05,rounding_size=0.12",
                                fc="white", ec=col, lw=1.8))
    ax.add_patch(Circle((11.18, ty + 0.29), 0.3, fc=col, ec="none"))
    ax.text(11.18, ty + 0.29, n, ha="center", va="center", fontsize=13, fontweight="bold", color="white")
    ax.text(11.65, ty + 0.52, name, fontsize=12.5, fontweight="bold", color=INK, va="center")
    ax.text(11.65, ty + 0.02, num, fontsize=11, color=GREY, va="center")
    ax.text(15.55, ty + 0.29, verdict, fontsize=11.5, fontweight="bold", color=col, ha="right", va="center")
    ty -= 1.42

ax.add_patch(FancyBboxPatch((10.75, 0.9), 4.95, 1.15,
                            boxstyle="round,pad=0.05,rounding_size=0.12",
                            fc=BLUE_L, ec=BLUE, lw=1.6))
ax.text(13.2, 1.47, "run the audit on any proposed score\nbefore claiming transfer",
        ha="center", va="center", fontsize=12.5, fontweight="bold", color=BLUE)

# separator lines
ax.plot([5.35, 5.35], [0.6, 8.3], color="#dddddd", lw=1.2)
ax.plot([10.6, 10.6], [0.6, 8.3], color="#dddddd", lw=1.2)

fig.savefig(OUT / "graphical_abstract.png", dpi=300, facecolor="white")
fig.savefig(OUT / "graphical_abstract.pdf", facecolor="white")
print("wrote", OUT / "graphical_abstract.png", "and .pdf")
