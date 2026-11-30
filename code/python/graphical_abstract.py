#!/usr/bin/env python3
"""graphical_abstract.py — Cell Press graphical abstract for the NetITH paper.

Strict three-column grid (equal width, equal gutters, one content band):
  left   : NetITH construction pipeline (CollecTRI prior -> weighted graph ->
           signed Laplacian -> spectrum -> spectral entropy)
  middle : the headline result — drug-association median rho per readout,
           raw vs lineage-adjusted (real numbers from SI-N25)
  right  : the four-test audit list with NetITH outcomes (Table 2)

All elements are centred on their column axis; every font is >= 10 pt at the
final figure size (16 x 9 in @ 300 dpi).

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

# ---- palette -----------------------------------------------------------------
BLUE, BLUE_L = "#3b6ea5", "#dbe7f3"
AMBER, AMBER_L = "#d9943b", "#f5e3c8"
GREEN, RED, GREY, INK = "#4e8a5a", "#b0492f", "#555555", "#222222"

# ---- strict grid ---------------------------------------------------------------
W, H = 16.0, 9.0
MARGIN, GUTTER = 0.45, 0.45
COL_W = (W - 2 * MARGIN - 2 * GUTTER) / 3.0          # 4.733
COLX = [MARGIN + i * (COL_W + GUTTER) for i in range(3)]   # left edges
COLC = [x + COL_W / 2 for x in COLX]                        # column centres
SEP = [MARGIN + COL_W + GUTTER / 2, MARGIN + 2 * COL_W + 1.5 * GUTTER]
TITLE_Y, SUB_Y = 8.55, 8.08                                # same for all columns
TOP, BOT = 7.62, 0.95                                      # shared content band

fig = plt.figure(figsize=(W, H), dpi=300)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

def box(x, y, w, h, text, fc=BLUE_L, ec=BLUE, fs=13, weight="bold", tc=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.12",
                                fc=fc, ec=ec, lw=1.6))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, fontweight=weight, color=tc)

def arrow(cx, y1, y2, lw=2.4, color=GREY):
    ax.add_patch(FancyArrowPatch((cx, y1), (cx, y2), arrowstyle="-|>",
                                 mutation_scale=20, lw=lw, color=color))

for s in SEP:                       # column separators, same height as band
    ax.plot([s, s], [BOT - 0.25, TITLE_Y - 0.25], color="#dddddd", lw=1.2)

# ============================ COLUMN 1: construction =========================
cx = COLC[0]
ax.text(cx, TITLE_Y, "The score", ha="center", fontsize=22, fontweight="bold", color=INK)
ax.text(cx, SUB_Y, "spectral entropy of a sample-specific\nTF\u2013target network",
        ha="center", fontsize=14, color=GREY)

# network icon, centred on cx: TFs (squares) left, targets (circles) right
tf_x, tg_x = cx - 0.95, cx + 0.95
tf_pos = [(tf_x, 6.95), (tf_x, 6.35)]
tg_pos = [(tg_x, 7.1), (tg_x, 6.62), (tg_x, 6.15)]
for x, y in tf_pos:
    ax.add_patch(Rectangle((x - 0.26, y - 0.26), 0.52, 0.52, fc=BLUE_L, ec=BLUE, lw=1.4))
    ax.text(x, y, "TF", ha="center", va="center", fontsize=13, fontweight="bold", color=BLUE)
for x, y in tg_pos:
    ax.add_patch(Circle((x, y), 0.24, fc="white", ec=GREY, lw=1.3))
for i, j, sgn in [(0, 0, "+"), (0, 1, "+"), (1, 1, "\u2212"), (1, 2, "+")]:
    ax.add_patch(FancyArrowPatch(tf_pos[i], tg_pos[j], arrowstyle="-", lw=1.4,
                                 color=BLUE if sgn == "+" else RED, shrinkA=11, shrinkB=11))
    mx, my = (tf_pos[i][0] + tg_pos[j][0]) / 2, (tf_pos[i][1] + tg_pos[j][1]) / 2
    ax.text(mx + 0.04, my + 0.1, sgn, fontsize=15, fontweight="bold",
            color=BLUE if sgn == "+" else RED)
ax.text(cx, 7.6, "CollecTRI prior (239 genes, \u00b1 edges)", ha="center",
        va="top", fontsize=13.5, color=GREY)

BW = COL_W - 0.3                       # all column-1 boxes share this width
bx = cx - BW / 2                       # boxes centred on cx
arrow(cx, 5.85, 5.68)
y = 4.95
box(bx, y, BW, 0.72, "per-sample weighted graph\n$A = w\\cdot|z_{TF}|\\cdot|z_{target}|$", fs=15.5)
arrow(cx, y, y - 0.28)
y = 4.05
box(bx, y, BW, 0.62, "signed Laplacian  $L = D - A$", fs=15.5)
arrow(cx, y, y - 0.25)

# eigenvalue spectrum, centred on cx, baseline 2.95
ev = np.array([0.45, 0.30, 0.18, 0.10, 0.06, 0.04, 0.02])
sw, sb, bh = 3.6, 2.9, 0.9             # spectrum width, baseline, max bar height
for k, h in enumerate(ev):
    ax.add_patch(Rectangle((cx - sw / 2 + 0.08 + k * (sw - 0.16) / 6 - 0.15, sb),
                           0.3, h * bh / 0.45, fc=BLUE_L, ec=BLUE, lw=1.0))
ax.plot([cx - sw / 2, cx + sw / 2], [sb, sb], color=GREY, lw=1.2)
ax.text(cx, sb - 0.35, "eigenvalue spectrum", ha="center", fontsize=13.5, color=GREY)

arrow(cx, sb - 0.5, 2.32)
box(bx, 1.1, BW, 1.15, "NetITH = $-\\sum\\tilde{\\lambda}_i\\log_2\\tilde{\\lambda}_i$\n(bits, clipped spectrum)",
    fc=AMBER_L, ec=AMBER, fs=15.5)

# ========================= COLUMN 2: the finding =============================
cx = COLC[1]
ax.text(cx, TITLE_Y, "The finding", ha="center", fontsize=22, fontweight="bold", color=INK)
ax.text(cx, SUB_Y, "drug-response association recurs across panels\nbut sits largely between cell lineages",
        ha="center", fontsize=14, color=GREY)

rows = [   # panel, readout, raw, adjusted (None = not computed)
    ("GDSC",   "$\\ln\\,IC_{50}$", 0.231, 0.051),
    ("GDSC",   "AUC",              0.019, -0.015),
    ("CTRPv2", "$\\ln\\,IC_{50}$", 0.194, 0.061),
    ("CTRPv2", "AAC",              0.133, 0.043),
    ("CTRPv2", "$GR_{AOC}$",       0.063, 0.026),
    ("PRISM",  "$\\log_2$ AUC",    0.002, None),
]
lab_x = COLX[1] + 1.55                 # row labels right-aligned here
x0 = lab_x + 0.18                      # bars start
bar_w = 2.42 / 0.24                    # units per rho unit
y_top, rh, gap = 7.3, 0.44, 0.72
ax.plot([x0, x0 + 2.42], [y_top + 0.02, y_top + 0.02], color=GREY, lw=1.4)
ax.text(cx, y_top + 0.34, "median Spearman $\\rho$ (286\u20131,482 drugs)",
        fontsize=14, color=GREY, ha="center")
for k, (panel, readout, raw, adj) in enumerate(rows):
    yy = y_top - (k + 1) * gap
    ymid = yy + rh / 2
    ax.text(lab_x, ymid + 0.15, panel, ha="right", va="center",
            fontsize=15.5, fontweight="bold", color=INK)
    ax.text(lab_x, ymid - 0.14, readout, ha="right", va="center",
            fontsize=14, color=GREY)
    ax.add_patch(Rectangle((x0, yy), raw * bar_w, rh, fc=BLUE, ec="none"))
    if adj is not None:
        ax.add_patch(Rectangle((x0, yy), max(adj, 0) * bar_w, rh, fc=AMBER, ec="none", alpha=0.95))
        if adj > 0:
            ax.text(x0 + 0.06, ymid, f"{adj:.2f}", va="center",
                    fontsize=13, color="white", fontweight="bold")
    ax.text(x0 + raw * bar_w + 0.08, ymid, f"{raw:.2f}" if raw >= 0.1 else f"{raw:.3f}",
            va="center", fontsize=14, color=INK)
    if adj is not None and adj <= 0:
        ax.text(x0 + raw * bar_w + 0.68, ymid, f"$-${abs(adj):.3f}", va="center",
                fontsize=13, color=AMBER, fontweight="bold")
    if adj is None:
        ax.text(x0 + raw * bar_w + 0.78, ymid, "(not computed)",
                va="center", fontsize=13, color=GREY, style="italic")

# legend, centred on cx
lx = cx - 2.15
ax.add_patch(Rectangle((lx, BOT + 1.15), 0.42, 0.3, fc=BLUE))
ax.text(lx + 0.55, BOT + 1.3, "raw", fontsize=14.5, va="center")
ax.add_patch(Rectangle((lx + 1.55, BOT + 1.15), 0.42, 0.3, fc=AMBER))
ax.text(lx + 2.1, BOT + 1.3, "after lineage adjustment", fontsize=14.5, va="center")
ax.text(cx, BOT + 0.55, "orthogonality checks:\ndoubling time $\\rho$=0.05; purity $|\\rho|\\leq$0.09\n"
                        "survival meta-analysis null (HR 0.95, p=0.12)",
        ha="center", va="center", fontsize=14, color=GREY, linespacing=1.5)

# ========================= COLUMN 3: the product =============================
cx = COLC[2]
ax.text(cx, TITLE_Y, "The product", ha="center", fontsize=22, fontweight="bold", color=INK)
ax.text(cx, SUB_Y, "a four-test audit list for\nnetwork-state descriptors",
        ha="center", fontsize=14, color=GREY)

tests = [
    ("1", "topology+sign vs null",   "PASS",         "0.232 vs null 0.140", GREEN),
    ("2", "scalar baseline (MAD)",   "not superior", "0.232 vs 0.274",      AMBER),
    ("3", "confounding (purity)",    "PASS",         "|\u03c1| \u2264 0.09", GREEN),
    ("4", "external-system transfer","FAIL",         "pCR OR 0.86, p=0.29", RED),
]
tw = COL_W - 0.3
tx = cx - tw / 2
th, tgap = 1.05, 0.22                  # box height, gap between boxes
ty = TOP - 0.35
for n, name, verdict, num, col in tests:
    ax.add_patch(FancyBboxPatch((tx, ty - th), tw, th,
                                boxstyle="round,pad=0.05,rounding_size=0.12",
                                fc="white", ec=col, lw=1.8))
    ax.add_patch(Circle((tx + 0.45, ty - th / 2), 0.3, fc=col, ec="none"))
    ax.text(tx + 0.45, ty - th / 2, n, ha="center", va="center",
            fontsize=17, fontweight="bold", color="white")
    ax.text(tx + 0.95, ty - 0.33, name, fontsize=15.5, fontweight="bold", color=INK, va="center")
    ax.text(tx + 0.95, ty - 0.74, num, fontsize=14, color=GREY, va="center")
    ax.text(tx + tw - 0.18, ty - 0.74, verdict, fontsize=14.5, fontweight="bold",
            color=col, ha="right", va="center")
    ty -= th + tgap

box(tx, BOT, tw, 1.0, "run the audit on any proposed score\nbefore claiming transfer",
    fc=BLUE_L, ec=BLUE, fs=15.5)

fig.savefig(OUT / "graphical_abstract.png", dpi=300, facecolor="white")
fig.savefig(OUT / "graphical_abstract.pdf", facecolor="white")
print("wrote", OUT / "graphical_abstract.png", "and .pdf")
