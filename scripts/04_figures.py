"""
Figures for the GSE76540 lineage check.
Run after scripts/03_lineage_check.py. Writes into results/figures/.
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 10, "text.color": TEXT,
    "axes.labelcolor": TEXT, "axes.edgecolor": GRID, "axes.linewidth": 1,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
})
OUT = "results/figures"

CLASS = {"ESR1": "breast", "FOXA1": "breast", "GATA3": "breast", "TFF1": "breast",
         "PGR": "breast", "KRT19": "breast", "CDH1": "breast",
         "PAX8": "ovarian", "WT1": "ovarian", "VIM": "ovarian",
         "ABCB1": "efflux"}
LABEL = {"breast": "luminal breast / epithelial", "ovarian": "ovarian / mesenchymal",
         "efflux": "drug efflux"}
COLOR = {"breast": BLUE, "ovarian": ORANGE, "efflux": AQUA}

# ---------- Figure 1: lineage markers ----------
mk = pd.read_csv("results/tables/lineage_markers.csv")
mk["class"] = mk["gene"].map(CLASS).fillna("efflux")
mk = mk.sort_values("change")
fig, ax = plt.subplots(figsize=(7.4, 4.6))
seen = set()
for _, r in mk.iterrows():
    c = r["class"]
    ax.barh(r["gene"], r["change"], color=COLOR[c], height=0.62,
            label=LABEL[c] if c not in seen else None)
    seen.add(c)
    off = 0.4 if r["change"] >= 0 else -0.4
    ax.text(r["change"] + off, r["gene"], f"{r['change']:+.1f}",
            va="center", ha="left" if r["change"] >= 0 else "right",
            fontsize=8.5, color=TEXT)
ax.axvline(0, color=MUTED, lw=1)
ax.set_xlabel("log2 change, GSE76540 \"MCF-7/ADR\" minus MCF-7")
ax.set_title("The resistant samples lose the entire luminal breast programme\n"
             "and gain ovarian markers",
             fontsize=11, loc="left", pad=12)
ax.legend(frameon=False, fontsize=8.5, loc="lower right")
ax.set_xlim(mk["change"].min() - 2.5, mk["change"].max() + 2.5)
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
fig.savefig(f"{OUT}/fig_lineage_markers.png"); plt.close(fig)

# ---------- Figure 2: NCI-60 reference panel ----------
sc = pd.read_csv("results/tables/nci60_lineage_correlation.csv").head(12)
sc = sc.iloc[::-1]
is_ov = sc["line"].isin(["OV:NCI/ADR-RES", "OV:OVCAR-8"])
fig, ax = plt.subplots(figsize=(7.4, 4.8))
ax.barh(sc["line"], sc["pearson"],
        color=[ORANGE if o else BLUE for o in is_ov], height=0.62)
for _, r in sc.iterrows():
    ax.text(r["pearson"] + 0.008, r["line"], f"{r['pearson']:.3f}",
            va="center", fontsize=8.5, color=TEXT)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=ORANGE, label="OVCAR-8 lineage"),
                   Patch(color=BLUE, label="all other NCI-60 lines")],
          frameon=False, fontsize=8.5, loc="lower right")
ax.set_xlabel("Pearson r between (NCI-60 line minus BR:MCF7)\n"
              "and (GSE76540 resistant minus parent)")
ax.set_title("Of 59 NCI-60 lines, the two that best explain the GSE76540 shift\n"
             "are NCI/ADR-RES and its drug-naive parent OVCAR-8",
             fontsize=11, loc="left", pad=12)
ax.set_xlim(0, sc["pearson"].max() * 1.15)
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
fig.savefig(f"{OUT}/fig_nci60_reference.png"); plt.close(fig)

print(f"wrote {OUT}/fig_lineage_markers.png")
print(f"wrote {OUT}/fig_nci60_reference.png")
