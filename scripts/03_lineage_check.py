"""
Is GSE76540's "MCF-7/ADR" actually MCF-7?

GSE76540 is deposited in GEO as "Expression data from MCF-7 and MCF-7/ADR
cells", with sample metadata reading "disease state: Breast cancer; cell line:
MCF-7/ADR". Several published analyses have used it as breast cancer
doxorubicin-resistance data on that basis.

The name is ambiguous. "MCF-7/ADR" refers in the literature both to lines
independently re-derived from genuine MCF-7 by long-term doxorubicin exposure,
and to the original Batist (1986) line, which was re-designated NCI/ADR-RES
after DNA fingerprinting showed it derives from the ovarian line OVCAR-8.
  Liscovitch & Ravid (2007) Cancer Lett 245:350-2   PMID 16504380
  Cellosaurus CVCL_1452 (ICLAC register of misidentified lines)

Two tests, neither requiring anything beyond public data:

  TEST 1  Lineage markers. A doxorubicin-resistant subline of MCF-7 should keep
          the luminal breast programme (ESR1, FOXA1, GATA3, TFF1, KRT19, CDH1).
          An ovarian line would not, and would instead carry Mullerian markers
          (PAX8, WT1).

  TEST 2  Reference panel. Correlate the GSE76540 resistant-minus-parent change
          against (line minus BR:MCF7) for all 59 other NCI-60 lines. If the
          "resistant" samples are really an OVCAR-8 derivative, OV:NCI/ADR-RES
          and OV:OVCAR-8 should top that ranking.

          The control that makes this interpretable: OVCAR-8 is drug-naive. If
          it ranks alongside NCI/ADR-RES, the shared signal is lineage, not
          drug resistance.

Usage: python scripts/03_lineage_check.py
"""

import gzip
import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

SOFT = "data/raw/GSE76540_family.soft.gz"
EXPR = "data/processed/GSE76540_expression_matrix.csv"
NCI60 = "data/processed/nci60_expression.csv"
PARENT = ["GSM2027638", "GSM2027639", "GSM2027640"]   # MCF-7
RESIST = ["GSM2027641", "GSM2027642", "GSM2027643"]   # "MCF-7/ADR"
REF = "BR:MCF7"

MARKERS = [
    ("ESR1",  "luminal breast, defining for MCF-7"),
    ("FOXA1", "luminal breast"),
    ("GATA3", "luminal breast"),
    ("TFF1",  "ER target, very high in MCF-7"),
    ("PGR",   "ER target"),
    ("KRT19", "epithelial"),
    ("CDH1",  "epithelial"),
    ("PAX8",  "Mullerian / ovarian"),
    ("WT1",   "ovarian serous"),
    ("VIM",   "mesenchymal"),
    ("ABCB1", "efflux pump, expected to rise with resistance"),
]

def probe_to_gene(soft_path):
    """Pull the ID -> Gene Symbol table out of the GEO SOFT platform section."""
    rows, header, in_table = [], None, False
    with gzip.open(soft_path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table, header = True, None
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                parts = line.rstrip("\n").split("\t")
                if header is None:
                    header = parts
                else:
                    rows.append(parts)
    tab = pd.DataFrame(rows, columns=header)
    col = next(c for c in tab.columns if c.strip().lower() == "gene symbol")
    out = tab[["ID", col]].rename(columns={col: "gene"}).dropna()
    out["gene"] = out["gene"].astype(str).str.split(" /// ").str[0]
    return out[out["gene"].ne("") & out["gene"].ne("nan")]

# ---------- load and collapse to gene level ----------
expr = pd.read_csv(EXPR, index_col=0)
expr = expr[~expr.index.astype(str).str.startswith("AFFX")]
expr = np.log2(expr.clip(lower=1))
mapping = probe_to_gene(SOFT).set_index("ID")["gene"]
expr["gene"] = mapping.reindex(expr.index).values
genes = expr.dropna(subset=["gene"]).groupby("gene").max()
print(f"GSE76540: {genes.shape[0]} genes x {genes.shape[1]} samples")

parent_mean = genes[PARENT].mean(axis=1)
resist_mean = genes[RESIST].mean(axis=1)
delta = resist_mean - parent_mean

# ---------- TEST 1 ----------
print("\nTEST 1: lineage markers (log2 intensity)")
print(f"{'gene':<8}{'MCF-7':>9}{'MCF-7/ADR':>12}{'change':>9}   note")
rows = []
for g, note in MARKERS:
    if g in genes.index:
        a, b = parent_mean[g], resist_mean[g]
        print(f"{g:<8}{a:>9.2f}{b:>12.2f}{b - a:>9.2f}   {note}")
        rows.append(dict(gene=g, mcf7=a, mcf7_adr=b, change=b - a, note=note))
pd.DataFrame(rows).to_csv("results/tables/lineage_markers.csv", index=False)

# ---------- TEST 2 ----------
if not os.path.exists(NCI60):
    print(f"\n{NCI60} not found. Run scripts/02_export_nci60_reference.R first.")
    raise SystemExit(0)

nci = pd.read_csv(NCI60, index_col=0)
shared = delta.index.intersection(nci.index)
d_geo = delta.loc[shared]
nci = nci.loc[shared]
print(f"\nTEST 2: {len(shared)} genes shared with the NCI-60 panel")

scores = []
for line in nci.columns:
    if line == REF:
        continue
    d_nci = nci[line] - nci[REF]
    scores.append(dict(line=line,
                       pearson=pearsonr(d_geo, d_nci)[0],
                       spearman=spearmanr(d_geo, d_nci)[0]))
scores = pd.DataFrame(scores).sort_values("pearson", ascending=False)
scores.to_csv("results/tables/nci60_lineage_correlation.csv", index=False)

print(f"\nHow well does 'NCI-60 line minus {REF}' explain the GSE76540")
print("resistant-minus-parent change? Top 10 of 59 lines:\n")
print(f"{'rank':<6}{'NCI-60 line':<20}{'Pearson':>9}{'Spearman':>10}")
for i, (_, r) in enumerate(scores.head(10).iterrows(), 1):
    mark = "  <-- OVCAR-8 lineage" if r["line"] in ("OV:NCI/ADR-RES", "OV:OVCAR-8") else ""
    print(f"{i:<6}{r['line']:<20}{r['pearson']:>9.3f}{r['spearman']:>10.3f}{mark}")

top2 = set(scores.head(2)["line"])
if top2 == {"OV:NCI/ADR-RES", "OV:OVCAR-8"}:
    gap = scores.iloc[1]["pearson"] - scores.iloc[2]["pearson"]
    print(f"\nBoth OVCAR-8-lineage lines rank first and second, ahead of third "
          f"place by {gap:.3f}.")
    print("OVCAR-8 is drug-naive, so this similarity is lineage, not resistance.")
    print("The GSE76540 'MCF-7/ADR' samples are consistent with the OVCAR-8")
    print("lineage rather than with MCF-7.")
