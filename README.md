# Is GSE76540's "MCF-7/ADR" actually MCF-7?

GSE76540 is deposited in GEO as "Expression data from MCF-7 and MCF-7/ADR
cells", with sample metadata reading `disease state: Breast cancer; cell line:
MCF-7/ADR`. It has been used in published work as breast cancer
doxorubicin-resistance data on that basis.

This analysis finds the resistant samples are consistent with the ovarian line
OVCAR-8 rather than with MCF-7, which means the differential expression between
the two groups is substantially a difference of lineage rather than of drug
resistance.

## Why the label is ambiguous

"MCF-7/ADR" refers to two different things in the literature:

1. Lines independently re-derived from genuine MCF-7 by long-term doxorubicin
   exposure. These are breast.
2. The original Batist (1986) line, re-designated NCI/ADR-RES in 1998 after DNA
   fingerprinting showed it derives from the ovarian line OVCAR-8. This one is
   an ICLAC-registered misidentified line.

- Liscovitch & Ravid (2007), *Cancer Lett* 245:350-2. [PMID 16504380](https://pubmed.ncbi.nlm.nih.gov/16504380/)
- [NCI DTP statement on NCI/ADR-RES](https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm)
- [Cellosaurus CVCL_1452](https://www.cellosaurus.org/CVCL_1452)

A GEO label cannot distinguish the two. Expression data can.

## Test 1: lineage markers

A doxorubicin-resistant subline of MCF-7 should still be MCF-7. It should keep
the luminal breast programme. Drug selection changes efflux and damage-response
genes, not cell identity.

![Lineage markers](results/figures/fig_lineage_markers.png)

| Gene | MCF-7 | "MCF-7/ADR" | log2 change | Marker for |
|---|---|---|---|---|
| KRT19 | 14.94 | 2.76 | -12.18 | epithelial |
| CDH1 | 14.58 | 5.10 | -9.48 | epithelial |
| TFF1 | 14.83 | 5.53 | -9.30 | ER target, very high in MCF-7 |
| ESR1 | 12.96 | 6.85 | -6.11 | luminal breast, defining for MCF-7 |
| FOXA1 | 11.50 | 6.66 | -4.84 | luminal breast |
| GATA3 | 14.79 | 11.35 | -3.44 | luminal breast |
| PGR | 10.68 | 7.49 | -3.19 | ER target |
| PAX8 | 8.68 | 10.91 | +2.22 | Mullerian / ovarian |
| VIM | 8.84 | 14.42 | +5.57 | mesenchymal |
| WT1 | 2.53 | 9.89 | +7.36 | ovarian serous |
| ABCB1 | 5.14 | 14.22 | +9.08 | drug efflux |

The ABCB1 increase is real and is what a resistance study would look for. The
problem is everything above it. Losing ESR1, FOXA1, GATA3, TFF1, KRT19 and CDH1
together, while gaining WT1 and PAX8, is a change of cell identity, not a change
of drug sensitivity.

## Test 2: the NCI-60 as a reference panel

The NCI-60 panel conveniently contains BR:MCF7, OV:NCI/ADR-RES and OV:OVCAR-8 on
one platform. That allows a direct question: of all 59 non-MCF7 lines in the
panel, which one's difference from MCF7 best matches the GSE76540
resistant-minus-parent change?

![NCI-60 reference](results/figures/fig_nci60_reference.png)

| Rank | NCI-60 line | Pearson r | Spearman |
|---|---|---|---|
| 1 | OV:NCI/ADR-RES | 0.535 | 0.556 |
| 2 | OV:OVCAR-8 | 0.526 | 0.535 |
| 3 | RE:SN12C | 0.384 | 0.376 |
| 4 | LC:HOP-62 | 0.353 | 0.352 |
| 5 | BR:MDA-MB-231 | 0.352 | 0.348 |

Computed over 18,549 shared genes. The two OVCAR-8-lineage lines rank first and
second, ahead of third place by 0.142.

The control that makes this interpretable is OVCAR-8 itself. OVCAR-8 is
drug-naive. It has never been selected for doxorubicin resistance. If the
similarity between GSE76540's resistant samples and NCI/ADR-RES were about
resistance, OVCAR-8 should not be sitting next to it at the top of the ranking.
It is there because what these samples share with NCI/ADR-RES is lineage.

## Conclusion

The GSE76540 "MCF-7/ADR" samples are consistent with the OVCAR-8 lineage rather
than with MCF-7. Differential expression between the two sample groups
therefore reflects a comparison between a breast line and an ovarian line, with
a genuine ABCB1-driven resistance phenotype layered on top. Gene lists derived
from that comparison and interpreted as breast cancer resistance mechanisms
should be treated with caution.

Expression correlation is strong evidence but it is not DNA fingerprinting. The
defensible claim is that these samples are consistent with the OVCAR-8 lineage,
not that their provenance has been proven. STR profiling would settle it.

## What this does not say

- It does not say every dataset labelled MCF-7/ADR is misidentified. Lines
  genuinely re-derived from MCF-7 exist.
- It does not say the ABCB1 phenotype is fake. The resistant samples clearly
  overexpress ABCB1.
- It does not say the original submitters did anything wrong. The line was
  distributed under the MCF-7/ADR name for over a decade before the
  re-designation, and the re-designation is still not universally applied.

## Running it

```bash
pip install -r requirements.txt

python scripts/01_download_data.py        # GSE76540 from GEO

# NCI-60 reference panel (R, once):
#   options(timeout = 3600)
#   BiocManager::install(c("rcellminer", "rcellminerData"))
#   setwd("<repo root>"); source("scripts/02_export_nci60_reference.R", echo = TRUE)

python scripts/03_lineage_check.py        # both tests
python scripts/04_figures.py              # figures
Rscript scripts/05_limma_differential_expression.R   # DE, see caveat below
```

Run from the repo root. Downloaded and exported data is gitignored.

## Repo structure

```
scripts/01_download_data.py                 GSE76540 from GEO via GEOparse
scripts/02_export_nci60_reference.R         NCI-60 expression via rcellminer
scripts/03_lineage_check.py                 marker test + reference panel test
scripts/04_figures.py                       regenerates both figures
scripts/05_limma_differential_expression.R  DE between the two sample groups
results/tables/lineage_markers.csv          marker values
results/tables/nci60_lineage_correlation.csv  all 59 lines ranked
results/figures/                            figures
```

The limma script is kept because the differential expression is informative in
light of the above. Taken at face value it reads as a resistance signature. Read
alongside the lineage tests, much of it is the difference between two cell
lineages.

## Related

The same cell line turned up independently in
[doxorubicin-response-prediction](https://github.com/cherrypi984/doxorubicin-response-prediction),
where NCI/ADR-RES was the single most influential point behind an apparent
ABCB1-doxorubicin association across the NCI-60. Removing it collapsed that
result.
