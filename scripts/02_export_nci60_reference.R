# Export the NCI-60 expression matrix, used as a lineage reference panel.
# Run from the repo root: source("scripts/02_export_nci60_reference.R", echo = TRUE)
#
# In R, once:
#   options(timeout = 3600)
#   BiocManager::install(c("rcellminer", "rcellminerData"))
#
# The point of this file: the NCI-60 contains BR:MCF7, OV:OVCAR-8 and
# OV:NCI/ADR-RES. NCI/ADR-RES is the line historically distributed as
# MCF-7/ADR, and OVCAR-8 is its true parent. Having all three on one platform
# lets us ask which of them the GSE76540 "MCF-7/ADR" samples actually resemble.

library(rcellminer)
library(rcellminerData)

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

molData <- getMolDataMatrices()
expr <- molData[["exp"]]
rownames(expr) <- sub("^exp", "", rownames(expr))
cat("NCI-60 expression:", dim(expr), "\n")

for (line in c("BR:MCF7", "OV:OVCAR-8", "OV:NCI/ADR-RES")) {
  cat(line, "present:", line %in% colnames(expr), "\n")
}

write.csv(expr, "data/processed/nci60_expression.csv")
cat("Wrote data/processed/nci60_expression.csv\n")
