"""
Download GSE76540 from GEO and build the expression matrix.

Run from the repo root: python scripts/01_download_data.py
Writes data/raw (the SOFT file) and data/processed (the matrix and metadata).
"""

import GEOparse
import pandas as pd
import os

DATA_DIR = "data/raw"
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs("data/processed", exist_ok=True)

# Downloads the series matrix + SOFT file into data/raw
# GEOparse caches it, so re-running won't re-download
gse = GEOparse.get_GEO(geo="GSE76540", destdir=DATA_DIR)

print("\n--- Dataset summary ---")
print(f"Title: {gse.metadata.get('title')}")
print(f"Summary: {gse.metadata.get('summary')}")
print(f"Number of samples (GSMs): {len(gse.gsms)}")

print("\n--- Sample names and titles ---")
for gsm_name, gsm in gse.gsms.items():
    print(f"{gsm_name}: {gsm.metadata.get('title')}")

# Pull out the expression table for each sample and stitch into one matrix
print("\n--- Building combined expression matrix ---")
expr_frames = {}
for gsm_name, gsm in gse.gsms.items():
    expr_frames[gsm_name] = gsm.table.set_index("ID_REF")["VALUE"]

expr_matrix = pd.DataFrame(expr_frames)
print(f"Combined matrix shape: {expr_matrix.shape}  (probes/genes x samples)")

# Save processed matrix for next steps
expr_matrix.to_csv("data/processed/GSE76540_expression_matrix.csv")
print("\nSaved to data/processed/GSE76540_expression_matrix.csv")

# Save sample metadata (you'll need this to label resistant vs parental)
meta_rows = []
for gsm_name, gsm in gse.gsms.items():
    meta_rows.append({
        "sample": gsm_name,
        "title": gsm.metadata.get("title", [""])[0],
        "characteristics": "; ".join(gsm.metadata.get("characteristics_ch1", []))
    })
meta_df = pd.DataFrame(meta_rows)
meta_df.to_csv("data/processed/GSE76540_sample_metadata.csv", index=False)
print("Saved metadata to data/processed/GSE76540_sample_metadata.csv")
print("\nOpen this CSV and manually confirm which samples are resistant vs parental.")