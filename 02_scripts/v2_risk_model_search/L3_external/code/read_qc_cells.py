"""Read Weng2023 MOESM8 QC-cell spreadsheet -> per-plate cell-barcode whitelist."""
import pandas as pd

XLSX = "/mnt/data/scATCA/01_data/raw/GSE194401/supp/Weng2023_MOESM8_qc_cells.xlsx"
OUT = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L3_external/results/qc_cells_per_plate.tsv"

xl = pd.ExcelFile(XLSX)
print("sheets:", xl.sheet_names)
for sn in xl.sheet_names[:3]:
    df = xl.parse(sn, nrows=5)
    print("=== sheet", sn, df.shape)
    print(df.head().to_string())
