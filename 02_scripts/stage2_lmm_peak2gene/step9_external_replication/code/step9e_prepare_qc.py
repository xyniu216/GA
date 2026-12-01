#!/usr/bin/env python3
"""Prepare per-donor QC cell barcode sets from Weng2023 MOESM8 (QC-passing cells).
QC cell ids look like '<donor>_<batch>TA:Z:<seq>'; we keep the set of 'TA:Z:<seq>'
barcode strings per donor. Donors HT8/T2D5 are not part of the GSE194401 scATAC
series and are skipped. T2D2 is absent from the QC sheet (flagged in metadata).
"""
import zipfile, re, os, collections, csv, sys

XL = "/mnt/data/scATCA/01_data/raw/GSE194401/supp/Weng2023_MOESM8_qc_cells.xlsx"
OUTDIR = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/donor_level"
SCATA_DONORS = {"HT1","HT2","HT3","HT4","HT5","HT6","HT7","T2D1","T2D2","T2D3","T2D4"}

z = zipfile.ZipFile(XL)
ss = z.read("xl/sharedStrings.xml").decode()
strings = re.findall(r"<t[^>]*>(.*?)</t>", ss, re.S)
sheet = z.read("xl/worksheets/sheet1.xml").decode()
rows = re.findall(r"<row[^>]*>(.*?)</row>", sheet, re.S)
cellpat = re.compile(r'<c r="[A-Z]+\d+"([^>]*)>(?:<v>([^<]*)</v>)?')

donor_bc = collections.defaultdict(set)
donor_n = collections.Counter()
for r in rows[1:]:
    vals = []
    for attrs, v in cellpat.findall(r):
        if not v:
            vals.append(""); continue
        vals.append(strings[int(v)] if 't="s"' in attrs else v)
    if not vals or not vals[0]:
        continue
    cid = vals[0]
    m = re.match(r"^([A-Za-z0-9]+)_.*(TA:Z:[ACGTN]+)$", cid)
    if not m:
        continue
    donor, bc = m.group(1), m.group(2)
    donor_n[donor] += 1
    if donor in SCATA_DONORS:
        donor_bc[donor].add(bc)

os.makedirs(OUTDIR, exist_ok=True)
for d, bcs in donor_bc.items():
    with open(os.path.join(OUTDIR, f"qc_barcodes_{d}.txt"), "w") as f:
        f.write("\n".join(sorted(bcs)) + "\n")

with open(os.path.join(OUTDIR, "donor_metadata.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["donor", "group", "n_qc_cells_sheet", "n_qc_barcodes", "qc_available"])
    for d in sorted(SCATA_DONORS):
        grp = "T2D" if d.startswith("T2D") else "ND"
        n = donor_n.get(d, 0)
        nb = len(donor_bc.get(d, set()))
        w.writerow([d, grp, n, nb, "yes" if nb else "no"])
print("donor QC barcode sets written to", OUTDIR)
for d in sorted(SCATA_DONORS):
    print(d, donor_n.get(d, 0), len(donor_bc.get(d, set())))
