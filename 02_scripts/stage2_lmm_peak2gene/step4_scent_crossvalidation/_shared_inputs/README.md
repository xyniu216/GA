# common — shared cell-level inputs (GSE200044 12-donor multiome)

Built once by `code/build_multiome_inputs.R` (log: `logs/build_multiome_inputs.log`)
from `01_data/external_datasets/GSE200044/processed_matrix/` — the only truly
paired multiome data locally (RNA + ATAC counts from the same 22,619 beta
cells, barcodes 100% identical, 12 MM\* donors mapped from
GSE169453_donor_metadata.csv short IDs). Do not rebuild; downstream
SCENT/scMultiMap/SCARlink analyses all read from here.

## Files (results/)

- `cell_meta_12donor.csv` — per-cell metadata (cell, donor, sex, disease,
  age, bmi, nUMI, nFrags)
- `rna_counts_12donor.rds` — dgCMatrix genes x cells (58,686 x 22,619), UMI counts
- `peak_counts_candidate.rds` — dgCMatrix candidate LMM peaks x cells,
  exact peak bins approximated from the filtered 500bp-bin matrix
  (bins overlapping the peak +-500bp, nearest-bin fallback <=2.5kb);
  median per-cell detection 0.4% (16/56 peaks zero)
- `locus25kb_counts.rds` — dgCMatrix, peak +-25kb locus aggregated from
  5kb tiles (used by SCENT Tier-2 / scMultiMap locus level); median
  detection 0.8%
- `tile5kb_hitgenes.rds` — dgCMatrix 5kb tiles x cells for all hit-gene
  windows (SCARlink / scMultiMap tile level)
- `granges_annotations.rds` — genomic ranges/annotations used for the
  peak -> bin mapping

Data limitation: GSE200044 ATAC is a filtered set of 412,113 non-contiguous
500bp bins (~6.6% of the genome), which forces the locus/tile approximations
above — see `../README.md`.
