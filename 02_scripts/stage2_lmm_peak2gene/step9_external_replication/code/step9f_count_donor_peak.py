#!/usr/bin/env python3
"""Count Tn5 insertions per donor x peak from a bowtie2 SAM stream (GSE194401).

Reads SAM from stdin (bowtie2 stdout), keeps mapped R1 alignments (MAPQ>=30),
maps each read to its cell barcode via the plate SRR_readName_BC_map file
(col1: SRR read name as in fastq/SAM; col3: 'TA:Z:<seq>' barcode), restricts to
QC-passing cells (donor barcode set from step9e_prepare_qc.py; if the set is
empty, all barcoded reads are kept and the plate is flagged unfiltered).

Outputs two CSVs:
  <out_prefix>.counts.csv : donor,plate,pair_id,insertions
  <out_prefix>.depth.csv  : donor,plate,qc_reads,chrY_reads,frac_chrY,n_barcodes_seen
"""
import argparse, sys, csv, collections

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plate", required=True, help="plate id, e.g. T2D4.3")
    ap.add_argument("--barcode_map", required=True, help="plate SRR_readName_BC_map(.gz)")
    ap.add_argument("--qc_set", required=True, help="donor QC barcode seq file (one per line)")
    ap.add_argument("--peaks", required=True, help="hits_19.csv (chrom,start,end,pair_id)")
    ap.add_argument("--out_prefix", required=True)
    a = ap.parse_args()

    qc_raw = set(l.strip() for l in open(a.qc_set) if l.strip())
    # barcode construct varies by prep batch: some batches key cells on the full
    # 'TA:Z:<28nt>' tag, others on the last 16 nt. Suffix-16 recovers the authors'
    # QC cells in both cases (16nt is the authors' cell key for the 16nt batches;
    # for full-tag batches suffix-16 is a coarser but still QC-restricted key; at
    # donor-level pseudobulk this merging is inconsequential).
    qc = set(x.split(":")[-1][-16:] for x in qc_raw)
    qc_filter = len(qc) > 0

    peaks = []
    with open(a.peaks) as f:
        for row in csv.DictReader(f):
            peaks.append((row["chrom"], int(row["start"]), int(row["end"]), row["pair_id"]))
    peak_by_chrom = collections.defaultdict(list)
    for p in peaks:
        peak_by_chrom[p[0]].append(p)

    import gzip
    bc_map = {}
    op = gzip.open if a.barcode_map.endswith(".gz") else open
    with op(a.barcode_map, "rt") as f:
        for line in f:
            c = line.split()
            if len(c) >= 3:
                bc_map[c[0]] = c[2]

    donor = a.plate.split(".")[0]
    peak_counts = collections.Counter()
    chrY = chrX = qc_reads = 0
    bc_seen = set()

    for line in sys.stdin:
        if line[0] == "@":
            continue
        c = line.rsplit("\n", 1)[0].split("\t")
        if len(c) < 11:
            continue
        flag = int(c[1])
        if flag & 0x4:
            continue
        if int(c[4]) < 30:
            continue
        bc = bc_map.get(c[0])
        if bc is None:
            continue
        if qc_filter and bc.split(":")[-1][-16:] not in qc:
            continue
        qc_reads += 1
        bc_seen.add(bc)
        rname, pos = c[2], int(c[3]) - 1
        if rname == "chrY":
            chrY += 1
        elif rname == "chrX":
            chrX += 1
        ins = pos + 4 if not (flag & 0x10) else pos - 5
        for (ch, s, e, pid) in peak_by_chrom.get(rname, ()):
            if s <= ins <= e:
                peak_counts[pid] += 1

    with open(a.out_prefix + ".counts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["donor", "plate", "pair_id", "insertions"])
        for pid, n in peak_counts.items():
            w.writerow([donor, a.plate, pid, n])
    with open(a.out_prefix + ".depth.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["donor", "plate", "qc_reads", "chrY_reads", "chrX_reads", "frac_chrY",
                    "n_qc_cells", "qc_filtered"])
        w.writerow([donor, a.plate, qc_reads, chrY, chrX, round(chrY / max(qc_reads, 1), 6),
                    len(bc_seen), qc_filter])

if __name__ == "__main__":
    main()
