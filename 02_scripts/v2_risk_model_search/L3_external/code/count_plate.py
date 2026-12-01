"""Count Tn5 cut sites of QC barcoded reads in the training consensus peak set,
for ONE GSE194401 plate (single-end R1).

Input:
  - R1 fastq (SRA format read names SRR<acc>.<n>)
  - SRR_readName_BC_map.txt.gz : "SRR<acc>.<n>  <illumina name>  TA:Z:<BC>"
QC: barcodes with >= MIN_BC_READS reads in the plate (whitelist), MAPQ >= 10,
    Tn5 cut-site shift +4/-5 on the 5' mapping position (single-end).
Output: results/counts/<plate>.npz  (csr: peak_idx x count over consensus peaks)
        results/counts/<plate>.json (alignment/QC stats)
"""
import argparse, gzip, json, os, subprocess, time
from collections import defaultdict
import numpy as np
import pandas as pd

BOWTIE2 = "/mnt/data/scATCA/software/external_step9/bowtie2-2.5.4-linux-x86_64/bowtie2-align-s"
IDX = "/mnt/data/scATCA/reference/hg38_genome/GSE194401_replication/hg38_index/hg38"
PEAKS = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/data/peaks_gr.tsv.gz"
MIN_BC_READS = 100
MAPQ = 10

BASE2BIT = {"A": 0, "C": 1, "G": 2, "T": 3}
CIGAR_REF = np.zeros(256, dtype=np.bool_)
for ch in b"MDN=X":
    CIGAR_REF[ch] = True
CIGAR_DIGIT = np.zeros(256, dtype=np.bool_)
for ch in b"0123456789":
    CIGAR_DIGIT[ch] = True


def encode_bc(bc):
    s = bc[5:] if bc.startswith("TA:Z:") else bc
    if len(s) > 31:
        return -1
    v = 0
    for ch in s:
        b = BASE2BIT.get(ch)
        if b is None:
            return -1
        v = (v << 2) | b
    return v


def load_map(map_path, coded_path=None):
    """Returns (nums int64 sorted, codes int32 aligned, whitelist sorted).
    Streaming parse with per-plate dict of raw BC fields -> small int codes
    (~1 GB max RSS); caches to coded_path npz."""
    t0 = time.time()
    if coded_path and os.path.exists(coded_path):
        z = np.load(coded_path)
        nums, codes, wl = z["nums"].astype(np.int64), z["codes"], z["wl"]
        print(f"  coded map loaded: {len(nums)} reads, wl={len(wl)} "
              f"({time.time()-t0:.0f}s)", flush=True)
        return nums, codes, wl
    bc_dict = {}
    cap = 16_000_000
    nums = np.empty(cap, dtype=np.int64)
    codes = np.empty(cap, dtype=np.int32)
    n = 0
    with gzip.open(map_path, "rb") as f:
        for line in f:
            if n == cap:
                cap *= 2
                nums = np.concatenate([nums, np.empty(cap // 2, dtype=np.int64)])
                codes = np.concatenate([codes, np.empty(cap // 2, dtype=np.int32)])
            p1 = line.index(b".") + 1
            p2 = line.index(b" ", p1)
            nums[n] = int(line[p1:p2])
            field = line.rstrip(b"\n").rsplit(b" ", 1)[-1]  # 'TA:Z:' + BC
            c = bc_dict.get(field)
            if c is None:
                c = len(bc_dict)
                bc_dict[field] = c
            codes[n] = c
            n += 1
    nums = nums[:n]; codes = codes[:n]
    del bc_dict
    order = np.argsort(nums, kind="stable")
    nums, codes = nums[order], codes[order]
    assert np.all(np.diff(nums) > 0), "map read numbers not unique"
    print(f"  map: {len(nums)} reads ({time.time()-t0:.0f}s)", flush=True)
    ucodes, ucnt = np.unique(codes, return_counts=True)
    wl = np.sort(ucodes[ucnt >= MIN_BC_READS])
    print(f"  whitelist: {len(wl)} BCs with >= {MIN_BC_READS} reads", flush=True)
    if coded_path:
        np.savez_compressed(coded_path, nums=nums.astype(np.int32),
                            codes=codes, wl=wl)
    return nums, codes, wl


def load_peaks():
    pk = pd.read_csv(PEAKS, sep="\t")
    out = {}
    for chrom, sub in pk.groupby("chr"):
        s = sub["start"].to_numpy(dtype=np.int64)
        e = sub["end"].to_numpy(dtype=np.int64)
        gi = sub.index.to_numpy()
        o = np.argsort(s, kind="stable")
        out[str(chrom)] = (s[o], e[o], gi[o])
    return out, len(pk)


def cigar_ref_spans(cigars):
    """vectorized reference span for a list of CIGAR byte strings."""
    arr = np.frombuffer(b";".join(cigars).replace(b";", b""), dtype=np.uint8) \
        if False else None
    # simpler: char-level ops on the concatenated string with per-cigar offsets
    lens = np.array([len(c) for c in cigars])
    total_len = int(lens.sum())
    flat = np.empty(total_len, dtype=np.uint8)
    offs = np.concatenate([[0], np.cumsum(lens)[:-1]])
    for c, o in zip(cigars, offs):
        flat[o:o + len(c)] = np.frombuffer(c, dtype=np.uint8)
    is_op = CIGAR_REF[flat]
    is_digit = CIGAR_DIGIT[flat]
    gid = np.repeat(np.arange(len(cigars)), lens)
    # digits -> numbers: within each cigar, digit groups
    digval = np.where(is_digit, flat - 48, 0).astype(np.int64)
    # number = sum over consecutive digit run: emulate via cumulative within group
    newnum = np.zeros(total_len, dtype=np.bool_)
    newnum[0] = is_digit[0]
    newnum[1:] = is_digit[1:] & ~is_digit[:-1]
    # iterate op positions only (few per read)
    op_pos = np.nonzero(is_op)[0]
    spans = np.zeros(len(cigars), dtype=np.int64)
    if len(op_pos):
        # for each op, its number = digits immediately before it back to prev non-digit
        nums_at_op = np.zeros(len(op_pos), dtype=np.int64)
        for k, p in enumerate(op_pos):
            g = gid[p]
            o = offs[g]
            v = 0
            q = p - 1
            while q >= o and is_digit[q]:
                v = v + digval[q] * (10 ** (p - 1 - q))
                q -= 1
            nums_at_op[k] = v
        np.add.at(spans, gid[op_pos], nums_at_op)
    return spans


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--srr", required=True)
    ap.add_argument("--plate", required=True)
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--map", required=True)
    ap.add_argument("--coded", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--prep-only", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    os.makedirs(args.outdir, exist_ok=True)
    nums, codes, wl = load_map(args.map, args.coded)
    if args.prep_only:
        print(f"PREP_DONE {args.plate}", flush=True)
        return
    pk_by_chr, n_peaks = load_peaks()

    cmd = [BOWTIE2, "--wrapper", "basic-0", "-x", IDX, "-U", "-",
           "-p", str(args.threads), "-k", "1", "--no-unal", "--seed", "42"]
    gz = subprocess.Popen(["pigz", "-dc", "-p", "2", args.fastq],
                          stdout=subprocess.PIPE)
    proc = subprocess.Popen(cmd, stdin=gz.stdout, stdout=subprocess.PIPE,
                            stderr=open(os.path.join(args.outdir, f"{args.plate}.bowtie2.log"), "w"),
                            bufsize=1024 * 1024 * 8)
    gz.stdout.close()

    counts = np.zeros(n_peaks, dtype=np.int32)
    stats = defaultdict(int)
    B = 200_000
    batch = []

    def flush(batch):
        qn = np.fromiter((int(l[0].split(b".", 1)[1]) for l in batch),
                         dtype=np.int64, count=len(batch))
        pos_in_map = np.searchsorted(nums, qn)
        inmap = nums[np.minimum(pos_in_map, len(nums) - 1)] == qn
        bc = np.where(inmap, codes[np.minimum(pos_in_map, len(nums) - 1)], -1)
        stats["aligned"] += len(batch)
        stats["not_in_map"] += int((~inmap).sum())
        keep = inmap & (bc >= 0)
        wl_hit = keep & (np.searchsorted(wl, bc, side="right") > 0) & \
                 (wl[np.maximum(np.searchsorted(wl, bc, side="right") - 1, 0)] == bc) \
                 if len(wl) else np.zeros(len(batch), bool)
        stats["whitelist"] += int(wl_hit.sum())
        if not wl_hit.any():
            return
        flags = np.fromiter((int(l[1]) for k, l in enumerate(batch) if wl_hit[k]),
                            dtype=np.int32, count=int(wl_hit.sum()))
        pos = np.fromiter((int(l[3]) for k, l in enumerate(batch) if wl_hit[k]),
                          dtype=np.int64, count=int(wl_hit.sum()))
        mapq = np.fromiter((int(l[4]) for k, l in enumerate(batch) if wl_hit[k]),
                           dtype=np.int32, count=int(wl_hit.sum()))
        rnames = [l[2].decode() for k, l in enumerate(batch) if wl_hit[k]]
        cigars = [l[5] for k, l in enumerate(batch) if wl_hit[k]]
        mq = mapq >= MAPQ
        stats["lt_mapq"] += int((~mq).sum())
        if not mq.any():
            return
        stats["qc_pass"] += int(mq.sum())
        flags, pos = flags[mq], pos[mq]
        rnames = [r for k, r in enumerate(rnames) if mq[k]]
        cigars = [c for k, c in enumerate(cigars) if mq[k]]
        # unique cigars -> spans
        ucig, inv = np.unique(np.array(cigars), return_inverse=True)
        spans = cigar_ref_spans([bytes(u) for u in ucig])[inv]
        rev = (flags & 16) > 0
        start0 = pos - 1
        cut = np.where(rev, start0 + spans - 1 - 5, start0 + 4)
        # per-chr counting
        rarr = np.array(rnames)
        for chrom in np.unique(rarr):
            m = rarr == chrom
            if chrom not in pk_by_chr:
                stats["unmapped_chr"] += int(m.sum())
                continue
            c = cut[m]
            s, e, gi = pk_by_chr[chrom]
            i = np.searchsorted(s, c, side="right") - 1
            oki = (i >= 0) & (c < e[i])
            np.add.at(counts, gi[i[oki]], 1)
            stats["in_peaks"] += int(oki.sum())
        stats["rev_frac_num"] += int(rev.sum())
        stats["rev_frac_den"] += len(rev)

    for raw in proc.stdout:
        if raw[0] == 64:  # '@' header
            continue
        batch.append(raw.rstrip(b"\n").split(b"\t", 6)[:6])
        if len(batch) >= B:
            flush(batch)
            batch = []
            if stats["aligned"] and stats["aligned"] % 5_000_000 < B:
                print(f"  ...{stats['aligned']/1e6:.0f}M aln "
                      f"({time.time()-t0:.0f}s)", flush=True)
    if batch:
        flush(batch)
    rc = proc.wait()
    if rc != 0:
        print(f"WARNING bowtie2 rc={rc}", flush=True)

    nz = np.nonzero(counts)[0]
    np.savez_compressed(os.path.join(args.outdir, f"{args.plate}.npz"),
                        idx=nz.astype(np.int64), cnt=counts[nz].astype(np.int32),
                        n_peaks=np.array([n_peaks]))
    meta = dict(plate=args.plate, srr=args.srr, n_peaks=int(n_peaks),
                min_bc_reads=MIN_BC_READS, mapq=MAPQ,
                seconds=round(time.time() - t0, 1))
    meta.update({k: int(v) for k, v in stats.items()})
    with open(os.path.join(args.outdir, f"{args.plate}.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(f"DONE {args.plate}: {dict(meta)}", flush=True)


if __name__ == "__main__":
    main()
