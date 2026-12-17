#!/usr/bin/env python3
"""MicroAS-seq read clean-up after fastq-multx: barcode remnant, spacer and read-end trimming.

Library layout (both reads):  5'-[barcode][spacer N x s][target primer ...]-3'
The spacer length s is fixed per barcode (0..n nt) and is detected from the reads.

For every demultiplexed sample (pairs <ID>.R1.fastq / <ID>.R2.fastq):
  1. R2 barcode: fastq-multx removes the R1 barcode but leaves the R2 barcode on read 2.
     If >= 80 % of R2 reads start with the sample's R2 barcode (<= 1 mismatch), it is removed.
  2. Spacer: removed from the 5' end of both reads. All samples share the same target primers,
     so each sample's 5' 12-mer profile is aligned to a reference sample; the best shift is the
     sample's spacer relative to the shortest one. This works for random (N) and fixed spacers.
     The shortest spacer itself is taken as 0, unless its bases are random: then it is the
     offset at which the 5' 12-mers stop being random.
  3. Last-cycle clip: reads still at full sequencing length lose their last --end-clip bases
     (the final cycles carry a 10-30x higher substitution rate).
  4. Read-through: when the insert is shorter than the read, the 3' end runs into the mate's
     spacer and barcode. The insert end is found from the mate's first 16 nt (reverse
     complement) and both reads are cut there.
Pairs with a read shorter than --min-length after trimming are dropped.

Usage: microAS_spacer_trim.py -b barcode.txt -i 04.Fastqmultx -o 04b.SpacerTrim [-t 8]
Writes <ID>.R1.fastq / <ID>.R2.fastq to the output directory and spacer_trim_report.tsv.
"""
import argparse
import os
import statistics
import sys
from collections import Counter
from multiprocessing import Pool

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
K_DETECT, N_DETECT, K_ANCHOR, PROFILE_SPAN, TOP = 12, 50000, 16, 24, 5


def rc(s):
    return s.translate(COMP)[::-1]


def read_fastq(path):
    with open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n"); f.readline(); q = f.readline().rstrip("\n")
            yield h.rstrip("\n"), s, q


def head_seqs(path, n):
    out = []
    for i, (_, s, _) in enumerate(read_fastq(path)):
        if i >= n:
            break
        out.append(s)
    return out


def mism(a, b):
    return sum(x != y for x, y in zip(a, b))


def kmer_diversity(seqs, off):
    """Distinct K_DETECT-mers at offset `off` needed to cover 80 % of the reads that reach it."""
    c = Counter(s[off:off + K_DETECT] for s in seqs if len(s) >= off + K_DETECT)
    tot = sum(c.values())
    if tot == 0:
        return None
    acc, n = 0, 0
    for _, v in c.most_common():
        acc += v; n += 1
        if acc >= 0.8 * tot:
            break
    return n


def random_spacer(div, max_spacer):
    """Smallest offset where the 5' k-mer diversity stops dropping (random-N spacer length)."""
    if any(x is None for x in div):
        return 0
    for o in range(max_spacer + 1):
        if div[o] <= 1.5 * min(div[o:]):
            return o
    return max_spacer


def top_kmers(seqs, off):
    c = Counter(s[off:off + K_DETECT] for s in seqs if len(s) >= off + K_DETECT)
    return {k for k, _ in c.most_common(TOP)}


def profile(job):
    """Phase 1: R2 barcode check, 5' k-mer profiles and diversity for both reads."""
    sid, bc1, bc2, a = job
    f1, f2 = (os.path.join(a.input, f"{sid}.R{i}.fastq") for i in (1, 2))
    h1, h2 = head_seqs(f1, N_DETECT), head_seqs(f2, N_DETECT)
    rep = {"sample": sid, "barcode_R1": bc1, "barcode_R2": bc2, "n_head": len(h1)}
    strip2 = 0
    if bc2 and h2:
        hit = sum(mism(x[:len(bc2)], bc2) <= 1 for x in h2) / len(h2)
        strip2 = len(bc2) if hit >= 0.8 else 0
        rep["R2_barcode_found_frac"] = round(hit, 4)
    rep["R2_barcode_removed"] = bool(strip2)
    rep["strip2"] = strip2
    h2 = [x[strip2:] for x in h2]
    span = a.max_spacer + PROFILE_SPAN
    for tag, h in (("R1", h1), ("R2", h2)):
        rep[f"prof_{tag}"] = [top_kmers(h, o) for o in range(span)]
        rep[f"div_{tag}"] = [kmer_diversity(h, o) for o in range(a.max_spacer + 2)]
        rep[f"full_{tag}"] = max((len(x) for x in h), default=0)
    rep["full_R2"] += strip2
    return rep


def assign_spacers(reps, tag, max_spacer):
    """Relative shift of every sample's k-mer profile against the deepest sample, plus baseline."""
    ok = [r for r in reps if r["n_head"] > 0]
    if not ok:
        return
    ref = max(ok, key=lambda r: r["n_head"])[f"prof_{tag}"]
    span = len(ref)
    for r in ok:
        p = r[f"prof_{tag}"]; best, bscore = 0, -1
        for d in range(-max_spacer, max_spacer + 1):
            sc = sum(len(p[o + d] & ref[o]) for o in range(span) if 0 <= o + d < span)
            if sc > bscore:
                best, bscore = d, sc
        r[f"shift_{tag}"], r[f"shift_score_{tag}"] = best, bscore
        r[f"rand_{tag}"] = random_spacer(r[f"div_{tag}"], max_spacer)
    med = statistics.median(r[f"shift_score_{tag}"] for r in ok)
    for r in ok:
        if r[f"shift_score_{tag}"] < 0.5 * med:
            r["note"] = (r.get("note", "") + f" {tag}: weak primer match (score {r[f'shift_score_{tag}']}"
                         f" vs median {med:g}), spacer uncertain").strip()
    m = min(r[f"shift_{tag}"] for r in ok)
    for r in ok:
        r[f"shift_{tag}"] -= m
    base = max(0, round(statistics.median(r[f"rand_{tag}"] - r[f"shift_{tag}"] for r in ok)))
    for r in ok:
        r[f"spacer_{tag}"] = min(base + r[f"shift_{tag}"], max_spacer)
        if r[f"rand_{tag}"] and r[f"rand_{tag}"] != r[f"spacer_{tag}"]:
            r["note"] = (r.get("note", "") + f" {tag}: random-base offset {r[f'rand_{tag}']} != assigned"
                         f" {r[f'spacer_{tag}']}, check").strip()


def trim(job):
    """Phase 2: trim one sample."""
    r, a = job
    sid = r["sample"]
    f1, f2 = (os.path.join(a.input, f"{sid}.R{i}.fastq") for i in (1, 2))
    o1, o2 = (os.path.join(a.output, f"{sid}.R{i}.fastq") for i in (1, 2))
    if r["n_head"] == 0:
        open(o1, "w").close(); open(o2, "w").close()
        return dict(pairs_in=0, pairs_out=0, note="empty")
    full1, full2 = r["full_R1"], r["full_R2"]
    cut1, cut2 = r["spacer_R1"], r["strip2"] + r["spacer_R2"]
    n_in = n_out = n_rt = n_clip = n_short = 0
    with open(o1, "w") as w1, open(o2, "w") as w2:
        for (h1, r1, q1), (h2, r2, q2) in zip(read_fastq(f1), read_fastq(f2)):
            n_in += 1
            # 3. last-cycle clip (only reads that still end at the final sequencing cycle)
            e1 = len(r1) - a.end_clip if len(r1) == full1 else len(r1)
            e2 = len(r2) - a.end_clip if len(r2) == full2 else len(r2)
            n_clip += (e1 < len(r1)) + (e2 < len(r2))
            r1, q1, r2, q2 = r1[cut1:e1], q1[cut1:e1], r2[cut2:e2], q2[cut2:e2]
            # 4. read-through: insert end located with the mate's 5' 16-mer
            L = None
            if len(r2) >= K_ANCHOR:
                j = r1.find(rc(r2[:K_ANCHOR]))
                if j >= 0:
                    L = j + K_ANCHOR
            if L is None and len(r1) >= K_ANCHOR:
                j = r2.find(rc(r1[:K_ANCHOR]))
                if j >= 0:
                    L = j + K_ANCHOR
            if L is not None and (L < len(r1) or L < len(r2)):
                n_rt += 1
                r1, q1, r2, q2 = r1[:L], q1[:L], r2[:L], q2[:L]
            if len(r1) < a.min_length or len(r2) < a.min_length:
                n_short += 1
                continue
            n_out += 1
            w1.write(f"{h1}\n{r1}\n+\n{q1}\n"); w2.write(f"{h2}\n{r2}\n+\n{q2}\n")
    return dict(pairs_in=n_in, pairs_out=n_out, readthrough_trimmed=n_rt, reads_end_clipped=n_clip,
                pairs_too_short=n_short)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-b", "--barcode", required=True, help="fastq-multx barcode file (ID<TAB>BC1-BC2)")
    ap.add_argument("-i", "--input", required=True, help="fastq-multx output directory")
    ap.add_argument("-o", "--output", required=True, help="output directory")
    ap.add_argument("-t", "--threads", type=int, default=8)
    ap.add_argument("--max-spacer", type=int, default=12, help="longest spacer to test (default 12)")
    ap.add_argument("--end-clip", type=int, default=3, help="bases clipped from reads at full length (default 3)")
    ap.add_argument("--min-length", type=int, default=30, help="minimum read length kept (default 30)")
    a = ap.parse_args()
    os.makedirs(a.output, exist_ok=True)
    jobs = []
    for line in open(a.barcode):
        f = line.split()
        if len(f) < 2:
            continue
        bc = f[1].split("-")
        jobs.append((f[0], bc[0], bc[1] if len(bc) > 1 else "", a))
    missing = [j[0] for j in jobs if not os.path.exists(os.path.join(a.input, f"{j[0]}.R1.fastq"))]
    if missing:
        sys.exit(f"Error: no demultiplexed FASTQ for: {', '.join(missing)}")
    with Pool(max(1, min(a.threads, len(jobs)))) as p:
        reps = p.map(profile, jobs)
        for tag in ("R1", "R2"):
            assign_spacers(reps, tag, a.max_spacer)
        for r, res in zip(reps, p.map(trim, [(r, a) for r in reps])):
            r.update(res)
            for tag in ("R1", "R2"):
                r[f"kmer_diversity_{tag}"] = ",".join(map(str, r[f"div_{tag}"]))
    cols = ["sample", "barcode_R1", "barcode_R2", "R2_barcode_removed", "R2_barcode_found_frac",
            "spacer_R1", "spacer_R2", "rand_R1", "rand_R2", "shift_score_R1", "shift_score_R2",
            "pairs_in", "pairs_out", "readthrough_trimmed", "reads_end_clipped",
            "pairs_too_short", "kmer_diversity_R1", "kmer_diversity_R2", "note"]
    with open(os.path.join(a.output, "spacer_trim_report.tsv"), "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in reps:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    for r in reps:
        print(f"{r['sample']}\tR1 spacer {r.get('spacer_R1')}\tR2 barcode removed {r.get('R2_barcode_removed')}"
              f"\tR2 spacer {r.get('spacer_R2')}\tpairs {r.get('pairs_in')} -> {r.get('pairs_out')}")


if __name__ == "__main__":
    main()
