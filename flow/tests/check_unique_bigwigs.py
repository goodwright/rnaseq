#!/usr/bin/env python3
"""Check the bigWigs made with --bigwig_unique_reads --bigwig_normalise against those of a run without.

usage: check_unique_bigwigs.py ALL_READS_BIGWIG_DIR UNIQUE_BIGWIG_DIR

For every sample of the all-reads run:
  - the unique-read files exist ('.unique' and '.unique.norm'; per strand when the sample has strand files);
  - unique-read coverage never exceeds all-read coverage in total;
  - each unique-read strand file follows the all-read file of the same strand, not the other one
    (this is what would break if STAR's str1/str2 were assigned to the wrong strand);
  - the normalised files sum to 1e8 (1 million reads of 100 nt), per sample over both strands.
Needs pyBigWig and numpy.
"""
import glob
import os
import sys

import numpy as np
import pyBigWig

all_dir, uniq_dir = sys.argv[1:3]
BIN = 200


def total(path):
    bw = pyBigWig.open(path)
    s = 0.0
    for chrom, length in bw.chroms().items():
        v = bw.stats(chrom, 0, length, type="sum", exact=True)[0]
        s += v or 0.0
    bw.close()
    return s


def binned(path):
    bw = pyBigWig.open(path)
    out = []
    for chrom, length in sorted(bw.chroms().items()):
        n = max(1, length // BIN)
        out.extend(x or 0.0 for x in bw.stats(chrom, 0, length, type="mean", nBins=n, exact=True))
    bw.close()
    return np.array(out)


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float("nan")


failures = []
combined = sorted(f for f in glob.glob(os.path.join(all_dir, "*.bigWig")) if not f.endswith((".forward.bigWig", ".reverse.bigWig")))
if not combined:
    sys.exit("no bigWig files in " + all_dir)
for path in combined:
    sample = os.path.basename(path)[: -len(".bigWig")]
    stranded = os.path.exists(os.path.join(all_dir, sample + ".forward.bigWig"))

    def u(suffix, sample=sample):
        return os.path.join(uniq_dir, sample + suffix)

    wanted = [".unique.bigWig", ".unique.norm.bigWig", ".unique.norm_factor.tsv"]
    if stranded:
        wanted += [".unique.forward.bigWig", ".unique.reverse.bigWig", ".unique.norm.forward.bigWig", ".unique.norm.reverse.bigWig"]
    missing = [s for s in wanted if not os.path.exists(u(s))]
    if missing:
        failures.append(f"{sample}: missing {missing}")
        continue
    t_all, t_uniq, t_norm = total(path), total(u(".unique.bigWig")), total(u(".unique.norm.bigWig"))
    line = f"{sample}: stranded={stranded} all={t_all:.4g} unique={t_uniq:.4g} ({100 * t_uniq / t_all:.1f}%) norm_sum={t_norm:.6g}"
    if not 0 < t_uniq <= t_all * 1.001:
        failures.append(f"{sample}: unique-read signal {t_uniq} is not within (0, all-read signal {t_all}]")
    if abs(t_norm - 1e8) > 5e5:
        failures.append(f"{sample}: normalised combined signal sums to {t_norm}, not 1e8")
    if stranded:
        t_strands = total(u(".unique.norm.forward.bigWig")) + total(u(".unique.norm.reverse.bigWig"))
        if abs(t_strands - 1e8) > 5e5:
            failures.append(f"{sample}: normalised strand files sum to {t_strands}, not 1e8")
        a_f, a_r = binned(os.path.join(all_dir, sample + ".forward.bigWig")), binned(os.path.join(all_dir, sample + ".reverse.bigWig"))
        for strand, same, other in (("forward", a_f, a_r), ("reverse", a_r, a_f)):
            x = binned(u(f".unique.{strand}.bigWig"))
            c_same, c_other = corr(x, same), corr(x, other)
            line += f" | {strand}: r(same strand)={c_same:.3f} r(other strand)={c_other:.3f}"
            if not (c_same > 0.8 and c_same > c_other):
                failures.append(f"{sample}: unique {strand} file does not follow the all-read {strand} file (r={c_same:.3f}, other strand r={c_other:.3f})")
    print(line)
if failures:
    sys.exit("FAILED\n" + "\n".join(failures))
print("unique-read bigWigs: strands and normalisation as expected")
