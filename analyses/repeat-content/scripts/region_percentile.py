#!/usr/bin/env python3
"""Where does the 20 Mb target region sit in the genome-wide distribution of
repeat content?  Compares it with all non-overlapping 20 Mb windows of
chr1-22,X,Y (windows with >10% assembly N are dropped).

Usage: python3 -I scripts/region_percentile.py [rmsk table] [tag]
"""
import gzip
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(ROOT, "data"))
OUT = os.path.join(ROOT, "out")

TABLE = sys.argv[1] if len(sys.argv) > 1 else "rmsk.txt.gz"
TAG = sys.argv[2] if len(sys.argv) > 2 else ""
W = 20_000_000
REGION = ("chrX", 130_000_000, 150_000_000)
MAIN = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY"]
MAINSET = set(MAIN)

sizes = {}
for line in open(os.path.join(DATA, "hg38.chrom.sizes")):
    c, l = line.split()[:2]
    sizes[c] = int(l)

# N bases per window from the gap table
gapiv = defaultdict(list)
with gzip.open(os.path.join(DATA, "gap.txt.gz"), "rt") as fh:
    for line in fh:
        f = line.split("\t")
        if f[1] in MAINSET:
            gapiv[f[1]].append((int(f[2]), int(f[3])))

cov = {c: bytearray(sizes[c]) for c in MAIN}
with gzip.open(os.path.join(DATA, TABLE), "rt") as fh:
    for line in fh:
        f = line.split("\t", 9)
        c = f[5]
        if c in MAINSET:
            s, e = int(f[6]), int(f[7])
            cov[c][s:e] = b"\x01" * (e - s)

rows = []
for c in MAIN:
    L = sizes[c]
    gaps = sorted(gapiv[c])
    for s in range(0, L - W + 1, W):
        e = s + W
        n = sum(min(e, ge) - max(s, gs) for gs, ge in gaps
                if min(e, ge) > max(s, gs))
        eff = (e - s) - n
        if eff < 0.9 * W:
            continue
        rep = sum(cov[c][s:e])
        rows.append((c, s, e, rep, eff, 100.0 * rep / eff))

# the target region itself (not necessarily on the 20 Mb grid)
c, s, e = REGION
gaps = sorted(gapiv[c])
n = sum(min(e, ge) - max(s, gs) for gs, ge in gaps if min(e, ge) > max(s, gs))
eff = (e - s) - n
rep = sum(cov[c][s:e])
reg_pct = 100.0 * rep / eff

pcts = sorted(r[5] for r in rows)
below = sum(1 for p in pcts if p < reg_pct)
with open(os.path.join(OUT, "region_percentile%s.txt" % TAG), "w") as fh:
    fh.write("annotation table: %s\n" % TABLE)
    fh.write("target region chrX:130,000,001-150,000,000: %.2f %% repeat "
             "(%d / %d non-N bp)\n" % (reg_pct, rep, eff))
    fh.write("genome-wide 20 Mb windows (chr1-22,X,Y, >=90%% non-N): n = %d\n"
             % len(rows))
    fh.write("  min %.2f %% / median %.2f %% / mean %.2f %% / max %.2f %%\n" % (
        pcts[0], pcts[len(pcts) // 2], sum(pcts) / len(pcts), pcts[-1]))
    fh.write("  the target region is above %d of %d windows (%.0fth percentile)\n"
             % (below, len(rows), 100.0 * below / len(rows)))
    fh.write("\nall windows, sorted by repeat %%:\n")
    for r in sorted(rows, key=lambda r: -r[5]):
        fh.write("  %-6s %12s-%-12s %6.2f %%\n" %
                 (r[0], "{:,}".format(r[1] + 1), "{:,}".format(r[2]), r[5]))
print(open(os.path.join(OUT, "region_percentile%s.txt" % TAG)).read()[:1200])
