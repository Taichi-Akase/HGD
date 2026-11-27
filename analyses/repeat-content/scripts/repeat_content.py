#!/usr/bin/env python3
"""Repeat content of the 20 Mb target region (chrX:130,000,001-150,000,000, hg38).

Source of repeat annotation: UCSC hg38 `rmsk` table = RepeatMasker annotation of
the reference assembly.  We do not re-run RepeatMasker; the reference annotation
is the citable, reproducible source.

Outputs (all in out/):
  repeat_summary_by_class.csv   class-level bp and % for region / chrX / genome
  repeat_by_family.csv          family-level bp and % within the region
  repeat_elements_region.csv    every repeat element inside the region
  repeat_windows_100kb.csv      repeat fraction in 100 kb windows across chrX
  repeat_summary.txt            human-readable summary

Coordinates: rmsk is 0-based half-open (BED-like).  The region is given 1-based
inclusive in the manuscript and converted here.
"""
import gzip
import os
import sys
from array import array
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(ROOT, "data"))
OUT = os.path.join(ROOT, "out")
os.makedirs(OUT, exist_ok=True)

REGION_CHROM = "chrX"
REGION_START = 130_000_000          # 0-based, = 130,000,001 1-based
REGION_END = 150_000_000            # exclusive
REGION_LEN = REGION_END - REGION_START

MAIN_CHROMS = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY"]
MAIN_SET = set(MAIN_CHROMS)

# RepeatMasker classes that are not interspersed repeats; often excluded when a
# paper quotes "interspersed repeat content".
NON_INTERSPERSED = {"Simple_repeat", "Low_complexity", "Satellite", "rRNA",
                    "scRNA", "snRNA", "srpRNA", "tRNA", "RNA", "Unknown"}
TE_CLASSES = {"SINE", "LINE", "LTR", "DNA", "Retroposon", "RC"}


def merge(iv):
    """iv: flat array of start,end pairs -> merged total bp and interval list."""
    pairs = sorted((iv[i], iv[i + 1]) for i in range(0, len(iv), 2))
    out = []
    for s, e in pairs:
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return sum(e - s for s, e in out), out


def clip(s, e, lo, hi):
    s = max(s, lo)
    e = min(e, hi)
    return (s, e) if e > s else None


def main():
    table = sys.argv[1] if len(sys.argv) > 1 else "rmsk.txt.gz"
    tag = sys.argv[2] if len(sys.argv) > 2 else ""
    rmsk = os.path.join(DATA, table)

    # --- pass over rmsk -----------------------------------------------------
    # per-scope interval stores: scope -> class -> array of start,end
    region_cls = defaultdict(lambda: array("i"))
    chrx_cls = defaultdict(lambda: array("i"))
    genome_cls = defaultdict(lambda: defaultdict(lambda: array("i")))  # chrom->class
    region_fam = defaultdict(lambda: array("i"))   # (class,family)
    region_name = defaultdict(lambda: array("i"))  # repName
    region_rows = []

    n_lines = 0
    with gzip.open(rmsk, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom = f[5]
            if chrom not in MAIN_SET:
                continue
            n_lines += 1
            start = int(f[6]); end = int(f[7])
            strand = f[9]; name = f[10]; cls = f[11]; fam = f[12]
            div = int(f[2]) / 10.0  # milliDiv -> % divergence
            genome_cls[chrom][cls].extend((start, end))
            if chrom == REGION_CHROM:
                chrx_cls[cls].extend((start, end))
                c = clip(start, end, REGION_START, REGION_END)
                if c:
                    region_cls[cls].extend(c)
                    region_fam[(cls, fam)].extend(c)
                    region_name[(cls, fam, name)].extend(c)
                    region_rows.append((chrom, start, end, name, cls, fam,
                                        strand, div, c[1] - c[0]))
    sys.stderr.write("rmsk records on main chromosomes: %d\n" % n_lines)

    # --- denominators -------------------------------------------------------
    sizes = {}
    with open(os.path.join(DATA, "hg38.chrom.sizes")) as fh:
        for line in fh:
            c, l = line.split()[:2]
            sizes[c] = int(l)

    gapbp = defaultdict(int)
    with gzip.open(os.path.join(DATA, "gap.txt.gz"), "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if f[1] in MAIN_SET:
                gapbp[f[1]] += int(f[3]) - int(f[2])

    # exact N counts for chrX and the region, from the sequence itself
    chrx_n = 0
    region_n = 0
    region_gc = 0
    region_acgt = 0
    pos = 0
    with gzip.open(os.path.join(DATA, "chrX.fa.gz"), "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            s = line.strip()
            L = len(s)
            seg_start, seg_end = pos, pos + L
            chrx_n += s.count("N") + s.count("n")
            ov = clip(seg_start, seg_end, REGION_START, REGION_END)
            if ov:
                sub = s[ov[0] - seg_start: ov[1] - seg_start]
                u = sub.upper()
                region_n += u.count("N")
                region_gc += u.count("G") + u.count("C")
                region_acgt += L if False else (len(u) - u.count("N"))
            pos = seg_end
    chrx_len = sizes["chrX"]
    chrx_eff = chrx_len - chrx_n
    region_eff = REGION_LEN - region_n
    genome_len = sum(sizes[c] for c in MAIN_CHROMS)
    genome_eff = genome_len - sum(gapbp[c] for c in MAIN_CHROMS)

    # --- aggregate ----------------------------------------------------------
    def class_table(store):
        res = {}
        allv = array("i")
        for cls, iv in store.items():
            bp, _ = merge(iv)
            res[cls] = bp
            allv.extend(iv)
        total, _ = merge(allv)
        return res, total

    reg_by_cls, reg_total = class_table(region_cls)
    chrx_by_cls, chrx_total = class_table(chrx_cls)

    gen_by_cls = defaultdict(int)
    gen_all = 0
    for chrom, per in genome_cls.items():
        allv = array("i")
        for cls, iv in per.items():
            bp, _ = merge(iv)
            gen_by_cls[cls] += bp
            allv.extend(iv)
        t, _ = merge(allv)
        gen_all += t

    def te_total(by_cls):
        """クラス別 union の単純和。クラスをまたぐ重なりを二重に数えるので過大。

        表の合計行としてのみ出す。報告する値は te_union() のほう。
        """
        v = sum(bp for cls, bp in by_cls.items() if cls.split("?")[0] in TE_CLASSES)
        return v

    def te_union(store):
        """TE クラスの区間をまとめてマージした、真の union の bp。"""
        allv = array("i")
        for cls, iv in store.items():
            if cls.split("?")[0] in TE_CLASSES:
                allv.extend(iv)
        return merge(allv)[0]

    reg_te = te_union(region_cls)
    chrx_te = te_union(chrx_cls)
    gen_te = sum(te_union(per) for per in genome_cls.values())

    # --- write class table --------------------------------------------------
    classes = sorted(set(reg_by_cls) | set(chrx_by_cls) | set(gen_by_cls),
                     key=lambda c: -reg_by_cls.get(c, 0))
    with open(os.path.join(OUT, "repeat_summary_by_class%s.csv" % tag), "w") as fh:
        fh.write("repeat_class,region_bp,region_pct,chrX_bp,chrX_pct,"
                 "genome_bp,genome_pct\n")
        for c in classes:
            fh.write("%s,%d,%.3f,%d,%.3f,%d,%.3f\n" % (
                c,
                reg_by_cls.get(c, 0), 100.0 * reg_by_cls.get(c, 0) / region_eff,
                chrx_by_cls.get(c, 0), 100.0 * chrx_by_cls.get(c, 0) / chrx_eff,
                gen_by_cls.get(c, 0), 100.0 * gen_by_cls.get(c, 0) / genome_eff))
        fh.write("TOTAL_all_repeats,%d,%.3f,%d,%.3f,%d,%.3f\n" % (
            reg_total, 100.0 * reg_total / region_eff,
            chrx_total, 100.0 * chrx_total / chrx_eff,
            gen_all, 100.0 * gen_all / genome_eff))
        # 報告に使うのは union のほう。class_sum はクラスをまたぐ重なりを
        # 二重に数えた過大値で、クラス別の行を足し上げた結果との照合用に残す。
        fh.write("TOTAL_transposable_elements_union,%d,%.3f,%d,%.3f,%d,%.3f\n" % (
            reg_te, 100.0 * reg_te / region_eff,
            chrx_te, 100.0 * chrx_te / chrx_eff,
            gen_te, 100.0 * gen_te / genome_eff))
        fh.write("TOTAL_transposable_elements_class_sum,%d,%.3f,%d,%.3f,%d,%.3f\n" % (
            te_total(reg_by_cls), 100.0 * te_total(reg_by_cls) / region_eff,
            te_total(chrx_by_cls), 100.0 * te_total(chrx_by_cls) / chrx_eff,
            te_total(gen_by_cls), 100.0 * te_total(gen_by_cls) / genome_eff))

    # --- family table (region) ---------------------------------------------
    with open(os.path.join(OUT, "repeat_by_family%s.csv" % tag), "w") as fh:
        fh.write("repeat_class,repeat_family,n_elements,region_bp,region_pct\n")
        counts = defaultdict(int)
        for r in region_rows:
            counts[(r[4], r[5])] += 1
        for (cls, fam), iv in sorted(region_fam.items(), key=lambda kv: -merge(kv[1])[0]):
            bp, _ = merge(iv)
            fh.write("%s,%s,%d,%d,%.3f\n" % (cls, fam, counts[(cls, fam)], bp,
                                             100.0 * bp / region_eff))

    # --- per-element table --------------------------------------------------
    with open(os.path.join(OUT, "repeat_elements_region%s.csv" % tag), "w") as fh:
        fh.write("chrom,start_1based,end,repName,repClass,repFamily,strand,"
                 "pct_divergence,bp_in_region\n")
        for chrom, s, e, name, cls, fam, strand, div, bp in sorted(region_rows,
                                                                  key=lambda r: r[1]):
            fh.write("%s,%d,%d,%s,%s,%s,%s,%.1f,%d\n" %
                     (chrom, s + 1, e, name, cls, fam, strand, div, bp))

    # --- top repeat names ---------------------------------------------------
    top_names = sorted(((merge(iv)[0], k) for k, iv in region_name.items()),
                       reverse=True)[:15]

    # --- 100 kb windows across chrX ----------------------------------------
    W = 100_000
    nwin = (chrx_len + W - 1) // W
    cov = bytearray(chrx_len)
    for cls, iv in chrx_cls.items():
        for i in range(0, len(iv), 2):
            cov[iv[i]:iv[i + 1]] = b"\x01" * (iv[i + 1] - iv[i])
    with open(os.path.join(OUT, "repeat_windows_100kb%s.csv" % tag), "w") as fh:
        fh.write("chrom,window_start_1based,window_end,repeat_bp,window_bp,"
                 "repeat_pct,in_target_region\n")
        for w in range(nwin):
            s = w * W
            e = min(s + W, chrx_len)
            bp = sum(cov[s:e])
            inreg = 1 if (s >= REGION_START and e <= REGION_END) else 0
            fh.write("%s,%d,%d,%d,%d,%.3f,%d\n" %
                     (REGION_CHROM, s + 1, e, bp, e - s, 100.0 * bp / (e - s), inreg))

    # --- summary text -------------------------------------------------------
    with open(os.path.join(OUT, "repeat_summary%s.txt" % tag), "w") as fh:
        p = lambda *a: fh.write(" ".join(str(x) for x in a) + "\n")
        p("Annotation table: %s" % table)
        p("Repeat content of chrX:%s-%s (hg38), UCSC rmsk (RepeatMasker)" %
          ("{:,}".format(REGION_START + 1), "{:,}".format(REGION_END)))
        p("")
        p("Region length                 : %s bp" % "{:,}".format(REGION_LEN))
        p("  assembly N (gap) in region  : %s bp" % "{:,}".format(region_n))
        p("  effective (non-N) length    : %s bp" % "{:,}".format(region_eff))
        p("  GC content (of non-N)       : %.2f %%" % (100.0 * region_gc / region_acgt))
        p("")
        p("NOTE: per-class and per-family bp are union-merged WITHIN a class or")
        p("      family only, so they are not additive across classes/families.")
        p("")
        p("Repeat-masked bases in region : %s bp (%.2f %% of non-N)" %
          ("{:,}".format(reg_total), 100.0 * reg_total / region_eff))
        p("  as %% of the full 20 Mb      : %.2f %%" % (100.0 * reg_total / REGION_LEN))
        p("Transposable elements only    : %s bp (%.2f %%)" %
          ("{:,}".format(reg_te), 100.0 * reg_te / region_eff))
        p("    (true union across TE classes; this is the value to quote.")
        p("     Summing the per-class rows instead gives %s bp (%.2f %%),"
          % ("{:,}".format(te_total(reg_by_cls)),
             100.0 * te_total(reg_by_cls) / region_eff))
        p("     which overcounts cross-class overlap by %s bp.)"
          % "{:,}".format(te_total(reg_by_cls) - reg_te))
        p("Number of repeat elements     : %s" % "{:,}".format(len(region_rows)))
        p("")
        p("Baselines (same annotation, union-merged, non-N denominators):")
        p("  chrX  : %.2f %% repeat-masked (%s / %s bp)" %
          (100.0 * chrx_total / chrx_eff, "{:,}".format(chrx_total), "{:,}".format(chrx_eff)))
        p("  genome: %.2f %% repeat-masked (%s / %s bp, chr1-22,X,Y)" %
          (100.0 * gen_all / genome_eff, "{:,}".format(gen_all), "{:,}".format(genome_eff)))
        p("")
        p("Most abundant repeat elements in the region (bp, union-merged):")
        for bp, (cls, fam, name) in top_names:
            p("  %-14s %-14s %-10s %10s bp  %5.2f %%" %
              (name, cls, fam, "{:,}".format(bp), 100.0 * bp / region_eff))

    print(open(os.path.join(OUT, "repeat_summary%s.txt" % tag)).read())


if __name__ == "__main__":
    main()
