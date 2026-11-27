#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Supplementary Data 1(RNA-seq のトラック)を BAM から作る(2026-11-26 版)。

旧版(make_supplementary_data1.py)は、受託先の wig(受託先 BAM → bam2wig 1.6 → log2)から
領域を切り出していた。本版は、自前の nf-core/rnaseq の BAM から同じ手順で作る。

手順(旧版と同じパラメータ):
  1. bam2wig 1.6(M. J. Axtell、https://github.com/MikeAxtell/bam2wig)を
     既定の設定で実行する: -F 3844(unmapped / secondary / QC fail / duplicate / supplementary を除く)、
     -s both(両鎖を合算)、閾値 0、正規化なし。
     bam2wig は CIGAR を解かず、各アラインメントを POS から SEQ の長さだけ数える(mate は別々に数える)。
     領域の端で取りこぼさないよう、-c で領域の前後 10 kb を余分に含めて走らせ、あとで切る。
  2. 塩基ごとに log2(depth + 1) を計算する(受託先のノートブック Making_chrX_plot.ipynb と同じ。
     値の文字列は Python の float の repr)。
  3. chrX:130,000,001-150,000,000 の範囲だけを、同じ値が続く塩基を 1 区間にまとめて bedGraph(.txt)で書く。

使い方:
    python3 make_supplementary_data1_from_bam.py <BAM> <出力 .txt> <作業ディレクトリ>
"""
import hashlib
import math
import os
import subprocess
import sys
import datetime

# bam2wig 1.6 (M. J. Axtell, https://github.com/MikeAxtell/bam2wig).
# Expected on PATH; set BAM2WIG to point at the executable elsewhere.
BAM2WIG = os.environ.get("BAM2WIG", "bam2wig")
CHROM = "chrX"
START, END = 130_000_001, 150_000_000
PAD = 10_000
TRACK = ('track type=bedGraph name="RNA expression (log2)" '
         'description="HCT116 RNA expression log2(count+1), '
         'chrX:130,000,001-150,000,000 (hg38)" visibility=full\n')


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    bam, out, work = sys.argv[1:4]
    os.makedirs(work, exist_ok=True)
    print("日時", datetime.datetime.now().isoformat(timespec="seconds"))
    print("BAM", bam, "サイズ", os.path.getsize(bam))
    print("bam2wig", BAM2WIG, "md5", md5(BAM2WIG))
    locus = "%s:%d-%d" % (CHROM, START - PAD, END + PAD)
    odir = os.path.join(work, "bam2wig_out")
    cmd = ["perl", BAM2WIG, "-c", locus, "-D", odir, bam]
    print("コマンド", " ".join(cmd))
    subprocess.run(cmd, cwd=work, check=True)
    wigs = [f for f in os.listdir(odir) if f.endswith(".wig")]
    if len(wigs) != 1:
        raise SystemExit("wig が 1 つではない: %s" % wigs)
    wig = os.path.join(odir, wigs[0])
    print("wig", wig, "md5", md5(wig))

    # wig は "variableStep chrom=C span=N" の行と "位置 値" の行が交互に並ぶ
    n_runs = covered = 0
    s0 = e = val = None
    with open(wig) as fh, open(out, "w") as fo:
        fo.write(TRACK)

        def flush():
            nonlocal n_runs, covered
            if s0 is not None:
                fo.write("%s\t%d\t%d\t%s\n" % (CHROM, s0, e, val))
                n_runs += 1
                covered += e - s0

        span = chrom = None
        for line in fh:
            if line.startswith("track"):
                continue
            if line.startswith("variableStep"):
                kv = dict(x.split("=") for x in line.split()[1:])
                chrom, span = kv["chrom"], int(kv["span"])
                continue
            if chrom != CHROM:
                raise SystemExit("想定外の染色体: %s" % chrom)
            a, b = line.split()
            p0, depth = int(a), float(b)
            v = repr(math.log2(depth + 1))
            lo, hi = max(p0, START), min(p0 + span - 1, END)   # 1-based、閉区間
            if lo > hi:
                continue
            if s0 is not None and lo == e + 1 and v == val:
                e = hi
            else:
                flush()
                s0, e, val = lo - 1, hi, v
        flush()
    print("出力", out, "区間数", n_runs, "カバー塩基", covered,
          "サイズ", os.path.getsize(out), "md5", md5(out))


if __name__ == "__main__":
    main()
