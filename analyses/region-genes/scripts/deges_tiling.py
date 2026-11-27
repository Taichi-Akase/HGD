#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DEGES で評価した 11 区間が 20 Mb を隙間なく覆うかを確かめる。

`count_ieg_genes.py` は必須遺伝子座を「IEG の隙間」として出すので、定義上
隙間は生じない。ここでは**必須遺伝子座もそれぞれ固有の sgRNA 対から独立に**
計算し、11 区間を座標順に並べて隙間と重なりを数える。

Abstract の "gap-free, tile-by-tile essentiality screen" という記述に対する
検証であり、結果は隙間 2 か所・合計 24,122 bp(20 Mb の 0.121 %)。
査読者も Supplementary Table の sgRNA 座標から同じ計算に到達できる。

使い方:
    python3 scripts/deges_tiling.py

出力:
    out/deges_tiling.csv       11 区間を座標順に並べたもの
    out/deges_tiling_gaps.csv  隙間と重なりの一覧
"""
import csv
import os

from count_ieg_genes import GRNA, PAIRS, cut_left, load_genes, OUT

# 必須遺伝子座の sgRNA 対。IEG の隙間ではなく、固有の対から独立に計算する。
ESSENTIAL_PAIRS = [
    ("AIFM1 locus",   "pgx0041", "pgx0188"),
    ("RBMX2 locus",   "pgx0050", "pgx0056"),
    ("MMGT1 locus",   "pgx0057", "pgx0063"),
    ("HTATSF1 locus", "pgx0189", "pgx0071"),
    ("RBMX locus",    "pgx0074", "pgx0193"),
]

# count_ieg_genes.py の GRNA に無い 3 本を足す
EXTRA_GRNA = {
    "pgx0041": (130_128_084, 130_128_106, "+"),   # AIFM1 Cen
    "pgx0071": (136_517_596, 136_517_618, "-"),   # HTATSF1 Tel
    "pgx0074": (136_811_931, 136_811_953, "-"),   # RBMX Cen
    "pgx0193": (136_885_293, 136_885_315, "+"),   # RBMX Tel
}
GRNA.update(EXTRA_GRNA)

EXPECTED_GAPS = [
    ("gap", 130_121_944, 130_128_100, 6_157),
    ("gap", 136_517_602, 136_535_566, 17_965),
    ("overlap", 136_811_937, 136_847_452, 35_516),
    ("overlap", 136_884_287, 136_885_309, 1_023),
]


def intervals():
    """11 区間を (名前, start, end, cen gRNA, tel gRNA) で座標順に返す。"""
    out = []
    for name, cen, tel in list(PAIRS) + ESSENTIAL_PAIRS:
        out.append((name, cut_left(cen) + 1, cut_left(tel), cen, tel))
    out.sort(key=lambda r: r[1])
    return out


def main():
    iv = intervals()
    genes = load_genes()

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "deges_tiling.csv")
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["interval_name", "start", "end", "length_bp",
                    "source_gRNA_cen", "source_gRNA_tel"])
        for name, lo, hi, cen, tel in iv:
            w.writerow([name, lo, hi, hi - lo + 1, cen, tel])
    print("書き出し:", p)

    # --- 隙間と重なり ---
    found = []
    for (na, _, ea, _, _), (nb, sb, _, _, _) in zip(iv, iv[1:]):
        if sb > ea + 1:
            found.append(("gap", ea + 1, sb - 1, na, nb))
        elif sb <= ea:
            found.append(("overlap", sb, ea, na, nb))

    def gene_names(lo, hi):
        hit = [g for g in genes if not (g["hi"] < lo or g["lo"] > hi)]
        return "; ".join("%s(%s)" % (g["sym"] or g["gid"], g["biotype"]) for g in hit)

    p = os.path.join(OUT, "deges_tiling_gaps.csv")
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["kind", "start", "end", "length_bp",
                    "between_a", "between_b", "overlapping_genes"])
        for kind, lo, hi, a, b in found:
            w.writerow([kind, lo, hi, hi - lo + 1, a, b, gene_names(lo, hi)])
    print("書き出し:", p)

    # --- 画面表示 ---
    print()
    print("%-16s %13s %13s %12s  %s" % ("区間", "開始", "終了", "長さ(bp)", "gRNA"))
    for name, lo, hi, cen, tel in iv:
        print("%-16s %13s %13s %12s  %s / %s"
              % (name, format(lo, ","), format(hi, ","),
                 format(hi - lo + 1, ","), cen, tel))

    gaps = [f for f in found if f[0] == "gap"]
    total_gap = sum(hi - lo + 1 for _, lo, hi, _, _ in gaps)
    print()
    print("隙間 %d か所、合計 %s bp(20 Mb の %.3f %%)"
          % (len(gaps), format(total_gap, ","), 100.0 * total_gap / 20_000_000))
    for kind, lo, hi, a, b in found:
        print("  %-8s %13s-%-13s %10s bp  %s | %s"
              % (kind, format(lo, ","), format(hi, ","),
                 format(hi - lo + 1, ","), a, b))
        g = gene_names(lo, hi)
        if g:
            print("           遺伝子: %s" % g)

    got = [(k, lo, hi, hi - lo + 1) for k, lo, hi, _, _ in found]
    if got != EXPECTED_GAPS:
        raise SystemExit("\n期待値と一致しない:\n  実測 %s\n  期待 %s"
                         % (got, EXPECTED_GAPS))
    print("\n期待値と一致。")


if __name__ == "__main__":
    main()
