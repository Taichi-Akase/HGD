#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""20 Mb 欠失領域を IEG 6 区間 + 必須遺伝子座 5 区間に分け、遺伝子を 1 つずつ割り当てる。

ドラフトの「43 and 42 genes within IEG#3 and IEG#6」を裏付ける表が論文にも
リポジトリにも無かったので、GENCODE v47 から独立に数え直して正本にする。

`count_reconciliation.csv` は丸めた領域(chrX:130,000,001-150,000,000)の中しか
持たず、IEG#1 の左端 129,996,266 と IEG#6 の右端 150,004,236 の外側を数えられない。
そのためここでは GTF を直接読む。

区間の境界は sgRNA の切断点。Supplementary Table の 23-mer(protospacer + PAM)の
座標から、- 鎖なら start+5 と start+6 の間、+ 鎖なら end-6 と end-5 の間で切れる
(`Genotyping/chrX_del_genotyping/README.md` の「PAM から 3 bp」の記述を式にしたもの。
- 鎖は README の 2 例と一致。+ 鎖は対称性からの導出で、1-2 bp の不確かさがある)。

使い方:
    python3 scripts/count_ieg_genes.py

出力:
    out/ieg_gene_counts.csv      区間ごとの遺伝子数
    out/ieg_gene_assignment.csv  遺伝子ごとの割り当て(全 biotype)
"""
import csv
import os
import re
from collections import OrderedDict

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHARED = os.path.join(HERE, "..", "..", "shared", "gencode_v47")
GENES_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_genes.gtf")
TX_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_tx.gtf")
OUT = os.path.join(HERE, "out")

ROUND = (130_000_001, 150_000_000)      # 図表で使う丸めた領域

# Supplementary Table の sgRNA/Cas9 発現プラスミド。23-mer の座標と鎖。
# 空欄 3 件は Comment の「Same sgRNA as ...」の参照先で埋めてある。
GRNA = {
    "pgx0204": (129_996_260, 129_996_282, "-"),   # IEG#1 Cen / 20 Mb Cen
    "pgx0208": (130_121_927, 130_121_949, "+"),   # IEG#1 Tel
    "pgx0188": (130_194_709, 130_194_731, "-"),   # AIFM1 Tel  = IEG#2 Cen
    "pgx0050": (130_399_109, 130_399_131, "-"),   # RBMX2 Cen  = IEG#2 Tel
    "pgx0056": (130_432_083, 130_432_105, "-"),   # RBMX2 Tel  = IEG#3 Cen
    "pgx0057": (135_944_801, 135_944_823, "-"),   # MMGT1 Cen  = IEG#3 Tel
    "pgx0063": (136_051_487, 136_051_509, "-"),   # MMGT1 Tel  = IEG#4 Cen
    "pgx0189": (136_480_504, 136_480_526, "-"),   # HTATSF1 Cen= IEG#4 Tel
    "pgx0229": (136_535_550, 136_535_572, "+"),   # IEG#5 Cen
    "pgx0231": (136_847_447, 136_847_469, "-"),   # IEG#5 Tel
    "pgx0211": (136_884_270, 136_884_292, "+"),   # IEG#6 Cen
    "pgx0216": (150_004_231, 150_004_253, "-"),   # IEG#6 Tel / 20 Mb Tel
}

PAIRS = [("IEG#1", "pgx0204", "pgx0208"), ("IEG#2", "pgx0188", "pgx0050"),
         ("IEG#3", "pgx0056", "pgx0057"), ("IEG#4", "pgx0063", "pgx0189"),
         ("IEG#5", "pgx0229", "pgx0231"), ("IEG#6", "pgx0211", "pgx0216")]

# IEG の隙間に入る必須遺伝子座。並び順は座標順。
ESSENTIAL = ["AIFM1 locus", "RBMX2 locus", "MMGT1 locus",
             "HTATSF1 locus", "RBMX locus"]

# 期待値。ずれたら実装か入力が変わったということなので止める。
EXPECTED = {           # 区間: (protein-coding 完全内包, うち MANE Select あり)
    "IEG#1": (1, 1), "AIFM1 locus": (2, 2), "IEG#2": (3, 3),
    "RBMX2 locus": (1, 1), "IEG#3": (47, 43), "MMGT1 locus": (2, 2),
    "IEG#4": (3, 3), "HTATSF1 locus": (2, 2), "IEG#5": (2, 2),
    "RBMX locus": (1, 1), "IEG#6": (44, 42),
}


def cut_left(name):
    """切断点のすぐ左の塩基。欠失はセントロメリック側で +1 から始まり、テロメリック側はここで終わる。"""
    s, e, strand = GRNA[name]
    return s + 5 if strand == "-" else e - 6


def build_bins():
    """11 区間を座標順に返す。[(名前, start, end), ...]"""
    ieg = OrderedDict((n, (cut_left(c) + 1, cut_left(t))) for n, c, t in PAIRS)
    bins = []
    prev = None
    gaps = iter(ESSENTIAL)
    for name, (lo, hi) in ieg.items():
        if prev is not None:
            if prev + 1 > lo - 1:
                raise SystemExit("IEG が隣接していて隙間が無い: %s" % name)
            bins.append((next(gaps), prev + 1, lo - 1))
        bins.append((name, lo, hi))
        prev = hi
    rest = list(gaps)
    if rest:
        raise SystemExit("必須遺伝子座の数が隙間と合わない。余り: %s" % rest)
    return ieg, bins


def load_genes():
    """GENCODE の gene レコードと、MANE Select を持つ gene_id の集合を読む。"""
    mane = set()
    with open(TX_GTF) as fh:
        for line in fh:
            if 'tag "MANE_Select"' in line:
                mane.add(re.search(r'gene_id "([^"]+)"', line).group(1))

    genes = []
    with open(GENES_GTF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "gene":
                continue
            a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
            genes.append({
                "sym": a.get("gene_name", ""),
                "gid": a["gene_id"],
                "lo": int(f[3]),
                "hi": int(f[4]),
                "biotype": a.get("gene_type", ""),
                "mane": a["gene_id"] in mane,
            })
    genes.sort(key=lambda g: (g["lo"], g["hi"]))
    return genes


def main():
    ieg, bins = build_bins()
    whole = (ieg["IEG#1"][0], ieg["IEG#6"][1])
    genes = load_genes()

    # --- 遺伝子ごとの割り当て ---
    rows = []
    for g in genes:
        if g["hi"] < min(whole[0], ROUND[0]) or g["lo"] > max(whole[1], ROUND[1]):
            continue
        assigned = "outside"
        for name, lo, hi in bins:
            if g["lo"] >= lo and g["hi"] <= hi:
                assigned = name
                break
        else:
            touched = [n for n, lo, hi in bins if not (g["hi"] < lo or g["lo"] > hi)]
            if touched:
                assigned = "straddles:" + "/".join(touched)
        rows.append({
            "gene_symbol": g["sym"], "gene_id": g["gid"],
            "start": g["lo"], "end": g["hi"], "biotype": g["biotype"],
            "has_MANE_Select": "yes" if g["mane"] else "no",
            "assigned_interval": assigned,
        })

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "ieg_gene_assignment.csv")
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("書き出し:", p, "(%d 行、全 biotype)" % len(rows))

    # --- 区間ごとの集計 ---
    def tally(lo, hi):
        pc_in = pc_st = mane_in = all_in = all_st = 0
        for g in genes:
            if g["hi"] < lo or g["lo"] > hi:
                continue
            contained = g["lo"] >= lo and g["hi"] <= hi
            if contained:
                all_in += 1
            else:
                all_st += 1
            if g["biotype"] == "protein_coding":
                if contained:
                    pc_in += 1
                    if g["mane"]:
                        mane_in += 1
                else:
                    pc_st += 1
        return pc_in, pc_st, mane_in, all_in, all_st

    out = []
    tot = [0, 0, 0, 0, 0]
    bad = []
    for name, lo, hi in bins:
        t = tally(lo, hi)
        out.append(dict(interval=name, start=lo, end=hi, length_bp=hi - lo + 1,
                        protein_coding_contained=t[0], protein_coding_straddling=t[1],
                        MANE_Select_contained=t[2],
                        all_biotypes_contained=t[3], all_biotypes_straddling=t[4]))
        for i in range(5):
            tot[i] += t[i]
        if name in EXPECTED and (t[0], t[2]) != EXPECTED[name]:
            bad.append("%s: 実測 %d/%d 期待 %d/%d"
                       % (name, t[0], t[2], *EXPECTED[name]))

    for label, (lo, hi) in (("11 intervals (subtotal)", (None, None)),
                            ("20 Mb deletion (whole)", whole),
                            ("rounded region", ROUND)):
        if lo is None:
            out.append(dict(interval=label, start="", end="", length_bp="",
                            protein_coding_contained=tot[0],
                            protein_coding_straddling=tot[1],
                            MANE_Select_contained=tot[2],
                            all_biotypes_contained=tot[3],
                            all_biotypes_straddling=tot[4]))
            continue
        t = tally(lo, hi)
        out.append(dict(interval=label, start=lo, end=hi, length_bp=hi - lo + 1,
                        protein_coding_contained=t[0], protein_coding_straddling=t[1],
                        MANE_Select_contained=t[2],
                        all_biotypes_contained=t[3], all_biotypes_straddling=t[4]))

    p = os.path.join(OUT, "ieg_gene_counts.csv")
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print("書き出し:", p)

    # --- 画面表示 ---
    print()
    print("%-24s %13s %13s %12s %7s %7s %7s"
          % ("区間", "開始", "終了", "長さ(bp)", "PC", "MANE", "跨ぐ"))
    for r in out:
        print("%-24s %13s %13s %12s %7s %7s %7s"
              % (r["interval"],
                 format(r["start"], ",") if r["start"] != "" else "",
                 format(r["end"], ",") if r["end"] != "" else "",
                 format(r["length_bp"], ",") if r["length_bp"] != "" else "",
                 r["protein_coding_contained"], r["MANE_Select_contained"],
                 r["protein_coding_straddling"]))

    straddlers = [r for r in rows
                  if r["assigned_interval"].startswith("straddles")
                  and r["biotype"] == "protein_coding"]
    print("\n区間の境界を跨ぐ protein-coding:")
    for r in straddlers:
        print("    %-12s %13s-%-13s MANE=%s  %s"
              % (r["gene_symbol"], format(r["start"], ","), format(r["end"], ","),
                 r["has_MANE_Select"], r["assigned_interval"]))

    if bad:
        raise SystemExit("\n期待値と一致しない:\n  " + "\n  ".join(bad))
    print("\n期待値と一致(11 区間すべて)。")


if __name__ == "__main__":
    main()
