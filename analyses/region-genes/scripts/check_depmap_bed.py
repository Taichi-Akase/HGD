#!/usr/bin/env python3
"""DepMap-24Q4_MANE の BED に漏れがないかを、元データと突き合わせて検査する。

元データ
  raw/DepMap_CRISPRGeneEffect_24Q4_20250413downloaded.csv  全細胞株の gene effect
  DepMap_CRISPRGeneEffect_24Q4_HCT116_ACH-000971_...tsv    HCT116 を抜いたもの
  hg38_MANE_gene_symbol_bed12_20250413.bed                 MANE Select の座標
検査対象
  DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed          上の 2 つを結合したもの
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))
RAW = os.path.join(DATA, "DepMap_CRISPRGeneEffect_24Q4_20250413downloaded.csv")
TSV = os.path.join(DATA, "DepMap_CRISPRGeneEffect_24Q4_HCT116_ACH-000971_ver1.0_20250413.tsv")
MANE = os.path.join(DATA, "hg38_MANE_gene_symbol_bed12_20250413.bed")
BED = os.path.join(DATA, "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed")

TOL = 1e-9


def load_raw_symbols():
    with open(RAW) as fo:
        hdr = next(csv.reader(fo))
    return {h.split(" (")[0].strip() for h in hdr[1:]}


def load_tsv():
    out = {}
    with open(TSV) as fo:
        r = csv.reader(fo, delimiter="\t")
        next(r)
        for row in r:
            # HCT116 で値が欠損している遺伝子は空欄になっている
            out[row[0]] = float(row[1]) if row[1] else None
    return out


def load_bed_names(path, namefn):
    rows = []
    for line in open(path):
        if line.startswith(("track", "browser", "#")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        rows.append((namefn(f[3]), f[0], int(f[1]) + 1, int(f[2])))
    return rows


def main():
    raw = load_raw_symbols()
    tsv = load_tsv()
    mane_rows = load_bed_names(MANE, lambda n: n)
    bed_rows = load_bed_names(BED, lambda n: n.rpartition("_")[0])

    mane = {}
    for n, c, s, e in mane_rows:
        mane.setdefault(n, []).append((c, s, e))
    bed = {}
    for n, c, s, e in bed_rows:
        bed.setdefault(n, []).append((c, s, e))

    # bed の score 部分
    bed_score = {}
    bed_noscore = set()
    for line in open(BED):
        if line.startswith("track"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        sym, _, sc = f[3].rpartition("_")
        if sc:
            bed_score[sym] = float(sc)
        else:
            bed_noscore.add(sym)

    fail = 0

    def check(label, ok, detail=""):
        nonlocal fail
        print(f"[{'OK  ' if ok else 'FAIL'}] {label}" + (f"  {detail}" if detail else ""))
        if not ok:
            fail += 1

    print(f"raw(全細胞株)の遺伝子    {len(raw):>7,}")
    print(f"HCT116 抽出 tsv の遺伝子   {len(tsv):>7,}")
    print(f"MANE Select の BED の行    {len(mane_rows):>7,}  ユニーク名 {len(mane):,}")
    print(f"DepMap-24Q4 BED の行       {len(bed_rows):>7,}  ユニーク名 {len(bed):,}")
    print()

    check("抽出 tsv の遺伝子集合が raw と一致", set(tsv) == raw,
          f"raw のみ {len(raw - set(tsv))}、tsv のみ {len(set(tsv) - raw)}")

    # 1) MANE にあり DepMap に値があるのに BED に載っていない遺伝子(= 真の漏れ)
    scored = {g for g, v in tsv.items() if v is not None}
    should_be = set(mane) & set(tsv)
    lost = sorted(should_be - set(bed))
    check("DepMap に値のある MANE 遺伝子がすべて BED にある", not lost,
          f"漏れ {len(lost)} 件: {lost[:20]}")

    # 2) BED にあるが score が空、しかし tsv には値がある(= 結合漏れ)
    lost_score = sorted(g for g in bed_noscore if tsv.get(g) is not None)
    check("score が空の行は tsv でも欠損", not lost_score,
          f"値があるのに空 {len(lost_score)} 件: {lost_score[:20]}")
    # 逆に、tsv で欠損なのに BED に値が入っていないか
    phantom = sorted(g for g in bed_score if g in tsv and tsv[g] is None)
    check("tsv で欠損の遺伝子に BED が値を付けていない", not phantom,
          f"{len(phantom)} 件: {phantom[:10]}")
    print(f"       (tsv 側の欠損 {sum(1 for v in tsv.values() if v is None):,} 件、"
          f"BED 側の空 score {len(bed_noscore):,} 件)")

    # 3) BED の score が tsv の値と一致するか
    mismatch = [
        (g, v, tsv[g]) for g, v in bed_score.items()
        if tsv.get(g) is not None and abs(v - tsv[g]) > TOL
    ]
    orphan = sorted(g for g in bed_score if g not in tsv)
    check("BED の score が tsv の値と一致", not mismatch, f"不一致 {len(mismatch)} 件: {mismatch[:5]}")
    check("BED の score に tsv 由来でない値がない", not orphan, f"{len(orphan)} 件: {orphan[:10]}")

    # 4) BED に MANE 以外の座標が混ざっていないか
    extra = sorted(set(bed) - set(mane))
    check("BED の遺伝子はすべて MANE の BED に存在", not extra, f"{len(extra)} 件: {extra[:10]}")

    # 5) 座標が MANE と一致するか
    coord_bad = []
    for n, locs in bed.items():
        if n not in mane:
            continue
        if sorted(locs) != sorted(mane[n])[: len(locs)] and set(locs) - set(mane[n]):
            coord_bad.append(n)
    check("BED の座標が MANE の BED と一致", not coord_bad,
          f"不一致 {len(coord_bad)} 件: {coord_bad[:10]}")

    # 6) 重複
    dup_bed = sorted(n for n, v in bed.items() if len(v) > 1)
    dup_mane = sorted(n for n, v in mane.items() if len(v) > 1)
    print()
    print(f"同名が複数行ある遺伝子: BED {len(dup_bed)} 件、MANE {len(dup_mane)} 件")
    print(f"  BED の例: {dup_bed[:10]}")

    # 7) 取りこぼしの内訳(漏れではなく原理的に載らないもの)
    print()
    print("BED に載らない遺伝子の内訳")
    print(f"  MANE にあるが DepMap のリストにない        {len(set(mane) - set(tsv)):>6,}")
    print(f"  DepMap にあるが HCT116 の値が欠損          {len(set(mane) & set(tsv)) - len(set(mane) & scored):>6,}")
    print(f"  DepMap にあるが MANE に座標がない         {len(set(tsv) - set(mane)):>6,}")
    only_tsv = sorted(set(tsv) - set(mane))
    print(f"    例: {only_tsv[:10]}")

    print()
    if fail:
        print(f"検査結果: {fail} 項目が不合格")
        sys.exit(1)
    print("検査結果: 全項目合格。BED に漏れはない。")


if __name__ == "__main__":
    main()
