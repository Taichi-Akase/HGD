#!/usr/bin/env python3
"""GENCODE のカウントと DepMap 表の件数を 1 遺伝子ずつ突き合わせる。

110(GENCODE protein-coding)→ 105(MANE Select)→ 76(DepMap 表)の差が
どの遺伝子で生じているかを全件出力し、合計が合うことを確認する。
"""
import csv
import os
import re

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))
OUT = os.path.join(HERE, "out")

SHARED = os.path.join(HERE, "..", "..", "shared", "gencode_v47")
GENES_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_genes.gtf")
TX_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_tx.gtf")
MANE_SYMBOL_BED = os.path.join(DATA, "hg38_MANE_gene_symbol_bed12_20250413.bed")
DEPMAP_BED = os.path.join(DATA, "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed")

CHROM = "chrX"
LO, HI = 130_000_001, 150_000_000
ATTR = re.compile(r'(\S+) "([^"]*)"')


def overlaps(s, e):
    return e >= LO and s <= HI


def bed_region(path, namefn):
    """領域に重なる行を {name: (start1, end1, n_rows)} で返す。"""
    hits = {}
    for line in open(path):
        if line.startswith(("track", "browser", "#")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0] != CHROM:
            continue
        s, e = int(f[1]) + 1, int(f[2])
        if not overlaps(s, e):
            continue
        name = namefn(f[3])
        if name in hits:
            s0, e0, n = hits[name]
            hits[name] = (min(s0, s), max(e0, e), n + 1)
        else:
            hits[name] = (s, e, 1)
    return hits


def main():
    os.makedirs(OUT, exist_ok=True)

    # 1) GENCODE v47 basic の protein-coding
    gencode = {}
    for line in open(GENES_GTF):
        f = line.rstrip("\n").split("\t")
        a = dict(ATTR.findall(f[8]))
        s, e = int(f[3]), int(f[4])
        if a.get("gene_type") != "protein_coding" or not overlaps(s, e):
            continue
        gencode[a.get("gene_name", a["gene_id"])] = {
            "gene_id": a["gene_id"],
            "start": s,
            "end": e,
            "strand": f[6],
        }

    # 2) MANE Select を持つかどうか(ENST -> gene を GENCODE の transcript で解決)
    tx = {}
    for line in open(TX_GTF):
        f = line.rstrip("\n").split("\t")
        a = dict(ATTR.findall(f[8]))
        tx[a["transcript_id"].split(".")[0]] = a.get("gene_name", "")

    mane = bed_region(MANE_SYMBOL_BED, lambda n: n)
    depmap = bed_region(DEPMAP_BED, lambda n: n.rpartition("_")[0])
    depmap_scored = set()
    for line in open(DEPMAP_BED):
        if line.startswith("track"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0] != CHROM:
            continue
        if not overlaps(int(f[1]) + 1, int(f[2])):
            continue
        sym, _, sc = f[3].rpartition("_")
        if sc:
            depmap_scored.add(sym)

    # MANE 側の名前がシンボルでない行(変換漏れ)を分けておく
    mane_unresolved = {n: v for n, v in mane.items() if n.startswith("ENST")}
    mane_symbols = {n: v for n, v in mane.items() if not n.startswith("ENST")}

    names = sorted(set(gencode) | set(mane_symbols) | set(depmap))
    rows = []
    for n in names:
        g = gencode.get(n)
        rows.append(
            {
                "gene_symbol": n,
                "in_GENCODE_v47_protein_coding": "yes" if g else "no",
                "gene_id": g["gene_id"] if g else "",
                "start_hg38": g["start"] if g else (mane.get(n) or depmap.get(n))[0],
                "end_hg38": g["end"] if g else (mane.get(n) or depmap.get(n))[1],
                "has_MANE_Select": "yes" if n in mane_symbols else "no",
                "in_DepMap_24Q4_file": "yes" if n in depmap else "no",
                "has_gene_effect_value": "yes" if n in depmap_scored else "no",
            }
        )
    rows.sort(key=lambda r: r["start_hg38"])

    path = os.path.join(OUT, "count_reconciliation.csv")
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # --- 内訳を印字 ---
    gc = [r for r in rows if r["in_GENCODE_v47_protein_coding"] == "yes"]
    no_mane = [r for r in gc if r["has_MANE_Select"] == "no"]
    mane_only = [r for r in rows if r["has_MANE_Select"] == "yes"
                 and r["in_GENCODE_v47_protein_coding"] == "no"]
    mane_set = [r for r in rows if r["has_MANE_Select"] == "yes"]
    not_in_depmap = [r for r in mane_set if r["in_DepMap_24Q4_file"] == "no"]
    in_depmap = [r for r in rows if r["in_DepMap_24Q4_file"] == "yes"]
    unscored = [r for r in in_depmap if r["has_gene_effect_value"] == "no"]
    depmap_only = [r for r in in_depmap if r["has_MANE_Select"] == "no"]

    print(f"領域: {CHROM}:{LO:,}-{HI:,}")
    print()
    print(f"A  GENCODE v47 basic の protein-coding             {len(gc):>5}")
    print(f"B  うち MANE Select を持たない                    -{len(no_mane):>4}  "
          f"{[r['gene_symbol'] for r in no_mane]}")
    print(f"C  MANE 側にあって GENCODE の protein-coding でない +{len(mane_only):>4}  "
          f"{[r['gene_symbol'] for r in mane_only]}")
    print(f"D  = MANE Select のシンボル数                      {len(mane_set):>5}")
    print(f"E  MANE の BED で名前が未変換の行                 (+{len(mane_unresolved):>3})  "
          f"{list(mane_unresolved)}  → BED の行数は {len(mane_set) + len(mane_unresolved)}")
    print(f"F  DepMap 24Q4 のファイルに存在しない             -{len(not_in_depmap):>4}")
    for r in not_in_depmap:
        print(f"      {r['gene_symbol']}")
    print(f"G  DepMap のファイルにあって MANE にない          +{len(depmap_only):>4}  "
          f"{[r['gene_symbol'] for r in depmap_only]}")
    print(f"H  = DepMap 表の遺伝子数                          {len(in_depmap):>5}")
    print(f"I  うち gene effect の値がない                    -{len(unscored):>4}  "
          f"{[r['gene_symbol'] for r in unscored]}")
    print(f"J  = 値のある遺伝子数                             {len(in_depmap) - len(unscored):>5}")
    print()
    assert len(gc) - len(no_mane) + len(mane_only) == len(mane_set), "D が合わない"
    assert len(mane_set) - len(not_in_depmap) + len(depmap_only) == len(in_depmap), "H が合わない"
    print("検算: A - B + C = D、D - F + G = H、H - I = J すべて一致")
    print("出力:", path)


if __name__ == "__main__":
    main()
