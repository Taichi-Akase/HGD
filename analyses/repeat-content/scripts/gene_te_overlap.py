#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""20 Mb 領域で「遺伝子領域」と「トランスポゾン」がどれだけ重なるかを測る。

repeat_content.py はクラスごとに union マージした bp を出すので、クラス別の値を
足すと、別クラスの注釈が重なった塩基を二重に数える。ここでは領域全体を 1 本の
マスクに塗って**真の union** を数える。したがって

  - 全リピートの bp は repeat_content.py と一致する(12,681,878 bp)
  - トランスポゾンの bp は repeat_content.py の TOTAL_transposable_elements より
    22,503 bp 少ない(62.44 % → 62.32 %)。少ないほうが正しい。

遺伝子領域は GENCODE v47 basic の gene 行(全 biotype)を union マージしたもの。
エキソン・イントロンの別は見ていない(エキソン注釈がリポジトリ内に無いため)。

使い方:
    python3 scripts/gene_te_overlap.py

出力は out/gene_te_overlap.txt と標準出力。
"""
import gzip
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(BASE, "..", ".."))
RMSK = os.path.join(BASE, "data", "rmskOutCurrent.txt.gz")
GENES = os.path.join(ROOT, "shared", "gencode_v47",
                     "gencode_v47_basic_chrX_genes.gtf")
OUT = os.path.join(BASE, "out", "gene_te_overlap.txt")

CHROM = "chrX"
START, END = 130_000_001, 150_000_000
LENGTH = END - START + 1
N_IN_REGION = 50_000                      # アセンブリ N。repeat_content.py と同じ
EFFECTIVE = LENGTH - N_IN_REGION          # 19,950,000 bp
TE_CLASSES = {"SINE", "LINE", "LTR", "DNA", "Retroposon", "RC"}


def masks():
    """リピート全体・トランスポゾン・遺伝子領域の 3 つのマスクを塗る。"""
    rep = bytearray(LENGTH)
    te = bytearray(LENGTH)
    with gzip.open(RMSK, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[5] != CHROM:
                continue
            s, e = int(f[6]) + 1, int(f[7])       # 0-based 半開 → 1-based 閉
            if e < START or s > END:
                continue
            a, b = max(s, START) - START, min(e, END) - START + 1
            rep[a:b] = b"\x01" * (b - a)
            if f[11].split("?")[0] in TE_CLASSES:
                te[a:b] = b"\x01" * (b - a)

    gene = bytearray(LENGTH)
    with open(GENES) as fh:
        for line in fh:
            f = line.split("\t")
            s, e = int(f[3]), int(f[4])
            if e < START or s > END:
                continue
            a, b = max(s, START) - START, min(e, END) - START + 1
            gene[a:b] = b"\x01" * (b - a)
    return rep, te, gene


def te_union_baselines():
    """chrX とゲノム(chr1-22,X,Y)のトランスポゾン union を区間マージで数える。

    repeat_summary*.txt の TOTAL_transposable_elements はクラス別の総和なので
    わずかに過大。ここで出す union がクラスをまたぐ重なりを除いた正しい値。
    """
    from array import array
    from collections import defaultdict

    keep = {"chr%s" % c for c in list(map(str, range(1, 23))) + ["X", "Y"]}
    iv = defaultdict(lambda: array("l"))
    with gzip.open(RMSK, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[5] not in keep or f[11].split("?")[0] not in TE_CLASSES:
                continue
            iv[f[5]].extend((int(f[6]), int(f[7])))

    total = 0
    chrx = 0
    for c, a in iv.items():
        u = 0
        cs = ce = None
        for s, e in sorted(zip(a[0::2], a[1::2])):
            if cs is None:
                cs, ce = s, e
            elif s <= ce:
                ce = max(ce, e)
            else:
                u += ce - cs
                cs, ce = s, e
        u += ce - cs
        total += u
        if c == "chrX":
            chrx = u
    return chrx, total


def main():
    rep, te, gene = masks()
    r, t, g = sum(rep), sum(te), sum(gene)
    both = sum(1 for i in range(LENGTH) if gene[i] and te[i])

    f = lambda x: format(x, ",")
    pct = lambda x: 100.0 * x / EFFECTIVE          # 分母は非 N の有効長
    lines = [
        "chrX:%s-%s (hg38) における遺伝子領域とトランスポゾンの重なり" % (f(START), f(END)),
        "注釈: UCSC rmskOutCurrent (RepeatMasker v4.0.7 / Dfam 2.0)、",
        "      GENCODE v47 basic の gene 行(全 biotype)",
        "分母: 非 N の有効長 %s bp" % f(EFFECTIVE),
        "",
        "リピート全体          : %13s bp  %6.2f %%" % (f(r), pct(r)),
        "トランスポゾン(union): %13s bp  %6.2f %%" % (f(t), pct(t)),
        "遺伝子領域(union)    : %13s bp  %6.2f %%" % (f(g), pct(g)),
        "遺伝子間              : %13s bp  %6.2f %%" % (f(EFFECTIVE - g), pct(EFFECTIVE - g)),
        "",
        "遺伝子領域 かつ TE    : %13s bp  %6.2f %%" % (f(both), pct(both)),
        "  遺伝子領域のうち TE : %6.2f %%" % (100.0 * both / g),
        "  TE のうち遺伝子領域 : %6.2f %%" % (100.0 * both / t),
        "  遺伝子間のうち TE   : %6.2f %%" % (100.0 * (t - both) / (EFFECTIVE - g)),
        "",
        "遺伝子領域 %.2f %% + TE %.2f %% = %.2f %%(100 %% を超える = 両者は排他でない)"
        % (pct(g), pct(t), pct(g) + pct(t)),
        "TE を除いた遺伝子領域 : %13s bp  %6.2f %%" % (f(g - both), pct(g - both)),
    ]

    chrx, genome = te_union_baselines()
    CHRX_NONN, GENOME_NONN = 154_893_029, 2_937_659_104   # repeat_summary と同じ
    lines += [
        "",
        "トランスポゾン union の比較対象(いずれも非 N 基準):",
        "  対象領域 : %6.2f %%(repeat_summary のクラス別総和 62.44 %%)" % pct(t),
        "  chrX     : %6.2f %%(同 62.09 %%)" % (100.0 * chrx / CHRX_NONN),
        "  genome   : %6.2f %%(同 53.28 %%)" % (100.0 * genome / GENOME_NONN),
        "  → 領域と chrX はトランスポゾン含量でほぼ同じ。",
    ]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    with open(OUT, "w") as out:
        out.write(text)
    print("書き出し:", OUT)


if __name__ == "__main__":
    main()
