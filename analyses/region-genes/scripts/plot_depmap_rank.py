#!/usr/bin/env python3
"""chrX:130,000,001-150,000,000 の DepMap gene effect(HCT116)のランク順ドットプロット。

入力は論文用の表 out/Table_chrX_130-150Mb_DepMap_gene_effect.csv(make_depmap_table.py が作る)。
20 Mb に完全に含まれる遺伝子(position_in_region == "fully within")のうち、
gene effect の値がある 69 遺伝子を昇順に並べ、x = ランク、y = gene effect をプロットする。
左の切断点を跨ぐ BCORL1 は表には載るが、論文の母数(109 / 69)に合わせて描かない
(2026-11-27 から。それまでは BCORL1 を含む 70 点で、その版は out/depmap_rank_plot/00_log/)。
閾値線は引かない。上位 6 遺伝子にだけ遺伝子名を付ける。

出力は out/depmap_rank_plot/ に PDF と PNG。
  形: square / portrait / landscape
  色: plain(全点黒) / enji(上位 6 遺伝子を臙脂色)
  基準線: nolines(なし) / ref(DepMap FAQ の -0.5 と -1 に灰色の破線)
  末尾の _69 は点の数。BCORL1 を含む 70 点の旧版(末尾なし)と区別する(2026-11-27 から)。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(HERE, "out", "Table_chrX_130-150Mb_DepMap_gene_effect.csv")
OUT = os.path.join(HERE, "out", "depmap_rank_plot")

N_LABEL = 6
N_EXPECTED = 69           # 109 protein-coding のうち DepMap のスコアがあるもの(Methods と同じ)
ENJI = "#B3424A"          # 臙脂色
DOT = "#1A1A1A"
# DepMap の FAQ が目安として挙げる値(-0.5 で depletion、-1 で強い殺傷)
REF_LINES = [(-0.5, "−0.5  depleted"), (-1.0, "−1.0  strongly killed")]

# フォントは Helvetica、字の大きさは 5-7 pt に収める
def ensure_helvetica_oblique():
    """macOS の Helvetica.ttc は Oblique が face 2 にあり、matplotlib は Regular しか
    拾わない。遺伝子名をイタリックにするため、Oblique の face だけを ttf に切り出して
    登録する(切り出したファイルは out/.fonts/ に置く)。"""
    import matplotlib.font_manager as fm

    src = "/System/Library/Fonts/Helvetica.ttc"
    dst_dir = os.path.join(os.path.dirname(OUT), ".fonts")
    dst = os.path.join(dst_dir, "Helvetica-Oblique.ttf")
    if not os.path.exists(dst):
        if not os.path.exists(src):
            return False
        from fontTools.ttLib import TTCollection
        os.makedirs(dst_dir, exist_ok=True)
        TTCollection(src).fonts[2].save(dst)   # face 2 = Helvetica Oblique
    fm.fontManager.addfont(dst)
    return True


matplotlib.rcParams.update({
    "font.family": "Helvetica",
    "pdf.fonttype": 42,     # Illustrator で編集できるよう TrueType で埋め込む
    "ps.fonttype": 42,
    "axes.labelsize": 7,
    "xtick.labelsize": 6,
    "ytick.labelsize": 6,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
})

SHAPES = {               # 名前: (幅, 高さ) インチ
    "square": (3.5, 3.5),
    "portrait": (2.8, 4.2),
    "landscape": (4.8, 3.0),
}

# 上位 6 遺伝子のラベル位置(データ座標)。左端 3 つは点のすぐ右、
# 密集する MMGT1 / AIFM1 / ZNF280C は右側の余白に点の順序どおり縦に並べ、
# 引き出し線で結ぶ(線が交差しないようにしてある)。
LABEL_POS = {
    "RBMX":    (3.0, -1.70, "left", "bottom"),
    "RBMX2":   (4.0, -1.02, "left", "bottom"),
    "HTATSF1": (5.0, -0.73, "left", "bottom"),
    "ZNF280C": (13.0, -0.26, "left", "center"),
    "AIFM1":   (13.0, -0.42, "left", "center"),
    "MMGT1":   (13.0, -0.58, "left", "center"),
}


def load():
    df = pd.read_csv(SRC)
    df = df[df["position_in_region"] == "fully within"]
    df = df.dropna(subset=["depmap_gene_effect_HCT116"]).copy()
    df = df.sort_values("depmap_gene_effect_HCT116").reset_index(drop=True)
    df["rank"] = df.index + 1
    return df


def draw(df, shape, enji, lines, path_stem):
    w, h = SHAPES[shape]
    fig, ax = plt.subplots(figsize=(w, h))

    top = df.head(N_LABEL)
    rest = df.tail(len(df) - N_LABEL)

    if lines:
        for y, text in REF_LINES:
            ax.axhline(y, color="0.65", linestyle=(0, (4, 2)), linewidth=0.5, zorder=0)
            ax.text(len(df) + 1, y + 0.03, text, fontsize=5, color="0.45",
                    ha="right", va="bottom")

    if enji:
        ax.scatter(rest["rank"], rest["depmap_gene_effect_HCT116"],
                   s=7, color=DOT, linewidths=0, zorder=3)
        ax.scatter(top["rank"], top["depmap_gene_effect_HCT116"],
                   s=7, color=ENJI, linewidths=0, zorder=3)
        label_color = ENJI
    else:
        ax.scatter(df["rank"], df["depmap_gene_effect_HCT116"],
                   s=7, color=DOT, linewidths=0, zorder=3)
        label_color = "black"

    for _, row in top.iterrows():
        tx, ty, ha, va = LABEL_POS[row["gene_symbol"]]
        x, y = row["rank"], row["depmap_gene_effect_HCT116"]
        ax.annotate(row["gene_symbol"], xy=(x, y), xytext=(tx, ty),
                    fontsize=6, style="italic", ha=ha, va=va, color=label_color,
                    annotation_clip=False, zorder=4,
                    arrowprops=dict(arrowstyle="-", color="0.55", lw=0.4,
                                    shrinkA=0.5, shrinkB=1.5))

    ax.set_xlabel("Rank (sorted by gene effect)")
    ax.set_ylabel("Gene effect in HCT116")
    ax.set_xlim(-2, len(df) + 3)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70])
    ax.set_ylim(-2.0, 0.5)
    ax.set_yticks([-2.0, -1.5, -1.0, -0.5, 0.0, 0.5])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout(pad=0.3)
    fig.savefig(path_stem + ".pdf", transparent=True)
    fig.savefig(path_stem + ".png", dpi=600, transparent=True)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    if not ensure_helvetica_oblique():
        print("warning: Helvetica Oblique を用意できなかったので遺伝子名が立体になる")
    df = load()
    print(f"plotted genes: {len(df)}")
    if len(df) != N_EXPECTED:
        raise SystemExit(f"error: 点の数が {len(df)} で、期待値 {N_EXPECTED} と合わない")
    print(df.head(N_LABEL)[["rank", "gene_symbol", "depmap_gene_effect_HCT116"]].to_string(index=False))
    for shape in SHAPES:
        for enji in (False, True):
            for lines in (False, True):
                stem = os.path.join(
                    OUT,
                    f"DepMap_gene_effect_rank_20Mb_{shape}_"
                    f"{'enji' if enji else 'plain'}_"
                    f"{'ref' if lines else 'nolines'}_{N_EXPECTED}")
                draw(df, shape, enji, lines, stem)
                print("wrote", os.path.basename(stem) + ".pdf/.png")


if __name__ == "__main__":
    main()
