#!/usr/bin/env python3
"""必須遺伝子と非必須遺伝子のイントロン合計長・エキソン合計長の箱ひげ図(論文用)。

入力: out/length_comparison_groups.tsv と out/length_comparison_stats.tsv(compare_lengths.py が作る)
箱は四分位、中の線は中央値、ひげは箱の端から 1.5 × IQR 以内の最も外側の値。
縦軸は線形で 0 から。P は Welch の t 検定(両側)。

対象は全染色体、群は main の定義(essential: gene effect < -0.2、non-essential: >= -0.2)だけ。
out/boxplot/ に PDF(フォント埋め込み、Illustrator で編集可)と PNG 600 dpi で出す。
  all_main_<intron|exon|pair>_<nooutliers|outliers>
    intron / exon : 個別の図(4 × 6 インチ。2025-02 の旧図と同じ大きさ)
    pair          : 2 つを横に並べた図(8 × 6 インチ)
    nooutliers    : 外れ値を描かない
    outliers      : 外れ値(ひげの外の値)を、横にばらつかせて(jitter)点で描く。散らし幅は
                    その高さの外れ値の密度に比例させる(sina plot。濃いところほど広い)。
                    縦軸は両版で同じで、軸の上限を超える外れ値は描けないので、その数を
                    各群の列の上に「957 > 200 kb」の形で書き、outliers_above_axis.tsv にも出す
大きさ・文字の大きさ・線の太さは旧図(ノートブックのセル 51-52)の指定に合わせる。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "out")
FIG = os.path.join(OUT, "boxplot")

matplotlib.rcParams.update({
    "font.family": "Arial",        # Nature: 図中の文字は Arial
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# 色は 2025-02 の旧図(ノートブックのセル 51-52)の指定に合わせる。両群とも同じ色で、指標ごとに色を変える
COLORS = {"intron": "lightpink", "exon": "lightblue"}
# 旧図の大きさと文字の大きさ
FIGSIZE = (4, 6)
FONT = 16          # x 軸の群名と縦軸のラベル
P_FONT = 12        # P 値
ANNOT_FONT = 10    # 軸の上限を超えた外れ値の数の注記(目盛りの数字と同じ大きさ)
BOX_WIDTH = 0.6
JITTER = 0.5       # 外れ値を散らす最大幅(箱の幅に対する割合。最も濃い高さでこの幅)
SEED = 0
METRIC = {"intron": ("intronic_bp", "Intron full length", "Intron full length (kb)"),
          "exon": ("exonic_bp", "Exon full length", "Exon full length (kb)")}
DEFS = {"main": ("group_main", "main (non-essential: gene effect >= -0.2)", "≥ −0.2"),
        "strict": ("group_strict", "strict (non-essential: gene effect > 0.2)", "> 0.2")}
SCOPES = {"all": "all chromosomes", "chrX": "chrX only"}


def nice_step(top):
    # 丸い数字の等間隔の目盛り
    for s in (1, 2, 2.5, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000):
        if top / s <= 6:
            return s
    return 10000


def p_text(p):
    if p >= 0.001:
        return f"$\\it{{P}}$ = {p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return f"$\\it{{P}}$ = {m} × 10$^{{{int(e)}}}$"


def draw(ax, d, col, metric, st_row, outliers):
    """箱ひげ図を 1 枚描き、軸の上限を超えて描けなかった外れ値の数を返す。

    縦軸の範囲は外れ値の有無によらず、ひげの最大値から決める(2 つの版で軸を揃える)。
    外れ値ありの版では、軸の範囲内の外れ値だけを描く。P のブラケットは外れ値の点と
    重ならないよう、描画範囲の上の外側に置く。
    """
    key, _, ylabel = METRIC[metric]
    groups = ["essential", "non-essential"]
    vals = [d.loc[d[col] == g, key].to_numpy() / 1000 for g in groups]
    # 外れ値は boxplot には描かせず、下で jitter を付けて自分で描く
    bp = ax.boxplot(vals, widths=BOX_WIDTH, patch_artist=True, showfliers=False,
                    whis=1.5,
                    medianprops=dict(color="black", linewidth=1),
                    boxprops=dict(linewidth=1))
    for patch in bp["boxes"]:
        patch.set_facecolor(COLORS[metric])
        patch.set_edgecolor("black")
    top = max(w.get_ydata().max() for w in bp["whiskers"])
    step = nice_step(top * 1.15)
    ymax = np.ceil(top * 1.15 / step) * step
    # イントロン長は単一エキソン遺伝子で 0 になり、ひげが 0 で終わる。キャップが x 軸の線に
    # 隠れないよう、表示範囲の下端だけ 0 より 2% 下げる(目盛りは 0 から)。
    ax.set_ylim(-ymax * 0.02, ymax)
    if outliers:
        rng = np.random.default_rng(SEED)
        for pos, v, cap in zip((1, 2), vals, bp["caps"][1::2]):
            hi = cap.get_ydata()[0]                       # 上のひげの端
            lo = bp["caps"][2 * (pos - 1)].get_ydata()[0]  # 下のひげの端
            o = v[((v > hi) | (v < lo)) & (v <= ymax)]
            # 横の散らし幅を外れ値の密度に比例させる(sina plot)。点の多い高さほど広く、
            # 少ない高さほど狭い。密度はガウス核密度推定で、最も濃い高さで箱の幅の JITTER 倍。
            if len(o) > 1 and np.ptp(o) > 0:
                dens = gaussian_kde(o)(o)
                half = dens / dens.max() * BOX_WIDTH / 2 * JITTER
            else:
                half = np.full(len(o), BOX_WIDTH / 2 * JITTER)
            x = pos + rng.uniform(-1, 1, len(o)) * half
            ax.scatter(x, o, s=2.5, color="black", linewidths=0, zorder=3)
    ax.set_yticks(np.arange(0, ymax + step / 2, step))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xticks([1, 2])
    # 群の軸なので目盛り線は描かない(下向きの目盛り線がひげの延長に見えるため)。
    ax.tick_params(axis="x", length=0)
    ax.set_xticklabels([f"Essential\n(n = {len(vals[0]):,})",
                        f"Non-essential\n(n = {len(vals[1]):,})"], fontsize=FONT)
    ax.set_ylabel(ylabel, fontsize=FONT)
    n_above = [int((v > ymax).sum()) for v in vals]
    y = ymax * 1.05
    if outliers:
        # 軸の上限を超えて描けない外れ値の数を、各群の列の上に書く。ブラケットはその上に上げる
        for pos, k in zip((1, 2), n_above):
            ax.text(pos, ymax * 1.01, f"{k:,} > {ymax:g} kb", ha="center", va="bottom",
                    fontsize=ANNOT_FONT)
        y = ymax * 1.10
    ax.plot([1, 1, 2, 2], [y - ymax * 0.015, y, y, y - ymax * 0.015], color="black", lw=1,
            clip_on=False)
    ax.text(1.5, y + ymax * 0.01, p_text(st_row["P_welch_t_two_sided"]),
            ha="center", va="bottom", fontsize=P_FONT)
    return n_above, ymax


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=600, bbox_inches="tight", transparent=True)
    plt.close(fig)


def main():
    df = pd.read_csv(os.path.join(OUT, "length_comparison_groups.tsv"), sep="\t")
    st = pd.read_csv(os.path.join(OUT, "length_comparison_stats.tsv"), sep="\t")
    col, dname, _ = DEFS["main"]

    def row(mk):
        return st[(st.scope == SCOPES["all"]) & (st.definition == dname)
                  & (st.metric == METRIC[mk][1])].iloc[0]

    hidden = []
    n = 0
    for style in ("nooutliers", "outliers"):
        out = style == "outliers"
        for mk in ("intron", "exon"):
            fig, ax = plt.subplots(figsize=FIGSIZE)
            n_above, ymax = draw(ax, df, col, mk, row(mk), out)
            save(fig, f"all_main_{mk}_{style}"); n += 1
            if out:
                for g, k in zip(("essential", "non-essential"), n_above):
                    hidden.append({"metric": METRIC[mk][1], "group": g,
                                   "axis_max_kb": ymax, "outliers_above_axis": k})
        fig, axes = plt.subplots(1, 2, figsize=(FIGSIZE[0] * 2, FIGSIZE[1]),
                                 gridspec_kw=dict(wspace=0.5))
        for ax, mk in zip(axes, ("intron", "exon")):
            draw(ax, df, col, mk, row(mk), out)
        save(fig, f"all_main_pair_{style}"); n += 1
    pd.DataFrame(hidden).to_csv(os.path.join(FIG, "outliers_above_axis.tsv"), sep="\t", index=False)
    print(f"{n} 図 × (PDF, PNG) を {FIG} に出力")
    print(pd.DataFrame(hidden).to_string(index=False))


if __name__ == "__main__":
    main()
