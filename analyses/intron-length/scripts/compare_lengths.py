#!/usr/bin/env python3
"""必須遺伝子と非必須遺伝子で、MANE Select 転写産物のイントロン合計長とエキソン合計長を比べる。

入力: out/gene_lengths_MANE_DepMap24Q4.tsv(build_gene_table.py が作る)
群の定義(DepMap 24Q4 の HCT116 gene effect)
  essential      : gene effect < -0.2
  non-essential  : gene effect >= -0.2(主解析。必須以外の全遺伝子。2026-11-25 にユーザーが決定)
  strict(比較用): non-essential を gene effect > 0.2 に限り、-0.2〜0.2 を除く(2025-02 の解析の定義)
対象: 全染色体の MANE Select 遺伝子のうち HCT116 の gene effect があるもの。chrX だけの結果も併記。
検定: Welch の t 検定(両側、等分散を仮定しない)。2025-02 の解析と同じ。図にはこの P を載せる。
       参考として Mann-Whitney U 検定(両側)の P と、効果量 rank-biserial 相関
       r = 1 - 2U/(n1 n2)(r > 0 は essential 群が短い傾向)も出す。

出力: out/length_comparison_stats.tsv、out/length_comparison_groups.tsv(遺伝子ごとの群)
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "out")
SRC = os.path.join(OUT, "gene_lengths_MANE_DepMap24Q4.tsv")

ESS = -0.2
NONESS = 0.2
METRICS = {"intronic_bp": "Intron full length", "exonic_bp": "Exon full length"}


def load():
    df = pd.read_csv(SRC, sep="\t")
    df = df[df["gene_effect_HCT116"].notna()].copy()
    ge = df["gene_effect_HCT116"]
    df["group_main"] = np.where(ge < ESS, "essential", "non-essential")
    df["group_strict"] = np.where(ge < ESS, "essential", np.where(ge > NONESS, "non-essential", "intermediate"))
    return df


def compare(a, b):
    t, p_t = ttest_ind(a, b, equal_var=False)
    u, p_u = mannwhitneyu(a, b, alternative="two-sided")
    return t, p_t, u, p_u, 1 - 2 * u / (len(a) * len(b))


def main():
    df = load()
    rows = []
    for scope, d in (("all chromosomes", df), ("chrX only", df[df["chrom"] == "chrX"])):
        for definition, col in (("main (non-essential: gene effect >= -0.2)", "group_main"),
                                ("strict (non-essential: gene effect > 0.2)", "group_strict")):
            for m, label in METRICS.items():
                a = d.loc[d[col] == "essential", m]
                b = d.loc[d[col] == "non-essential", m]
                t, p_t, u, p_u, r = compare(a, b)
                rows.append({
                    "scope": scope, "definition": definition, "metric": label,
                    "n_essential": len(a), "n_non_essential": len(b),
                    "median_essential_bp": a.median(), "median_non_essential_bp": b.median(),
                    "IQR_essential_bp": f"{a.quantile(.25):.0f}-{a.quantile(.75):.0f}",
                    "IQR_non_essential_bp": f"{b.quantile(.25):.0f}-{b.quantile(.75):.0f}",
                    "mean_essential_bp": a.mean(), "mean_non_essential_bp": b.mean(),
                    "welch_t": t, "P_welch_t_two_sided": p_t,
                    "mann_whitney_U": u, "P_mann_whitney_reference": p_u,
                    "rank_biserial_r": r,
                })
    st = pd.DataFrame(rows)
    st.to_csv(os.path.join(OUT, "length_comparison_stats.tsv"), sep="\t", index=False)
    df[["gene_symbol", "transcript_id", "chrom", "start_1based", "end", "strand",
        "exon_count", "exonic_bp", "intronic_bp", "gene_effect_HCT116",
        "group_main", "group_strict"]].to_csv(
        os.path.join(OUT, "length_comparison_groups.tsv"), sep="\t", index=False)

    print(f"gene effect のある MANE Select 遺伝子: {len(df):,}")
    print(df["group_main"].value_counts().to_string())
    print(df["group_strict"].value_counts().to_string())
    print(f"  ちょうど -0.2 / 0.2 の遺伝子: {(df.gene_effect_HCT116 == ESS).sum()} / {(df.gene_effect_HCT116 == NONESS).sum()}")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(st[["scope", "definition", "metric", "n_essential", "n_non_essential",
                  "median_essential_bp", "median_non_essential_bp",
                  "P_welch_t_two_sided", "P_mann_whitney_reference", "rank_biserial_r"]].to_string(index=False))


if __name__ == "__main__":
    main()
