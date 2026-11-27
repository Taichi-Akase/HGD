#!/usr/bin/env python3
"""対象領域 chrX:130,000,001-150,000,000 の遺伝子・座標・DepMap gene effect の表(論文用)。

入力は MANE Select の BED12 に DepMap 24Q4 の gene effect(HCT116, ACH-000971)を
対応させたファイル。name 列が "SYMBOL_geneeffect"(値がない遺伝子は "SYMBOL_")、
itemRgb が値に応じた色。座標は BED(0-based, half-open)なので 1-based inclusive に直す。
"""
import csv
import os

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))
SRC = os.path.join(DATA, "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed")
OUT = os.path.join(HERE, "out")
# 同名の行が 2 本ある遺伝子(MANE Plus Clinical を含む)を MANE Select に決めるための GTF(transcript 行のみ)
TX_GTF = os.path.join(os.path.dirname(os.path.dirname(HERE)), "shared", "gencode_v47",
                      "gencode_v47_basic_chrX_tx.gtf")

CHROM = "chrX"
LO, HI = 130_000_001, 150_000_000   # 1-based inclusive
THRESHOLD = -0.2                    # 必須遺伝子候補の基準(既存解析と同じ)

DEPMAP_RELEASE = "DepMap Public 24Q4, CRISPRGeneEffect (Chronos)"
CELL_LINE = "HCT116 (ACH-000971)"
# 同じ領域を GENCODE v47 で数えた結果(scripts/count_genes.py)。README に書くため。
GENCODE_PC_OVERLAP = 110
MANE_IN_REGION = 105


def load_bed(path):
    rows = []
    with open(path) as fo:
        for line in fo:
            if line.startswith(("track", "browser", "#")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            symbol, _, score = f[3].rpartition("_")
            start = int(f[1]) + 1          # BED -> 1-based inclusive
            end = int(f[2])
            sizes = [int(x) for x in f[10].split(",") if x]
            rows.append(
                {
                    "gene_symbol": symbol,
                    "chromosome": f[0],
                    "start_hg38": start,
                    "end_hg38": end,
                    "strand": f[5],
                    "gene_span_bp": end - start + 1,
                    "exonic_bp": sum(sizes),
                    "intronic_bp": end - start + 1 - sum(sizes),
                    "exon_count": int(f[9]),
                    "depmap_gene_effect_HCT116": float(score) if score else None,
                }
            )
    return rows


def mane_select_spans(path):
    """GENCODE v47 basic で tag "MANE_Select" の転写産物の (chrom, start, end, strand) → transcript_id"""
    spans = {}
    with open(path) as fo:
        for line in fo:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript" or 'tag "MANE_Select"' not in f[8]:
                continue
            tid = f[8].split('transcript_id "')[1].split('"')[0]
            spans[(f[0], int(f[3]), int(f[4]), f[6])] = tid
    return spans


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = load_bed(SRC)
    print(f"入力: {len(rows):,} 行(MANE Select × DepMap 24Q4)")

    sel = [
        r
        for r in rows
        if r["chromosome"] == CHROM and r["end_hg38"] >= LO and r["start_hg38"] <= HI
    ]
    print(f"領域に重なる行: {len(sel)}")

    # 同じシンボルが 2 行以上ある場合(MANE Plus Clinical など)は、BED の name に区分が無いので、
    # 転写産物の座標(chrom, start, end, strand)を GENCODE v47 basic の MANE_Select と照合して決める。
    # (2026-11-25 まで span の長い方を残しており、FHL1 で MANE Plus Clinical を選んでいた。)
    spans = mane_select_spans(TX_GTF)
    by_sym = {}
    for r in sel:
        by_sym.setdefault(r["gene_symbol"], []).append(r)
    best = {}
    for sym, rs in by_sym.items():
        if len(rs) == 1:
            best[sym] = rs[0]
            continue
        hit = [r for r in rs if (r["chromosome"], r["start_hg38"], r["end_hg38"], r["strand"]) in spans]
        if len(hit) != 1:
            raise SystemExit(f"{sym}: {len(rs)} 行のうち MANE_Select と座標が一致する行が {len(hit)} 本")
        h = hit[0]
        tid = spans[(h["chromosome"], h["start_hg38"], h["end_hg38"], h["strand"])]
        print(f"  {sym}: {len(rs)} 行 → MANE_Select {tid}(chrX:{h['start_hg38']:,}-{h['end_hg38']:,})を残した")
        best[sym] = h
    sel = sorted(best.values(), key=lambda r: r["start_hg38"])

    for r in sel:
        r["position_in_region"] = (
            "fully within"
            if (r["start_hg38"] >= LO and r["end_hg38"] <= HI)
            else "spans a breakpoint"
        )
        v = r["depmap_gene_effect_HCT116"]
        r["depmap_screened"] = "no" if v is None else "yes"
        r["essential_candidate"] = (
            "not screened" if v is None else ("yes" if v <= THRESHOLD else "no")
        )

    cols = [
        "gene_symbol",
        "depmap_gene_effect_HCT116",   # gene_symbol のすぐ横に置く
        "chromosome",
        "start_hg38",
        "end_hg38",
        "strand",
        "gene_span_bp",
        "exonic_bp",
        "intronic_bp",
        "exon_count",
        "depmap_screened",
        "essential_candidate",
        "position_in_region",
    ]
    csv_path = os.path.join(OUT, "Table_chrX_130-150Mb_DepMap_gene_effect.csv")
    with open(csv_path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sel)

    df = pd.DataFrame(sel)[cols]
    n_scored = int((df["depmap_screened"] == "yes").sum())
    n_ess = int((df["essential_candidate"] == "yes").sum())
    notes = pd.DataFrame(
        {
            "item": [
                "Region",
                "Genome build",
                "Coordinates",
                "Gene model",
                "Gene span",
                "Dependency data",
                "Cell line",
                "Source file",
                "Essentiality threshold",
                "Rows in this table",
                "With a DepMap gene effect",
                "Not screened by DepMap",
                "Essential candidates",
                "Fully within the region",
                "Spanning a breakpoint",
                "Coverage caveat 1",
                "Coverage caveat 2",
                "License / attribution",
            ],
            "value": [
                f"{CHROM}:{LO:,}-{HI:,} ({(HI - LO + 1) / 1e6:.0f} Mb)",
                "hg38 / GRCh38",
                "1-based, inclusive (converted from BED 0-based half-open)",
                "MANE Select (one transcript per protein-coding gene)",
                "Span of the MANE Select transcript, not the union of all isoforms",
                DEPMAP_RELEASE,
                CELL_LINE,
                os.path.basename(SRC),
                f"gene effect <= {THRESHOLD}",
                len(df),
                n_scored,
                len(df) - n_scored,
                n_ess,
                int((df["position_in_region"] == "fully within").sum()),
                int((df["position_in_region"] == "spans a breakpoint").sum()),
                f"MANE Select annotates {MANE_IN_REGION} genes overlapping this region; "
                f"{MANE_IN_REGION - len(df)} of them are absent from the DepMap gene list "
                "altogether (multi-copy cancer-testis and other paralogue families such as "
                "CT45A*, SPANXA*, MAGEA9*, HSFX*, ETD*, SMIM10L2*, CXorf51*).",
                f"GENCODE v47 annotates {GENCODE_PC_OVERLAP} protein-coding genes overlapping "
                "the region. This table is therefore a dependency-screen table, not a complete "
                "gene inventory of the deleted interval.",
                "DepMap data are released under CC BY 4.0. Cite the 24Q4 release DOI and the "
                "DepMap / Chronos papers in the legend.",
            ],
        }
    )
    xlsx_path = os.path.join(OUT, "Table_chrX_130-150Mb_DepMap_gene_effect.xlsx")
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as xw:
        df.to_excel(xw, sheet_name="Table_gene_effect", index=False)
        notes.to_excel(xw, sheet_name="README", index=False)
        # 遺伝子数の照合表(scripts/reconcile_counts.py の出力)があれば同梱する
        rec = os.path.join(OUT, "count_reconciliation.csv")
        if os.path.exists(rec):
            pd.read_csv(rec).to_excel(xw, sheet_name="Reconciliation", index=False)
        else:
            print("注意: count_reconciliation.csv がないため Reconciliation シートを省いた。"
                  "scripts/reconcile_counts.py を先に実行すること。")

    print(f"遺伝子数: {len(df)}(gene effect あり {n_scored}、未測定 {len(df) - n_scored})")
    print(f"  完全に領域内: {int((df['position_in_region'] == 'fully within').sum())}")
    print(f"  切断点を跨ぐ: {int((df['position_in_region'] == 'spans a breakpoint').sum())}")
    print(f"  必須遺伝子候補(<= {THRESHOLD}): {n_ess}")
    print()
    print("未測定の遺伝子:", ", ".join(df[df["depmap_screened"] == "no"]["gene_symbol"]))
    print()
    print("gene effect の低い順 上位 12:")
    print(
        df.nsmallest(12, "depmap_gene_effect_HCT116")[
            ["gene_symbol", "start_hg38", "end_hg38", "strand", "depmap_gene_effect_HCT116"]
        ].to_string(index=False)
    )
    print()
    print("出力:", csv_path)
    print("出力:", xlsx_path)


if __name__ == "__main__":
    main()
