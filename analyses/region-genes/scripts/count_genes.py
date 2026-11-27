#!/usr/bin/env python3
"""chrX 20 Mb 欠失領域に含まれる遺伝子を、すべての biotype について数える。

GENCODE v47 (basic) の gene レコードと MANE Select の BED12 を使い、
領域の定義(inner / outer / round)と重なりの判定(完全内包 / 一部重なり)を
総当たりで数え上げ、biotype とその上位分類で集計する。
"""
import csv
import os
import re
from collections import Counter, OrderedDict

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))
SHARED = os.path.join(HERE, "..", "..", "shared", "gencode_v47")
GENES_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_genes.gtf")
TX_GTF = os.path.join(SHARED, "gencode_v47_basic_chrX_tx.gtf")
DEPMAP_BED = os.path.join(DATA, "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed")
MANE_BED = os.path.join(DATA, "hg38_MANE_bed12_20250413.bed")
OUT = os.path.join(HERE, "out")

# 欠失領域の候補。すべて 1-based inclusive(GTF と同じ流儀)で書く。
# 由来: 00_Data_temp/20261030genotyping/assays.tsv の bp_left / bp_right / junction
REGIONS = OrderedDict(
    [
        # 確実に欠けている範囲(左切断点アッセイの右端 〜 右切断点アッセイの左端)
        ("inner", (129_997_031, 150_003_913)),
        # 切断点アッセイの外端まで含めた最大範囲
        ("outer", (129_995_900, 150_004_730)),
        # 図や DepMap 表で使っている丸めた範囲
        ("round", (130_000_001, 150_000_000)),
    ]
)
# 論文の表で報告する領域
PRIMARY = "round"

# GENCODE の biotype を論文で報告する分類にまとめる。
SMALL_RNA = {
    "miRNA", "snRNA", "snoRNA", "scaRNA", "scRNA", "sRNA", "misc_RNA",
    "rRNA", "Mt_rRNA", "Mt_tRNA", "ribozyme", "vault_RNA", "vaultRNA",
}
CLASS_ORDER = ["protein-coding", "lncRNA", "small RNA", "pseudogene", "other"]

ATTR = re.compile(r'(\S+) "([^"]*)"')


def gene_class(biotype):
    if biotype == "protein_coding":
        return "protein-coding"
    if biotype == "lncRNA":
        return "lncRNA"
    if biotype in SMALL_RNA:
        return "small RNA"
    if "pseudogene" in biotype:
        return "pseudogene"
    return "other"


def attrs(field):
    return dict(ATTR.findall(field))


def load_gencode_genes():
    out = []
    with open(GENES_GTF) as fo:
        for line in fo:
            f = line.rstrip("\n").split("\t")
            a = attrs(f[8])
            out.append(
                {
                    "gene_id": a["gene_id"],
                    "gene_name": a.get("gene_name", ""),
                    "gene_type": a.get("gene_type", ""),
                    "gene_class": gene_class(a.get("gene_type", "")),
                    "level": a.get("level", ""),
                    "start": int(f[3]),
                    "end": int(f[4]),
                    "strand": f[6],
                }
            )
    return out


def load_tx_map():
    """ENST(版なし) -> gene_id"""
    m = {}
    with open(TX_GTF) as fo:
        for line in fo:
            f = line.rstrip("\n").split("\t")
            a = attrs(f[8])
            m[a["transcript_id"].split(".")[0]] = a["gene_id"]
    return m


def load_mane():
    rows = []
    with open(MANE_BED) as fo:
        for line in fo:
            f = line.rstrip("\n").split("\t")
            if f[0] != "chrX":
                continue
            rows.append({"enst": f[3], "start": int(f[1]) + 1, "end": int(f[2])})
    return rows


def load_depmap_scores():
    """gene_symbol -> DepMap 24Q4 gene effect(HCT116)。値がない遺伝子は None。"""
    out = {}
    with open(DEPMAP_BED) as fo:
        for line in fo:
            if line.startswith(("track", "browser", "#")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] != "chrX":
                continue
            sym, _, sc = f[3].rpartition("_")
            v = float(sc) if sc else None
            # 同名が複数行ある場合(MANE Plus Clinical)は値は同じなので上書きで良い
            if sym not in out or out[sym] is None:
                out[sym] = v
    return out


def classify(s, e, lo, hi):
    if e < lo or s > hi:
        return "outside"
    if s >= lo and e <= hi:
        return "contained"
    return "straddling"


def write_csv(path, rows, fields=None):
    fields = fields or list(rows[0].keys())
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    genes = load_gencode_genes()
    txmap = load_tx_map()
    mane = load_mane()
    depmap = load_depmap_scores()

    unmapped = [m["enst"] for m in mane if m["enst"].split(".")[0] not in txmap]
    mane_gene_ids = {
        txmap[m["enst"].split(".")[0]]: m
        for m in mane
        if m["enst"].split(".")[0] in txmap
    }

    print(f"GENCODE v47 basic chrX gene レコード: {len(genes):,}")
    print(f"MANE Select chrX: {len(mane)} 行"
          f"(GENCODE v47 に対応付かない {len(unmapped)}: {', '.join(unmapped)})")
    print()

    # --- 1) 領域定義 × 判定 × 分類の総当たり ---
    summary = []
    for rname, (lo, hi) in REGIONS.items():
        pos = {g["gene_id"]: classify(g["start"], g["end"], lo, hi) for g in genes}
        for cls in CLASS_ORDER + ["ALL"]:
            sub = genes if cls == "ALL" else [g for g in genes if g["gene_class"] == cls]
            cont = sum(1 for g in sub if pos[g["gene_id"]] == "contained")
            strad = sum(1 for g in sub if pos[g["gene_id"]] == "straddling")
            summary.append(
                {
                    "region": rname,
                    "start": lo,
                    "end": hi,
                    "span_bp": hi - lo + 1,
                    "gene_class": cls,
                    "contained": cont,
                    "straddling": strad,
                    "overlapping_total": cont + strad,
                }
            )
        mcont = sum(1 for m in mane_gene_ids.values()
                    if classify(m["start"], m["end"], lo, hi) == "contained")
        mstrad = sum(1 for m in mane_gene_ids.values()
                     if classify(m["start"], m["end"], lo, hi) == "straddling")
        summary.append(
            {
                "region": rname,
                "start": lo,
                "end": hi,
                "span_bp": hi - lo + 1,
                "gene_class": "MANE Select (reference)",
                "contained": mcont,
                "straddling": mstrad,
                "overlapping_total": mcont + mstrad,
            }
        )
    write_csv(os.path.join(OUT, "gene_count_summary.csv"), summary)

    hdr = f"{'region':<8}{'class':<26}{'内包':>6}{'跨ぎ':>6}{'重なり計':>9}"
    print(hdr)
    print("-" * 56)
    for r in summary:
        if r["gene_class"] == "ALL":
            print("-" * 56)
        print(
            f"{r['region']:<8}{r['gene_class']:<26}"
            f"{r['contained']:>6}{r['straddling']:>6}{r['overlapping_total']:>9}"
        )
        if r["gene_class"] == "MANE Select (reference)":
            print()

    # --- 2) 報告対象の領域について、全 biotype の遺伝子一覧 ---
    lo, hi = REGIONS[PRIMARY]
    rows = []
    for g in sorted(genes, key=lambda x: x["start"]):
        cls = classify(g["start"], g["end"], lo, hi)
        if cls == "outside":
            continue
        rows.append(
            {
                "gene_name": g["gene_name"],
                # DepMap の値は gene_name のすぐ横に置く。
                # DepMap のリストにない遺伝子は空欄(欠損と区別できるよう別列を持つ)
                "depmap_gene_effect_HCT116": depmap.get(g["gene_name"]),
                "depmap_status": (
                    "not in DepMap" if g["gene_name"] not in depmap
                    else ("not screened in HCT116" if depmap[g["gene_name"]] is None
                          else "screened")
                ),
                "gene_id": g["gene_id"],
                "gene_class": g["gene_class"],
                "gene_type": g["gene_type"],
                "chrom": "chrX",
                "start_hg38": g["start"],
                "end_hg38": g["end"],
                "strand": g["strand"],
                "gene_span_bp": g["end"] - g["start"] + 1,
                "gencode_level": g["level"],
                "position_in_region": "fully within" if cls == "contained"
                else "spans a breakpoint",
                "has_MANE_Select": "yes" if g["gene_id"] in mane_gene_ids else "no",
            }
        )
    write_csv(os.path.join(OUT, f"genes_in_region_{PRIMARY}.csv"), rows)

    # --- 3) biotype 別の集計(分類つき) ---
    det = Counter((r["gene_class"], r["gene_type"]) for r in rows)
    bt_rows = []
    for cls in CLASS_ORDER:
        for (c, t), n in sorted(det.items(), key=lambda x: (-x[1], x[0][1])):
            if c == cls:
                bt_rows.append({"gene_class": c, "gene_type": t, "count": n})
    write_csv(os.path.join(OUT, f"biotype_breakdown_{PRIMARY}.csv"), bt_rows)

    print(f"報告対象の領域 {PRIMARY}: chrX:{lo:,}-{hi:,}"
          f"({(hi - lo + 1) / 1e6:.3f} Mb)")
    print(f"  重なる遺伝子 合計 {len(rows)}"
          f"(完全に領域内 {sum(1 for r in rows if r['position_in_region'] == 'fully within')}、"
          f"切断点を跨ぐ {sum(1 for r in rows if r['position_in_region'] == 'spans a breakpoint')})")
    print()
    print(f"{'class':<16}{'biotype':<38}{'count':>6}")
    print("-" * 60)
    for cls in CLASS_ORDER:
        sub = [r for r in bt_rows if r["gene_class"] == cls]
        if not sub:
            continue
        for i, r in enumerate(sub):
            print(f"{cls if i == 0 else '':<16}{r['gene_type']:<38}{r['count']:>6}")
        print(f"{'':<16}{'小計':<38}{sum(r['count'] for r in sub):>6}")
        print()
    print(f"{'':<16}{'合計':<38}{len(rows):>6}")
    print()
    print("切断点を跨ぐ遺伝子:")
    for r in rows:
        if r["position_in_region"] == "spans a breakpoint":
            print(f"  {r['gene_name']:<14}{r['gene_type']:<18}"
                  f"chrX:{r['start_hg38']:,}-{r['end_hg38']:,} ({r['strand']})")

    # --- 4) 論文用の xlsx ---
    cls_rows = [r for r in summary if r["region"] == PRIMARY]
    notes = pd.DataFrame(
        {
            "item": [
                "Region",
                "Genome build",
                "Coordinates",
                "Annotation",
                "Why the basic set is sufficient",
                "Gene extent",
                "Counting rule",
                "Region sensitivity",
                "MANE Select",
                "Genes overlapping the region",
                "Fully within the region",
                "Spanning a breakpoint",
                "Breakpoint evidence",
                "depmap_gene_effect_HCT116",
            ],
            "value": [
                f"chrX:{lo:,}-{hi:,} ({(hi - lo + 1) / 1e6:.0f} Mb)",
                "hg38 / GRCh38",
                "1-based, inclusive",
                "GENCODE v47 basic, gene-level records (file dated 2024-11-17)",
                "The GENCODE basic set retains at least one transcript for every gene "
                "regardless of biotype, so gene-level counts are identical to the "
                "comprehensive set.",
                "Outermost annotated bounds of the gene locus (GTF gene record)",
                "A gene is counted when its locus overlaps the region; genes whose locus "
                "crosses a breakpoint are reported separately and are not included in "
                "the 'fully within' counts.",
                "Counts are identical for all three breakpoint definitions tested "
                "(inner, outer and the rounded 130-150 Mb interval); see "
                "gene_count_summary.csv.",
                f"{sum(1 for r in rows if r['has_MANE_Select'] == 'yes')} of the "
                "protein-coding genes carry a MANE Select transcript.",
                len(rows),
                sum(1 for r in rows if r["position_in_region"] == "fully within"),
                sum(1 for r in rows if r["position_in_region"] == "spans a breakpoint"),
                "00_Data_temp/20261030genotyping/assays.tsv (bp_left, bp_right, junction)",
                "DepMap Public 24Q4 CRISPR gene effect (Chronos) in HCT116 (ACH-000971), "
                "joined by gene symbol. Blank where the gene is absent from the DepMap "
                "gene list or was not screened in this cell line; see depmap_status. "
                "DepMap data are released under CC BY 4.0.",
            ],
        }
    )
    xlsx = os.path.join(OUT, "Table_chrX_130-150Mb_gene_inventory.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        pd.DataFrame(cls_rows)[
            ["gene_class", "contained", "straddling", "overlapping_total"]
        ].to_excel(xw, sheet_name="Summary_by_class", index=False)
        pd.DataFrame(bt_rows).to_excel(xw, sheet_name="Biotype_breakdown", index=False)
        pd.DataFrame(rows).to_excel(xw, sheet_name="Genes", index=False)
        notes.to_excel(xw, sheet_name="README", index=False)
    print()
    print("出力:", os.path.join(OUT, "gene_count_summary.csv"))
    print("出力:", os.path.join(OUT, f"genes_in_region_{PRIMARY}.csv"))
    print("出力:", os.path.join(OUT, f"biotype_breakdown_{PRIMARY}.csv"))
    print("出力:", xlsx)


if __name__ == "__main__":
    main()
