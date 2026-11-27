#!/usr/bin/env python3
"""リピート含量の投稿用テーブル 2 件を作る。

規定上の切り分け(materials/nature/ の保存版で確認):
  - 1 ページに収まる普通の表は **Extended Data table**
  - SI の表は large data set / raw data で Excel が適するものに限る
→ クラス別(22 行)+ 主要ファミリー(区間の 0.5 % 以上)は Extended Data、
  全 57 ファミリーの目録は Supplementary Table。

入力は repeat_content.py の出力(RM 4.0.7 / Dfam 2.0 = rmskOutCurrent)。
出力は paper/tables に差し込める 2 シートの xlsx。版上げは HGD-Methods が行う。
"""
import csv
import os

from openpyxl import Workbook
from openpyxl.styles import Font

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "out")
BY_CLASS = os.path.join(OUT, "repeat_summary_by_class_rm407.csv")
BY_FAMILY = os.path.join(OUT, "repeat_by_family_rm407.csv")
DEST = os.path.join(OUT, "repeat_content_tables_for_submission.xlsx")

REGION = "chrX:130,000,001-150,000,000"
EFFECTIVE = 19_950_000          # 非 N の有効長。領域 20,000,000 - アセンブリ N 50,000
CHRX_EFF = 154_893_029
GENOME_EFF = 2_937_659_104
FAMILY_CUTOFF = 0.5             # Extended Data に載せるファミリーの下限(区間の %)

ANNOT = ("UCSC rmskOutCurrent (RepeatMasker 4.0.7, Dfam 2.0)")

TITLE_ED = ("Extended Data Table X. Repeat content of the target region, "
            "by repeat class and major repeat family")
TITLE_SI = ("Supplementary Table X. Complete breakdown of repeat content in the "
            "target region by repeat family")

NOTE_COMMON = [
    "Repeat annotation is %s, as distributed by the UCSC Genome Browser for hg38." % ANNOT,
    "Overlapping annotations are union-merged, so every base is counted once within each "
    "class (and within each family). Percentages therefore DO NOT sum to the total: the "
    "sum of class-level values exceeds the all-class union because an interval may be "
    "annotated to more than one class.",
    "Denominators are non-N effective lengths: target region %s bp (20,000,000 bp minus "
    "50,000 bp of assembly gap), chrX %s bp, genome %s bp (chr1-22, X, Y)."
    % (format(EFFECTIVE, ","), format(CHRX_EFF, ","), format(GENOME_EFF, ",")),
]


def read_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def put(ws, r, values, bold=False):
    for c, v in enumerate(values, start=1):
        cell = ws.cell(row=r, column=c, value=v)
        cell.font = Font(name="Arial", bold=bold)
    return r + 1


def main():
    by_cls = read_rows(BY_CLASS)
    by_fam = read_rows(BY_FAMILY)

    # ファミリーの n_elements をクラスごとに合計して、クラスの素子数を出す
    n_by_cls = {}
    for r in by_fam:
        n_by_cls[r["repeat_class"]] = n_by_cls.get(r["repeat_class"], 0) + int(r["n_elements"])

    classes = [r for r in by_cls if not r["repeat_class"].startswith("TOTAL")]
    totals = {r["repeat_class"]: r for r in by_cls if r["repeat_class"].startswith("TOTAL")}
    classes.sort(key=lambda r: -float(r["region_bp"]))

    wb = Workbook()

    # ---------- Extended Data table ----------
    ws = wb.active
    ws.title = "ED_Repeat_Content"
    r = put(ws, 1, [TITLE_ED], bold=True)
    for line in NOTE_COMMON:
        r = put(ws, r, [line])
    r = put(ws, r, ["Block (a) gives every repeat class. Block (b) gives the repeat families "
                    "accounting for at least %.1f%% of the target region; the complete "
                    "family-level breakdown is given in Supplementary Table X." % FAMILY_CUTOFF])
    r = put(ws, r, ["TOTAL (all repeats) is the union across all classes and is the correct "
                    "figure for overall repeat content. TOTAL (transposable elements) is given "
                    "twice: as the true union across the six TE classes and their uncertain "
                    "assignments, and as the simple sum of the class-level values, which "
                    "double-counts cross-class overlap. Use the union."])
    r += 1

    r = put(ws, r, ["(a) Repeat classes"], bold=True)
    r = put(ws, r, ["Repeat class", "Elements (n)", "Target region (bp)",
                    "Target region (%)", "chrX (%)", "Genome (%)"], bold=True)
    for row in classes:
        cls = row["repeat_class"]
        r = put(ws, r, [cls, n_by_cls.get(cls, 0), int(row["region_bp"]),
                        float(row["region_pct"]), float(row["chrX_pct"]),
                        float(row["genome_pct"])])
    for key, label in (
        ("TOTAL_all_repeats", "TOTAL, all repeats (union across all classes)"),
        ("TOTAL_transposable_elements_union", "TOTAL, transposable elements (true union)"),
        ("TOTAL_transposable_elements_class_sum",
         "TOTAL, transposable elements (sum of class values; double-counts overlap)"),
    ):
        row = totals[key]
        r = put(ws, r, [label, "", int(row["region_bp"]), float(row["region_pct"]),
                        float(row["chrX_pct"]), float(row["genome_pct"])], bold=True)

    r += 1
    r = put(ws, r, ["(b) Major repeat families (>= %.1f%% of the target region)" % FAMILY_CUTOFF],
            bold=True)
    r = put(ws, r, ["Repeat class", "Repeat family", "Elements (n)",
                    "Target region (bp)", "Target region (%)"], bold=True)
    major = [x for x in by_fam if float(x["region_pct"]) >= FAMILY_CUTOFF]
    major.sort(key=lambda x: -float(x["region_bp"]))
    for x in major:
        r = put(ws, r, [x["repeat_class"], x["repeat_family"], int(x["n_elements"]),
                        int(x["region_bp"]), float(x["region_pct"])])
    ed_rows = r - 1

    # ---------- Supplementary table ----------
    ws2 = wb.create_sheet("Supp_Repeat_Family")
    r = put(ws2, 1, [TITLE_SI], bold=True)
    for line in NOTE_COMMON:
        r = put(ws2, r, [line])
    r = put(ws2, r, ["Families are listed in decreasing order of occupancy in the target "
                     "region. Class-level totals and the comparison against chrX and the "
                     "whole genome are given in Extended Data Table X."])
    r += 1
    r = put(ws2, r, ["Repeat class", "Repeat family", "Elements (n)",
                     "Target region (bp)", "Target region (%)"], bold=True)
    fams = sorted(by_fam, key=lambda x: -float(x["region_bp"]))
    for x in fams:
        r = put(ws2, r, [x["repeat_class"], x["repeat_family"], int(x["n_elements"]),
                         int(x["region_bp"]), float(x["region_pct"])])

    for w, widths in ((ws, [58, 13, 19, 18, 11, 12]), (ws2, [16, 18, 13, 19, 18])):
        for i, width in enumerate(widths, start=1):
            w.column_dimensions[chr(64 + i)].width = width

    wb.save(DEST)

    # ---------- 検算 ----------
    tot_all = int(totals["TOTAL_all_repeats"]["region_bp"])
    te_u = int(totals["TOTAL_transposable_elements_union"]["region_bp"])
    te_s = int(totals["TOTAL_transposable_elements_class_sum"]["region_bp"])
    cls_sum = sum(int(x["region_bp"]) for x in classes)
    fam_sum = sum(int(x["region_bp"]) for x in fams)
    print("出力:", DEST)
    print("  ED シート: %d 行(クラス %d + 主要ファミリー %d)" % (ed_rows, len(classes), len(major)))
    print("  SI シート: 全 %d ファミリー" % len(fams))
    print()
    print("検算(すべて区間、分母 %s bp)" % format(EFFECTIVE, ","))
    print("  全リピート union          %12s bp  %7.3f %%" % (format(tot_all, ","), 100 * tot_all / EFFECTIVE))
    print("  クラス別の総和            %12s bp  %7.3f %%  (union より %s bp 多い)"
          % (format(cls_sum, ","), 100 * cls_sum / EFFECTIVE, format(cls_sum - tot_all, ",")))
    print("  ファミリー別の総和        %12s bp  %7.3f %%  (union より %s bp 多い)"
          % (format(fam_sum, ","), 100 * fam_sum / EFFECTIVE, format(fam_sum - tot_all, ",")))
    print("  TE union                  %12s bp  %7.3f %%" % (format(te_u, ","), 100 * te_u / EFFECTIVE))
    print("  TE クラス別の総和         %12s bp  %7.3f %%  (union より %s bp 多い)"
          % (format(te_s, ","), 100 * te_s / EFFECTIVE, format(te_s - te_u, ",")))
    assert cls_sum >= tot_all and fam_sum >= tot_all and te_s >= te_u, "union が総和を超えている"
    print()
    print("本文 line 31 が要求する値: 全リピート %.2f %%(%s bp)、L1 %.2f %%、Alu %.2f %%"
          % (100 * tot_all / EFFECTIVE, format(tot_all, ","),
             next(float(x["region_pct"]) for x in fams if x["repeat_family"] == "L1"),
             next(float(x["region_pct"]) for x in fams if x["repeat_family"] == "Alu")))


if __name__ == "__main__":
    main()
