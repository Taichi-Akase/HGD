#!/usr/bin/env python3
"""MANE Select 転写産物 1 遺伝子 1 本で、エキソン長・イントロン長と DepMap gene effect の表を作る。

基準は論文の他の解析(01_region-genes)と同じ。
  遺伝子モデル : MANE Select(v1.4、GRCh38)。GENCODE v47 basic の MANE_Select タグで判定
  必須性       : DepMap Public 24Q4 CRISPRGeneEffect(Chronos)、HCT116(ACH-000971)
入力 BED は同名の行が 2 本ある遺伝子がある(MANE Plus Clinical)。座標で ENST に戻し、
MANE_Select の行だけを残す。

長さの定義(MANE Select 転写産物 1 本について)
  exonic_bp   = BED12 の blockSizes の合計(UTR を含む成熟 mRNA の長さ)
  intronic_bp = 転写産物のゲノム上の長さ(end - start)- exonic_bp = イントロンの合計長
  exon_count  = blockCount

出力: out/gene_lengths_MANE_DepMap24Q4.tsv(gene effect のない遺伝子も含めて全行)
"""
import collections
import csv
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))
OUT = os.path.join(HERE, "out")
DEPMAP_BED = os.path.join(DATA, "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed")
MANE_BED = os.path.join(DATA, "hg38_MANE_bed12_20250413.bed")
TAGS = os.path.join(DATA, "gencode_v47_MANE_tags.tsv")


def bed_rows(path):
    with open(path) as fo:
        for line in fo:
            if line.startswith(("track", "browser", "#")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 12:
                yield f


def key(f):
    # 転写産物の構造そのもので突き合わせる
    return (f[0], f[1], f[2], f[5], f[10], f[11])


def main():
    os.makedirs(OUT, exist_ok=True)
    tags = {}
    with open(TAGS) as fo:
        for r in csv.DictReader(fo, delimiter="\t"):
            tags[r["transcript_id"].split(".")[0]] = r

    mane_by_key = collections.defaultdict(list)
    for f in bed_rows(MANE_BED):
        mane_by_key[key(f)].append(f[3])

    # GENCODE の MANE_Select を遺伝子名と座標で引けるようにする(ENST が版で変わった場合の照合用)
    select_by_coord = {(t["gene_name"], t["chrom"], int(t["start_1based"]) - 1, int(t["end"]), t["strand"]): t
                       for t in tags.values() if t["mane_tag"] == "MANE_Select"}

    # まず全行に ENST と MANE の区分を付け、遺伝子ごとにまとめる
    by_sym = collections.defaultdict(list)
    for f in bed_rows(DEPMAP_BED):
        sym, _, sc = f[3].rpartition("_")
        ensts = mane_by_key.get(key(f), [])
        tag_rows = [tags[e.split(".")[0]] for e in ensts if e.split(".")[0] in tags]
        sel = [t for t in tag_rows if t["mane_tag"] == "MANE_Select"]
        how = None
        if sel:
            t, how = sel[0], "ENST"
        elif tag_rows:
            t, how = tag_rows[0], "ENST"
        else:
            t = select_by_coord.get((sym, f[0], int(f[1]), int(f[2]), f[5]))
            how = "coordinates" if t else None
        by_sym[sym].append((f, sc, t, how, ensts))

    rows, unmatched, notes = [], [], []
    for sym, cands in by_sym.items():
        sel = [c for c in cands if c[2] is not None and c[2]["mane_tag"] == "MANE_Select" and c[3] == "ENST"]
        if not sel:
            sel = [c for c in cands if c[3] == "coordinates"]
        for c in cands:
            if c not in sel:
                note = "MANE_Plus_Clinical" if (c[2] and c[2]["mane_tag"] == "MANE_Plus_Clinical") else "untagged"
                notes.append((sym, ",".join(c[4]), "dropped (" + note + ")"))
        if len(sel) != 1:
            unmatched.append(sym)
            continue
        f, sc, t, how, ensts = sel[0]
        if how == "coordinates":
            notes.append((sym, ",".join(ensts), f"kept: MANE BED の ENST が GENCODE v47 にない。座標が {t['transcript_id']}(MANE_Select)と一致"))
        mane_tag = "MANE_Select"
        start, end = int(f[1]), int(f[2])
        exonic = sum(int(x) for x in f[10].split(",") if x)
        rows.append({
            "gene_symbol": sym,
            "transcript_id": t["transcript_id"],
            "gene_id": t["gene_id"],
            "mane_tag": mane_tag,
            "chrom": f[0],
            "start_1based": start + 1,
            "end": end,
            "strand": f[5],
            "transcript_span_bp": end - start,
            "exonic_bp": exonic,
            "intronic_bp": end - start - exonic,
            "exon_count": int(f[9]),
            "gene_effect_HCT116": sc,          # 空欄 = HCT116 で値なし
        })

    n_bed = sum(len(v) for v in by_sym.values())
    print(f"DepMap BED: {n_bed:,} 行、{len(by_sym):,} 遺伝子名")
    print(f"  MANE Select を 1 本に決められなかった遺伝子: {len(unmatched)} {unmatched[:10]}")
    dropped = [n for n in notes if n[2].startswith("dropped")]
    print(f"  落とした行(MANE Select 以外): {len(dropped)}")
    for n in notes:
        if n[2].startswith("kept"):
            print(f"  {n[0]} {n[1]}: {n[2]}")
    with open(os.path.join(OUT, "mane_select_resolution.tsv"), "w") as fo:
        fo.write("gene_symbol\tbed_transcript_ids\taction\n")
        for n in sorted(notes):
            fo.write("\t".join(n) + "\n")
    sel = rows
    dup = [k for k, v in collections.Counter(r["gene_symbol"] for r in sel).items() if v > 1]
    print(f"  MANE_Select だけにしたあと同名が残る遺伝子: {len(dup)} {dup[:10]}")
    if unmatched or dup:
        sys.exit("突き合わせに失敗した行がある。入力を確認すること。")

    sel.sort(key=lambda r: (r["chrom"], r["start_1based"]))
    os.makedirs(OUT, exist_ok=True)
    out = os.path.join(OUT, "gene_lengths_MANE_DepMap24Q4.tsv")
    with open(out, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(sel[0]), delimiter="\t")
        w.writeheader()
        w.writerows(sel)
    n_sc = sum(1 for r in sel if r["gene_effect_HCT116"] != "")
    print(f"出力: {out}")
    print(f"  MANE Select 遺伝子 {len(sel):,}(HCT116 の gene effect あり {n_sc:,}、なし {len(sel) - n_sc:,})")


if __name__ == "__main__":
    main()
