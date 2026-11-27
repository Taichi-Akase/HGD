#!/usr/bin/env python3
"""Build gencode_v47_MANE_tags.tsv, the one derived input of this analysis.

Inputs (place them in data/, or point HGD_DATA at the directory holding them;
see data/README.md for where each one comes from):

1. DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed
   MANE BED12 annotated with the DepMap 24Q4 HCT116 gene effect. The name
   column is "SYMBOL_geneeffect". Used as is; nothing to prepare.
2. hg38_MANE_bed12_20250413.bed
   The same MANE BED12 with ENST in the name column. Matched to 1 by
   coordinates to recover the transcript ID. Used as is.
3. gencode.v47.basic.annotation.gtf
   Read by this script to write gencode_v47_MANE_tags.tsv: the transcripts
   tagged MANE_Select or MANE_Plus_Clinical, with their coordinates. The GTF
   itself is about 1 GB and is not copied.

Usage:
    python3 scripts/prepare_inputs.py
"""
import os
import re

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Inputs live in this analysis's data/ directory; override with HGD_DATA.
DATA = os.environ.get("HGD_DATA", os.path.join(HERE, "data"))

SRC_GTF = os.path.join(DATA, "gencode.v47.basic.annotation.gtf")
REQUIRED = (
    "DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed",
    "hg38_MANE_bed12_20250413.bed",
)


def main():
    os.makedirs(DATA, exist_ok=True)

    missing = [n for n in REQUIRED + (os.path.basename(SRC_GTF),)
               if not os.path.exists(os.path.join(DATA, n))]
    if missing:
        raise SystemExit(
            "missing input(s) in %s:\n  %s\nSee data/README.md."
            % (DATA, "\n  ".join(missing)))

    out = os.path.join(DATA, "gencode_v47_MANE_tags.tsv")
    n = 0
    with open(SRC_GTF) as fi, open(out, "w") as fo:
        fo.write("transcript_id\tgene_id\tgene_name\tchrom\tstart_1based\tend\tstrand\tmane_tag\n")
        for line in fi:
            if "MANE_" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "transcript":
                continue
            tags = re.findall(r'tag "(MANE_[A-Za-z_]+)"', f[8])
            tag = "MANE_Select" if "MANE_Select" in tags else (
                "MANE_Plus_Clinical" if "MANE_Plus_Clinical" in tags else None)
            if tag is None:
                continue
            g = lambda k: re.search(k + r' "([^"]+)"', f[8]).group(1)
            fo.write("\t".join([g("transcript_id"), g("gene_id"), g("gene_name"),
                                f[0], f[3], f[4], f[6], tag]) + "\n")
            n += 1
    print(f"wrote: {out} ({n:,} transcripts)")


if __name__ == "__main__":
    main()
