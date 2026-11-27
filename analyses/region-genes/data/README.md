# region-genes / data

Inputs are not tracked by git. Place the files below in this directory, or
point `HGD_DATA` at the directory that holds them.

## From DepMap

DepMap Public 24Q4, `CRISPRGeneEffect.csv` (Chronos gene effect), downloaded
from the DepMap portal.

| file | size (bytes) | md5 |
| --- | --- | --- |
| `DepMap_CRISPRGeneEffect_24Q4_20250413downloaded.csv` | _to be completed_ | |
| `DepMap_CRISPRGeneEffect_24Q4_HCT116_ACH-000971_ver1.0_20250413.tsv` | _to be completed_ | |

The `.tsv` is the HCT116 (ACH-000971) column of that release, extracted for
this study.

## MANE BED12 files

| file | size (bytes) | md5 |
| --- | --- | --- |
| `DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed` | 3,347,607 | `3381b964538a35d392d8780e64fb625d` |
| `hg38_MANE_bed12_20250413.bed` | 3,402,368 | `8222bd8b5214ce11ea1d4efab66de4dd` |
| `hg38_MANE_gene_symbol_bed12_20250413.bed` | _to be completed_ | |

These three were derived for this study from the MANE release 1.4 BED12 and
the DepMap release above: `hg38_MANE_bed12_20250413.bed` carries the transcript
ID in the name column, `hg38_MANE_gene_symbol_bed12_20250413.bed` carries the
gene symbol, and `DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed` carries
`SYMBOL_geneeffect`. `check_depmap_bed.py` verifies the third against the
DepMap release it was built from.
