# intron-length / data

Inputs are not tracked by git. Place the files below in this directory, or
point `HGD_DATA` at the directory that holds them.

| file | size (bytes) | md5 | where it comes from |
| --- | --- | --- | --- |
| `gencode.v47.basic.annotation.gtf` | 1,050,847,297 | `2ebec764ff92f1472ea51b0dd4a78a20` | GENCODE release 47, basic annotation (see `shared/README.md` for the URL) |
| `DepMap-24Q4_MANE_bed12_full_ver1.0_20250413.bed` | 3,347,607 | `3381b964538a35d392d8780e64fb625d` | derived for this study; see `analyses/region-genes/data/README.md` |
| `hg38_MANE_bed12_20250413.bed` | 3,402,368 | `8222bd8b5214ce11ea1d4efab66de4dd` | derived for this study; see `analyses/region-genes/data/README.md` |

`prepare_inputs.py` writes one further file into this directory:

| file | size (bytes) | md5 |
| --- | --- | --- |
| `gencode_v47_MANE_tags.tsv` | 1,566,214 | `bc37c0ed81060f854b1c0f8108d7af4b` |
