# repeat-content

Repeat and transposable-element content of the target region
(chrX:130,000,001–150,000,000, hg38), compared with chrX and with the genome.
RepeatMasker is not re-run: the repeat annotation of the reference assembly is
the one distributed by UCSC, and both of the versions UCSC serves are analysed.

## Scripts

| script | what it does |
| --- | --- |
| `repeat_content.py` | occupancy of every repeat class and family in the region, on chrX and genome-wide, merging overlapping annotations within each class |
| `make_repeat_tables.py` | turns that output into the manuscript tables |
| `gene_te_overlap.py` | how much of the region is gene, how much is transposable element, and how much is both, painting one mask over the region so that nothing is double-counted |
| `region_percentile.py` | where the region falls in the distribution of 20 Mb windows across the genome |

Run them in that order:

```
python3 scripts/repeat_content.py
python3 scripts/make_repeat_tables.py
```

`gene_te_overlap.py` and `region_percentile.py` are independent of each other
and can be run at any point after the inputs are in place.

## Inputs

See `data/README.md`. `gene_te_overlap.py` also reads the chrX gene annotation
from `shared/`.

## Outputs

Written to `out/`: the per-class and per-family occupancy tables, the
gene/transposable-element overlap summary, and the percentile of the region.
