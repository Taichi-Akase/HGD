# region-genes

Gene content of the target region (chrX:130,000,001–150,000,000, hg38) and the
CRISPR dependency score of each gene in HCT116 (ACH-000971).

## Scripts

| script | what it does |
| --- | --- |
| `count_genes.py` | counts the annotated loci in the region by gene class and GENCODE biotype, and writes the gene inventory |
| `reconcile_counts.py` | reconciles the GENCODE count with the MANE and DepMap sets, so that every difference between the two totals is accounted for |
| `make_depmap_table.py` | builds the table of DepMap gene effect scores for the genes in the region; genes with two MANE rows are resolved to MANE Select using the transcript GTF |
| `plot_depmap_rank.py` | rank plot of the gene effect scores, for the loci lying entirely within the region (69 points; the one locus that spans a breakpoint is kept in the table but not plotted) |
| `check_depmap_bed.py` | checks the annotated BED against the DepMap release it was built from |
| `count_ieg_genes.py` | gene counts for each intermediate deletion interval and each essential-gene locus; interval boundaries are the cut sites derived from the sgRNA sequences |
| `deges_tiling.py` | checks whether the deletion intervals tile the region without gaps |

Order:

```
python3 scripts/count_genes.py
python3 scripts/reconcile_counts.py
python3 scripts/make_depmap_table.py
python3 scripts/plot_depmap_rank.py
```

`check_depmap_bed.py`, `count_ieg_genes.py` and `deges_tiling.py` are checks and
can be run independently.

## Inputs

See `data/README.md`, plus the chrX annotation in `shared/`.

## Outputs

Written to `out/`: the gene inventory, the biotype breakdown, the reconciliation
table, the DepMap gene effect table, the per-interval gene counts and the rank
plot.
