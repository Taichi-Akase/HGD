# intron-length

Total exonic and total intronic length of essential and non-essential genes,
genome-wide. Each gene is represented by its single MANE Select transcript;
genes are split by their HCT116 CRISPR gene effect score and the two groups are
compared with a two-sided Welch's t-test.

## Scripts

| script | what it does |
| --- | --- |
| `prepare_inputs.py` | extracts the MANE Select and MANE Plus Clinical transcripts from the GENCODE GTF into `gencode_v47_MANE_tags.tsv` |
| `build_gene_table.py` | one row per gene: MANE Select transcript, exonic length, intronic length, gene effect score, group |
| `compare_lengths.py` | the group comparison and the test statistics |
| `plot_length_boxplots.py` | the box plots |

```
python3 scripts/prepare_inputs.py
python3 scripts/build_gene_table.py
python3 scripts/compare_lengths.py
python3 scripts/plot_length_boxplots.py
```

## Definitions

Exonic length is the sum of the lengths of all exons of the transcript,
untranslated regions included. Intronic length is the genomic span of the
transcript minus its exonic length, so single-exon genes have an intronic
length of zero and are kept. MANE Plus Clinical transcripts are excluded, so
that every gene contributes exactly one value per measure.

## Inputs

See `data/README.md`.

## Outputs

Written to `out/`: the per-gene table, the comparison statistics and the plots.
