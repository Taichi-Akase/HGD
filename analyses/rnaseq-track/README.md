# rnaseq-track

The expression track over the target region that is distributed as
Supplementary Data with the manuscript.

Only the track is built here. Read trimming, alignment and transcript
quantification were done with published pipelines and tools, whose names and
versions are given in the Methods; there is no custom code for those steps, so
none is included.

## Script

`make_supplementary_data1_from_bam.py` runs bam2wig 1.6 (M. J. Axtell,
https://github.com/MikeAxtell/bam2wig) over the alignment with its default
settings — `-F 3844` (drop unmapped, secondary, QC-fail, duplicate and
supplementary alignments), `-s both` (both strands combined), threshold 0, no
normalisation — computes log2(depth + 1) per base, and writes the target region
as a bedGraph, collapsing runs of equal value into one interval. The region is
padded by 10 kb while running and trimmed afterwards so that nothing is lost at
the edges.

```
python3 scripts/make_supplementary_data1_from_bam.py <BAM> <output .txt> <work dir>
```

bam2wig is expected on `PATH`; set `BAM2WIG` to point at the executable
elsewhere.

## Inputs

See `data/README.md`.

## Output

A bedGraph-formatted `.txt` with a UCSC track line, so that it loads directly
as a custom track.
