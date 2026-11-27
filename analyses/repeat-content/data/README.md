# repeat-content / data

Inputs are not tracked by git; `rmsk.txt.gz` and `rmskOutCurrent.txt.gz` alone
are over 100 MB each, which GitHub refuses. Download them from the UCSC Genome
Browser and place them in this directory.

```
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmskOutCurrent.txt.gz
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chrX.fa.gz
```

| file | size (bytes) | md5 |
| --- | --- | --- |
| `rmsk.txt.gz` | 155,633,856 | `b2e108b535550ba9e3cf83c77417380f` |
| `rmskOutCurrent.txt.gz` | 170,393,235 | `85f2738f7b83995fef2fc3fb9df4de66` |
| `gap.txt.gz` | 12,368 | `da739b566b6a0db5eb0dd6c8c206adb6` |
| `hg38.chrom.sizes` | 11,672 | `c42e9f75fff906c6a7143cb2fac86602` |
| `chrX.fa.gz` | 49,662,430 | `58259f5bd35fe7e16aeec4c24ee02206` |

UCSC refreshes these tables over time, so the checksums, not the URLs, identify
the versions that were used. `rmsk` and `rmskOutCurrent` are two different
RepeatMasker runs of the same assembly; both are analysed, and the manuscript
states which one each number comes from.

`chrX.fa.gz` is used only to count assembly N bases, which set the non-N
denominator of every percentage.
