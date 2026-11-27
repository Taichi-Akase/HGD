# shared/

Reference annotation used by more than one analysis. The files are not tracked
by git; derive them with the commands below and verify the checksums.

## GENCODE release 47, basic annotation

Download `gencode.v47.basic.annotation.gtf.gz` from GENCODE release 47 and
decompress it:

```
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz
```

| file | size (bytes) | md5 |
| --- | --- | --- |
| `gencode.v47.basic.annotation.gtf` | 1,050,847,297 | `2ebec764ff92f1472ea51b0dd4a78a20` |

## Derived files used by the analyses

Both are plain subsets of that GTF. Write them into `shared/gencode_v47/`:

```
mkdir -p shared/gencode_v47
awk -F'\t' '$1=="chrX" && $3=="gene"'       gencode.v47.basic.annotation.gtf \
    > shared/gencode_v47/gencode_v47_basic_chrX_genes.gtf
awk -F'\t' '$1=="chrX" && $3=="transcript"' gencode.v47.basic.annotation.gtf \
    > shared/gencode_v47/gencode_v47_basic_chrX_tx.gtf
```

| file | lines | size (bytes) | md5 |
| --- | --- | --- | --- |
| `gencode_v47_basic_chrX_genes.gtf` | 2,956 | 529,561 | `85a16525e2b4e83e323e42bacd8dcdb8` |
| `gencode_v47_basic_chrX_tx.gtf` | 5,613 | 2,295,712 | `02a66110486d7f825e2b3919c1594021` |

The checksums above were reproduced from the GTF with exactly these commands.
