# Genomic relationship matrices as GEMMA computes them

Computes GEMMA's centred genomic relationship matrix (`-gk 1`), \\Z Z' /
M\\, where `Z` contains the `M` mean-centred SNP dosages (with missing
entries imputed at the SNP mean). When `groups` is provided, returns one
leave-one-group-out (typically leave-one-chromosome-out, LOCO) matrix
per group using all remaining SNPs.

## Usage

``` r
indri_gemma_kinship(genotypes, groups = NULL)
```

## Arguments

- genotypes:

  Numeric matrix of dosages with individuals in rows and SNPs in
  columns.

- groups:

  Optional vector of length `ncol(genotypes)` defining groups (such as
  chromosomes).

## Value

A symmetric relationship matrix (individuals by individuals), or a list
of matrices named by group when `groups` is supplied.
