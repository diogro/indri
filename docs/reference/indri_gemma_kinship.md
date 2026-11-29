# Genomic relationship matrices as GEMMA computes them

The centred relationship matrix of GEMMA's `-gk 1`: \\Z Z' / M\\, where
`Z` holds the `M` SNP dosages each centred on its mean (missing dosages
set to the mean). With `groups`, one matrix per group (chromosome) from
the SNPs of all other groups, the leave-one-chromosome-out (LOCO)
matrices.

## Usage

``` r
indri_gemma_kinship(genotypes, groups = NULL)
```

## Arguments

- genotypes:

  Numeric matrix, individuals by SNPs (dosages).

- groups:

  Optional vector, one value per SNP (typically the chromosome).

## Value

A relationship matrix (individuals by individuals), or with `groups` a
list of them named by group.
