# Tetraploid Coalescence Simulation

Simulate backwards-in-time conditional and marginal site frequency
spectrums (SFS) for a population of tetraploids with mixed mating
(outcrossing and selfing) and double reduction. @param samplesize Sample
size, i.e. number of autotetraploid individual. @param numpedigrees
Number of pedigrees to generate. @param numloci Number of gene
genealogies to generate given each pedigree. @param max2line Assumed
number of 2-line branches at top of tree. In our manuscript, this is the
r value. @param s Probability an individual is produced by
self-fertilization. Value may range from 0 to 1. @param alpha
Probability of double reduction. Value may range from 0 to 1.

## Usage

``` r
tetraploid_sfs(samplesize, numpedigrees, numloci, max2lines, s, alpha)
```

## Value

    List of values, including: samplesize, numpedigrees, numloci, max2lines, s, alpha, SFSs: Conditional SFS for each pedigree, and margSFS.

## Examples

``` r
out <- tetraploid_sfs(samplesize = 10,
                      numpedigrees = 1,
                      numloci = 100,
                      max2lines = 4,
                      s = 0.5,
                      alpha = 0.01)
#> Starting now.
#> Elapsed (seconds): 0 s
```
