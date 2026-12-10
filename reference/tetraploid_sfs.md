# Tetraploid site-frequency spectra

Simulate backwards-in-time conditional and marginal site-frequency
spectra (SFS) for a population of tetraploids with tetrasomic
inheritance, mixed mating (outcrossing and selfing), and double
reduction. Generations are non-overlapping and partial-selfing follows a
Wright-Fisher model. Here we include both recent ancestries conditional
of the population pedigree (2-line process) and deep ancestry (4-line
process). Mutation and selection are not included in this model. The
calculated site-frequency spectrum is the sum of the branch length
(i.e., time since the ancestor node) with a number of descendants. Here,
the conditional SFS is conditional on the population pedigree and
marginal SFS is across all pedigrees.

## Usage

``` r
tetraploid_sfs(samplesize, numpedigrees, numloci, max2lines, s, alpha)
```

## Arguments

- samplesize:

  Sample size (n), or the number of autotetraploid individual to sample
  from the population (N). Here we assume N, or population size, has
  gone to inifinity.

- numpedigrees:

  Number of pedigrees to generate.

- numloci:

  Number of gene genealogies to generate given each pedigree. Each
  individual has four alleles at each locus.

- s:

  Probability an individual is produced by self-fertilization. Value may
  range from 0 to 1, however it cannot be equal to one.

- alpha:

  Probability of double reduction. Value may range from 0 to 1.

- max2line:

  Assumed number of 2-line branches at top of tree. In our manuscript,
  this value is equal to 2^r.

## Value

List of values, including: samplesize, numpedigrees, numloci, max2lines,
s, alpha, SFSs (Conditional SFS for each pedigree), and margSFS (the
marginal SFS).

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
