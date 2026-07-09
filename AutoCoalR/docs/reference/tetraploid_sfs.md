# Tetraploid Coalescence Simulation

Simulate backwards-in-time conditional and marginal site frequency
spectrums (SFS) for a population of tetraploids with tetrasomic
inheritance, mixed mating (outcrossing and selfing), and double
reduction. Generations are non-overlapping and mixed-mating follows a
Wright-Fisher model.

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
  this is the r value.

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
