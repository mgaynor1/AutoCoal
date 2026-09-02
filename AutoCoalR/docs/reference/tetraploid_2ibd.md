# Tetraploid two-locus IBD frequencies

Simulate two unlinked loci backwards-in-time for a population of
tetraploids with tetrasomic inheritance, mixed mating (outcrossing and
selfing), and double reduction. Here, we calculate the frequencies for
each IBD state for two biallelic loci and return the mean across all
pedigrees for locus A and locus B.

## Usage

``` r
tetraploid_2ibd(numloci, max2lines, s, alphaA, alphaB)
```

## Arguments

- numloci:

  Number of loci to generate.

- s:

  Probability an individual is produced by self-fertilization. Value may
  range from 0 to 1, however it cannot be equal to one.

- alphaA:

  Probability of double reduction at locus A. Value may range from 0 to
  1.

- alphaB:

  Probability of double reduction at locus B. Value may range from 0 to
  1.

- max2line:

  Assumed number of 2-line branches at top of tree. In our manuscript,
  this value is equal to 2^r.

## Value

List of values, including: numloci, max2lines, s, alphaA, alphaB, pa,
pb, and DDs. DDs is a list of three items: meanDvectA, meanDvectB, and
meanDDmat.

## Examples

``` r
out <- tetraploid_2ibd(numloci = 1,
                        max2line = 4,
                        s = 0.010000,
                        alphaA = 0.01,
                        alphaB = 0.01)
#> Starting now.
#> Elapsed (seconds): 0 s
```
