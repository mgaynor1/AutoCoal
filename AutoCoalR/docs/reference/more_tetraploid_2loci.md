# Tetraploid two-locus genotype frequencies across 101 selfing rates

Simulate two unlinked loci backwards-in-time for a population of
tetraploids with tetrasomic inheritance, mixed mating (outcrossing and
selfing), and double reduction. See
[`tetraploid_sfs()`](http://mlgaynor.com/AutoCoal/reference/tetraploid_sfs.md)
for more information on the simulation. Here, we calculate the genotype
frequencies for two biallelic loci and return the mean across all
pedigrees for locus A and locus B for 101 selfing rates.

## Usage

``` r
more_tetraploid_2loci(numloci, max2lines, alphaA, alphaB, pa, pb)
```

## Arguments

- numloci:

  Number of loci to generate.

- alphaA:

  Probability of double reduction at locus A. Value may range from 0 to
  1.

- alphaB:

  Probability of double reduction at locus B. Value may range from 0 to
  1.

- pa:

  Population frequency of focal allele a at locus A.

- pb:

  Population frequency of focal allele b at locus B.

- max2line:

  Assumed number of 2-line branches at top of tree. In our manuscript,
  this value is equal to 2^r.

## Value

List of values, including: numloci, max2lines, alphaA, alphaB, pa, pb,
and DDs. DDs is a list of three items: meanDvectA, meanDvectB,
meanDDmat, and svec.

## Examples

``` r
out <- more_tetraploid_2loci(numloci = 1,
                        max2line = 8,
                        alphaA = 0.01,
                        alphaB = 0.01,
                        pa = 0.5,
                        pb = 0.5)
#> Starting now.
#> Elapsed (seconds): 0 s
```
