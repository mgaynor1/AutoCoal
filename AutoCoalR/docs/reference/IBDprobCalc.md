# Identity by Decent Probability Calculation

The five absorbing states of IBD - Representing state (1) four
individuals, 1 descendant each. (2) 3 individuals, with two descendants,
one descendant, and one descendant. (3) 1 individual with three
descendants and one inidvidual with one descendant. (4) 2 individuals
with two descendants each. (5) 1 individual with 4 descendants.

## Usage

``` r
IBDprobCalc(s, a)
```

## Arguments

- s:

  selfing rate.

- a:

  probability of double reduction, or alpha.

## Value

Vector of 5 probablities.

## Examples

``` r
checkIBD <- IBDprobCalc(s = 0.5, a = 0.01)
```
