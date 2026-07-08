# Bennett's F Calculation

Probability of identity by decent for two gene copies chosen uniformly
at random without replacement from the same individual. 1/3 of the time
the gametes are expected to be from the same gamete. 2/3 of the time,
the gametes are from different gametes. This value can be used to
calculate time to common ancestor, where Ne = 4N/1+3F.

## Usage

``` r
BennettF(s, a)
```

## Arguments

- s:

  selfing rate.

- a:

  probability of double reduction, or alpha.

## Value

Single value representing Bennet's F.

## Examples

``` r
bF <- BennettF(s = 0.5, a = 0.01)
```
