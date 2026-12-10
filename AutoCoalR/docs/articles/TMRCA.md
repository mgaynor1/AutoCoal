# TMRCA

Based on Arnold et al. (2012), for a well-mixed autotetraploid
population without double reduction, the rate of coalescence is 1/4 and
$`N_e=4N`$. Here, we find that the rate of coalescence
$`\lambda = \frac{1+2\alpha}{4-3s+2\alpha}`$ where s is probability of
self fertilization and $`\alpha`$ is probability of double reduction.
Additionally, $`N_e = \frac{N}{\lambda} = \frac{4N}{1+3F}`$ where F,
Bennett’s probability of identity, is equal to
$`\frac{s+2\alpha}{4-3s+2\alpha}`$.

## Bennett’s F

Here we look at the impact of s, the probability of self fertilization,
and $`\alpha`$, the probability of double reduction, on F. Here
$`F = \frac{s+2\alpha}{4-3s+2\alpha}`$.

Note, we show these plots between 0 and 1/6 as $`\alpha`$ theoritical
maximum is 1/6.

``` r

Fout <- list()
Faout <- list()
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)

for(s in 1:length(sset)){
  Fout  <- c(Fout, BennettF(s = sset[[s]], a = 0.0))
  Faout  <- c(Faout, BennettF(s = 0.0, a = sset[s]))
}

Fout <- do.call(rbind, Fout)
Faout <- do.call(rbind, Faout)

par(mfrow = c(1, 2))
plot(x = sset, y = Fout, xlab = "Selfing Rate", ylab = "F", ylim = c(0,1))
plot(x = sset, y = Faout, ylim = c(0,1), xlab = "Double Reduction", ylab = "F")
```

![](TMRCA_files/figure-html/unnamed-chunk-2-1.png)

``` r

par(mfrow = c(1, 2))
plot(x = sset, y = Fout,xlim = c(0, 1/6), xlab = "Selfing Rate", ylab = "F", ylim = c(0,1))
plot(x = sset, y = Faout, xlim = c(0, 1/6), ylim = c(0,1), xlab = "Double Reduction", ylab = "F")
```

![](TMRCA_files/figure-html/unnamed-chunk-3-1.png)

## Effective Population Size

Here we calculate $`N_e = \frac{4N}{1+3F}`$ assuming a population size
of 10 million.

Note, we show these plots between 0 and 1/6 as $`\alpha`$ theoritical
maximum is 1/6.

``` r

FoutNE <- ((4*1000000)/(1 + (3*Fout)))
FaoutNE <- ((4*1000000)/(1 + (3*Faout)))

par(mfrow = c(1, 2))
plot(x = sset, y = FoutNE, xlab = "Selfing Rate", ylab = "Effective Population Size",ylim= c(1000000, 4000000))
plot(x = sset, y = FaoutNE, xlab = "Double Reduction", ylab = "Effective Population Size", ylim= c(1000000, 4000000))
```

![](TMRCA_files/figure-html/unnamed-chunk-4-1.png)

``` r

par(mfrow = c(1, 2))
plot(x = sset, y = FoutNE, xlim = c(0, 1/6), ylim= c(1000000, 4000000), xlab = "Selfing Rate", ylab = "Effective Population Size")
plot(x = sset, y = FaoutNE, xlim = c(0, 1/6),ylim= c(1000000, 4000000),  xlab = "Double Reduction", ylab = "Effective Population Size")
```

![](TMRCA_files/figure-html/unnamed-chunk-5-1.png)
