# IdentityDisequilibrium

## Identity Disequilibrium

Selfing can result in genotypes at unlinked loci being non-independent.
In a diploid, with two unlinked loci A and B, identity disequilibrium
can be seen in an excess of homozygote-homozygote and
heterozygote-heterozygote genotypes (i.e., excess of AABB, aabb, and
AaBb), with a deficiency of homozygote-heterozygote genotypes (i.e.,
deficiency of AABb, AaBB, aaBb, Aabb).

Here we explore two unlinked loci in a tetraploid.

### No Double Reduction - Alpha = 0

#### Calculate Genotype Frequency for A and B

Assuming a and b alleles are both rare (~1% population frequency), we
calculate the joint frequencies and the frequency of each genotype at
locus A and at locus B for selfing rates between 0 and 1.

``` r
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)
ddA <- c()
ddB <- c()
meanDD <- c()

for(i in 1:length(sset)){
  out <- tetraploid_2loci(numloci = 1000000, 
                          max2lines = 8,
                          s = sset[i], 
                          alphaA = 0.000000, 
                          alphaB = 0.000000,
                          pa = 0.010000, 
                          pb = 0.010000)
  
  ddA[[i]] <- t(out$DDs$meanDvectA)
  ddB[[i]] <- t(out$DDs$meanDvectB)
  meanDD[[i]] <- out$DDs$meanDDmat
}
```

#### Format

Here we are converting the simulations into a plotable format and
calculating excess/deficiency. We calculate the log ratio of observed
joint frequency to the expected frequency under independence.

``` r
keyA <-  c("AAAA", "AAAa","AAaa", "Aaaa", "aaaa")
keyB <- c("BBBB", "BBBb", "BBbb", "Bbbb", "bbbb")
fillme <- c()
# row, column
for(r in 1:101){
  collect <- matrix(ncol = 7, nrow = 25)
  collect[,1] <-  sset[r]
  counter <- 1
  for(i in 1:5){
    for(j in 1:5){
      collect[counter,2] <- keyA[i]
      collect[counter,3] <- keyB[j]
      collect[counter,4] <- meanDD[[r]][i, j]
      collect[counter,5] <- ddA[[r]][1, i]
      collect[counter,6] <- ddB[[r]][1, j]
      collect[counter,7] <- as.numeric(log10(meanDD[[r]][i, j]) -
                               log10(ddA[[r]][1, i]) - 
                               log10(ddB[[r]][1, j]))
      counter <- counter + 1
    }
  }
  fillme[[r]] <- collect
}
all <- do.call(rbind, fillme)
ALL <- as.data.frame(all)
colnames(ALL) <- c("s", "Row", "Column", "jointfreq", "freqA", "freqB", "pme")
ALL$pme<- as.numeric(ALL$pme)
ALL$s<- as.numeric(ALL$s)
ALL$jointfreq<- round(as.numeric(ALL$jointfreq), digits = 7)
ALL$freqA<- as.numeric(ALL$freqA)
ALL$freqB <- as.numeric(ALL$freqB)
ALL$Row <- factor(ALL$Row, levels = c("AAAA", "AAAa",
                      "AAaa", "Aaaa",
                      "aaaa"))
ALL$Column <- factor(ALL$Column, levels =  c("BBBB", "BBBb",
                      "BBbb", "Bbbb",
                      "bbbb"))
```

#### Plot

Similarly to the diploid case, we see excess homozygote-homozygote
(AAAABBBB, AAAAbbbb, aaaaBBBB, aaaabbbb).

Using terms seen in early literature and counts of the alternative
allele, we can simply these comparisons. Here, we consider the
following: 4 = homozygous (aaaa), 3 = triplex (Aaaa), 2 = duplex (AAaa),
1 = simplex (AAAa) and 0 = nulliplex (AAAA).

Summarizing:

- No matter the selfing rate, excess: (00),(04),(40),(44),(11),(22),(33)
  (7 total)  
- Excess with dip: (23), (32) (2 total)  
- No matter the selfing rate, deficiency: (01), (10), (14), (41) (4
  total)  
- As selfing rate increases there is a shift from deficiency to
  excess: (12) at s = 0.69, (21) at s = 0.69, (13) at s = 0.88, (31) at
  s = 0.88 (4 total)  
- As selfing rate increases there is a shift from excess to
  deficiency: (02) at s = 0.66, (03) at s = 0.86, (20) at s = 0.66, (30)
  at s = 0.86, (24) at s = 0.53, (34) at s = 0.81, (42) at s =
  0.53, (43) at s = 0.81 (8 total)

Simplified:

- No matter the selfing rate, there is a excess of
  homozygous-homozygous, triplex-triplex, duplex-duplex, simplex-simplex
  and nulliplex-nulliplex. We see a slight deficiency, but mostly excess
  for duplex-triplex.  
- No matter the selfing rate, there is a deficiency of
  nulliplex-homozygotes and simplex-homozygotes.  
- As selfing rate increases, we see a shift from deficiency to excess
  for simplex-duplex and simplex-triplex.  
- As selfing rate increases, we see a shift from excess to deficiency
  for nulliplex-duplex, nulliplex-triplex, duplex-homozygotes, and
  triplex-homozygotes.

``` r
 excessplot <- ggplot(ALL, aes(x = s, y = pme)) +
               geom_link2(aes(colour = after_stat(ifelse(y > 0, 
                                                         "positve", 
                                                         "negative")))) +
              scale_color_manual(values = c("#2c7bb6",  "#d7191c")) +
              facet_grid2(Row ~ Column, scale = "free_y", axes = "y", independent = "y") +
              theme_bw() +
              scale_x_continuous(breaks = c(0.0, 0.2, 0.4, 0.6, 0.8, 1.0),
                                 labels = c("0.", "0.2", "0.4", "0.6", "0.8", "1.")) +
              geom_hline(yintercept = 0) +
              labs(x = expression(italic(s)), y = expression(log[10]~excess))  +
              theme(legend.position = "none") +
              theme(text = element_text(size = 8)) + 
  labs(title = "alpha = 0")


 excessplot
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-4-1.png)

### Impact of Double Reduction

There are many ways to investigate these values. Here we show the impact
of double reduction past the theoritical maximum.

### Combined Alpha

#### Plot - 6 Alpha Values

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-10-1.png)

#### GIF - 25 Alpha Values

![](../reference/figures/gganimate-alpha.gif)

#### GIF - Covariance

Here we plot the covariance $`P(X_A, X_B)-P(X_A)P(X_B)`$.

![](../reference/figures/gganimate-covar4alphacolor.gif)
