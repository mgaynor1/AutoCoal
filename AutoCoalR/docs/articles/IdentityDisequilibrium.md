# IdentityDisequilibrium

## Identity Disequilibrium

Selfing can result in genotypes at unlinked loci being non-independent.
In a diploid, with two unlinked loci A and B, identity disequilibrium
can be seen in an excess of homozygote-homozygote and
heterozygote-heterozygote genotypes (i.e., excess of AABB, aabb, and
AaBb), with a deficiency of homozygote-heterozygote genotypes (i.e.,
deficiency of AABb, AaBB, aaBb, Aabb).

Here we explore two unlinked loci in a tetraploid with no double
reduction.

### No Double Reduction - Alpha = 0

#### Calculate Genotype Frequency for A and B

Assuming a and b alleles are both rare (~1% population frequency), we
calculate the joint frequencies and the frequency of each genotype at
loci A and B for selfing rates between 0 and 1.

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
calculating excess/deficiency. Here, we calculate the log ratio of
observed joint frequency to the expected frequency under independence.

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

#### 1 \> Alpha \> 0

##### Calculate Genotype Frequency for A and B

``` r
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)
avals <- c(1/24, 1/12, 1/8, 1/6)
allddA <- list(c(),c(), c(),c() )
allddB <- list(c(), c(), c(), c())
allmeanDD <- list(c(), c(), c(), c())
for(j in 1:length(avals)){
  for(i in 1:length(sset)){
    out <- tetraploid_2loci(numloci = 1000000, 
                            max2lines = 8,
                            s = sset[i], 
                            alphaA = avals[j], 
                            alphaB = avals[j],
                            pa = 0.010000, 
                            pb = 0.010000)
    
    allddA[[j]][[i]] <- t(out$DDs$meanDvectA)
    allddB[[j]][[i]]  <- t(out$DDs$meanDvectB)
    allmeanDD[[j]][[i]] <- out$DDs$meanDDmat
  
  }
}
```

##### Format

``` r
keyA <-  c("AAAA", "AAAa","AAaa", "Aaaa", "aaaa")
keyB <- c("BBBB", "BBBb", "BBbb", "Bbbb", "bbbb")
fillme <- list(c(),c(), c(),c() )
avals <- c(1/24, 1/12, 1/8, 1/6)

count2 <- 1
  addme <- -1
# row, column
for(x in 1:4){
  av <- avals[x]
for(r in 1:101){
  collect <- matrix(ncol = 8, nrow = 25)
  collect[,1] <-  sset[r]
  collect[,2] <-  av
  counter <- 1
  for(i in 1:5){
    for(j in 1:5){
      collect[counter,3] <- keyA[i]
      collect[counter,4] <- keyB[j]
      collect[counter,5] <- allmeanDD[[x]][[r]][i, j]
      collect[counter,6] <- allddA[[x]][[r]][1, i]
      collect[counter,7] <- allddB[[x]][[r]][1, j]
      collect[counter,8] <- as.numeric(log10(allmeanDD[[x]][[r]][i, j]) -
                               log10(allddA[[x]][[r]][1, i]) - 
                               log10(allddB[[x]][[r]][1, j]))
      counter <- counter + 1
    }
  }

  fillme[[x]][[r]] <- collect
  }
}
  
allalph <- rbind(do.call(rbind, fillme[[1]]), do.call(rbind, fillme[[2]]), do.call(rbind, fillme[[3]]), do.call(rbind, fillme[[4]]))
ALLalph <- as.data.frame(allalph)
colnames(ALLalph) <- c("s", "alpha", "Row", "Column", "jointfreq", "freqA", "freqB", "pme")
ALLalph$pme <- as.numeric(ALLalph$pme)
ALLalph$s <- as.numeric(ALLalph$s)
ALLalph$alpha <- as.numeric(ALLalph$alpha)
ALLalph$jointfreq<- round(as.numeric(ALLalph$jointfreq), digits = 7)
ALLalph$freqA<- as.numeric(ALLalph$freqA)
ALLalph$freqB <- as.numeric(ALLalph$freqB)
ALLalph$Row <- factor(ALLalph$Row, levels = c("AAAA", "AAAa",
                      "AAaa", "Aaaa",
                      "aaaa"))
ALLalph$Column <- factor(ALLalph$Column, levels =  c("BBBB", "BBBb",
                      "BBbb", "Bbbb",
                      "bbbb"))
```

##### Plot

``` r
ALLalph1 <- ALLalph[which(ALLalph$alpha == (unique(ALLalph$alpha))[1]), ]
ALLalph2 <- ALLalph[which(ALLalph$alpha == (unique(ALLalph$alpha))[2]), ]
ALLalph3 <- ALLalph[which(ALLalph$alpha ==  (unique(ALLalph$alpha))[3]), ]
ALLalph4 <- ALLalph[which(ALLalph$alpha == (unique(ALLalph$alpha))[4]), ]
excessplota1 <- ggplot(ALLalph1, aes(x = s, y = pme)) +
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
  labs(title="alpha = 1/24")
excessplota2 <- ggplot(ALLalph2, aes(x = s, y = pme)) +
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
   labs(title="alpha = 1/12")

excessplota3 <- ggplot(ALLalph3, aes(x = s, y = pme)) +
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
 labs(title="alpha = 1/8")

excessplota4 <- ggplot(ALLalph4, aes(x = s, y = pme)) +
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
   labs(title="alpha = 1/6")
```

``` r
excessplota1
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-8-1.png)

``` r
excessplota2
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-8-2.png)

``` r
excessplota3
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-8-3.png)

``` r
excessplota4
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-8-4.png)

#### Alpha = 1

##### Calculate Genotype Frequency for A and B

``` r
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)
dd1A <- c()
dd1B <- c()
mean1DD <- c()

for(i in 1:length(sset)){
  out <- tetraploid_2loci(numloci = 1000000, 
                          max2lines = 8,
                          s = sset[i], 
                          alphaA = 1.0, 
                          alphaB = 1.0,
                          pa = 0.010000, 
                          pb = 0.010000)
  
  dd1A[[i]] <- t(out$DDs$meanDvectA)
  dd1B[[i]] <- t(out$DDs$meanDvectB)
  mean1DD[[i]] <- out$DDs$meanDDmat
}
```

##### Format and Plot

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
      collect[counter,4] <- mean1DD[[r]][i, j]
      collect[counter,5] <- dd1A[[r]][1, i]
      collect[counter,6] <- dd1B[[r]][1, j]
      collect[counter,7] <- as.numeric(log10(mean1DD[[r]][i, j]) -
                               log10(dd1A[[r]][1, i]) - 
                               log10(dd1B[[r]][1, j]))
      counter <- counter + 1
    }
  }
  fillme[[r]] <- collect
}
alla0 <- do.call(rbind, fillme)
ALLa0 <- as.data.frame(alla0)
colnames(ALLa0) <- c("s", "Row", "Column", "jointfreq", "freqA", "freqB", "pme")
ALLa0$pme<- as.numeric(ALLa0$pme)
ALLa0$s<- as.numeric(ALLa0$s)
ALLa0$jointfreq<- round(as.numeric(ALL$jointfreq), digits = 7)
ALLa0$freqA<- as.numeric(ALLa0$freqA)
ALLa0$freqB <- as.numeric(ALLa0$freqB)
ALLa0$Row <- factor(ALLa0$Row, levels = c("AAAA", "AAAa",
                      "AAaa", "Aaaa",
                      "aaaa"))
ALLa0$Column <- factor(ALLa0$Column, levels =  c("BBBB", "BBBb",
                      "BBbb", "Bbbb",
                      "bbbb"))

excessplota5 <- ggplot(ALLa0, aes(x = s, y = pme)) +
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
   labs(title="alpha = 1")
excessplota5
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-10-1.png)

### Combined Alpha

#### Plot - 6 Alpha Values

``` r
ALL$alpha <- 0 
ALLa0$alpha <- 1.0
combo <- rbind(ALL, ALLalph, ALLa0)
combo$alpha <- factor(combo$alpha, levels = c(0, unique(ALLalph$alpha), 1), 
                      labels = c("0", "1/24", "1/12", "1/8", "1/6", "1"))

ggplot(combo, aes(x = s, y = pme, 
                       group = factor(alpha), color = factor(alpha))) +
              geom_line() +
              facet_grid2(Row ~ Column, scale = "free_y", 
                          axes = "y", independent = "y") +
              theme_bw() +
              scale_x_continuous(breaks = c(0.0, 0.2, 0.4, 0.6, 0.8, 1.0),
                                 labels = c("0.", "0.2", "0.4", "0.6", "0.8", "1.")) +
              geom_hline(yintercept = 0, alpha = 0.5) +
              labs(x = expression(italic(s)), y = expression(log[10]~excess))  +
              #theme(legend.position = "none") +
              theme(text = element_text(size = 8)) 
```

![](IdentityDisequilibrium_files/figure-html/unnamed-chunk-11-1.png)

#### GIF - 25 Alpha Values

![](../reference/figures/gganimate-alpha.gif)

#### GIF - Covariance

Here we plot the covariance P(X_A, X_B)-P(X_A)P(X_B).

![](../reference/figures/gganimate-covar4alphacolor.gif)
