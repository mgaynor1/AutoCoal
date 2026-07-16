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

### Calculate Genotype Frequency for A and B

Assuming a and b alleles are both rare (~1% population frequency), we
calculate the joint frequencies and the frequency of each genotype at
loci A and B for selfing rates between 0 and 1.

``` r
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)
ddA <- c()
ddB <- c()
meanDD <- c()

for(i in 1:length(sset)){
  out <- tetraploid_2loci(numpedigrees = 1000000, 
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

### Format for Plotting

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

### Plot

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

``` r
sset <- round(c(seq(from = 0.000000, to = 0.990000, length.out = 100), 1.000000), digits = 6)
avals <- c(1/24, 1/12, 1/8, 1/6)
allddA <- c()
allddB <- c()
allmeanDD <- c()
counter <- 1
for(j in 1:length(avals)){
for(i in 1:length(sset)){
  out <- tetraploid_2loci(numpedigrees = 1000000, 
                          max2lines = 8,
                          s = sset[i], 
                          alphaA = avals[j], 
                          alphaB = avals[j],
                          pa = 0.010000, 
                          pb = 0.010000)
  
  allddA[[counter]] <- t(out$DDs$meanDvectA)
  allddB[[counter]] <- t(out$DDs$meanDvectB)
  allmeanDD[[counter]] <- out$DDs$meanDDmat
  counter <- counter + 1
}
}
```

``` r
keyA <-  c("AAAA", "AAAa","AAaa", "Aaaa", "aaaa")
keyB <- c("BBBB", "BBBb", "BBbb", "Bbbb", "bbbb")
fillme <- c()
avals <- c(1/24, 1/12, 1/8, 1/6)

count2 <- 1
  addme <- -1
# row, column
for(x in 1:4){
  av <- avals[x]
  addme <- addme+1
for(r in 1:101){
  collect <- matrix(ncol = 8, nrow = 25)
  collect[,1] <-  sset[r]
  collect[,2] <-  av
  counter <- 1
  for(i in 1:5){
    for(j in 1:5){
      index <- ((av*101)+r)
      collect[counter,3] <- keyA[i]
      collect[counter,4] <- keyB[j]
      collect[counter,5] <- allmeanDD[[index]][i, j]
      collect[counter,6] <- allddA[[index]][1, i]
      collect[counter,7] <- allddB[[index]][1, j]
      collect[counter,8] <- as.numeric(log10(allmeanDD[[index]][i, j]) -
                               log10(allddA[[index]][1, i]) - 
                               log10(allddB[[index]][1, j]))
      counter <- counter + 1
    }
  }

  fillme[[count2]] <- collect
  count2 <- count2 +1
  }
}
  
allalph <- do.call(rbind, fillme)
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

``` r
library(gganimate)
library(gifski)

plots <- list(
  excessplot,
  excessplota1,
  excessplota2,
  excessplota3,
  excessplota4
)

files <- sprintf("frame%03d.png", seq_along(plots))

# Save each plot at high resolution
purrr::walk2(plots, files, ~ggsave(
  filename = .y,
  plot = .x,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
))

# Create GIF
gifski(
  png_files = files,
  gif_file = "man/figures/explicit_my3.gif",
  width = 2400,
  height = 1800,
  delay = 1
)

unlink(files)
```

![](../reference/figures/explicit_my3.gif)
