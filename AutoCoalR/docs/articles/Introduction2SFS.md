# Introduction2SFS

## Site Frequency Spectrum - Introduction

The calculated site frequency spectrum (SFS) is the sum of the branch
length (, time since the ancestor node) with a number of descendants.
Here, the conditional SFS is conditional on the population pedigree and
marginal SFS is across all pedigrees.

Here we recreate Figure 5 from the manuscript using the
[`tetraploid_sfs()`](http://mlgaynor.com/AutoCoal/reference/tetraploid_sfs.md)
function.

### Generate the SFS

Simulate backwards-in-time conditional and marginal site frequency
spectrums (SFS) for a population of tetraploids with tetrasomic
inheritance, mixed mating (outcrossing and selfing), and double
reduction.

``` r
outA <- tetraploid_sfs(samplesize = 5, # n = 5
                      numpedigrees =  5,
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.1, 
                      alpha = 1/6)
```

### Plot the SFS

``` r
## Step 1: Format to plot
expectedSFS <- as.data.frame(do.call(cbind, outA$SFSs))
marginalSFS <- as.data.frame(outA$margSFS)

## Step 2: Plot
plotA <- ggplot() +
         geom_point(expectedSFS, mapping = aes(x = 1:19, y = V1), 
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFS, mapping = aes(x = 1:19, y = V1), 
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFS, mapping= aes(x = 1:19, y = V2),
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFS, mapping= aes(x = 1:19, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFS, mapping = aes(x = 1:19, y = V3), 
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFS, mapping = aes(x = 1:19,  y = V3),
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFS, mapping = aes(x = 1:19, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFS, mapping = aes(x = 1:19,  y = V4), 
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFS, mapping = aes(x = 1:19, y = V4), 
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFS,  mapping = aes(x = 1:19,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFS, mapping = aes(x = 1:19,  y = V1),
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFS, mapping = aes(x = 1:19,  y = V1),
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 5") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.1\n", "\u03b1"," = 1/6"),
                             x = Inf, y = Inf)) +
              theme(text = element_text(size = 8))
plotA
```

![](Introduction2SFS_files/figure-html/unnamed-chunk-3-1.png)

### Repeat for Additional Parameters

#### Generate the SFS

``` r
outB <- tetraploid_sfs(samplesize = 5,
                      numpedigrees =  5, 
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.5, 
                      alpha = 1/6)
outC <- tetraploid_sfs(samplesize = 5,
                      numpedigrees =  5, 
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.9, 
                      alpha = 1/6)
outD <- tetraploid_sfs(samplesize = 5,
                      numpedigrees =  5, 
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.1, 
                      alpha = 0)
outE <- tetraploid_sfs(samplesize = 100,
                      numpedigrees =  5, 
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.5, 
                      alpha = 1/6 )
outF <- tetraploid_sfs(samplesize = 100,
                      numpedigrees =  5, 
                      numloci = 10^6, 
                      max2lines = 4, 
                      s = 0.9, 
                      alpha = 1/6 )
```

#### Format the SFS and Plot

``` r
## Step 1: Format to plot + Step 2: Plot
plotB <- plotSFS(outB) + theme(legend.position="none")
plotC <- plotSFS(outC) + theme(legend.position="none")
plotD <- plotSFS(outD) + theme(legend.position="none")
plotE <- plotSFS(outE, nset = 5) + theme(legend.position="none")
plotF <- plotSFS(outF, nset = 5) + theme(legend.position="none")
```

### Plot All SFS

``` r
ggpubr::ggarrange(plotA,plotB, plotC, plotD, plotE, plotF, 
                  nrow = 2,ncol = 3, 
                  labels = c("A", "B", "C", "D", "E", "F"))
```

![](Introduction2SFS_files/figure-html/unnamed-chunk-6-1.png)
