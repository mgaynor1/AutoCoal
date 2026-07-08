# SFSIntro

## Site Frequency Spectrum Introduction

Here we recreate Figure 5 from the manuscript using the
[`tetraploid_sfs()`](http://mlgaynor.com/AutoCoal/reference/tetraploid_sfs.md)
function.

### Generate the SFS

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
                             x = Inf, y = Inf))
plotA
```

![](SFSIntro_files/figure-html/unnamed-chunk-3-1.png)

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

#### Format the SFS

``` r
## Step 1: Format to plot
expectedSFSB <- as.data.frame(do.call(cbind, outB$SFSs))
marginalSFSB <- as.data.frame(outB$margSFS)

expectedSFSC <- as.data.frame(do.call(cbind, outC$SFSs))
marginalSFSC <- as.data.frame(outC$margSFS)

expectedSFSD <- as.data.frame(do.call(cbind, outD$SFSs))
marginalSFSD <- as.data.frame(outD$margSFS)

expectedSFSE <- as.data.frame(do.call(cbind, outE$SFSs))
marginalSFSE <- as.data.frame(outE$margSFS)

expectedSFSF <- as.data.frame(do.call(cbind, outF$SFSs))
marginalSFSF <- as.data.frame(outF$margSFS)
```

#### Plot the SFS

``` r
## Step 2: Plot
plotB <- ggplot() +
         geom_point(expectedSFSB,  mapping = aes(x = 1:19, y = V1), 
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFSB,  mapping = aes(x = 1:19, y = V1), 
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFSB, mapping = aes(x = 1:19, y = V2), 
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFSB, mapping = aes(x = 1:19, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFSB, mapping = aes(x = 1:19, y = V3), 
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFSB, mapping = aes(x = 1:19,  y = V3), 
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFSB, mapping = aes(x = 1:19, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFSB, mapping = aes(x = 1:19,  y = V4),
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFSB, mapping = aes(x = 1:19, y = V4), 
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFSB,  mapping = aes(x = 1:19,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFSB, mapping = aes(x = 1:19,  y = V1),
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFSB, mapping = aes(x = 1:19,  y = V1), 
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 5") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.5\n", "\u03b1"," = 1/6"),
                             x = Inf, y = Inf))


plotC <- ggplot() +
         geom_point(expectedSFSC,mapping = aes(x = 1:19, y = V1),
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFSC, mapping = aes(x = 1:19, y = V1), 
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFSC, mapping = aes(x = 1:19, y = V2), 
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFSC, mapping = aes(x = 1:19, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFSC, mapping = aes(x = 1:19, y = V3), 
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFSC, mapping = aes(x = 1:19,  y = V3), 
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFSC, mapping = aes(x = 1:19, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFSC, mapping = aes(x = 1:19,  y = V4), 
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFSC, mapping = aes(x = 1:19, y = V4),
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFSC,mapping = aes(x = 1:19,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFSC, mapping = aes(x = 1:19,  y = V1), 
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFSC, mapping = aes(x = 1:19,  y = V1), 
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 5") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.9\n", "\u03b1"," = 1/6"), 
                             x = Inf, y = Inf))

plotD <- ggplot() +
         geom_point(expectedSFSD,mapping = aes(x = 1:19, y = V1), 
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFSD, mapping = aes(x = 1:19, y = V1), 
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFSD, mapping = aes(x = 1:19, y = V2), 
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFSD, mapping = aes(x = 1:19, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFSD, mapping = aes(x = 1:19, y = V3), 
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFSD,  mapping = aes(x = 1:19,  y = V3), 
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFSD, mapping = aes(x = 1:19, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFSD, mapping = aes(x = 1:19,  y = V4),
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFSD, mapping = aes(x = 1:19, y = V4), 
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFSD,  mapping = aes(x = 1:19,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFSD, mapping = aes(x = 1:19,  y = V1),
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFSD, mapping = aes(x = 1:19,  y = V1),
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 5") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.1\n", "\u03b1"," = 0"), 
                             x = Inf, y = Inf))

plotE <- ggplot() +
         geom_point(expectedSFSE, mapping = aes(x = 1:399, y = V1), 
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFSE,mapping = aes(x = 1:399, y = V1),
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFSE,mapping = aes(x = 1:399, y = V2), 
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFSE, mapping = aes(x = 1:399, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFSE, mapping = aes(x = 1:399, y = V3), 
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFSE, mapping = aes(x = 1:399,  y = V3), 
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFSE,  mapping = aes(x = 1:399, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFSE, mapping = aes(x = 1:399,  y = V4), 
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFSE,mapping = aes(x = 1:399, y = V4),
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFSE, mapping = aes(x = 1:399,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFSE, mapping = aes(x = 1:399,  y = V1),
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFSE, mapping = aes(x = 1:399,  y = V1), 
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 100") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.5\n", "\u03b1"," = 1/6"), 
                             x = Inf, y = Inf))

plotF <- ggplot() +
         geom_point(expectedSFSF, mapping = aes(x = 1:399, y = V1), 
                    col = "blue",  alpha = 0.5) +
         geom_line(expectedSFSF, mapping = aes(x = 1:399, y = V1), 
                   col = "blue", alpha = 0.5) +
         geom_point(expectedSFSF, mapping = aes(x = 1:399, y = V2), 
                    col = "orange",  alpha = 0.5) +
         geom_line(expectedSFSF, mapping = aes(x = 1:399, y = V2), 
                   col = "orange", alpha = 0.5) +
         geom_point(expectedSFSF, mapping = aes(x = 1:399, y = V3),
                    col = "red",  alpha = 0.5) +
         geom_line(expectedSFSF, mapping = aes(x = 1:399,  y = V3), 
                   col = "red", alpha = 0.5) +
         geom_point(expectedSFSF, mapping = aes(x = 1:399, y = V4), 
                    col = "lightblue",  alpha = 0.5) +
         geom_line(expectedSFSF, mapping = aes(x = 1:399,  y = V4), 
                   col = "lightblue", alpha = 0.5) +
         geom_point(expectedSFSF, mapping = aes(x = 1:399, y = V4), 
                    col = "magenta",  alpha = 0.5) +
         geom_line(expectedSFSF, mapping = aes(x = 1:399,  y = V5), 
                   col = "magenta", alpha = 0.5) +
         geom_point(marginalSFSF, mapping = aes(x = 1:399,  y = V1), 
                    col = "black", alpha = 0.5) +
         geom_line(marginalSFSF, mapping = aes(x = 1:399,  y = V1), 
                   col = "black",  alpha = 0.5) +
         xlab("mutant count in sample, n = 100") +
         ylab("proportion of sites") +
         theme_bw() +
         scale_x_continuous(limits = c(1,19), 
                            breaks = c(1, 5, 10, 15, 19)) +
         scale_y_continuous(limits = c(0,0.3), 
                            breaks = c(0, 0.1, 0.2, 0.3))  +
         geom_text(mapping=aes(hjust = 1.25, vjust = 1.25, 
                             label = paste0("s = 0.9\n", "\u03b1"," = 1/6"), 
                             x = Inf, y = Inf))
```

### Plot All SFS

``` r
ggpubr::ggarrange(plotA,plotB, plotC, plotD, plotE, plotF, 
                  nrow = 2,ncol =3, 
                  labels = c("A", "B", "C", "D", "E", "F"))
```

![](SFSIntro_files/figure-html/unnamed-chunk-7-1.png)
