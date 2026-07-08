# ProbofIBD

## Probability of Identity by Descent

### Introduction

There are five absorbing states and patterns of identity by descent for
the four copies at a locus for an autopolyploid individual. These states
indicate the ancestor of each allele copy, with:

1.  $`P_{1,7}`$ = four individuals, 1 descendant each.
2.  $`P_{1,14}`$ = 3 individuals, with two descendants, one descendant,
    and one descendant.
3.  $`P_{1,17}`$ = 1 individual with three descendants and one
    individual with one descendant.
4.  $`P_{1,20}`$ = 2 individuals with two descendants each.
5.  $`P_{1,21}`$ = 1 individual with 4 descendants.

Here we are going to use
[`IBDprobCalc()`](http://mlgaynor.com/AutoCoal/reference/IBDprobCalc.md)
to calculate the probability of IBD with different alpha values
(probability of double reduction) and different selfing rates (s).

### Calculate the Probability of IBD

``` r
## When alpha = 0 and s ranges from 0.1 to 1
a <- 0
s <- seq(from = 0, to = 1, by = 0.1)
probs <- matrix(nrow =11, ncol = 5)
for(i in 1:11){
  probs[i,] <-IBDprobCalc(s = s[i], a = 0)
}
p2 <- as.data.frame(probs)
p2$s <- s
p2$V6 <- 1-p2$V1 - p2$V2 - p2$V3 - p2$V4  - p2$V5


## When alpha = 1/6 and s ranges from 0.1 to 1
s <- seq(from = 0, to = 1, by = 0.1)
probs <- matrix(nrow =11, ncol = 5)
for(i in 1:11){
  probs[i,] <- IBDprobCalc(s = s[i], a = 1/6)
}
p3 <- as.data.frame(probs)
p3$s <- s
p3$V6 <- 1-p3$V1 - p3$V2 - p3$V3 - p3$V4  - p3$V5
```

### Plot the probabilities of IBD

``` r
p1 <- ggplot(p2)+
      geom_point(mapping = aes(x = s, y = V1), color = "blue") +
      geom_line(mapping = aes(x = s, y = V1), col = "blue") +
      geom_point(mapping = aes(x = s, y = V2), color = "orange") +
      geom_line(mapping = aes(x = s, y = V2), col = "orange") +
      geom_point(mapping = aes(x = s, y = V3), color = "red") +
      geom_line(mapping = aes(x = s, y = V3), col = "red") +
      geom_point(mapping = aes(x = s, y = V4), color = "lightblue") +
      geom_line(mapping = aes(x = s, y = V4), col = "lightblue") +
      geom_point(mapping = aes(x = s, y = V5), color = "magenta") +
      geom_line(mapping = aes(x = s, y = V5), col = "magenta") +
      xlab("Self-fertilization probability, s") +
      ylab("IBD-pattern frequency") +
      theme_bw() +
      labs(title = "A. double-reduction probability, alpha = 0") +
      theme(title = element_text(size = 8))
  
p2 <- ggplot(p3) +
      geom_point(mapping = aes(x = s, y = V1, color = "V1")) +
      geom_line(mapping = aes(x = s, y = V1, color = "V1")) +
      geom_point(mapping = aes(x = s, y = V2, color = "V2")) +
      geom_line(mapping = aes(x = s, y = V2, color = "V2")) +
      geom_point(mapping = aes(x = s, y = V3, color = "V3")) +
      geom_line(mapping = aes(x = s, y = V3, color = "V3")) +
      geom_point(mapping = aes(x = s, y = V4, color = "V4")) +
      geom_line(mapping = aes(x = s, y = V4, color = "V4")) +
      geom_point(mapping = aes(x = s, y = V5, color = "V5")) +
      geom_line(mapping = aes(x = s, y = V5, color = "V5")) +
      xlab("Self-fertilization probability, s") +
      ylab("IBD-pattern frequency") +
      theme_bw() +
      scale_color_manual(values = c("V1" = "blue", "V2" = "orange", "V3" = "red",
               "V4" = "lightblue", "V5" = "magenta"),
               labels = c(expression(P["1,7"]),
                          expression(P["1,14"]),
                          expression(P["1,17"]),
                          expression(P["1,20"]),
                          expression(P["1,21"]))) +
      labs(color = NULL, title = "B. double-reduction probability, alpha = 1/6") +
      theme(title = element_text(size = 8))
```

### Inspect the probabilities of IBD

``` r
ggpubr::ggarrange(p1, p2, common.legend = TRUE)
```

![](ProbofIBD_files/figure-html/unnamed-chunk-4-1.png)
