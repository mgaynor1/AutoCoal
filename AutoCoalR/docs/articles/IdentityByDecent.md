# IdentityByDecent

## Probability of Identity by Descent

### Introduction

Here, we look at the five possible patterns of identity by descent in a
tetraploid individual with four alleles at a single locus. Here, we are
looking at recent ancestry, as this is only marginal to the pedigree.

Though there are 21 ancestral states of a sample with four alleles, only
five of these are absorbing states. These states indicate the ancestor
of each allele copy, with:

1.  ![](../reference/figures/4line.png)$`P_{1,7}`$ = four individuals, 1
    descendant each.
2.  ![](../reference/figures/34line.png)$`P_{1,14}`$= 3 individuals,
    with two descendants, one descendant, and one descendant.
3.  ![](../reference/figures/2311line.png)$`P_{1,17}`$ = 1 individual
    with three descendants and one individual with one descendant.
4.  ![](../reference/figures/24line.png)$`P_{1,20}`$ = 2 individuals
    with two descendants each.
5.  ![](../reference/figures/14line.png)$`P_{1,21}`$ = 1 individual with
    4 descendants.

Here we are going to use
[`IBDprobCalc()`](http://mlgaynor.com/AutoCoal/reference/IBDprobCalc.md)
to calculate the probability of IBD with different alpha values
(probability of double reduction) and different selfing rates (s).

### Calculate the Probability of IBD

``` r

## If alpha is 0 = no double reduction AND selfing rate ranges from 0-1
a <- 0
s <- seq(from = 0, to = 1, by = 0.1)

probs <- matrix(nrow =11, ncol = 5)
for(i in 1:11){
  probs[i,] <-IBDprobCalc(s = s[i], a = 0)
}
p2 <- as.data.frame(probs)
p2$s <- s
p2$V6 <- 1-p2$V1 - p2$V2 - p2$V3 - p2$V4  - p2$V5


## If alpha is the maximum value (1/6) AND selfing rate ranges from 0-1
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

plot1 <- ggplot(p2)+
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
      theme(title = element_text(size = 8)) +
     scale_x_continuous(limits = c(0, 1),
                                breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1.0))
  
plot2 <- ggplot(p3) +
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
      scale_color_manual(values = c("V1" = "blue", "V2" = "orange",
                                    "V3" = "red","V4" = "lightblue", 
                                    "V5" = "magenta"),
               labels = c(expression(P["1,7"]),
                          expression(P["1,14"]),
                          expression(P["1,17"]),
                          expression(P["1,20"]),
                          expression(P["1,21"]))) +
      labs(color = NULL, title = "B. double-reduction probability, alpha = 1/6") +
      theme(title = element_text(size = 8)) +
     scale_x_continuous(limits = c(0.0, 1.0),
                                breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1.0))
```

### Inspect the probabilities of IBD

``` r

ggpubr::ggarrange(plot1, plot2, common.legend = TRUE)
```

![](IdentityByDecent_files/figure-html/unnamed-chunk-4-1.png)

### Compare alpha values

Here, we look at the difference beteween $`\alpha = 1/6`$ and
$`\alpha = 0`$.

``` r

plot3 <- ggplot(p2) +
      geom_point(mapping = aes(x = s, y = p3$V1-p2$V1, color = "V1")) +
      geom_line(mapping = aes(x = s, y = p3$V1-p2$V1, color = "V1")) +
      geom_point(mapping = aes(x = s, y = p3$V2-p2$V2, color = "V2")) +
      geom_line(mapping = aes(x = s, y = p3$V2-p2$V2, color = "V2")) +
      geom_point(mapping = aes(x = s, y = p3$V3-p2$V3, color = "V3")) +
      geom_line(mapping = aes(x = s, y = p3$V3 - p2$V3, color = "V3")) +
      geom_point(mapping = aes(x = s, y = p3$V4 - p2$V4, color = "V4")) +
      geom_line(mapping = aes(x = s, y = p3$V4 - p2$V4, color = "V4")) +
      geom_point(mapping = aes(x = s, y = p3$V5 - p2$V5, color = "V5")) +
      geom_line(mapping = aes(x = s, y = p3$V5 - p2$V5, color = "V5")) +
      xlab("Self-fertilization probability, s") +
      ylab("IBD-pattern frequency") +
      theme_bw() +
      scale_color_manual(values = c("V1" = "blue", "V2" = "orange",
                                    "V3" = "red","V4" = "lightblue", 
                                    "V5" = "magenta"),
               labels = c(expression(P["1,7"]),
                          expression(P["1,14"]),
                          expression(P["1,17"]),
                          expression(P["1,20"]),
                          expression(P["1,21"]))) +
      labs(color = NULL, title = "alpha = 1/6 verse alpha = 0") +
      geom_hline(yintercept = 0) +
      theme(title = element_text(size = 8))
plot3
```

![](IdentityByDecent_files/figure-html/unnamed-chunk-5-1.png)

We see that ![](../reference/figures/4line.png) is smaller when
$`\alpha = 1/6`$ compared to $`\alpha = 0`$, except when selfing rate is
high. At s \< 0.5, we see excess ![](../reference/figures/34line.png),
however when s \> 0.5 there is a deficit of this IBD.
