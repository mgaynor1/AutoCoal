# AutoCoal

## Table of Contents


-   [Overview](#overview)     
-   [Coalescence](#coalescence)
 	- [tetraploidsfs](#tetraploidsfs)
	- [tetraploid2loci](#tetraploid2loci)
 	- [associated_code](#associatedcode)     
- 	[AutoCoalR Folder](#autocoalr)     
-	[SLiM Folder](#slim)
-	[Reference](#reference)   
  

## Overview 
This repository contains code related to Gaynor, Conover, Wakeley (2026). This work aimed to build new models for autotetraploid species with tetrasomic inheritance, allowing for various rates of double reduction and partial-selfing. For all models, we assume constant population size, no selection,
non-overlapping generations, possible selfing and otherwise random mating.

Code in this repository includes C, Mathematica, C++, R, python, and SLiM.

## Coalescence

All C files need to be compiled for use. The exact commands to compile depends on your operating system. 

For macOS, this is how you can compile these files:

```{bash}
gcc Coalescence/tetraploidsfs.c -o Coalescence/tetraploidsfs
gcc Coalescence/tetraploid2loci.c -o Coalescence/tetraploid_2loci
```

### tetraploidsfs

This is compiled C code that can be used to simulate backwards-in-time conditional 
and marginal site frequency spectrum (SFS) for a population of tetraploids with 
mixed mating (outcrossing and selfing) and double reduction. 

Here we include both recent ancestries conditional of the 
population pedigree (2-line process) and deep ancestry (4-line process).
Mutation and selection are not included in this model. 

The output includes a site frequency spectrum that represents the sum of 
the branch length (*i.e.*, time since the ancestor node) with a number of
descendants. Here, the conditional SFS is conditional on the population pedigree 
and the marginal SFS is across all pedigrees

#### Parameters: 
      
- **samplesize**: Sample size (n), or the number of autotetraploid individual to sample from the population (N). Here we assume N, or population size, has gone to infinity.
- **numpedigrees**: Number of pedigrees to simulate. One conditional SFS will be simulated for each pedigree.      
- **numloci**:Number of gene genealogies to generate given each pedigree. For each locus, we assume each individual has four alleles.       
- **max2lines**: Assumed number of 2-line branches at top of tree. In the manuscript, this value is equivalent to 2^r .      
- **s**: Selfing rate or the probability an individual is produced by self-fertilization.      
- **alpha**: Probability of double reduction.      
- **outfile**: where to store the output.      
	
#### Usage in bash:

```{bash}
## ./tetraploidsfs samplesize numpedigrees numloci max2lines s alpha outfile.txt
Coalescence/tetraploidsfs 100 10 1000 4 0.5 0.01 simulationout.txt
```

#### Returns:     

- **samplesize**     
- **numpedigrees**     
- **numloci**     
- **max2lines**     
- **ess**: This is equivalent to s, but renamed for Mathmatica.      
- **alpha**     
- **SFSs**: Conditional SFS for each pedigree.      
- **margSFS**: Marginal SFS.     


### tetraploid2loci       
This is compiled C code that can be used to simulate two unlinked loci.  Here, we calculate the genotype frequencies for two biallelic loci and 
return the mean across all pedigrees for locus A and locus B.

#### Parameters:     

- **numpedigrees**: Number of loci to simulate.       
- **max2lines**: Assumed number of 2-line branches at top of tree.    
- **s**: Selfing rate or the probability an individual is produced by self-fertilization.      
- **alphaA**: Probability of double reduction at locus A.      
- **alphaB**: Probability of double reduction at locus B.      
- **pa**: Population frequency of focal allele a at locus A.   
- **pb**: Population frequency of focal allele b at locus B.   
- **outfilename**: Prefix for three output files.       
	
#### Usage in bash:     

```{bash}
## ./tetraploid2loci numpedigrees max2lines s alphaA alphaB pa pb outfilename.txt
Coalescence/tetraploid2loci 1 4 0.5 0 0.01 0.5 0.5 outfilename
```


#### Returns:  

1. **outfilenameA**     
	- **meanDsA**: Mean genotype frequencies for AAAA, AAAa, AAaa, Aaaa, and aaaa.        
	
2.  **outfilenameB**     
	- **meanDsB**: Mean genotype frequencies for BBBB, BBBb, BBbb, Bbbb, and bbbb.       
	
3.  **outfilenameAB**     
	- **alphaA**     
	- **alphaB**     
	- **pa**      
	- **pb**     
	- **numpedigrees**     
	- **max2lines**      
	- **numsvals**: Number of selfing rates included.     
	- **sseries**: Selfing rates used to calculate output.     
	- **meanDDsAB**: Average of frequency of genotype A times frequency of genotype B for each selfing rate. 

	
### AssociatedCode
This folder includes supplemental code for 2lineprocess.nb, 4lineprocess.nb, and autotetraploidIBDmarg.nb. As described in-text:

- **2lineprocess.nb** and **4lineprocess.nb** describe how we calculated the probabilities of the five possible patterns of IBD for an individual given the pedigree.
- **autotetraploidIBDmarg.nb** describes equations 19 through 20, and relate these results to that of Haldane (1930), Bennett (1968), and Geiringer (1949). 


## AutoCoalR    

This folder contains C++ and R code that recreates the above C code. See more here: [mlgaynor.com/AutoCoal/](https://mlgaynor.com/AutoCoal/)


```{bash}
install.packages("remotes")
remotes::install_github("mgaynor1/AutoCoal", subdir = "AutoCoalR")
```

## SLiM     


## Reference

Gaynor ML, Conover JL, and Wakeley J. 2026. Patterns of coalescence and genetic variation in autotetraploid species conditional on the population pedigree. *In Prep.*

