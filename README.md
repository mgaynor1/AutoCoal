# AutoCoal

## Table of Contents


[Overview](#overview)     
[Coalescence Folder](#coalescence)  
	[tetraploidsfs](#tetraploidsfs)  
	[tetraploid2loci](#tetraploid2loci)  
[AutoCoalR Folder](#autocoalr)     
[SLiM Folder](#slim)     
  

## Overview 
This repository contains code related to Gaynor, Conover, and Wakeley. 

The main goal of this project was to extend [Arnold et al. (2012)](https://doi.org/10.1534/genetics.112.140582) to be conditional on the population pedigree. 



Code in this repository includes C, C++, R, python, and SLiM.

## Coalescence

All C files need to be compiled for use. The exact commands to compile depends on your operating system. 

For macOS, I did the following:

```{bash}
gcc Coalescence/tetraploidsfs.c -o Coalescence/tetraploidsfs
gcc Coalescence/tetraploid2loci.c -o Coalescence/tetraploid_2loci
```


### tetraploidsfs

This is compiled C code that can be used to simulate backwards-in-time conditional and marginal site frequency spectrums (SFS) for a population of tetraploids with mixed mating (outcrossing and selfing) and double reduction. 

#### Parameters: 
      
- **samplesize**: Number of autotetraploid inidividuals to simulate.     
- **numpedigrees**: Number of pedigrees to simulate. One conditional SFS will be simulated for each pedigree.      
- **numloci**:  Number of gene genealogies to generate given each pedigree.      
- **max2lines**: Assumed number of 2-line branches at top of tree. In the manuscript, we refer to this value as r.      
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
This is compiled C code that can be used to simulate two unlinked loci.      

#### Parameters:     

- **numpedigrees**: Number of pedigrees to simulate.       
- **max2lines**: Assumed number of 2-line branches at top of tree. In the manuscript, we refer to this value as k.      
- **s**: Selfing rate or the probability an individual is produced by self-fertilization.      
- **alphaA**: Probability of double reduction at locus A.      
- **alphaB**: Probability of double reduction at locus B.      
- **pa**: Frequency of reference allele at locus A.      
- **pb**: Frequency of reference allele at locus B.     
- **outfilename**: Prefix for three output files.       
	
#### Usage in bash:     

```{bash}
## ./tetraploid2loci numpedigrees max2lines s alphaA alphaB pa pb outfilename.txt
Coalescence/tetraploid2loci 1 4 0.5 0 0.01 0.5 0.5 outfilename
```


#### Returns:  

1. **outfilenameA**     
	- **meanDsA**         
	
2.  **outfilenameB**     
	- **meanDsB**     
	
3.  **outfilenameAB**     
	- **alphaA**     
	- **alphaB**     
	- **pa**      
	- **pb**     
	- **numpedigrees**     
	- **max2lines**      
	- **numsvals**     
	- **sseries**     
	- **meanDDsAB**     

	
## AutoCoalR     

```{bash}
install.packages("remotes")
remotes::install_github("mgaynor1/AutoCoal", subdir = "AutoCoalR")
```

## SLiM     
