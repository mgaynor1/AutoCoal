
/*  tetraploid2loci.c - two-locus genotype frequencies of tetraploid individuals  */
/*  conditional on the population pedigree, or really covariances/deviations from */
/*  products of single-locus frequencies; started as copy of tetraploidSFSplus.c  */
/*  then got trimmed down a lot to focus on two-locus genotypes and IBD probs.  */

/*  see Gaynor, Conover and Wakeley. 2026. "Patterns of coalescence and genetic  */
/*  variation in autotetraploid species conditional on the population pedigree"  */

/*  current usage: ./a.out numpedigrees max2lines s alphaA alphaB pa pb outfilename  */ 

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* basic error reporting and kill the run */

void MyError(char error_text[])
{
	fprintf(stderr,"\nJW's run-time error...\n");
	fprintf(stderr,"\n\t%s\n",error_text);
	fprintf(stderr,"\n...now exiting to system...\n\n");
	exit(1);
}

/* write formatted run-time */

void WriteTime(long start,long finish,FILE *fptr)
{
	double seconds,hours,minutes;
	
	seconds = (double)(finish-start);
	modf(seconds/3600.0,&hours);
	seconds -= 3600.0*hours;
	modf(seconds/60.0,&minutes);
	seconds -= 60.0*minutes;
	fprintf(fptr,"\nTotal Running Time = %1.0f:%1.0f:%1.0f\n\n",hours,minutes,seconds);
	fflush(fptr);
}

/* next three lines for pseudo-random numbers */

void srand48(long int seedval);
double drand48(void);  /* uniform [0,1) */
long int lrand48(void);  /* uniform [0,2^31) */

/*	geometricdev deviates K ~ p(1-p)^k with mean (1-p)/p.	*/

int geometricdev(double p) 
{ 
	int k;
	
	if(p==0) MyError("bad probability of success equal to zero in geometricdev()");
	
	if(p==1)
		k = 0;
	else 
		k = (int)(log(1.0 - drand48())/log(1.0-p)); 
		
	return k; 
} 

/*	exponentialdev - mean 1, deviates. For mean m, multiple by m.	*/

double exponentialdev(void) 
{ 
	return -log(1.0 - drand48()); 
} 

typedef double fourbyfourmatrix[4][4];  /* makes allocating the tree of M2vals easier */

/* InitializeKandM2 -- collected here just to make ComputeFvect, etc., a bit easier to read */

void InitializeKandM2(int toplevel,int *numksthislevel,double s,int **kvals,fourbyfourmatrix **M2vals)
{
	int i,j,x,y;

	for(i=toplevel;i>=0;i--) 
		for(j=0;j<numksthislevel[i];j++) {
			kvals[i][j] = geometricdev(1.0-s);  /* numbers of selfing generations in ancestry */
			/* p=1-s in geometric since you're waiting to see the first outcrossing event. */
			/* next just as a placeholder set all M2vals to 4x4 identity matrices: */
			for(x=0;x<4;x++) /* just a note: if toplevel==0, there is still one M2, which is superfluous */ 
				for(y=0;y<4;y++)
					if(x==y)
						M2vals[i][j][x][y] = 1.0; 
					else 
						M2vals[i][j][x][y] = 0.0;
		}
}

/* InitializeKandM2AB -- like previous but for both locus A and locus B */

void InitializeKandM2AB(int toplevel,int *numksthislevel,double s,int **kvals,fourbyfourmatrix **M2valsA,fourbyfourmatrix **M2valsB)
{
	int i,j,x,y;

	for(i=toplevel;i>=0;i--) 
		for(j=0;j<numksthislevel[i];j++) {
			kvals[i][j] = geometricdev(1.0-s);  /* numbers of selfing generations in ancestry */
			/* p=1-s in geometric since you're waiting to see the first outcrossing event. */
			/* next just as a placeholder set all M2vals to 4x4 identity matrices: */
			for(x=0;x<4;x++) /* just a note: if toplevel==0, there is still one M2, which is superfluous */ 
				for(y=0;y<4;y++)
					if(x==y) {
						M2valsA[i][j][x][y] = 1.0; 
						M2valsB[i][j][x][y] = 1.0; 
					}
					else {
						M2valsA[i][j][x][y] = 0.0;
						M2valsB[i][j][x][y] = 0.0;
					}
		}
}

/* SetM2k -- see newIDBtetraploidconditional.nb */
/* especially "BLOCK TO SIMPLIFY M2k, k > 0 FOR CODING IN C" */

void SetM2k(double alpha,int kin,double M2k[4][4])
{
	double k; /* for use in pow() */
	double term1,term2; /* for simplicity and to reduce pow() calls */
	
	if(kin==0) {
		M2k[0][0] = (1.0-alpha)/3.0;
		M2k[0][1] = 2.0*(1.0-alpha)/3.0;
		M2k[0][2] = 0.0;
		M2k[0][3] = alpha;
		M2k[1][0] = 0.0;
		M2k[1][1] = 0.0;
		M2k[1][2] = 1.0;
		M2k[1][3] = 0.0;
		M2k[2][0] = 0.0;
		M2k[2][1] = 0.0;
		M2k[2][2] = 1.0;
		M2k[2][3] = 0.0;
		M2k[3][0] = 0.0;
		M2k[3][1] = 0.0;
		M2k[3][2] = 0.0;
		M2k[3][3] = 1.0;
	} else {
		k = (double)kin;
		term1 = (1.0-alpha)*(1.0-alpha)/9.0;
		term2 = pow((5.0-2.0*alpha)/6.0,k-1.0);
		M2k[0][0] = term1*term2;
		M2k[0][1] = 2.0*term1*term2;
		M2k[0][2] = 2.0*(1.0-alpha)*term2/3.0;
		M2k[0][3] = 1.0 - 3.0*term1*term2 - 2.0*(1.0-alpha)*term2/3.0;
		M2k[1][0] = (1.0-alpha)*term2/12.0;
		M2k[1][1] = (1.0-alpha)*term2/6.0;
		M2k[1][2] = term2/2.0;
		M2k[1][3] = 1.0 - (1.0-alpha)*term2/4.0 - term2/2.0;
		M2k[2][0] = 0.0;
		M2k[2][1] = 0.0;
		M2k[2][2] = 1.0;
		M2k[2][3] = 0.0;
		M2k[3][0] = 0.0;
		M2k[3][1] = 0.0;
		M2k[3][2] = 0.0;
		M2k[3][3] = 1.0;
	}
}

/* SetM4k1 -- again see newIDBtetraploidconditional.nb */
/* but even more so see conditionalprocess4.nb */
/* this is the outcome of the 4-line part/process in the individual's ancestry */
/* it ends in one of the 14 states for the initial two lines of the 2-line part */

void SetM4k1(double alpha,int kin,double M4k1[14])
{
	int i;
	double a,b,c,ak,bk,ck;
	double k;
	
	if(kin==0) {
		M4k1[0] = (1.0-alpha)*(1.0-alpha)/9.0;
		M4k1[1] = 4.0*(1.0-alpha)*(1.0-alpha)/9.0;
		M4k1[2] = 4.0*(1.0-alpha)*(1.0-alpha)/9.0;
		M4k1[3] = 0.0;
		M4k1[4] = 0.0;
		M4k1[5] = 2.0*alpha*(1.0-alpha)/3.0;
		M4k1[6] = 4.0*alpha*(1.0-alpha)/3.0;
		M4k1[7] = 0.0;
		M4k1[8] = 0.0;
		M4k1[9] = 0.0;
		M4k1[10] = 0.0;
		M4k1[11] = 0.0;
		M4k1[12] = alpha*alpha;
		M4k1[13] = 0.0;
	} else {
		/* these are the non-unit eigenvalues of the 8x8 transition matrix of the 4-line process */
		a = (5.0 - 2.0*alpha)/6.0;
		b = (1.0 - alpha)/2.0;
		c = (1.0 - alpha)*(1.0 - alpha)/6.0;
		k = (double)kin;
		/* which then appear repeatedly in M4k1 as */
		ak = pow(a,k);
		bk = pow(b,k);
		ck = pow(c,k);
		/* one by one: */
		M4k1[0] = ck*(1.0-alpha)*(1.0-alpha)/9.0;
		M4k1[1] = 4.0*M4k1[0];
		M4k1[2] = 4.0*M4k1[0];
		M4k1[3] = bk*4.0*(1.0-alpha)/9.0 - ck*4.0*(1.0-alpha)/9.0;
		M4k1[4] = 2.0*M4k1[3];
		M4k1[5] = bk*2.0*(1.0-alpha)/9.0 - ck*2.0*(1.0-alpha)*(1.0-3.0*alpha)/9.0;
		M4k1[6] = 2.0*M4k1[5];
		M4k1[7] = ak*4.0*(1.0-alpha)*(1.0-alpha)*(1.0+2.0*alpha)/(9.0*(4-alpha*alpha)) - bk*2.0*(1.0-alpha)/9.0; 
		M4k1[7] += ck*2.0*(1.0-alpha)*(2.0-2.0*alpha+3.0*alpha*alpha)/(9.0*(4-alpha*alpha));
		M4k1[8] = 2.0*M4k1[7];
		M4k1[9] = ak*(1.0-alpha)*(2.0-2.0*alpha+3.0*alpha*alpha)/(6.0*(4-alpha*alpha)) - bk*(1.0-alpha)/9.0;
		M4k1[9] += ck*(1.0-alpha)*(2.0+6.0*alpha-11.0*alpha*alpha)/(18.0*(4-alpha*alpha));
		M4k1[10] = 2.0*M4k1[9];
		M4k1[11] = ak*8.0*(1.0-alpha)*(1.0+2.0*alpha)/(3.0*(4-alpha*alpha)) - bk*4.0*(1.0-alpha)/3.0;
		M4k1[11] += ck*4.0*(1.0-alpha)*(2.0-4.0*alpha-alpha*alpha)/(3.0*(4-alpha*alpha));
		M4k1[12] = ak*(2.0-2.0*alpha+3.0*alpha*alpha)/(4-alpha*alpha) - bk*2.0*(1.0-alpha)/3.0;
		M4k1[12] += ck*(1.0-alpha)*(1.0+alpha)*(2.0-2.0*alpha+3.0*alpha*alpha)/(3.0*(4-alpha*alpha));
		M4k1[13] = 1.0;  /* these have */
		for(i=0;i<=12;i++)  /* to add up */
			M4k1[13] -= M4k1[i];  /* to one */
	}
}

/* SetR -- mapping/resolution of the 14 end states of the 4-line process to the five IBD probs */
/*  H[0][3] = 1 - H[0][3] is the "f1" for the left incoming 2-line (function of all its kvals)  */
/*  H[1][3] = 1 - H[1][3] is the "f2" for the left incoming 2-line (function of all its kvals)  */
/*  J[0][3] = 1 - J[0][3] is the "f1" for the right incoming 2-line (function of all its kvals)  */
/*  J[1][3] = 1 - J[1][3] is the "f2" for the right incoming 2-line (function of all its kvals)  */

void SetR(double R[14][5],double H[4][4],double J[4][4])
{
	int i,j;
	double fixedR[14][5] = {{H[0][2]*J[0][2],H[0][3]*J[0][2]+H[0][2]*J[0][3],0.0,H[0][3]*J[0][3],0.0},
 {(H[0][2]*J[1][2]+J[0][2]*H[1][2])/2.0,(H[0][3]*J[1][2]+H[0][2]*J[1][3]+J[0][3]*H[1][2]+J[0][2]*H[1][3])/2.0,0.0,(H[0][3]*J[1][3]+J[0][3]*H[1][3])/2.0,0.0},
 {H[1][2]*J[1][2],H[1][3]*J[1][2]+H[1][2]*J[1][3],0.0,H[1][3]*J[1][3],0.0},
 {0.0,(H[0][2]+J[0][2])/2.0,(H[0][3]+J[0][3])/2.0,0.0,0.0},
 {0.0,(H[1][2]+J[1][2])/2.0,(H[1][3]+J[1][3])/2.0,0.0,0.0},
 {0.0,(H[0][2]+J[0][2])/2.0,0.0,(H[0][3]+J[0][3])/2.0,0.0},
 {0.0,(H[1][2]+J[1][2])/2.0,0.0,(H[1][3]+J[1][3])/2.0,0.0},
 {0.0,0.0,(H[0][2]+J[0][2])/2.0,0.0,(H[0][3]+J[0][3])/2.0},
 {0.0,0.0,(H[1][2]+J[1][2])/2.0,0.0,(H[1][3]+J[1][3])/2.0},
 {0.0,0.0,0.0,(H[0][2]+J[0][2])/2.0,(H[0][3]+J[0][3])/2.0},
 {0.0,0.0,0.0,(H[1][2]+J[1][2])/2.0,(H[1][3]+J[1][3])/2.0},
 {0.0,0.0,1.0,0.0,0.0},
 {0.0,0.0,0.0,1.0,0.0},
 {0.0,0.0,0.0,0.0,1.0}};

	for(i=0;i<14;i++)
		for(j=0;j<5;j++)
			R[i][j] = fixedR[i][j];
}

/* Multiply4by4 -- basic routine for (4x4) matrix multiplication */

void Multiply4by4(double matprod[4][4],double mat1[4][4],double mat2[4][4]) 
{
    int i,j,k;
	double termsum;
	
	for(i=0;i<4;i++) 
		for(j=0;j<4;j++) {
			termsum = 0.0;
			for(k=0;k<4;k++)
				termsum += mat1[i][k]*mat2[k][j];
			matprod[i][j] = termsum;
		}
}

/* Average4by4 -- average of two 4x4 matrices */

void Average4by4(double avemat[4][4],double mat1[4][4],double mat2[4][4]) 
{
    int i,j;
	
	for(i=0;i<4;i++) 
		for(j=0;j<4;j++) 
			avemat[i][j] = (mat1[i][j]+mat2[i][j])/2.0;
}

/* Write4by4 -- just what it says, for testing; NOT CURRENTLY USED */

void Write4by4(double mat[4][4]) 
{
	int i,j;
	
	fputc('\n',stdout);
	fputc('{',stdout);
	for(i=0;i<4;i++) {
		fputc('{',stdout);
		for(j=0;j<4;j++) {
			if(j==3)
				fprintf(stdout,"%lf",mat[i][j]);
			else
				fprintf(stdout,"%lf,",mat[i][j]);
		}
		fputc('}',stdout);
		if(i<3) fputc('\n',stdout);
	}
	fputc('}',stdout);
	fputc('\n',stdout);
	fflush(stdout);
}

/* ComputeCondFvect -- computes the F[5] for an individual conditional on its recent ancestry */
/* which is an ancestral tree up to the cutoff level (toplevel below) and where that ancestry */
/* with all its kvalues is generated in (and forgotten/limited to) this routine */

void ComputeCondFvect(int max2lines,double s,double alpha,double Fvect[5])
{
	int i,j;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel */
	fourbyfourmatrix **M2vals;  /* one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of these (M2vals[0][0], not used) so the indexing matches kvals */
	double f1,f2;  /* the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2k[4][4];  	/* for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double R[14][5];  /* resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in ComputeCondFvect()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in ComputeCondFvect()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in ComputeCondFvect()");
	M2vals = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2vals == NULL ) MyError("prob w/M2vals in ComputeCondFvect()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in ComputeCondFvect()");
		M2vals[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2vals[i] == NULL ) MyError("prob w/M2vals[i] in ComputeCondFvect()");
	}
	
	/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
	f1 = (s + 6.0*alpha - 4.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (6) currently in write-up */
	f2 = (s + 2.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (7) currently in write-up */
	/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
	double P2[4][4] = {{0.0,0.0,1.0-f1,f1},{0.0,0.0,1.0-f2,f2},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};

	/* the main block of this function */
	InitializeKandM2(toplevel,numksthislevel,s,kvals,M2vals);
	/* 2-line part of the ancestry (or not, if toplevel==0): */
	for(i=toplevel;i>=1;i--) {
		for(j=0;j<numksthislevel[i];j++) {
			SetM2k(alpha,kvals[i][j],M2k);
			if(i == toplevel) 
				Multiply4by4(M2vals[i][j],M2k,P2);  /* at the top, use P2 as the cap */
			else {
				Average4by4(M2cap,M2vals[i+1][2*j],M2vals[i+1][2*j+1]);  /* average of two incoming matrices */
				/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
				Multiply4by4(M2vals[i][j],M2k,M2cap);  /* for the rest, use the average matrix as the cap */
			}
		}
	}
	/* separately do the last case "i=0" (or if toplevel==0) for the 4-line part of the ancestry: */
	SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
	if(toplevel==0)
		SetR(R,P2,P2);  /* use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
	else
		SetR(R,M2vals[1][0],M2vals[1][1]);  /* use final 2-line matrices to resolve 4-line outcomes */
	for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
		Fvect[i] = 0.0;
		for(j=0;j<14;j++) 
			Fvect[i] += M4k1[j]*R[j][i];
	}
	
	/* next bit just for testing a single run of this versus same in IBDtetraploidconditional.nb */
	/* fprintf(stdout,"max2lines = %i\n",max2lines);
	fprintf(stdout,"ess = %lf\n",s);
	fprintf(stdout,"alpha = %lf\n",alpha);
	fprintf(stdout,"k1 = %i\n",kvals[0][0]);
	fprintf(stdout,"kvalues = {");
	for(i=1;i<=toplevel;i++)
		for(j=0;j<numksthislevel[i];j++) {
			if(j==0) fprintf(stdout,"{%i,",kvals[i][j]);
			else {
				if(j==numksthislevel[i]-1) {
					if(i==toplevel) fprintf(stdout,"%i}",kvals[i][j]);
					else fprintf(stdout,"%i},",kvals[i][j]);
				}
				else fprintf(stdout,"%i,",kvals[i][j]);
			}
		}
	fprintf(stdout,"}\n"); */
	
	/* free the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2vals[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2vals ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
}

/* ComputeMargFvect -- computes the marginal F[5], i.e. values implicitly averaged over the pedigree */

void ComputeMargFvect(double s,double alpha,double Fvect[5])
{
	double term1,term2,term3;  /* for convenience, some repeated terms in (16) through (20) in write-up */
	
	term1 = 6.0 - s*(1-alpha)*(1-alpha);
	term2 = 4.0 - 3.0*s + 2.0*alpha;
	term3 = 2.0 - s + s*alpha;
	
	Fvect[0] = 96.0*(1.0-s)*(1.0-s)*(1.0-s)*(1.0-alpha)*(1.0-alpha)/(term1*term2*term2);
	Fvect[1] = s*(2.0-alpha-alpha*alpha)/term3 + 3.0*alpha + 3.0*(1.0-alpha)*(s+2.0*alpha)/term2;
	Fvect[1] *= 16.0*(1.0-s)*(1.0-s)*(1.0-alpha)/(term1*term2);
	Fvect[2] = (s-s*alpha+2.0*alpha)*(2.0-alpha-alpha*alpha)/term3 + 3.0*alpha*(1.0-alpha);
	Fvect[2] *= 8.0*s*(1.0-s)/(term1*term2);
	Fvect[3] = 3.0*alpha*alpha + 3.0*(1.0-alpha)*(1.0-alpha)*(s+2.0*alpha)*(s+2.0*alpha)/(term2*term2);
	Fvect[3] += 2.0*s*(s-s*alpha+2.0*alpha)*(2.0-alpha-alpha*alpha)/(term2*term3);
	Fvect[3] += (12.0*alpha*alpha*(1.0-alpha)+s*(2.0+2.0*alpha+5.0*alpha*alpha))/term2;
	Fvect[3] *= 2.0*(1.0-s)/term1;
	Fvect[4] = 1.0 - Fvect[0] - Fvect[1] - Fvect[2] - Fvect[3];
}

/* WriteNumpedigreesFs -- computes numpedigrees conditional F[5]s as in ComputeCondFvect and prints to fptr */

void WriteNumpedigreesFs(int numpedigrees,int max2lines,double s,double alpha,FILE *fptr)
{
	int x,i,j;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel */
	fourbyfourmatrix **M2vals;  /* one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of these (M2vals[0][0], not used) so the indexing matches kvals */
	double f1,f2;  /* the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2k[4][4];  	/* for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double R[14][5];  /* resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double Fvect[5];  /* compared to ComputeFvect, now this is local */ 
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in WriteNumpedigreesFs()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in WriteNumpedigreesFs()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in WriteNumpedigreesFs()");
	M2vals = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2vals == NULL ) MyError("prob w/M2vals in WriteNumpedigreesFs()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in WriteNumpedigreesFs()");
		M2vals[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2vals[i] == NULL ) MyError("prob w/M2vals[i] in WriteNumpedigreesFs()");
	}
	
	/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
	f1 = (s + 6.0*alpha - 4.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (6) currently in write-up */
	f2 = (s + 2.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (7) currently in write-up */
	/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
	double P2[4][4] = {{0.0,0.0,1.0-f1,f1},{0.0,0.0,1.0-f2,f2},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};

	/* write key params to file: */
	fprintf(fptr,"(* output of tetraploidsfs.c WriteNumpedigreesFs() for input into Mathematica using Get[] *)\n");
	fprintf(fptr,"s = %lf;\n",s); 
	fprintf(fptr,"alpha = %lf;\n",alpha);
	fprintf(fptr,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptr,"max2lines = %i;\n",max2lines);
	fprintf(fptr,"Fks = {");
	/* main loop: */
	for(x=0;x<numpedigrees;x++) {
		InitializeKandM2(toplevel,numksthislevel,s,kvals,M2vals);
		/* 2-line part of the ancestry: */
		for(i=toplevel;i>=1;i--) {
			for(j=0;j<numksthislevel[i];j++) {
				SetM2k(alpha,kvals[i][j],M2k);
				if(i == toplevel) 
					Multiply4by4(M2vals[i][j],M2k,P2);  /* at the top, use P2 as the cap */
				else {
					Average4by4(M2cap,M2vals[i+1][2*j],M2vals[i+1][2*j+1]);  /* average of two incoming matrices */
					/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
					Multiply4by4(M2vals[i][j],M2k,M2cap);  /* for the rest, use the average matrix as the cap */
				}
			}
		}
		/* separately do the last case "i=0" (or if toplevel==0) for the 4-line part of the ancestry: */
		SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
		if(toplevel==0)
			SetR(R,P2,P2);  /* use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
		else
			SetR(R,M2vals[1][0],M2vals[1][1]);  /* use final 2-line matrices to resolve 4-line outcomes */
		for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
			Fvect[i] = 0.0;
			for(j=0;j<14;j++) 
				Fvect[i] += M4k1[j]*R[j][i];
		}
		/* write these Fs to file: */
		fputc('{',fptr);
		for(i=0;i<5;i++)
			if(i==4)
				fprintf(fptr,"%lf",Fvect[i]);
			else
				fprintf(fptr,"%lf,",Fvect[i]);
		fputc('}',fptr);
		if(x<numpedigrees-1) fputc(',',fptr);
		fflush(fptr);
		/* fprintf(stdout,"k1 = %d\n",kvals[0][0]); */ /* this was just for testing */
	}
	/* finish writing to file: */
	fprintf(fptr,"};\n");
	fflush(fptr);
	
	/* this block frees the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2vals[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2vals ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
}

/* WriteMeanFFsSeriesAB -- mean frequencies of patterns IBD at two loci (A,B) */
/* also prints out marginal frequencies for each locus, so three files: a main "AB" file plus "A" and "B" files */
/* all cf. Haldane (1949) of course */
/* w.r.t. other, single-locus routines, now need two of all variables that differ for A vs B */

void WriteMeanFFsSeriesAB(int numpedigrees,int max2lines,double alphaA,double alphaB,char *outfilename)
{
	int x,i,j,r;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel, shared by both loci */
	fourbyfourmatrix **M2valsA;  /* locus A, one for each of the 2-line branches in the individual's ancestry */
	fourbyfourmatrix **M2valsB;  /* locus B, one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of each of these ([0][0], not used) so indexing matches that of kvals */
	double f1A,f2A;  /* locus A, the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double f1B,f2B;  /* locus B, the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2kA[4][4];  /* locus A, for stem matrix at each Y in the 2-line part of the ancestry */
	double M2kB[4][4];  /* locus B, for stem matrix at each Y in the 2-line part of the ancestry */
	double M2capA[4][4]; /* locus A, for average of the two incoming matrices at each Y in 2-line ancestry */
	double M2capB[4][4]; /* locus B, for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1A[14];  /* locus A, first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double M4k1B[14];  /* locus B, first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double RA[14][5];  /* locus A, resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double RB[14][5];  /* locus B, resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double FvectA[5];  /* five Fs for locus A */ 
	double FvectB[5];  /* five Fs for locus B */ 
	double meanFvectA[5];  /* joint frequencies of IBD patterns at locus A over the numpedigrees (for each s) */ 
	double meanFvectB[5];  /* joint frequencies of IBD patterns at locus B over the numpedigrees (for each s) */ 
	double meanFFmat[5][5];  /* joint frequencies of two-locus IBD patterns over the numpedigrees (for each s) */ 
	double n;  /* for convenience, the sample size = numpedigrees but cast as double, used in normalization */
	/* now fptrs are local: */
	FILE *fptrA,*fptrB,*fptrAB; 
	char nameinA[50],nameinB[50],nameinAB[50];

	strcpy(nameinA,outfilename);
	strcpy(nameinB,outfilename);
	strcpy(nameinAB,outfilename);
	/* open them: */
	fptrA = fopen(strcat(nameinA,"A"),"w"); 
	fptrB = fopen(strcat(nameinB,"B"),"w"); 
	fptrAB = fopen(strcat(nameinAB,"AB"),"w"); 
	
	/* next lines hardwire the series of 101 values of s from 0 to 1 in increments of 0.01 */
	int numsvals = 101;
	double s[101]; 
	for(r=0;r<numsvals;r++)
		s[r] = 0.01*(double)(r); 
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in WriteMeanDDsSeriesAB()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in WriteMeanFFsSeriesAB()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in WriteMeanFFsSeriesAB()");
	M2valsA = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2valsA == NULL ) MyError("prob w/M2valsA in WriteMeanFFsSeriesAB()");
	M2valsB = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2valsB == NULL ) MyError("prob w/M2valsB in WriteMeanFFsSeriesAB()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in WriteMeanFFsSeriesAB()");
		M2valsA[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2valsA[i] == NULL ) MyError("prob w/M2valsA[i] in WriteMeanFFsSeriesAB()");
		M2valsB[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2valsB[i] == NULL ) MyError("prob w/M2valsB[i] in WriteMeanFFsSeriesAB()");
	}
	
	/* write key params to file: */
	fprintf(fptrAB,"(* two-locus AB output of tetraploid2loci.c WriteMeanFFsSeriesAB() for input into Mathematica using Get[] *)\n");
	fprintf(fptrAB,"alphaA = %lf;\n",alphaA);
	fprintf(fptrAB,"alphaB = %lf;\n",alphaB);
	fprintf(fptrAB,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptrAB,"max2lines = %i;\n",max2lines);
	fprintf(fptrAB,"numsvals = %i;\n",numsvals);
	fprintf(fptrAB,"sseries = {"); 
	for(r=0;r<numsvals;r++) {
		if(r==numsvals-1)
			fprintf(fptrAB,"%lf",s[r]);
		else
			fprintf(fptrAB,"%lf,",s[r]);
	}
	fprintf(fptrAB,"};\n");
	fflush(fptrAB);
	fprintf(fptrAB,"meanFFsAB = {");  
	fprintf(fptrA,"(* locus A output corresponding to AB output with same outfile name root *)\n");
	fprintf(fptrA,"meanFsA = {");  
	fprintf(fptrB,"(* locus B output corresponding to AB output with same outfile name root *)\n");
	fprintf(fptrB,"meanFsB = {");  
	
	/* about next line now you need to update these for each s[r] in series */
	double P2A[4][4] = {{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};
	double P2B[4][4] = {{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};
	for(r=0;r<numsvals;r++) {
		/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
		f1A = (s[r] + 6.0*alphaA - 4.0*s[r]*alphaA)/(4.0 - 3.0*s[r] + 2.0*alphaA);  /* as in (6) currently in write-up */
		f2A = (s[r] + 2.0*s[r]*alphaA)/(4.0 - 3.0*s[r] + 2.0*alphaA);  /* as in (7) currently in write-up */
		P2A[0][2] = 1.0-f1A;
		P2A[0][3] = f1A;
		P2A[1][2] = 1.0-f2A;
		P2A[1][3] = f2A;
		f1B = (s[r] + 6.0*alphaB - 4.0*s[r]*alphaB)/(4.0 - 3.0*s[r] + 2.0*alphaB);  /* as in (6) currently in write-up */
		f2B = (s[r] + 2.0*s[r]*alphaB)/(4.0 - 3.0*s[r] + 2.0*alphaB);  /* as in (7) currently in write-up */
		P2B[0][2] = 1.0-f1B;
		P2B[0][3] = f1B;
		P2B[1][2] = 1.0-f2B;
		P2B[1][3] = f2B;
		/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
		/* initialize vect and mat */
		for(i=0;i<5;i++) {
			meanFvectA[i] = 0.0;
			meanFvectB[i] = 0.0;
			for(j=0;j<5;j++)
				meanFFmat[i][j] = 0.0;
		}
		/* main loops: */
		for(x=0;x<numpedigrees;x++) {
			if(s[r]==1) {  /* degenerate case but clearly all four alleles should be IBD at both loci */
				FvectA[0] = 0.0; FvectA[1] = 0.0; FvectA[2] = 0.0; FvectA[3] = 0.0; FvectA[4] = 1.0;
				FvectB[0] = 0.0; FvectB[1] = 0.0; FvectB[2] = 0.0; FvectB[3] = 0.0; FvectB[4] = 1.0;
			} else {  /* otherwise, if s<1 do the usual calculation */
				InitializeKandM2AB(toplevel,numksthislevel,s[r],kvals,M2valsA,M2valsB);
				/* 2-line part of the ancestry: */
				for(i=toplevel;i>=1;i--) {
					for(j=0;j<numksthislevel[i];j++) {
						SetM2k(alphaA,kvals[i][j],M2kA);
						SetM2k(alphaB,kvals[i][j],M2kB);
						if(i == toplevel) {
							Multiply4by4(M2valsA[i][j],M2kA,P2A);  /* A at the top, use P2 as the cap */
							Multiply4by4(M2valsB[i][j],M2kB,P2B);  /* B at the top, use P2 as the cap */
						}
						else {
							Average4by4(M2capA,M2valsA[i+1][2*j],M2valsA[i+1][2*j+1]);  /* A average of two incoming matrices */
							Average4by4(M2capB,M2valsB[i+1][2*j],M2valsB[i+1][2*j+1]);  /* B average of two incoming matrices */
							/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
							Multiply4by4(M2valsA[i][j],M2kA,M2capA);  /* A for the rest, use the average matrix as the cap */
							Multiply4by4(M2valsB[i][j],M2kB,M2capB);  /* B for the rest, use the average matrix as the cap */
						}
					}
				}
				/* separately do the last case "i=0" (or if toplevel==0) for the 4-line part of the ancestry: */
				SetM4k1(alphaA,kvals[0][0],M4k1A);  /* A probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
				SetM4k1(alphaB,kvals[0][0],M4k1B);  /* B probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
				if(toplevel==0) {
					SetR(RA,P2A,P2A);  /* A use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
					SetR(RB,P2B,P2B);  /* B use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
				}
				else {
					SetR(RA,M2valsA[1][0],M2valsA[1][1]);  /* A use final 2-line matrices to resolve 4-line outcomes */
					SetR(RB,M2valsB[1][0],M2valsB[1][1]);  /* B use final 2-line matrices to resolve 4-line outcomes */
				}
				for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
					FvectA[i] = 0.0;
					FvectB[i] = 0.0;
					for(j=0;j<14;j++) {
						FvectA[i] += M4k1A[j]*RA[j][i];
						FvectB[i] += M4k1B[j]*RB[j][i];
					}
				}
			} /* end of "else" calculation for s<1 */
			for(i=0;i<5;i++) {
				meanFvectA[i] += FvectA[i];
				meanFvectB[i] += FvectB[i];
				for(j=0;j<5;j++)
					meanFFmat[i][j] += FvectA[i]*FvectB[j];
			}
		}
		/* normalize vects and mat */
		n = (double)numpedigrees;
		for(i=0;i<5;i++) {
			meanFvectA[i] /= n;
			meanFvectB[i] /= n;
			for(j=0;j<5;j++)
				meanFFmat[i][j] /= n;
		}
		/* write these to file for this s[r] */
		/* first for locus A */
		fputc('{',fptrA);
		for(i=0;i<5;i++) {
			if(i==4)
				fprintf(fptrA,"%15.14lf",meanFvectA[i]);
			else
				fprintf(fptrA,"%15.14lf,",meanFvectA[i]);
		}
		fputc('}',fptrA);
		if(r<numsvals-1) 
			fputc(',',fptrA);
		fflush(fptrA);
		/* next for locus B */
		fputc('{',fptrB);
		for(i=0;i<5;i++) {
			if(i==4)
				fprintf(fptrB,"%15.14lf",meanFvectB[i]);
			else
				fprintf(fptrB,"%15.14lf,",meanFvectB[i]);
		}
		fputc('}',fptrB);
		if(r<numsvals-1) 
			fputc(',',fptrB);
		fflush(fptrB);
		/* finally for joint two-locus */
		fputc('{',fptrAB);
		for(i=0;i<5;i++) {
			fputc('{',fptrAB);
			for(j=0;j<5;j++) {
				if(j==4)
					fprintf(fptrAB,"%15.14lf",meanFFmat[i][j]);
				else
					fprintf(fptrAB,"%15.14lf,",meanFFmat[i][j]); 
			}
			fputc('}',fptrAB);
			if(i==4)
				fputc('}',fptrAB);
			else
				fputc(',',fptrAB);
		}
		if(r<numsvals-1) 
			fputc(',',fptrAB);
		fflush(fptrAB);
	} /* done */
	fprintf(fptrA,"};\n");
	fflush(fptrA);
	fprintf(fptrB,"};\n");
	fflush(fptrB);
	fprintf(fptrAB,"};\n");
	fflush(fptrAB);
	
	/* this block frees the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2valsB[i] );
		free( (void *)M2valsA[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2valsB ); 
	free( (void *)M2valsA ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
	
	/* just for good measure */
	fclose(fptrA);
	fclose(fptrB);
	fclose(fptrAB);
}

/* ComputeFtoDmat -- for use in the next function, WriteMeanDDsSeriesAB */
/* FtoDmat is what's called "pIBDtogenotype" in autotetraploid_identity_disequilibrium.nb  */

void ComputeFtoDmat(double p,double FtoDmat[5][5])
{
 	FtoDmat[0][0] = (1.0-p)*(1.0-p)*(1.0-p)*(1.0-p);
	FtoDmat[0][1] = (1.0-p)*(1.0-p)*(1.0-p);
	FtoDmat[0][2] = (1.0-p)*(1.0-p);
	FtoDmat[0][3] = (1.0-p)*(1.0-p);
	FtoDmat[0][4] = (1.0-p);
	FtoDmat[1][0] = 4.0*(1.0-p)*(1.0-p)*(1.0-p)*p;
	FtoDmat[1][1] = 2.0*(1.0-p)*(1.0-p)*p;
	FtoDmat[1][2] = (1.0-p)*p;
	FtoDmat[1][3] = 0.0;
	FtoDmat[1][4] = 0.0;
	FtoDmat[2][0] = 6.0*(1.0-p)*(1.0-p)*p*p;
	FtoDmat[2][1] = (1.0-p)*(1.0-p)*p + (1.0-p)*p*p;
	FtoDmat[2][2] = 0.0;
	FtoDmat[2][3] = 2.0*(1.0-p)*p;
	FtoDmat[2][4] = 0.0;
	FtoDmat[3][0] = 4.0*p*p*p*(1.0-p);
	FtoDmat[3][1] = 2.0*(1.0-p)*p*p;
	FtoDmat[3][2] = (1.0-p)*p;
	FtoDmat[3][3] = 0.0;
	FtoDmat[3][4] = 0.0;
	FtoDmat[4][0] = p*p*p*p;
	FtoDmat[4][1] = p*p*p;
	FtoDmat[4][2] = p*p;
	FtoDmat[4][3] = p*p;
	FtoDmat[4][4] = p;
}

/* WriteMeanDDsSeriesAB -- mean frequencies of genotypes (or dosages D) of focal alleles at two loci (A,B) */
/* also prints out marginal frequencies for each locus, so three files: a main "AB" file plus "A" and "B" files */
/* all cf. Haldane (1949) of course */
/* w.r.t. other, single-locus routines, now need two of all variables that differ for A vs B */

void WriteMeanDDsSeriesAB(int numpedigrees,int max2lines,double alphaA,double alphaB,double pa,double pb,char *outfilename)
{
	int x,i,j,r;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel, shared by both loci */
	fourbyfourmatrix **M2valsA;  /* locus A, one for each of the 2-line branches in the individual's ancestry */
	fourbyfourmatrix **M2valsB;  /* locus B, one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of each of these ([0][0], not used) so indexing matches that of kvals */
	double f1A,f2A;  /* locus A, the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double f1B,f2B;  /* locus B, the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2kA[4][4];  /* locus A, for stem matrix at each Y in the 2-line part of the ancestry */
	double M2kB[4][4];  /* locus B, for stem matrix at each Y in the 2-line part of the ancestry */
	double M2capA[4][4]; /* locus A, for average of the two incoming matrices at each Y in 2-line ancestry */
	double M2capB[4][4]; /* locus B, for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1A[14];  /* locus A, first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double M4k1B[14];  /* locus B, first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double RA[14][5];  /* locus A, resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double RB[14][5];  /* locus B, resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double FvectA[5];  /* five Fs for locus A */ 
	double FvectB[5];  /* five Fs for locus B */ 
	double FtoDmatA[5][5];  /* FtoDmatA[i][j] is the probability of dosage i given IBD pattern j at locus A */ 
	double FtoDmatB[5][5];  /* FtoDmatB[i][j] is the probability of dosage i given IBD pattern j at locus B */ 
	double DvectA[5];  /* predicted dosage frequencies at locus A given Fvect[5] and pa */
	double DvectB[5];  /* predicted dosage frequencies at locus B given Fvect[5] and pb */
	double meanDvectA[5];  /* average of predicted dosage frequencies at locus A over the numpedigrees (for each s) */ 
	double meanDvectB[5];  /* average of predicted dosage frequencies at locus B over the numpedigrees (for each s) */ 
	double meanDDmat[5][5];  /* average of upper right triangle of DvectA[5].DvectB[5] over the numpedigrees (for each s) */ 
	double n;  /* for convenience, the sample size = numpedigrees but cast as double, used in normalization */
	/* now fptrs are local: */
	FILE *fptrA,*fptrB,*fptrAB; 
	char nameinA[50],nameinB[50],nameinAB[50];

	strcpy(nameinA,outfilename);
	strcpy(nameinB,outfilename);
	strcpy(nameinAB,outfilename);
	/* open them: */
	fptrA = fopen(strcat(nameinA,"A"),"w"); 
	fptrB = fopen(strcat(nameinB,"B"),"w"); 
	fptrAB = fopen(strcat(nameinAB,"AB"),"w"); 
	
	/* next lines computed FtoDmatA and FtoDmatB which depend on pa and pb */
	ComputeFtoDmat(pa,FtoDmatA);
	ComputeFtoDmat(pb,FtoDmatB);
	
	/* next lines hardwire the series of 101 values of s from 0 to 1 in increments of 0.01 */
	int numsvals = 101;
	double s[101]; 
	for(r=0;r<numsvals;r++)
		s[r] = 0.01*(double)(r); 
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in WriteMeanDDsSeriesAB()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in WriteMeanDDsSeriesAB()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in WriteMeanDDsSeriesAB()");
	M2valsA = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2valsA == NULL ) MyError("prob w/M2valsA in WriteMeanDDsSeriesAB()");
	M2valsB = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2valsB == NULL ) MyError("prob w/M2valsB in WriteMeanDDsSeriesAB()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in WriteMeanDDsSeriesAB()");
		M2valsA[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2valsA[i] == NULL ) MyError("prob w/M2valsA[i] in WriteMeanDDsSeriesAB()");
		M2valsB[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2valsB[i] == NULL ) MyError("prob w/M2valsB[i] in WriteMeanDDsSeriesAB()");
	}
	
	/* write key params to file: */
	fprintf(fptrAB,"(* two-locus AB output of tetraploid2loci.c WriteMeanDDsSeriesAB() for input into Mathematica using Get[] *)\n");
	fprintf(fptrAB,"alphaA = %lf;\n",alphaA);
	fprintf(fptrAB,"alphaB = %lf;\n",alphaB);
	fprintf(fptrAB,"pa = %lf;\n",pa);
	fprintf(fptrAB,"pb = %lf;\n",pb);
	fprintf(fptrAB,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptrAB,"max2lines = %i;\n",max2lines);
	fprintf(fptrAB,"numsvals = %i;\n",numsvals);
	fprintf(fptrAB,"sseries = {"); 
	for(r=0;r<numsvals;r++) {
		if(r==numsvals-1)
			fprintf(fptrAB,"%lf",s[r]);
		else
			fprintf(fptrAB,"%lf,",s[r]);
	}
	fprintf(fptrAB,"};\n");
	fflush(fptrAB);
	fprintf(fptrAB,"meanDDsAB = {");  
	fprintf(fptrA,"(* locus A output corresponding to AB output with same outfile name root *)\n");
	fprintf(fptrA,"meanDsA = {");  
	fprintf(fptrB,"(* locus B output corresponding to AB output with same outfile name root *)\n");
	fprintf(fptrB,"meanDsB = {");  
	
	/* about next line now you need to update these for each s[r] in series */
	double P2A[4][4] = {{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};
	double P2B[4][4] = {{0.0,0.0,0.0,0.0},{0.0,0.0,0.0,0.0},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};
	for(r=0;r<numsvals;r++) {
		/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
		f1A = (s[r] + 6.0*alphaA - 4.0*s[r]*alphaA)/(4.0 - 3.0*s[r] + 2.0*alphaA);  /* as in (6) currently in write-up */
		f2A = (s[r] + 2.0*s[r]*alphaA)/(4.0 - 3.0*s[r] + 2.0*alphaA);  /* as in (7) currently in write-up */
		P2A[0][2] = 1.0-f1A;
		P2A[0][3] = f1A;
		P2A[1][2] = 1.0-f2A;
		P2A[1][3] = f2A;
		f1B = (s[r] + 6.0*alphaB - 4.0*s[r]*alphaB)/(4.0 - 3.0*s[r] + 2.0*alphaB);  /* as in (6) currently in write-up */
		f2B = (s[r] + 2.0*s[r]*alphaB)/(4.0 - 3.0*s[r] + 2.0*alphaB);  /* as in (7) currently in write-up */
		P2B[0][2] = 1.0-f1B;
		P2B[0][3] = f1B;
		P2B[1][2] = 1.0-f2B;
		P2B[1][3] = f2B;
		/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
		/* initialize vect and mat */
		for(i=0;i<5;i++) {
			meanDvectA[i] = 0.0;
			meanDvectB[i] = 0.0;
			for(j=0;j<5;j++)
				meanDDmat[i][j] = 0.0;
		}
		/* main loops: */
		for(x=0;x<numpedigrees;x++) {
			if(s[r]==1) {  /* degenerate case but clearly all four alleles should be IBD at both loci */
				FvectA[0] = 0.0; FvectA[1] = 0.0; FvectA[2] = 0.0; FvectA[3] = 0.0; FvectA[4] = 1.0;
				FvectB[0] = 0.0; FvectB[1] = 0.0; FvectB[2] = 0.0; FvectB[3] = 0.0; FvectB[4] = 1.0;
			} else {  /* otherwise, if s<1 do the usual calculation */
				InitializeKandM2AB(toplevel,numksthislevel,s[r],kvals,M2valsA,M2valsB);
				/* 2-line part of the ancestry: */
				for(i=toplevel;i>=1;i--) {
					for(j=0;j<numksthislevel[i];j++) {
						SetM2k(alphaA,kvals[i][j],M2kA);
						SetM2k(alphaB,kvals[i][j],M2kB);
						if(i == toplevel) {
							Multiply4by4(M2valsA[i][j],M2kA,P2A);  /* A at the top, use P2 as the cap */
							Multiply4by4(M2valsB[i][j],M2kB,P2B);  /* B at the top, use P2 as the cap */
						}
						else {
							Average4by4(M2capA,M2valsA[i+1][2*j],M2valsA[i+1][2*j+1]);  /* A average of two incoming matrices */
							Average4by4(M2capB,M2valsB[i+1][2*j],M2valsB[i+1][2*j+1]);  /* B average of two incoming matrices */
							/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
							Multiply4by4(M2valsA[i][j],M2kA,M2capA);  /* A for the rest, use the average matrix as the cap */
							Multiply4by4(M2valsB[i][j],M2kB,M2capB);  /* B for the rest, use the average matrix as the cap */
						}
					}
				}
				/* separately do the last case "i=0" (or if toplevel==0) for the 4-line part of the ancestry: */
				SetM4k1(alphaA,kvals[0][0],M4k1A);  /* A probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
				SetM4k1(alphaB,kvals[0][0],M4k1B);  /* B probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
				if(toplevel==0) {
					SetR(RA,P2A,P2A);  /* A use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
					SetR(RB,P2B,P2B);  /* B use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
				}
				else {
					SetR(RA,M2valsA[1][0],M2valsA[1][1]);  /* A use final 2-line matrices to resolve 4-line outcomes */
					SetR(RB,M2valsB[1][0],M2valsB[1][1]);  /* B use final 2-line matrices to resolve 4-line outcomes */
				}
				for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
					FvectA[i] = 0.0;
					FvectB[i] = 0.0;
					for(j=0;j<14;j++) {
						FvectA[i] += M4k1A[j]*RA[j][i];
						FvectB[i] += M4k1B[j]*RB[j][i];
					}
				}
			} /* end of "else" calculation for s<1 */
			for(i=0;i<5;i++) {
				DvectA[i] = 0.0;
				DvectB[i] = 0.0;
				for(j=0;j<5;j++){
					DvectB[i] += FtoDmatB[i][j]*FvectB[j];
					DvectA[i] += FtoDmatA[i][j]*FvectA[j];
				}
			}
			for(i=0;i<5;i++) {
				meanDvectA[i] += DvectA[i];
				meanDvectB[i] += DvectB[i];
				for(j=0;j<5;j++)
					meanDDmat[i][j] += DvectA[i]*DvectB[j];
			}
		}
		/* normalize vects and mat */
		n = (double)numpedigrees;
		for(i=0;i<5;i++) {
			meanDvectA[i] /= n;
			meanDvectB[i] /= n;
			for(j=0;j<5;j++)
				meanDDmat[i][j] /= n;
		}
		/* write these to file for this s[r] */
		/* first for locus A */
		fputc('{',fptrA);
		for(i=0;i<5;i++) {
			if(i==4)
				fprintf(fptrA,"%15.14lf",meanDvectA[i]);
			else
				fprintf(fptrA,"%15.14lf,",meanDvectA[i]);
		}
		fputc('}',fptrA);
		if(r<numsvals-1) 
			fputc(',',fptrA);
		fflush(fptrA);
		/* next for locus B */
		fputc('{',fptrB);
		for(i=0;i<5;i++) {
			if(i==4)
				fprintf(fptrB,"%15.14lf",meanDvectB[i]);
			else
				fprintf(fptrB,"%15.14lf,",meanDvectB[i]);
		}
		fputc('}',fptrB);
		if(r<numsvals-1) 
			fputc(',',fptrB);
		fflush(fptrB);
		/* finally for joint two-locus */
		fputc('{',fptrAB);
		for(i=0;i<5;i++) {
			fputc('{',fptrAB);
			for(j=0;j<5;j++) {
				if(j==4)
					fprintf(fptrAB,"%15.14lf",meanDDmat[i][j]);
				else
					fprintf(fptrAB,"%15.14lf,",meanDDmat[i][j]); 
			}
			fputc('}',fptrAB);
			if(i==4)
				fputc('}',fptrAB);
			else
				fputc(',',fptrAB);
		}
		if(r<numsvals-1) 
			fputc(',',fptrAB);
		fflush(fptrAB);
	} /* done */
	fprintf(fptrA,"};\n");
	fflush(fptrA);
	fprintf(fptrB,"};\n");
	fflush(fptrB);
	fprintf(fptrAB,"};\n");
	fflush(fptrAB);
	
	/* this block frees the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2valsB[i] );
		free( (void *)M2valsA[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2valsB ); 
	free( (void *)M2valsA ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
	
	/* just for good measure */
	fclose(fptrA);
	fclose(fptrB);
	fclose(fptrAB);
}

/* KEEPING THIS BECAUSE YOU MIGHT WANT TO MODIFY IT FOR PDFS OF GENOTYPE FREQUENCIES */
/* WriteEstimatedPDFsofFs -- computes numpedigrees conditional F[5]s */
/* and makes histograms with numbins bins but rescaled like a PDF */

void WriteEstimatedPDFsofFs(int numbins,int numpedigrees,int max2lines,double s,double alpha,FILE *fptr)
{
	int x,i,j;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel */
	fourbyfourmatrix **M2vals;  /* one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of these (M2vals[0][0], not used) so the indexing matches kvals */
	double f1,f2;  /* the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2k[4][4];  	/* for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double R[14][5];  /* resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double Fvect[5];  /* compared to ComputeFvect, now this is local */ 
	/* new variables beyond what's in WriteNumpedigreesFs() */
	double binwidth; /* like it sounds, i.e. 1/numbins */ 
	double expected; /* in each bin, i.e. numpedigrees/numbins; as a uniform(0,1) would have */
	double *uppercuts; /* the upper limit of each bin, in order lowest=binwidth to highest=1.0 */
	double *midpoints; /* the center of each bin, where the probability for the bin will be placed */ 
	double **relativefrequencies; /* for each F, the weights for each bin, a histogram but scaled like a PDF */
	
	/* first the new stuff beyond what's in WriteNumpedigreesFs() */
	binwidth = 1.0/((double)numbins);
	expected = ((double)numpedigrees)/((double)numbins);
	uppercuts = (double *)malloc( (size_t)numbins*sizeof(double) );
	if( uppercuts == NULL ) MyError("prob w/uppercuts in WriteEstimatedPDFsofFs()");
	midpoints = (double *)malloc( (size_t)numbins*sizeof(double) );
	if( midpoints == NULL ) MyError("prob w/midpoints in WriteEstimatedPDFsofFs()");
	relativefrequencies = (double **)malloc( (size_t)5*sizeof(double *) );
	if( relativefrequencies == NULL ) MyError("prob w/relativefrequencies in WriteEstimatedPDFsofFs()");
	for(i=0;i<5;i++) {
		relativefrequencies[i] = (double *)malloc( (size_t)numbins*sizeof(double) );
		if( relativefrequencies[i] == NULL ) MyError("prob w/relativefrequencies[i] in WriteEstimatedPDFsofFs()");
	}
	for(i=0;i<numbins;i++) {
		uppercuts[i] = (1.0+(double)i)*binwidth;
		midpoints[i] = uppercuts[i] - binwidth/2.0;
		for(j=0;j<5;j++)
			relativefrequencies[j][i] = 0.0;
	} 
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in WriteEstimatedPDFsofFs()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in WriteEstimatedPDFsofFs()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in WriteEstimatedPDFsofFs()");
	M2vals = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2vals == NULL ) MyError("prob w/M2vals in WriteEstimatedPDFsofFs()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in WriteEstimatedPDFsofFs()");
		M2vals[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2vals[i] == NULL ) MyError("prob w/M2vals[i] in WriteEstimatedPDFsofFs()");
	}
	
	/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
	f1 = (s + 6.0*alpha - 4.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (6) currently in write-up */
	f2 = (s + 2.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (7) currently in write-up */
	/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
	double P2[4][4] = {{0.0,0.0,1.0-f1,f1},{0.0,0.0,1.0-f2,f2},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};

	/* write key params to file: */
	fprintf(fptr,"(* output of tetraploidsfs.c WriteEstimatedPDFsofFs() for input into Mathematica using Get[] *)\n");
	fprintf(fptr,"s = %lf;\n",s); 
	fprintf(fptr,"alpha = %lf;\n",alpha);
	fprintf(fptr,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptr,"max2lines = %i;\n",max2lines);
	/* main loop: */
	for(x=0;x<numpedigrees;x++) {
		InitializeKandM2(toplevel,numksthislevel,s,kvals,M2vals);
		/* 2-line part of the ancestry: */
		for(i=toplevel;i>=1;i--) {
			for(j=0;j<numksthislevel[i];j++) {
				SetM2k(alpha,kvals[i][j],M2k);
				if(i == toplevel) 
					Multiply4by4(M2vals[i][j],M2k,P2);  /* at the top, use P2 as the cap */
				else {
					Average4by4(M2cap,M2vals[i+1][2*j],M2vals[i+1][2*j+1]);  /* average of two incoming matrices */
					/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
					Multiply4by4(M2vals[i][j],M2k,M2cap);  /* for the rest, use the average matrix as the cap */
				}
			}
		}
		/* separately do the last case "i=0" (or if toplevel==0) for the 4-line part of the ancestry: */
		SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
		if(toplevel==0)
			SetR(R,P2,P2);  /* use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
		else
			SetR(R,M2vals[1][0],M2vals[1][1]);  /* use final 2-line matrices to resolve 4-line outcomes */
		for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
			Fvect[i] = 0.0;
			for(j=0;j<14;j++) 
				Fvect[i] += M4k1[j]*R[j][i];
			for(j=0;j<numbins;j++)
				if(Fvect[i]<uppercuts[j]) {
					relativefrequencies[i][j] += 1.0;
					j = numbins;
				}
		}
	}
	for(i=0;i<5;i++) {
		fprintf(fptr,"relfreqs[[%i]] = ",i+1);
		fputc('{',fptr);
		for(j=0;j<numbins;j++)
			if(j==numbins-1)
				fprintf(fptr,"{%lf,%lf}",midpoints[j],relativefrequencies[i][j]/expected);
			else
				fprintf(fptr,"{%lf,%lf},",midpoints[j],relativefrequencies[i][j]/expected);
		fputc('}',fptr);
		fputc(';',fptr);
		fputc('\n',fptr);
	}
	fflush(fptr);

	/* this block frees the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2vals[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2vals ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
	/* new stuff beyond what's in WriteNumpedigreesFs() */
	for(i=0;i<5;i++)
		free( (void *)relativefrequencies[i] ); 
	free( (void *)relativefrequencies );
	free( (void *)midpoints );
	free( (void *)uppercuts );
}

/* KEEPING THIS BECAUSE YOU MIGHT WANT TO MODIFY IT FOR PDFS OF GENOTYPE FREQUENCIES */
/* WriteEstimatedPDFsofFsSeries -- computes numpedigrees conditional F[5]s  */
/* like previous except now for a fixed series of cutoff levels r = 0,1,2,3,...,toplevel */
/* still making histograms with numbins bins but rescaled like a PDF, now five for each r */

void WriteEstimatedPDFsofFsSeries(int numbins,int numpedigrees,int max2lines,double s,double alpha,FILE *fptr)
{
	int x,i,j,r;  /* r is new here wrt WriteEstimatedPDFsofFs() */
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel */
	fourbyfourmatrix **M2vals;  /* one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of these (M2vals[0][0], not used) so the indexing matches kvals */
	double f1,f2;  /* the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2k[4][4];  	/* for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double R[14][5];  /* resolution of 4-line outcomes into five IBD states depending on 2-line processes */
	double Fvect[5];  /* compared to ComputeFvect, now this is local */ 
	/* new variables beyond what's in WriteNumpedigreesFs() */
	double binwidth; /* like it sounds, i.e. 1/numbins */ 
	double expected; /* in each bin, i.e. numpedigrees/numbins; as a uniform(0,1) would have */
	double *uppercuts; /* the upper limit of each bin, in order lowest=binwidth to highest=1.0 */
	double *midpoints; /* the center of each bin, where the probability for the bin will be placed */ 
	double **relativefrequencies; /* for each F, the weights for each bin, a histogram but scaled like a PDF */
	
	/* first the new stuff beyond what's in WriteNumpedigreesFs() */
	binwidth = 1.0/((double)numbins);
	expected = ((double)numpedigrees)/((double)numbins);
	uppercuts = (double *)malloc( (size_t)numbins*sizeof(double) );
	if( uppercuts == NULL ) MyError("prob w/uppercuts in WriteEstimatedPDFsofFs()");
	midpoints = (double *)malloc( (size_t)numbins*sizeof(double) );
	if( midpoints == NULL ) MyError("prob w/midpoints in WriteEstimatedPDFsofFs()");
	relativefrequencies = (double **)malloc( (size_t)5*sizeof(double *) );
	if( relativefrequencies == NULL ) MyError("prob w/relativefrequencies in WriteEstimatedPDFsofFs()");
	for(i=0;i<5;i++) {
		relativefrequencies[i] = (double *)malloc( (size_t)numbins*sizeof(double) );
		if( relativefrequencies[i] == NULL ) MyError("prob w/relativefrequencies[i] in WriteEstimatedPDFsofFs()");
	}
	for(i=0;i<numbins;i++) {
		uppercuts[i] = (1.0+(double)i)*binwidth;
		midpoints[i] = uppercuts[i] - binwidth/2.0;
	} 
	
	if(max2lines < 0 || max2lines%2 != 0) 
		MyError("0, 2, 4, 8, 16, etc., are the only possible values for max2lines in WriteEstimatedPDFsofFs()");
	if(max2lines==0)
		toplevel = 0;
	else
		toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	/* also, just a note: if toplevel==0, there is still one M2, which is superfluous */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
	if( numksthislevel == NULL ) MyError("prob w/numksthislevel in WriteEstimatedPDFsofFs()");
	kvals = (int **)malloc( (size_t)(toplevel+1)*sizeof(int *) );
	if( kvals == NULL ) MyError("prob w/kvals in WriteEstimatedPDFsofFs()");
	M2vals = (fourbyfourmatrix **)malloc( (size_t)(toplevel+1)*sizeof(fourbyfourmatrix *) );
	if( M2vals == NULL ) MyError("prob w/M2vals in WriteEstimatedPDFsofFs()");
	for(i=0;i<=toplevel;i++) {
		numksthislevel[i] = (int)pow(2.0,(double)i);
		kvals[i] = (int *)malloc( (size_t)(numksthislevel[i])*sizeof(int) );
		if( kvals[i] == NULL ) MyError("prob w/kvals[i] in WriteEstimatedPDFsofFs()");
		M2vals[i] = (fourbyfourmatrix *)malloc( (size_t)(numksthislevel[i])*sizeof(fourbyfourmatrix) );
		if( M2vals[i] == NULL ) MyError("prob w/M2vals[i] in WriteEstimatedPDFsofFs()");
	}
	
	/* this block sets the values of the average 2-line process for use above ("capping") toplevel lineages */
	f1 = (s + 6.0*alpha - 4.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (6) currently in write-up */
	f2 = (s + 2.0*s*alpha)/(4.0 - 3.0*s + 2.0*alpha);  /* as in (7) currently in write-up */
	/* two-lineage fast-process outcome matrix, currently P in (5) in write-up: */
	double P2[4][4] = {{0.0,0.0,1.0-f1,f1},{0.0,0.0,1.0-f2,f2},{0.0,0.0,1.0,0.0},{0.0,0.0,0.0,1.0}};

	/* write key params to file: */
	fprintf(fptr,"(* output of tetraploidsfs.c WriteEstimatedPDFsofFs() for input into Mathematica using Get[] *)\n");
	fprintf(fptr,"numbins = %i;\n",numbins);
	fprintf(fptr,"s = %lf;\n",s); 
	fprintf(fptr,"alpha = %lf;\n",alpha);
	fprintf(fptr,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptr,"max2lines = %i;\n",max2lines);

	/* main loop(s): */
	
	for(r=0;r<=toplevel;r++) {  /* new loop here wrt WriteEstimatedPDFsofFs() */
		
		for(i=0;i<5;i++)  /* moved this here wrt WriteEstimatedPDFsofFs() */
			for(j=0;j<numbins;j++)
				relativefrequencies[i][j] = 0.0;
		
		for(x=0;x<numpedigrees;x++) {
			InitializeKandM2(r,numksthislevel,s,kvals,M2vals);
			/* 2-line part of the ancestry: */
			for(i=r;i>=1;i--) {
				for(j=0;j<numksthislevel[i];j++) {
					SetM2k(alpha,kvals[i][j],M2k);
					if(i == r) 
						Multiply4by4(M2vals[i][j],M2k,P2);  /* at the top, use P2 as the cap */
					else {
						Average4by4(M2cap,M2vals[i+1][2*j],M2vals[i+1][2*j+1]);  /* average of two incoming matrices */
						/* note indexing of j>=0 in previous line is different than in Mathematica where j>=1 */
						Multiply4by4(M2vals[i][j],M2k,M2cap);  /* for the rest, use the average matrix as the cap */
					}
				}
			}
			/* separately do the last case "i=0" (or if r==0) for the 4-line part of the ancestry: */
			SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
			if(r==0)
				SetR(R,P2,P2);  /* use annealed 2-line matrix for resolution of 4-line outcomes into five IBD states */
			else
				SetR(R,M2vals[1][0],M2vals[1][1]);  /* use final 2-line matrices to resolve 4-line outcomes */
			for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
				Fvect[i] = 0.0;
				for(j=0;j<14;j++) 
					Fvect[i] += M4k1[j]*R[j][i];
				for(j=0;j<numbins;j++)
					if(Fvect[i]<uppercuts[j]) {
						relativefrequencies[i][j] += 1.0;
						j = numbins;
					}
			}
		}
		
		for(i=0;i<5;i++) {
			fprintf(fptr,"relfreqseries[[%i,%i]] = ",r+1,i+1);
			fputc('{',fptr);
			for(j=0;j<numbins;j++)
				if(j==numbins-1)
					fprintf(fptr,"{%lf,%lf}",midpoints[j],relativefrequencies[i][j]/expected);
				else
					fprintf(fptr,"{%lf,%lf},",midpoints[j],relativefrequencies[i][j]/expected);
			fputc('}',fptr);
			fputc(';',fptr);
			fputc('\n',fptr);
		}
		fflush(fptr);
		
	}

	/* this block frees the stuff you allocated */
	for(i=0;i<=toplevel;i++) {
		free( (void *)M2vals[i] );
		free( (void *)kvals[i] );
	}
	free( (void *)M2vals ); 
	free( (void *)kvals ); 
	free( (void *)numksthislevel ); 
	/* new stuff beyond what's in WriteNumpedigreesFs() */
	for(i=0;i<5;i++)
		free( (void *)relativefrequencies[i] ); 
	free( (void *)relativefrequencies );
	free( (void *)midpoints );
	free( (void *)uppercuts );
}

/* MAIN */

int main(int argc,char *argv[]) 
{
	int x,y,z;  /* indices for for loops as needed */
	time_t start,finish;  /* like it sounds, but also for seeding the random number generator */
	FILE *fptr; /* legacy, in case you need, for an outfile here in main */

	/* input parameters */
	int numpedigrees;  /* number of pedigrees to generate */
	int max2lines;     /* assumed number of 2-line branches at top of tree */
	double s;          /* probability an individual is produced by self-fertilization */
	double alphaA;     /* probability of double reduction at locus A */
	double alphaB;     /* probability of double reduction at locus B */
	double pa;         /* population frequency of focal allele a at locus A */
	double pb;         /* population frequency of focal allele b at locus B */
	char *outfilename; /* so you can concatenate extensions for multiple outfiles */
	
	time(&start); 
	srand48( (long int)start ); 
	/* srand48( 14 ); */  /* or set your own */

	if(argc != 9) {
		fprintf(stderr,"%s","usage:  ./a.out numpedigrees max2lines s alphaA alphaB pa pb outfilename\n");
		return 0;
	}
	numpedigrees = atoi(argv[1]);
	max2lines = atoi(argv[2]); 
	s = atof(argv[3]); 
	alphaA = atof(argv[4]); 
	alphaB = atof(argv[5]); 
	pa = atof(argv[6]); 
	pb = atof(argv[7]); 
	outfilename = argv[8];
	
	/* fptr = fopen(outfilename,"w"); */
	
	/* some basic checks on input */
	if(s < 0 || s > 1) MyError("s needs to be in [0,1]");
	if(alphaA < 0 || alphaA > 1) MyError("alphaA needs to be in [0,1] (and really max should be 1/6)");
	if(alphaB < 0 || alphaB > 1) MyError("alphaB needs to be in [0,1] (and really max should be 1/6)");
	if(pa < 0 || pa > 1) MyError("pa needs to be in [0,1]");
	if(pb < 0 || pb > 1) MyError("pb needs to be in [0,1]");
	if(s == 1) MyError("s=1 not allowed (since this code assumes independent Kingman for deep ancestries of unlinked loci)");
	
	/* compute and write-to-file the frequencies of two-locus IBD patterns  */
	/* also the expectations for each locus, for a series of values of s from 0 to 1 -- input s, ps, pb not used */
	/* Fig S10, Fig S11 command line: ./Fa.out 1000000 8 0.5 0.166667 0.166667 0.01 0.01 resF2locusaA0167aB0167mean */
	/* Fig S14, Fig S15 command line: ./Fa.out 1000000 8 0.5 0.0 0.166667 0.01 0.01 resF2locusaA0aB0167mean */
	/* Fig S18, Fig S19 command line: ./Fa.out 1000000 8 0.5 0.0 0.0 0.01 0.01 resF2locusaA0aB0mean */
	/* each of the above take 7.5 minutes to run */
	/* WriteMeanFFsSeriesAB(numpedigrees,max2lines,alphaA,alphaB,outfilename); */
	
	/* compute and write-to-file the two-locus genotype or dosage frequencies  */
	/* also each of their expectations, for a series of values of s from 0 to 1 */
	/* Fig S12, Fig S13 command line: ./Da.out 1000000 8 0.5 0.166667 0.166667 0.01 0.01 resF2locusaA0167aB0167pa001pb001mean */
	/* Fig S16, Fig S17 command line: ./Da.out 1000000 8 0.5 0.0 0.166667 0.01 0.01 resF2locusaA0aB0167pa001pb001mean */
	/* Fig S20, Fig S21 command line: ./Da.out 1000000 8 0.5 0.0 0.0 0.01 0.01 resF2locusaA0aB0pa001pb001mean */
	/* each of the above take 7.5 minutes to run */
	WriteMeanDDsSeriesAB(numpedigrees,max2lines,alphaA,alphaB,pa,pb,outfilename);
	
	/* COUPLE LEGACY CALLS YOU WOULD NEED TO UPDATE */
	
	/* calculate covariances of F[5]s among numpedigrees and write them to file; also writes input params to file */
	/* WriteCovFs(numpedigrees,max2lines,s,alpha,fptr); */
	
	/* same as above covariances of F[5]s among numpedigrees but now for a series of s from 0 to 1 */
	/* WriteCovFsSeries(numpedigrees,max2lines,alpha,fptr); */
	
	/* COMMENTED STUFF BELOW IS JUST IN CASE, BUT NOTE USES OLD COMMAND-LINE STRUCTURE */
	
	/* calculate numpedigrees conditional SFSs and write them to file; also writes input params to file */
	/* WriteCondSFSs(samplesize,numpedigrees,numloci,max2lines,s,alpha,fptr); */
	/* calculate marginal SFS and write to file; fyi (re)writes input params to file */
	/* WriteMargSFSs(samplesize,numloci,s,alpha,fptr); */
	
	/* option, calculate numpedigrees conditional F[5]s and print to file */
	/* note this also (re)writes s, alpha, numpedigrees and max2lines to file */
	/* WriteNumpedigreesFs(numpedigrees,max2lines,s,alpha,fptr); */
	
	/* compute numpedigrees conditional F[5]s and write scaled histograms to file */
	/* note, for one cutoff r, also (re)writes s, alpha, numpedigrees and max2lines to file */
	/* WriteEstimatedPDFsofFs(100,numpedigrees,max2lines,s,alpha,fptr);  */
	
	/* code for Figures S3 through S8 */
	/* compute numpedigrees conditional F[5]s and write scaled histograms to file */
	/* like previous but now for r=0,1,2,3,4,5,6 */
	/* also (re)writes s, alpha, numpedigrees and max2lines to file */
	/* Fig S3 command line: ./a.out 1 10000000 1 64 0.1 0.0 resultPDFs01a00 */
	/* Fig S4 command line: ./a.out 1 10000000 1 64 0.1 0.1667 resultPDFs01a01667 */
	/* Fig S5 or S9A command line: ./a.out 1 10000000 1 64 0.5 0.0 resultPDFs05a00 */
	/* Fig S6 command line: ./a.out 1 10000000 1 64 0.5 0.1667 resultPDFs05a01667 */
	/* Fig S7 command line: ./a.out 1 10000000 1 64 0.9 0.0 resultPDFs09a00 */
	/* Fig S8 command line: ./a.out 1 10000000 1 64 0.9 0.1667 resultPDFs09a01667 */
	/* each of the above take about 7 minutes, the next take 37 minutes */ 
	/* also note that for all of these you have to manually change numbins below, e.g. 100, 500, 1000 */
	/* alt 1 Fig 9B command line: ./a.out 1 50000000 1 64 0.5 0.0 resultPDFs05a00finer500 */
	/* alt 2 Fig 9B command line: ./a.out 1 50000000 1 64 0.5 0.0 resultPDFs05a00finer1000a */ /* (b,c,d,etc) */
	/* first argument below is the number of bins for Fk and 100 looks like plenty for these PDFs */
	/* WriteEstimatedPDFsofFsSeries(500,numpedigrees,max2lines,s,alpha,fptr); */
					
	time(&finish); 
	WriteTime(start,finish,stdout); 

	fclose(fptr); 
	
	return 0;
}
