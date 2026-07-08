
/*  tetraploidsfs.c - site-frequency spectrum for a sample of tetraploid individuals  */
/*  conditional on the population pedigree, approximated as in your notes 8/15-22/25  */
/*  with background before that in same notebook "Autopolyploid Population Genetics"  */

/*  The ancient part of the ancestry, when all remaining lineages in different are   */
/*  in different individuals, is modeled with a standard Kingman coalescent process  */

/*  current usage: ./a.out samplesize numpedigrees numloci max2lines s alpha outfilename  */ 

/*  previous notes to self:  */
/*  the SFS part of this is based on JereAndMatthhias/Simulations/sfscoalmm.c   */
/*  which started as a copy of the program SingleSiteCoalMut/tipstatescoal2.c;  */
/*  the usage of node->numtips is different, though, here just for the tips;    */
/*  you switched to drand48() and srand48() from random() and srandom() at the  */
/*  time of SurvivalGame/survivalgame2.c due to a sequential correlation issue. */
/*  all of these eventually trace back to PlainCoal/coalesce.c, etc., developed */
/*  using the routine make_tree() in Hudson (1990, Quarterly Rev. of Biology).  */

#include <stdio.h>
#include <stdlib.h>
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

/*  BEGIN FIRST BLOCK -- RANDOM NUMBER GENERATION  */

/* next three lines for pseudo-random numbers */

void srand48(long int seedval);
double drand48(void);  /* uniform [0,1) */
long int lrand48(void);  /* uniform [0,2^31) */

/*	geometricdev deviates K ~ p(1-p)^k with mean (1-p)/p.	*/

int geometricdev(double p) 
{ 
	int k;
	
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

/*  END FIRST BLOCK -- RANDOM NUMBER GENERATION  */

/*  BEGIN SECOND BLOCK -- COALESCENT TREES AND THEIR SFS  */

/* structure for nodes in the tree or gene genealogy */ 
/* hybrid of previous versions, in which some information about the (labeled) tree */
/* using anc but also adding a counter numtips for easy computation of expected SFS */

struct node {
	int id;        /* nodes 0 to numseqs-1 are tips, numseqs and larger are internal/coal nodes */ 
	int numtips;   /* number tips subtended by this node, or really by the branch above this node */
	double time;   /* time of node, from present back into past */
	struct node *anc;  /* the ancestral/parental node of this node in the tree */
}; 

/* InitializeTree */
/* note, there is some flexibility in use of arrays of pointers to structures,   */
/* i.e. that (tree + x)->id = x and tree[x].id = x are the effectively the same. */
/* below in MakeTree() and MakeKingmanTree() you reserve the latter for "list".  */

void InitializeTree(int numlineages,struct node *tree)
{
	int x;

	for(x=0;x<(2*numlineages);x++) {
		(tree+x)->id = x;
		if(x < numlineages)
			(tree+x)->numtips = -1;  /* will get some value 0 to 4 later */
		else
			(tree+x)->numtips = 0;
		(tree+x)->time = 0.0;
		(tree+x)->anc = NULL;
	}
}

/*  MakeKingmanTree - Kingman-only version of above, ultimately based on make_tree() in Hudson (1990)  */
/*  really just for reference here since it's not being used; also note it is kind of a hybrid on the  */
/*  way to MakeTree above, e.g. with Kingman you don't need a while loop and the root is always equal  */
/*  to 2*numseqs-2 the way you reckon things.  */

void MakeKingmanTree(int numlineages,int *rootp,struct node *tree)
{
	int x,pick,cnode;
	double t,xf;
	struct node **list;
	
	list = (struct node **)malloc( (size_t)numlineages*sizeof(struct node *) );
	if(list == NULL) MyError("problem with list memory allocation");
	for(x=0;x<numlineages;x++)    /* initialize list of nodes/lineages available to coalesce */
		list[x] = tree+x;     /* which at first are the samples, or tips of tree */
		
	t = 0.0;          /* current time, incremented below, starts as zero, or the present time */
	x = numlineages;      /* number of ancestral lineages remaining to coalesce */
	cnode = numlineages;  /* index of current ancestral/parent/coalescent node */ 
	while(x > 1) {    /* keep going until the MRCA is reached  */
		t += exponentialdev()*2.0/(double)(x*(x-1));   /* increment the time with expo(x choose 2) */
		(tree+cnode)->time = t;                        /* make the time of this cnode equal to the current time */
		pick = lrand48() % x;                          /* choose the first node to coalesce */
		list[pick]->anc = tree+cnode;                  /* chosen node has cnode as its ancestor */
		(tree+cnode)->numtips += list[pick]->numtips;  /* cnode gets chosen node's tip count */
		list[pick] = list[x-1];                        /* put last active list element in the picked slot so you can: */
		x -= 1;  /* decrement number of active lineages so you can pick the second one to coalesce */
		pick = lrand48() % x;                          /* choose the second node to coalesce */
		list[pick]->anc = tree+cnode;                  /* chosen node has cnode as its ancestor */
		(tree+cnode)->numtips += list[pick]->numtips;  /* cnode gets chosen node's tip count */
		list[pick] = tree+cnode;                       /* put ancestral cnode in active list, in place of second pick */
		if(x > 1)  /* you will need another ancestral/parent/coalescent node */
			cnode += 1;  /* set it to the next free node in tree */  
	}
	*rootp = cnode;  /* record final cnode as the root */
	
	free( (void *)list );
}

/* CountSiteFreqLengths - use the anc and time information to compute expected SFS in units of time */

void CountSiteFreqLengths(int numseqs,int root,double *sitefreqlengths,struct node *tree)
{
	int x,tipcount;

	for(x=1;x<numseqs;x++)
		sitefreqlengths[x] = 0.0;   /* note index running from 1 to n-1 */
	for(x=0;x<root;x++) {  /* for each node except the root */
		sitefreqlengths[(tree+x)->numtips] += (tree+x)->anc->time - (tree+x)->time;
	}
}

/* TotalTreeLength - use the anc and time information to compute length of gene genealogy/tree */

double TotalTreeLength(int root,struct node *tree)
{
	int x;
	double Ttot;

	Ttot = 0.0; 
	for(x=0;x<root;x++) {  /* for each node except the root */
		Ttot += (tree+x)->anc->time - (tree+x)->time;
	}
	return Ttot;
}

/* WriteTreeInfo - print whatever you want to stare at; NOT CURRENTLY USED */

void WriteTreeInfo(int numlineages,int root,struct node *tree,FILE *fptr)
{
	int x;

	/* for Kingman root = 2*numlineages-2, otherwise something smaller */

	fputc('\n',fptr);
	fprintf(fptr,"     id   numtips  time   anc\n");
	for(x=0;x<=2*numlineages-2;x++) {
		fprintf(fptr,"%7d",(tree + x)->id);
		fprintf(fptr,"%7d",(tree + x)->numtips);
		fprintf(fptr,"%14lf",(tree + x)->time);
		if( (tree + x)->id < root )
			fprintf(fptr,"%7d",(tree + x)->anc->id);
		fputc('\n',fptr);
		fflush(fptr);
	}
	fputc('\n',fptr);
	fflush(fptr);
}

/*  END SECOND BLOCK -- COALESCENT TREES AND THEIR SFS  */

/*  BEGIN THIRD BLOCK -- CONDITIONAL F VECTOR FOR AN INDIVIDUAL */

typedef double fourbyfourmatrix[4][4];  /* makes allocating the tree of M2vals easier */

/* InitializeKandM2 -- collected here just to make ComputeFvect a bit easier to read */

void InitializeKandM2(int toplevel,int *numksthislevel,double s,int **kvals,fourbyfourmatrix **M2vals)
{
	int i,j,x,y;

	for(i=toplevel;i>=0;i--) 
		for(j=0;j<numksthislevel[i];j++) {
			kvals[i][j] = geometricdev(1.0-s);  /* numbers of selfing generations in ancestry */
			/* p=1-s in geometric since you're waiting to see the first outcrossing event. */
			/* next just as a placeholder set all M2vals to 4x4 identity matrices: */
			for(x=0;x<4;x++)
				for(y=0;y<4;y++)
					if(x==y)
						M2vals[i][j][x][y] = 1.0; 
					else 
						M2vals[i][j][x][y] = 0.0;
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

/* SetM4cap -- mapping from the 14 end states of the 4-line process to the five IBD probs */
/*  H[0][3] = 1 - H[0][3] is the "f1" for the left incoming 2-line (function of all its kvals)  */
/*  H[1][3] = 1 - H[1][3] is the "f2" for the left incoming 2-line (function of all its kvals)  */
/*  J[0][3] = 1 - J[0][3] is the "f1" for the right incoming 2-line (function of all its kvals)  */
/*  J[1][3] = 1 - J[1][3] is the "f2" for the right incoming 2-line (function of all its kvals)  */

void SetM4cap(double M4cap[14][5],double H[4][4],double J[4][4])
{
	int i,j;
	double fixedM4cap[14][5] = {{H[0][2]*J[0][2],H[0][3]*J[0][2]+H[0][2]*J[0][3],0.0,H[0][3]*J[0][3],0.0},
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
			M4cap[i][j] = fixedM4cap[i][j];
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
	double M2k[4][4];  	/* dummy for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* dummy for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double M4cap[14][5];  /* here not just the average of the two incoming 2-lines */
	
	toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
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
	/* separately do the last case "i=0" for the 4-line part of the ancestry: */
	SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
	SetM4cap(M4cap,M2vals[1][0],M2vals[1][1]);  /* not a simple average like the 2-line case but a mapping from 14 to 5 IBD states */
	for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
		Fvect[i] = 0.0;
		for(j=0;j<14;j++) 
			Fvect[i] += M4k1[j]*M4cap[j][i];
	}
	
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

/* WriteNumpedigreesFs -- modified version of ComputeCondFvect to print numpedigrees conditional F[5]s */

void WriteNumpedigreesFs(int numpedigrees,int max2lines,double s,double alpha,FILE *fptr)
{
	int x,i,j;
	int toplevel;  /* level at which there are max2lines */
	int *numksthislevel;  /* = 2^i for level i in {0,1,...,toplevel} */
	int **kvals;  /* numbers of selfing generations in the individual's ancestry up to toplevel */
	fourbyfourmatrix **M2vals;  /* one for each of the 2-line branches in the individual's ancestry */
	/* note there is an extra one of these (M2vals[0][0], not used) so the indexing matches kvals */
	double f1,f2;  /* the two kinds of pairwise identity coefficients, currently (6) and (7) in write-up */ 
	double M2k[4][4];  	/* dummy for stem matrix at each Y in the 2-line part of the ancestry */
	double M2cap[4][4]; /* dummy for average of the two incoming matrices at each Y in 2-line ancestry */
	double M4k1[14];  /* first row of M4k, all you need given initial state 1, i.e. 4 in one individual */
	double M4cap[14][5];  /* here not just the average of the two incoming 2-lines */
	double Fvect[5];  /* compared to ComputeFvect, now this is local */ 
	
	toplevel = (int)log2( (double)max2lines );
	
	/* this block allocates stuff you'll need; note, numksthislevel are also set here */
	numksthislevel = (int *)malloc( (size_t)(toplevel+1)*sizeof(int) );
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

	/* write key params to file: */
	fprintf(fptr,"ess = %lf;\n",s); /* in your Mathematica notebooks you have ess for s */
	fprintf(fptr,"alpha = %lf;\n",alpha);
	fprintf(fptr,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptr,"max2lines = %i;\n",numpedigrees);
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
		/* separately do the last case "i=0" for the 4-line part of the ancestry: */
		SetM4k1(alpha,kvals[0][0],M4k1);  /* probs of ending the 4-line process in each of 14 states (of the two incoming 2-lines) */
		SetM4cap(M4cap,M2vals[1][0],M2vals[1][1]);  /* not a simple average like the 2-line case but a mapping from 14 to 5 IBD states */
		for(i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
			Fvect[i] = 0.0;
			for(j=0;j<14;j++) 
				Fvect[i] += M4k1[j]*M4cap[j][i];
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

/*  END THIRD BLOCK -- CONDITIONAL F VECTOR FOR AN INDIVIDUAL */

/*  FINALLY THE MAIN GOAL - numpedigrees SFSs averaged over numloci on each pedigree. */
/*  Draws on both SECOND BLOCK and THIRD BLOCK.  */

int PickIBDpattern(double condF[5])
{
	int x,ibdpattern;
	double uni,sum;
	
	uni = drand48();
	sum = 0.0;
	for(x=0;x<5;x++) {
		sum += condF[x];
		if(uni<sum) {
			ibdpattern = x;
			x = 5;
		}
	}	
	return ibdpattern;
}

/* for each individual, values determined by the IBD pattern */

struct ibdtipset {
	int numblocks;  /* from 5 down to 1 for IBD patterns 0 through 4 */
	int sizes[5];   /* associated sizes of IBD groups, for 0 to numblocks-1, zero otherwise */
};

/* AssignIBDtips -- for use in WriteCondSFSs; note the zeros are superfluous, never referred to */

void AssignIBDtips(int pattern,struct ibdtipset *thisind)
{
	switch (pattern) {
		case 0: 
			thisind->numblocks = 4;
			thisind->sizes[0] = 1; 
			thisind->sizes[1] = 1; 
			thisind->sizes[2] = 1; 
			thisind->sizes[3] = 1; 
			break;
		case 1: 
			thisind->numblocks = 3;
			thisind->sizes[0] = 2; 
			thisind->sizes[1] = 1; 
			thisind->sizes[2] = 1; 
			thisind->sizes[3] = 0; 
			break;
		case 2: 
			thisind->numblocks = 2;
			thisind->sizes[0] = 3; 
			thisind->sizes[1] = 1; 
			thisind->sizes[2] = 0; 
			thisind->sizes[3] = 0; 
			break;
		case 3: 
			thisind->numblocks = 2;
			thisind->sizes[0] = 2; 
			thisind->sizes[1] = 2; 
			thisind->sizes[2] = 0; 
			thisind->sizes[3] = 0; 
			break;
		case 4: 
			thisind->numblocks = 1;
			thisind->sizes[0] = 4; 
			thisind->sizes[1] = 0; 
			thisind->sizes[2] = 0; 
			thisind->sizes[3] = 0; 
			break;
		default:
			MyError("bad IBD pattern in AssignIBDtips()");
	}
}

/* WriteCondSFSs -- writes numpedigrees SFSs conditional on each pedigree, i.e. the */
/* ancestral trees of samplesize individuals back to the cutoff level of max2lines, */
/* generated here (with the Fs written to a second file resultsF if sampleszie==1). */
/* The SFSs are the average total lengths of branches with 1<=i<=samplesize-1 tips */
/* in the sample calcuated over numloci gene genealogies simulated conditional on  */
/* the Fvect for each given pedigree. The SFS format is for input into Mathematica */
/* using Get[]. FYI, started as a copy of WriteNumpedigreesFs above. */

typedef double fivevect[5];  /* lazy but convenient for allocating samplesize Fvects */

void WriteCondSFSs(int samplesize,int numpedigrees,int numloci,int max2lines,double s,double alpha,FILE *fptr)
{
	int x,y,z,i,j;
	fivevect *Fvects;  /* will be the F[5] for each of the samplesize individuals */ 
	int numseqs;  /* will be 4*samplesize, the total number of tips of the implicit larger coalescent tree */
	int numlineages;  /* random number of ancestral lines after short-time IBD process, anywhere from samplesize to 4*samplesize */
	int root;  /* node id of the root of the tree, and since Kingman: root = 2*numlineages-2 */ 
	double *sitefreqlengths;  /* total lengths of branches with i descendants, i from 1 to numseqs-1 */
	double *sitefreqprops;    /* proportional lengths of branches with i descendants, i from 1 to numseqs-1 */
	double Ttot,sumTtot;  /* for normalizing the SFS, so it sums to one */
	struct node *tree;  /* for the coalescent tree of course, and don't forget that numlineages is a random variable */
	struct ibdtipset *ibdoutcomes;  /* for the ibd states of the samplesize individuals at a locus */
	int thisibdcase;  /* random ibd pattern given Fvect at a locus, possible values 0, 1, 2, 3, or 4 */
	int lineagecounter;  /* just for indexing, the current lineage of the tree when assigning numtips */
	
	/* allocate memory for Fs and SFS. Note: value of numseqs is also set here */
	Fvects = (fivevect *)malloc( (size_t)(samplesize)*sizeof(fivevect) );
	if( Fvects == NULL ) MyError("prob w/Fvects in WriteCondSFSs()");
	numseqs = 4*samplesize; /* 4 because it's tetraploid! */
	/* note sitefreqlengths is padded with 0 and numseqs, but you are only using 1 through numseqs-1 */ 
	sitefreqlengths = (double *)malloc( (size_t)(numseqs+1)*sizeof(double) );  
	if(sitefreqlengths == NULL) MyError("problem getting memory for sitefreqlengths in WriteCondSFSs()");
	/* ditto sitefreqprops is padded with 0 and numseqs, but you are only using 1 through numseqs-1 */
	sitefreqprops = (double *)malloc( (size_t)(numseqs+1)*sizeof(double) );   
	if(sitefreqprops == NULL) MyError("problem getting memory for sitefreqlengths in WriteCondSFSs()");

	/* write key params to file (right now for Mathematica): */
	fprintf(fptr,"samplesize = %i;\n",samplesize);
	fprintf(fptr,"numpedigrees = %i;\n",numpedigrees);
	fprintf(fptr,"numloci = %i;\n",numloci);
	fprintf(fptr,"max2lines = %i;\n",max2lines);
	fprintf(fptr,"ess = %lf;\n",s); /* in the Mathematica notebooks, ess means s */
	fprintf(fptr,"alpha = %lf;\n",alpha);

	/* main loop */
	
	/* the aim being to write numpedigrees SFSs to file, formatted for Mathematica: */
	fprintf(fptr,"SFSs = {");
	for(x=0;x<numpedigrees;x++) {

		/* conditional F vector for each individual: */
		for(z=0;z<samplesize;z++) 
			ComputeCondFvect(max2lines,s,alpha,Fvects[z]);
		
		/* coalescent tree and SFS calculation, write SFS to file: */
		sumTtot = 0.0;  /* for normalizing the SFS */ 
		for(z=0;z<=numseqs;z++)  /* note again, 0 and n are not used */
			sitefreqprops[z] = 0.0;
		for(y=0;y<numloci;y++) {
			ibdoutcomes = (struct ibdtipset *)malloc( (size_t)samplesize*sizeof(struct ibdtipset) );
			if(ibdoutcomes == NULL) MyError("problem getting memory for ibdoutcomes in WriteCondSFSs()");
			/* next lines/loop samples from Fs and sets what will be the coalescent tree tip states */
			numlineages = 0; /* also computes total random number of "dispersed" ancestral lineages */
			for(z=0;z<samplesize;z++) {
				thisibdcase = PickIBDpattern(Fvects[z]);
				AssignIBDtips(thisibdcase,&ibdoutcomes[z]);
				numlineages += ibdoutcomes[z].numblocks;
			} 
			tree = (struct node *)malloc( (size_t)2*numlineages*sizeof(struct node) );
			if(tree == NULL) MyError("problem getting memory for tree in WriteCondSFSs()");
			InitializeTree(numlineages,tree);
			/* next lines/loop assigns the coalescent tree tip states, each individual-locus IBD blocks */
			lineagecounter = 0; /* just a dummy variable for indexing */
			for(z=0;z<samplesize;z++) {
				for(i=0;i<ibdoutcomes[z].numblocks;i++) {
					(tree+lineagecounter)->numtips = ibdoutcomes[z].sizes[i];  
					lineagecounter += 1;
				}
			} 	
			if(lineagecounter!=numlineages) MyError("lineagecounter should match numlineages in WriteCondSFSs()");
			/* next lines generate the coalescent tree and puts the lengths of branched in SFS bins */
			MakeKingmanTree(numlineages,&root,tree); 
			Ttot = TotalTreeLength(root,tree);
			sumTtot += Ttot;
			CountSiteFreqLengths(numseqs,root,sitefreqlengths,tree);
			for(z=1;z<numseqs;z++) 
				sitefreqprops[z] += sitefreqlengths[z];		
			free( (void *)tree );
			free( (void *)ibdoutcomes );
		}
		for(z=0;z<=numseqs;z++) 
			sitefreqprops[z] = sitefreqprops[z]/sumTtot; /* normalize SFS */
		for(z=1;z<numseqs;z++) 
			if(z==1)
				fprintf(fptr,"{%11.9lf,",sitefreqprops[z]);
			else 
				if(z==numseqs-1)
					fprintf(fptr,"%11.9lf}",sitefreqprops[z]);
				else
					fprintf(fptr,"%11.9lf,",sitefreqprops[z]);
		if(x<numpedigrees-1) fputc(',',fptr);
		fflush(fptr); 
	}
	/* finish writing SFS matrix to file for Mathematica: */
	fprintf(fptr,"};\n");
	fflush(fptr);
	
	/* done main loop */
	
	/* free the memory you allocated */
	free( (void *)sitefreqprops );
	free( (void *)sitefreqlengths );
	free( (void *)Fvects ); 
}

void WriteMargSFSs(int samplesize,int numloci,double s,double alpha,FILE *fptr)
{
	int x,y,z,i,j;
	double aveF[5];  /* here same marginal F[5] for all samplesize individuals */ 
	int numseqs;  /* will be 4*samplesize, the total number of tips of the implicit larger coalescent tree */
	int numlineages;  /* random number of ancestral lines after short-time IBD process, anywhere from samplesize to 4*samplesize */
	int root;  /* node id of the root of the tree, and since Kingman: root = 2*numlineages-2 */ 
	double *sitefreqlengths;  /* total lengths of branches with i descendants, i from 1 to numseqs-1 */
	double *sitefreqprops;    /* proportional lengths of branches with i descendants, i from 1 to numseqs-1 */
	double Ttot,sumTtot;  /* for normalizing the SFS, so it sums to one */
	struct node *tree;  /* for the coalescent tree of course, and don't forget that numlineages is a random variable */
	struct ibdtipset *ibdoutcomes;  /* for the ibd states of the samplesize individuals at a locus */
	int thisibdcase;  /* random ibd pattern given Fvect at a locus, possible values 0, 1, 2, 3, or 4 */
	int lineagecounter;  /* just for indexing, the current lineage of the tree when assigning numtips */
	
	/* allocate memory for Fs and SFS. Note: value of numseqs is also set here */
	numseqs = 4*samplesize; /* 4 because it's tetraploid! */
	/* note sitefreqlengths is padded with 0 and numseqs, but you are only using 1 through numseqs-1 */ 
	sitefreqlengths = (double *)malloc( (size_t)(numseqs+1)*sizeof(double) );  
	if(sitefreqlengths == NULL) MyError("problem getting memory for sitefreqlengths in WriteCondSFSs()");
	/* ditto sitefreqprops is padded with 0 and numseqs, but you are only using 1 through numseqs-1 */
	sitefreqprops = (double *)malloc( (size_t)(numseqs+1)*sizeof(double) );   
	if(sitefreqprops == NULL) MyError("problem getting memory for sitefreqlengths in WriteCondSFSs()");

	/* write key params to file (right now for Mathematica): */
	fprintf(fptr,"samplesize = %i;\n",samplesize);
	fprintf(fptr,"numloci = %i;\n",numloci);
	fprintf(fptr,"ess = %lf;\n",s); /* in the Mathematica notebooks, ess means s */
	fprintf(fptr,"alpha = %lf;\n",alpha);

	/* main loop, which is now just over numloci for the one average F[5] */
	
	/* one marginal F vector to be used for each individual on every pedigree: */
	ComputeMargFvect(s,alpha,aveF);
		
	/* the aim being to write one marginal SFS to file, formatted for Mathematica: */
	sumTtot = 0.0;  /* for normalizing the SFS */ 
	for(z=0;z<=numseqs;z++)  /* note again, 0 and n are not used */
		sitefreqprops[z] = 0.0;
	for(y=0;y<numloci;y++) {
		ibdoutcomes = (struct ibdtipset *)malloc( (size_t)samplesize*sizeof(struct ibdtipset) );
		if(ibdoutcomes == NULL) MyError("problem getting memory for ibdoutcomes in WriteCondSFSs()");
		/* next lines/loop samples from Fs and sets what will be the coalescent tree tip states */
		numlineages = 0; /* also computes total random number of "dispersed" ancestral lineages */
		for(z=0;z<samplesize;z++) {
			thisibdcase = PickIBDpattern(aveF);
			AssignIBDtips(thisibdcase,&ibdoutcomes[z]);
			numlineages += ibdoutcomes[z].numblocks;
		} 
		tree = (struct node *)malloc( (size_t)2*numlineages*sizeof(struct node) );
		if(tree == NULL) MyError("problem getting memory for tree in WriteCondSFSs()");
		InitializeTree(numlineages,tree);
		/* next lines/loop assigns the coalescent tree tip states, each individual-locus IBD blocks */
		lineagecounter = 0; /* just a dummy variable for indexing */
		for(z=0;z<samplesize;z++) {
			for(i=0;i<ibdoutcomes[z].numblocks;i++) {
				(tree+lineagecounter)->numtips = ibdoutcomes[z].sizes[i];  
				lineagecounter += 1;
			}
		} 	
		if(lineagecounter!=numlineages) MyError("lineagecounter should match numlineages in WriteCondSFSs()");
		/* next lines generate the coalescent tree and puts the lengths of branched in SFS bins */
		MakeKingmanTree(numlineages,&root,tree); 
		Ttot = TotalTreeLength(root,tree);
		sumTtot += Ttot;
		CountSiteFreqLengths(numseqs,root,sitefreqlengths,tree);
		for(z=1;z<numseqs;z++) 
			sitefreqprops[z] += sitefreqlengths[z];		
		free( (void *)tree );
		free( (void *)ibdoutcomes );
	}
	for(z=0;z<=numseqs;z++) 
		sitefreqprops[z] = sitefreqprops[z]/sumTtot; /* normalize SFS */
	for(z=1;z<numseqs;z++) 
		if(z==1)
			fprintf(fptr,"margSFS = {%11.9lf,",sitefreqprops[z]);
		else 
			if(z==numseqs-1)
				fprintf(fptr,"%11.9lf};\n",sitefreqprops[z]);
			else
				fprintf(fptr,"%11.9lf,",sitefreqprops[z]);
	fflush(fptr);
	
	/* done main loop */
	
	/* free the memory you allocated */
	free( (void *)sitefreqprops );
	free( (void *)sitefreqlengths );
}

/* MAIN */

int main(int argc,char *argv[]) 
{
	int x,y,z;  /* indices for for loops as needed */
	time_t start,finish;  /* like it sounds, but also for seeding the random number generator */

	/* input parameters */
	int samplesize;   /* sample size, i.e. number of autotetraploid individuals */
	int numpedigrees; /* number of pedigrees to generate */
	int numloci;      /* number of gene genealogies to generate given each pedigree */
	int max2lines;    /* assumed number of 2-line branches at top of tree */
	double s;         /* probability an individual is produced by self-fertilization */
	double alpha;     /* probability of double reduction */
	FILE *fptr;       /* for the outfile as input, though you may wat to reset */
	
	time(&start); 
	srand48( (long int)start ); 
	/* srand48( 14 ); */  /* or set your own */

	if(argc != 8) {
		fprintf(stderr,"%s","usage:  ./a.out samplesize numpedigrees numloci max2lines s alpha outfilename\n");
		return 0;
	}
	samplesize = atoi(argv[1]);
	numpedigrees = atoi(argv[2]); 
	numloci = atoi(argv[3]);
	max2lines = atoi(argv[4]); 
	s = atof(argv[5]); 
	alpha = atof(argv[6]); 
	fptr = fopen(argv[7],"w"); 
	
	if(s==1) MyError("s=1 not allowed (and really this is not the best model for s very close to one)");
	
	/* calculate numpedigrees conditional SFSs and write them to file; also writes input params to file */
	WriteCondSFSs(samplesize,numpedigrees,numloci,max2lines,s,alpha,fptr);
	
	/* calculate marginal SFS and write to file; fyi (re)writes input params to file */
	WriteMargSFSs(samplesize,numloci,s,alpha,fptr);
	
	/* option, calculate numpedigrees conditional F[5]s and print to file */
	/* note this also (re)writes s, alpha, numpedigrees and max2lines to file */
	/* WriteNumpedigreesFs(numpedigrees,max2lines,s,alpha,fptr); */
	
	/* just used for checking newest code against Mathematica */
	/* double Fvect[5];
	ComputeMargFvect(s,alpha,Fvect);
	for(x=0;x<5;x++)
		if(x==4) 
			fprintf(stdout,"%lf\n",Fvect[x]);
		else 
			fprintf(stdout,"%lf  ",Fvect[x]); */
	
	time(&finish); 
	WriteTime(start,finish,stdout);

	fclose(fptr); 
	
	return 0;
}
