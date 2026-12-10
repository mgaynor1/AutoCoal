// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
#include "sharedTetraploid.h"
#include <chrono>


/* Trees Start here */
/* Tree structure */
struct Tree{
  arma::vec id;        // 0 to numlineages
  arma::vec numtips;   // number of tips subtended
  arma::vec time;      // coalescent time
  arma::vec anc;      // ancestor index (-1 = root)
  int root = -1;
};


/* Compute Conditional F */
arma::vec ComputeCondFvect(int max2lines,
                           double s,
                           double alpha){

  double d = static_cast<double>(max2lines);
  double r = std::log2(d);
  int toplevel = static_cast<int>(r);

  arma::vec  numksthislevel(toplevel+1);
  for(int i=0;i<=toplevel;i++){
    numksthislevel(i) = (int)pow(2.0,(double)i);
  }
  Rcpp::List kvals = makekvalues(s, toplevel, numksthislevel);
  arma::mat P2 = setP2(s, alpha);

  arma::mat M2k(4,4);
  arma::mat M2cap(4,4);
  arma::vec M4k1(14);
  arma::mat M4cap(14,5);
  arma::vec Fvect(5);
  using Mat4 = arma::mat;                 // 4 × 4
  std::vector<std::vector<Mat4>> M2vals; // M2vals[i][j] is a 4×4 matrix
  // Outer vector – one entry per level 0 … toplevel
  M2vals.resize(toplevel + 1);

  // The inner vector size depends on the level:
  for (int i = 0; i <= toplevel; ++i) {
    int n_j = static_cast<int>(numksthislevel(i));  // same as numksthislevel(i)
    M2vals[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
  }


  /* 2-line part of the ancestry: */
  for(int i = toplevel; i >= 1; i--){
    arma::vec k = Rcpp::as<arma::vec>(kvals[i]);   // <-- get the i‑th vector from the List
    for(int j = 0; j<numksthislevel[i];j++){
     M2k = SetM2k(alpha, k(j));
      if(i == toplevel){
        M2vals[i][j] = Multiply4by4(M2k, P2);
      }else{
        M2cap = Average4by4(M2vals[i+1][2*j],
                            M2vals[i+1][2*j+1]);
        M2vals[i][j] = Multiply4by4(M2k, M2cap);
      }
     }
  }
  /* separately do the last case "i=0" for the 4-line part of the ancestry: */
  arma::vec k = kvals[0];
  M4k1 = SetM4k1(alpha, k(0));
  M4cap = SetM4cap(M2vals[1][0], M2vals[1][1]);
  for(int i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
  Fvect(i) = 0.0;
    for(int j=0;j<14;j++) {
      Fvect(i) += M4k1(j)*M4cap(j,i);
  }
  }
  return(Fvect);
}

// @title  ComputeMargFvect
// @description Computes the marginal F[5], i.e. values implicitly averaged over the pedigree
// @param s Probability an individual is produced by self-fertilization
// @param alpha Probability of double reduction, or alpha.
// @param aveF One marginal F vector to be used for each individual on every pedigree.
arma::vec ComputeMargFvect(double s,
                           double alpha){


  double term1 = (6.0 - (s*(1.0-alpha)*(1.0-alpha)));
  double term2 = (4.0 - (3.0*s) + (2.0*alpha));
  double term3 = (2.0 - s + (s*alpha));


  arma::vec Fvect(5);
  Fvect[0] = (96.0*(1.0-s)*(1.0-s)*(1.0-s)*(1.0-alpha)*(1.0-alpha))/(term1*term2*term2);
  Fvect[1] = (s*(2.0-alpha-alpha*alpha)/term3 + 3.0*alpha + 3.0*(1.0-alpha)*(s+2.0*alpha)/term2)*(16.0*(1.0-s)*(1.0-s)*(1.0-alpha)/(term1*term2));
  Fvect[2] = ((s-s*alpha+2.0*alpha)*(2.0-alpha-alpha*alpha)/term3 + 3.0*alpha*(1.0-alpha))*(8.0*s*(1.0-s)/(term1*term2));
  Fvect[3] = ((3.0*alpha*alpha + 3.0*(1.0-alpha)*(1.0-alpha)*(s+2.0*alpha)*(s+2.0*alpha)/(term2*term2)) + (2.0*s*(s-s*alpha+2.0*alpha)*(2.0-alpha-alpha*alpha)/(term2*term3)) + ((12.0*alpha*alpha*(1.0-alpha)+s*(2.0+2.0*alpha+5.0*alpha*alpha))/term2))*(2.0*(1.0-s)/term1);
  Fvect[4] = 1.0 - Fvect[0] - Fvect[1] - Fvect[2] - Fvect[3];

  return(Fvect);
}

/* Third Block */
/* PickIBDpattern */
int PickIBDpattern(arma::vec Fvectin){
  int ibdpattern;
  double uni = drand48();
  double sum = 0.0;

  for(int x=0;x<5;x++) {
    sum += Fvectin(x);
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
  arma::vec sizes;   /* associated sizes of IBD groups, for 0 to numblocks-1, zero otherwise */
};

/* AssignIBDtips  */
ibdtipset AssignIBDtips(int pattern){
  ibdtipset thisind;
  thisind.sizes = arma::vec(4, arma::fill::zeros);
      if(pattern==0){
          thisind.numblocks = 4;
          thisind.sizes(0) = 1;
          thisind.sizes(1) = 1;
          thisind.sizes(2) = 1;
          thisind.sizes(3) = 1;
      }else if(pattern == 1){
          thisind.numblocks = 3;
          thisind.sizes(0) = 2;
          thisind.sizes(1) = 1;
          thisind.sizes(2) = 1;
          thisind.sizes(3) = 0;
      } else if(pattern == 2){
          thisind.numblocks  = 2;
          thisind.sizes(0) = 3;
          thisind.sizes(1) = 1;
          thisind.sizes(2) = 0;
          thisind.sizes(3) = 0;
      } else if(pattern == 3){
          thisind.numblocks  = 2;
          thisind.sizes(0) = 2;
          thisind.sizes(1) = 2;
          thisind.sizes(2) = 0;
          thisind.sizes(3) = 0;
      } else if(pattern == 4){
          thisind.numblocks  = 1;
          thisind.sizes(0) = 4;
          thisind.sizes(1) = 0;
          thisind.sizes(2) = 0;
          thisind.sizes(3) = 0;
      }
      return(thisind);
}




// @title  WriteCondSFS
Rcpp::List WriteCondSFSs(int samplesize, int numpedigrees,
                   int numloci,
                   int max2lines,
                   double s,
                   double alpha){

  const int numseqs = 4*samplesize;   /* will be 4*samplesize, the total number of tips of the implicit larger coalescent tree */
  Rcpp::List out(numpedigrees);
 // auto sitefreqprops = makeVectors(numpedigrees, numseqs);

  /* Loop through each PEDIGREE */
  for(int x=0;x<numpedigrees;x++) {
    /* SETUP */
    double sumTtot = 0.0;  /* for normalizing the SFS */
    arma::vec sitefreqprops(numseqs, arma::fill::zeros);

    arma::mat Fvects(samplesize, 5);
    /* conditional F vector for each individual: */

    for(int z=0;z<samplesize;z++){
      Fvects.row(z) =  arma::trans(ComputeCondFvect(max2lines,s,alpha));
     }

    /* FOR EACH LOCI */

    for(int y=0;y<numloci;y++) {
        int numlineages = 0;
        int thisibdcase;

        std::vector<ibdtipset> ibdoutcomes(samplesize);
        /* FOR EACH SAMPLE PICK IBD*/
        for(int z=0; z<samplesize;z++) {
          thisibdcase = PickIBDpattern(arma::trans(Fvects.row(z)));
          ibdoutcomes[z] =  AssignIBDtips(thisibdcase);
          numlineages += ibdoutcomes[z].numblocks;
        }

        Tree tree =   InitializeTreeIdx(numlineages);

        /* next lines/loop assigns the coalescent tree tip states, each individual-locus IBD blocks */
        int lineagecounter = 0; /* just a dummy variable for indexing */
        for(int z=0;z<samplesize;z++) {
          for(int i=0;i<ibdoutcomes[z].numblocks;i++) {
            tree.numtips[lineagecounter] = ibdoutcomes[z].sizes[i];
            lineagecounter += 1;
          }
        }


          /* next lines generate the coalescent tree and puts the lengths of branched in SFS bins */
        tree = MakeKingmanTree(numlineages, tree);
        double Ttot = TotalTreeLength(numseqs, tree);
        sumTtot += Ttot;

        arma::vec sitefreqlengths = CountSiteFreqLengths(numseqs, tree);

        for(int z=1;z<numseqs;++z) {
          sitefreqprops(z) += sitefreqlengths(z);
        }
    }

    for(int z=1;z<numseqs;++z) {
      if(sumTtot > 0.0 ){
      sitefreqprops(z) /= sumTtot; /* normalize SFS */
     }
    }
    sitefreqprops.shed_row(0);
    sitefreqprops = trimTrailingZeros(sitefreqprops);
    out[x] = sitefreqprops;
  }

  return(out);
}


arma::vec WriteMargSFSs(int samplesize,
                        int numloci,
                        double s,
                        double alpha){
  const int numseqs = 4*samplesize;   /* will be 4*samplesize, the total number of tips of the implicit larger coalescent tree */

  arma::vec aveF = ComputeMargFvect(s, alpha);
  arma::vec sitefreqprops(numseqs, arma::fill::zeros);
  double sumTtot = 0.0;

  for (int y = 0; y < numloci; ++y) {

    int numlineages = 0;
    std::vector<ibdtipset> ibdoutcomes(samplesize);

    // Sample IBD pattern for each individual
    for (int z = 0; z < samplesize; ++z) {
      int pattern = PickIBDpattern(aveF);
      ibdoutcomes[z] = AssignIBDtips(pattern);
      numlineages += ibdoutcomes[z].numblocks;
    }

    // Build tree
    Tree tree = InitializeTreeIdx(numlineages);

    int lineagecounter = 0;
    for (int z = 0; z < samplesize; ++z) {
      for (int i = 0; i < ibdoutcomes[z].numblocks; ++i) {
        tree.numtips(lineagecounter) = ibdoutcomes[z].sizes(i);
        lineagecounter += 1;
      }
    }

    tree = MakeKingmanTree(numlineages, tree);

    double Ttot = TotalTreeLength(numseqs, tree);
    sumTtot += Ttot;

    arma::vec sitefreqlengths = CountSiteFreqLengths(numseqs, tree);

  for (int z = 1; z < numseqs; ++z){
    sitefreqprops(z) += sitefreqlengths(z);
    }
  }
  if (sumTtot > 0.0){
    sitefreqprops /= sumTtot;
  }
  sitefreqprops.shed_row(0);
  sitefreqprops = trimTrailingZeros(sitefreqprops);
  return  sitefreqprops;
}



//' @title Tetraploid Site Frequency Spectrum
//' @description Simulate backwards-in-time conditional and marginal site frequency spectrums (SFS) for a
//' population of tetraploids with tetrasomic inheritance, mixed mating (outcrossing and selfing), and double reduction.
//' Generations are non-overlapping and partial-selfing follows a Wright-Fisher model. Here we include both recent ancestries conditional of the population pedigree (2-line process)
//' and deep ancestry (4-line process). Mutation and selection are not included in this model.
//' The calculated site frequency spectrum is the sum of the branch length (i.e.,
//' time since the ancestor node) with a number of descendants. Here, the conditional
//' SFS is conditional on the population pedigree and marginal SFS is across all pedigrees.
//' @param samplesize Sample size (n), or the number of autotetraploid individual to sample from the population (N).
//' Here we assume N, or population size, has gone to inifinity.
//' @param numpedigrees Number of pedigrees to generate.
//' @param numloci Number of gene genealogies to generate given each pedigree. Each individual has four alleles at each locus.
//' @param max2line Assumed number of 2-line branches at top of tree. In our manuscript, this value is equal to 2^r.
//' @param s Probability an individual is produced by self-fertilization. Value may range from 0 to 1, however it cannot be equal to one.
//' @param alpha Probability of double reduction.  Value may range from 0 to 1.
//' @examples
//' out <- tetraploid_sfs(samplesize = 10,
//'                       numpedigrees = 1,
//'                       numloci = 100,
//'                       max2lines = 4,
//'                       s = 0.5,
//'                       alpha = 0.01)
//' @returns List of values, including: samplesize, numpedigrees, numloci, max2lines, s, alpha, SFSs (Conditional SFS for each pedigree), and margSFS (the marginal SFS).
// [[Rcpp::export]]
Rcpp::List tetraploid_sfs(int samplesize,
                     int numpedigrees,
                     int numloci,
                     int max2lines,
                     double s,
                     double alpha){
  auto start = std::chrono::steady_clock::now();
  Rcpp::Rcout  << "Starting now." << "\n";

  /* calculate numpedigrees conditional SFSs and write them to file; also writes input params to file */
  Rcpp::List  SFSsout = WriteCondSFSs(samplesize,numpedigrees,numloci,max2lines,s,alpha);

  /* calculate marginal SFS and write to file; fyi (re)writes input params to file */
  arma::vec margSFS = WriteMargSFSs(samplesize,numloci,s,alpha);

  auto elapsed = std::chrono::steady_clock::now() - start;
  Rcpp::Rcout << "Elapsed (seconds): "
              << std::chrono::duration_cast<std::chrono::seconds>(elapsed).count()
              << " s\n";
  return Rcpp::List::create(Rcpp::Named("samplesize") = samplesize,
             Rcpp::Named("numpedigrees") = numpedigrees,
             Rcpp::Named("numloci") = numloci,
             Rcpp::Named("max2lines") = max2lines,
             Rcpp::Named("selfing") = s,
             Rcpp::Named("alpha") = alpha,
             Rcpp::Named("SFSs") = SFSsout,
             Rcpp::Named("margSFS") = margSFS);
}






