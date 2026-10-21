// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
#include "sharedTetraploid.h"
#include <chrono>
using std::pow;
using std::exp;
using std::log;

/* Trees Start here */
/* Tree structure */
struct Tree{
  arma::vec id;        // 0 to numlineages
  arma::vec numtips;   // number of tips subtended
  arma::vec time;      // coalescent time
  arma::vec anc;      // ancestor index (-1 = root)
  int root = -1;
};


// SetR
arma::mat SetR(const arma::mat H, const arma::mat J){
  arma::mat fixedR(14, 5);
  fixedR.row(0) = arma::rowvec({H(0,2)*J(0, 2), H(0, 3)*J(0, 2)+H(0, 2)*J(0, 3), 0.0, H(0, 3)*J(0, 3), 0.0});
  fixedR.row(1) = arma::rowvec({(H(0, 2)*J(1, 2)+J(0, 2)*H(1, 2))/2.0, (H(0, 3)*J(1, 2)+H(0, 2)*J(1, 3)+J(0, 3)*H(1, 2)+J(0, 2)*H(1, 3))/2.0, 0.0, (H(0, 3)*J(1, 3)+J(0, 3)*H(1, 3))/2.0, 0.0});
  fixedR.row(2) = arma::rowvec({H(1, 2)*J(1, 2),H(1, 3)*J(1, 2)+H(1, 2)*J(1, 3),0.0,H(1, 3)*J(1, 3),0.0});
  fixedR.row(3) = arma::rowvec({0.0,(H(0, 2)+J(0, 2))/2.0,(H(0, 3)+J(0, 3))/2.0,0.0,0.0});
  fixedR.row(4) = arma::rowvec({0.0,(H(1, 2)+J(1, 2))/2.0,(H(1, 3)+J(1, 3))/2.0,0.0,0.0});
  fixedR.row(5) = arma::rowvec({0.0,(H(0, 2)+J(0, 2))/2.0,0.0,(H(0, 3)+J(0, 3))/2.0,0.0});
  fixedR.row(6) = arma::rowvec({0.0,(H(1, 2)+J(1, 2))/2.0,0.0,(H(1, 3)+J(1, 3))/2.0,0.0});
  fixedR.row(7) = arma::rowvec({0.0,0.0,(H(0, 2)+J(0, 2))/2.0,0.0,(H(0, 3)+J(0, 3))/2.0});
  fixedR.row(8) = arma::rowvec({0.0,0.0,(H(1, 2)+J(1, 2))/2.0,0.0,(H(1, 3)+J(1, 3))/2.0});
  fixedR.row(9) = arma::rowvec({0.0,0.0,0.0,(H(0, 2)+J(0, 2))/2.0,(H(0, 3)+J(0, 3))/2.0});
  fixedR.row(10) = arma::rowvec({0.0,0.0,0.0,(H(1, 2)+J(1, 2))/2.0,(H(1, 3)+J(1, 3))/2.0});
  fixedR.row(11) = arma::rowvec({0.0,0.0,1.0,0.0,0.0});
  fixedR.row(12) = arma::rowvec({0.0,0.0,0.0,1.0,0.0});
  fixedR.row(13) = arma::rowvec({0.0,0.0,0.0,0.0,1.0});
  return(fixedR);
}

/* Compute Conditional F */
arma::vec ComputeCondFvect2L(const int max2lines,
                             const double s,
                             const  double alpha){

  int toplevel;
  if(max2lines < 0 || max2lines%2 != 0){
    Rcpp::Rcerr << "0, 2, 4, 8, 16, etc., are the only possible values for max2lines in ComputeCondFvect() \n";
  } if(max2lines==0){
    toplevel = 0;
  } else{
    double d = static_cast<double>(max2lines);
    double r = std::log2(d);
    toplevel = static_cast<int>(r);
  }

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
  arma::mat R(14, 5);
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
  //M4cap = SetM4cap(M2vals[1][0], M2vals[1][1]);
  if(toplevel == 0){
    R = SetR(P2, P2);
  }else{
    R = SetR(M2vals[1][0], M2vals[1][1]);
  }
  for(int i=0;i<5;i++) {  /* vector times the matrix gives the final five IBD probs given the individual's ancestry (i.e. kvals) */
  Fvect(i) = 0.0;
    for(int j=0;j<14;j++) {
      Fvect(i) += M4k1(j)*R(j,i);
  }
  }
  return(Fvect);
}

// @title  ComputeMargFvect
// @description Computes the marginal F[5], i.e. values implicitly averaged over the pedigree
// @param s Probability an individual is produced by self-fertilization
// @param alpha Probability of double reduction, or alpha.
// @param aveF One marginal F vector to be used for each individual on every pedigree.
arma::vec ComputeMargFvect2L(const double s,
                             const double alpha){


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

// Called ONCE before the pedigree loop to allocate
std::vector<std::vector<int>> allocate_kvals(const int toplevel,
                                             const arma::vec& numksthislevel) {
  std::vector<std::vector<int>> kvals(toplevel + 1);
  for (int i = 0; i <= toplevel; ++i)
    kvals[i].resize(static_cast<int>(numksthislevel(i)));
  return kvals;
}

// Called INSIDE the pedigree loop — no allocation, just fills in-place
void refill_kvals(std::vector<std::vector<int>>& kvals,
                  const double s,
                  const int toplevel,
                  const arma::vec& numksthislevel) {
  double p = 1.0 - s;
  for (int i = toplevel; i >= 0; --i)
    for (int j = 0; j < static_cast<int>(numksthislevel(i)); ++j)
      kvals[i][j] = geometricdev(p);
}



/* ComputeFtoDmat -- for use in the next function, WriteMeanDDsSeriesAB */
/* FtoDmat is what's called "pIBDtogenotype" in autotetraploid_identity_disequilibrium.nb  */
arma::mat ComputeFtoDmat(const double p){
  arma::mat FtoDmat(5, 5);
  FtoDmat.row(0) = arma::rowvec({(1.0-p)*(1.0-p)*(1.0-p)*(1.0-p), (1.0-p)*(1.0-p)*(1.0-p), (1.0-p)*(1.0-p), (1.0-p)*(1.0-p), (1.0-p)}); /* times IBD freqs, and summed equals P(X = AAAA) */
  FtoDmat.row(1) = arma::rowvec({ 4.0*(1.0-p)*(1.0-p)*(1.0-p)*p, 2.0*(1.0-p)*(1.0-p)*p, (1.0-p)*p, 0.0, 0.0}); /* times IBD freqs, and summed equals P(X = AAAa) */
  FtoDmat.row(2) = arma::rowvec({6.0*(1.0-p)*(1.0-p)*p*p, (1.0-p)*(1.0-p)*p + (1.0-p)*p*p, 0.0, 2.0*(1.0-p)*p, 0.0}); /* times IBD freqs, and summed equals P(X = AAaa) */
  FtoDmat.row(3) = arma::rowvec({4.0*p*p*p*(1.0-p), 2.0*(1.0-p)*p*p, (1.0-p)*p, 0.0, 0.0}); /* times IBD freqs, and summed equals P(X = Aaaa) */
  FtoDmat.row(4) = arma::rowvec({p*p*p*p, p*p*p, p*p, p*p, p}); /* times IBD freqs, and summed equals P(X = aaaa) */
  return(FtoDmat);
}

// WriteMeanDDsSeriesAB
//
Rcpp::List WriteMeanDDsSeriesAB(const int numpedigrees, const int max2lines,
                                const double alphaA, const double alphaB,
                                const double pa, const double pb, const double s){

  arma::mat FtoDmatA = ComputeFtoDmat(pa);
  arma::mat FtoDmatB = ComputeFtoDmat(pb);
  arma::vec DvectA(5);
  arma::vec DvectB(5);
  arma::vec meanDvectA(5);
  arma::vec meanDvectB(5);
  arma::mat meanDDmat(5,5);

  int toplevel;
  if(max2lines < 0 || max2lines%2 != 0){
    Rcpp::Rcerr << "0, 2, 4, 8, 16, etc., are the only possible values for max2lines in ComputeCondFvect() \n";
  } if(max2lines==0){
    toplevel = 0;
  } else{
    double d = static_cast<double>(max2lines);
    double r = std::log2(d);
    toplevel = static_cast<int>(r);
  }

  arma::vec  numksthislevel(toplevel+1);
  for(int i=0;i<=toplevel;i++){
    numksthislevel(i) = (int)pow(2.0,(double)i);
  }
  auto kvals = allocate_kvals(toplevel, numksthislevel);
  arma::mat P2A = setP2(s, alphaA);
  arma::mat P2B = setP2(s, alphaB);

  arma::mat M2kA(4,4);
  arma::mat M2kB(4,4);

  arma::mat M2capA(4,4);
  arma::mat M2capB(4,4);

  arma::vec M4k1A(14);
  arma::vec M4k1B(14);

  arma::mat RA(14,5);
  arma::mat RB(14,5);

  arma::vec FvectA(5);
  arma::vec FvectB(5);

  for(int x = 0; x < numpedigrees; x++){

    if(s == 1.0){
      FvectA = {0.0, 0.0, 0.0, 0.0, 1.0};
      FvectB = {0.0, 0.0, 0.0, 0.0, 1.0};
    }else{
      refill_kvals(kvals, s, toplevel, numksthislevel);

      using Mat4 = arma::mat;                 // 4 × 4
      std::vector<std::vector<Mat4>> M2valsA; // M2vals[i][j] is a 4×4 matrix
      std::vector<std::vector<Mat4>> M2valsB; // M2vals[i][j] is a 4×4 matrix
      // Outer vector – one entry per level 0 … toplevel
      M2valsA.resize(toplevel + 1);
      M2valsB.resize(toplevel + 1);

      // The inner vector size depends on the level:
      for (int i = 0; i <= toplevel; ++i) {
        int n_j = static_cast<int>(numksthislevel(i));  // same as numksthislevel(i)
        M2valsA[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
        M2valsB[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
      }

      for(int i = toplevel; i >= 1; i--){
        for(int j = 0; j<numksthislevel[i];j++){
          M2kA = SetM2k(alphaA, kvals[i][j]);
          M2kB = SetM2k(alphaB, kvals[i][j]);
          if(i == toplevel){
            M2valsA[i][j] = Multiply4by4(M2kA, P2A);
            M2valsB[i][j] = Multiply4by4(M2kB, P2B);
          }else{
            M2capA = Average4by4(M2valsA[i+1][2*j],
                                M2valsA[i+1][2*j+1]);
            M2capB = Average4by4(M2valsB[i+1][2*j],
                                 M2valsB[i+1][2*j+1]);
            M2valsA[i][j] = Multiply4by4(M2kA, M2capA);
            M2valsB[i][j] = Multiply4by4(M2kB, M2capB);
          }
        }
      }
      /* separately do the last case "i=0" for the 4-line part of the ancestry: */
      M4k1A = SetM4k1(alphaA, kvals[0][0]);
      M4k1B = SetM4k1(alphaB, kvals[0][0]);
      //M4cap = SetM4cap(M2vals[1][0], M2vals[1][1]);
      if(toplevel == 0){
        RA = SetR(P2A, P2A);
        RB = SetR(P2B, P2B);
      }else{
        RA = SetR(M2valsA[1][0], M2valsA[1][1]);
        RB = SetR(M2valsB[1][0], M2valsB[1][1]);
      }

      for(int i=0;i<5;i++) {
        FvectA(i) = 0.0;
        FvectB(i) = 0.0;
        for(int j=0;j<14;j++) {
          FvectA(i) += M4k1A(j)*RA(j,i);
          FvectB(i) += M4k1B(j)*RB(j,i);
        }
      }
    }
    for(int i=0;i<5;i++) {
      DvectA(i) = 0.0;
      DvectB(i) = 0.0;
      for(int j=0;j<5;j++){
        DvectB(i) += FtoDmatB(i, j)*FvectB(j);
        DvectA(i) += FtoDmatA(i, j)*FvectA(j);
      }
    }
    for(int i=0;i<5;i++) {
      meanDvectA(i) += DvectA(i);
      meanDvectB(i) += DvectB(i);
      for(int j=0;j<5;j++)
        meanDDmat(i,j) += DvectA(i)*DvectB(j);
    }
  }

  double n = static_cast<double>(numpedigrees);
  for(int i=0;i<5;i++) {
    meanDvectA(i) /= n;
    meanDvectB(i) /= n;
    for(int j=0;j<5;j++)
      meanDDmat(i,j) /= n;
  }

  return Rcpp::List::create(Rcpp::Named("meanDvectA") = meanDvectA,
                            Rcpp::Named("meanDvectB") = meanDvectB,
                            Rcpp::Named("meanDDmat") = meanDDmat);
}



Rcpp::List WriteMeanDDsSeriesABmanys(const int numpedigrees, const int max2lines,
                                const double alphaA, const double alphaB,
                                const double pa, const double pb){

  arma::mat mainmeanDvectA(5, 101);
  arma::mat mainmeanDvectB(5, 101);
  Rcpp::List mainmeanDDmat(101);
  arma::vec svec(101);
  for(double re=0.0; re < 101.0;re++){
    svec(re) = (0.01*re);
  }

  arma::mat FtoDmatA = ComputeFtoDmat(pa);
  arma::mat FtoDmatB = ComputeFtoDmat(pb);
  arma::vec DvectA(5);
  arma::vec DvectB(5);
  arma::vec meanDvectA(5);
  arma::vec meanDvectB(5);
  arma::mat meanDDmat(5,5);

  int toplevel;
  if(max2lines < 0 || max2lines%2 != 0){
    Rcpp::Rcerr << "0, 2, 4, 8, 16, etc., are the only possible values for max2lines in ComputeCondFvect() \n";
  } if(max2lines==0){
    toplevel = 0;
    } else{
    double d = static_cast<double>(max2lines);
    double r = std::log2(d);
    toplevel = static_cast<int>(r);
  }
    arma::vec  numksthislevel(toplevel+1);
    for(int i=0;i<=toplevel;i++){
      numksthislevel(i) = (int)pow(2.0,(double)i);
    }
    auto kvals = allocate_kvals(toplevel, numksthislevel);
    arma::mat M2kA(4,4);
    arma::mat M2kB(4,4);

    arma::mat M2capA(4,4);
    arma::mat M2capB(4,4);

    arma::vec M4k1A(14);
    arma::vec M4k1B(14);

    arma::mat RA(14,5);
    arma::mat RB(14,5);

    arma::vec FvectA(5);
    arma::vec FvectB(5);


  for(int al = 0; al < 101; al++){
    double s = svec(al);

    arma::mat P2A = setP2(s, alphaA);
    arma::mat P2B = setP2(s, alphaB);

    for(int x = 0; x < numpedigrees; x++){
      if(s == 1.0){
        FvectA = {0.0, 0.0, 0.0, 0.0, 1.0};
        FvectB = {0.0, 0.0, 0.0, 0.0, 1.0};
      }else{
        refill_kvals(kvals, s, toplevel, numksthislevel);

        using Mat4 = arma::mat;                 // 4 × 4
        std::vector<std::vector<Mat4>> M2valsA; // M2vals[i][j] is a 4×4 matrix
        std::vector<std::vector<Mat4>> M2valsB; // M2vals[i][j] is a 4×4 matrix
        // Outer vector – one entry per level 0 … toplevel
        M2valsA.resize(toplevel + 1);
        M2valsB.resize(toplevel + 1);

        // The inner vector size depends on the level:
        for (int i = 0; i <= toplevel; ++i) {
          int n_j = static_cast<int>(numksthislevel(i));  // same as numksthislevel(i)
          M2valsA[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
          M2valsB[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
        }

        for(int i = toplevel; i >= 1; i--){
          for(int j = 0; j<numksthislevel[i];j++){
            M2kA = SetM2k(alphaA, kvals[i][j]);
            M2kB = SetM2k(alphaB, kvals[i][j]);
            if(i == toplevel){
              M2valsA[i][j] = Multiply4by4(M2kA, P2A);
              M2valsB[i][j] = Multiply4by4(M2kB, P2B);
            }else{
              M2capA = Average4by4(M2valsA[i+1][2*j],
                                   M2valsA[i+1][2*j+1]);
              M2capB = Average4by4(M2valsB[i+1][2*j],
                                   M2valsB[i+1][2*j+1]);
              M2valsA[i][j] = Multiply4by4(M2kA, M2capA);
              M2valsB[i][j] = Multiply4by4(M2kB, M2capB);
            }
          }
        }
        /* separately do the last case "i=0" for the 4-line part of the ancestry: */
        M4k1A = SetM4k1(alphaA, kvals[0][0]);
        M4k1B = SetM4k1(alphaB, kvals[0][0]);
        //M4cap = SetM4cap(M2vals[1][0], M2vals[1][1]);
        if(toplevel == 0){
          RA = SetR(P2A, P2A);
          RB = SetR(P2B, P2B);
        }else{
          RA = SetR(M2valsA[1][0], M2valsA[1][1]);
          RB = SetR(M2valsB[1][0], M2valsB[1][1]);
        }

        for(int i=0;i<5;i++) {
          FvectA(i) = 0.0;
          FvectB(i) = 0.0;
          for(int j=0;j<14;j++) {
            FvectA(i) += M4k1A(j)*RA(j,i);
            FvectB(i) += M4k1B(j)*RB(j,i);
          }
        }
      }
      for(int i=0;i<5;i++) {
        DvectA(i) = 0.0;
        DvectB(i) = 0.0;
        for(int j=0;j<5;j++){
          DvectB(i) += FtoDmatB(i, j)*FvectB(j);
          DvectA(i) += FtoDmatA(i, j)*FvectA(j);
        }
      }
      for(int i=0;i<5;i++) {
        meanDvectA(i) += DvectA(i);
        meanDvectB(i) += DvectB(i);
        for(int j=0;j<5;j++)
          meanDDmat(i,j) += DvectA(i)*DvectB(j);
      }
    }

    double n = static_cast<double>(numpedigrees);
    for(int i=0;i<5;i++) {
      meanDvectA(i) /= n;
      meanDvectB(i) /= n;
      for(int j=0;j<5;j++)
        meanDDmat(i,j) /= n;
    }

  mainmeanDvectA.col(al) = meanDvectA;
  mainmeanDvectB.col(al) = meanDvectB;
  mainmeanDDmat[al] = meanDDmat;

  }

  return Rcpp::List::create(Rcpp::Named("meanDvectA") = mainmeanDvectA,
                            Rcpp::Named("meanDvectB") = mainmeanDvectB,
                            Rcpp::Named("meanDDmat") = mainmeanDDmat,
                            Rcpp::Named("svec") = svec);
}

//' @title Tetraploid two-locus genotype frequencies
//' @description Simulate two unlinked loci backwards-in-time for a
//' population of tetraploids with tetrasomic inheritance, mixed mating (outcrossing and selfing), and double reduction.
//' See `tetraploid_sfs()` for more information on the simulation.
//' Here, we calculate the genotype frequencies for two biallelic loci and return the mean across all pedigrees for locus A and locus B.
//'
//' @param numloci Number of loci to generate.
//' @param max2line Assumed number of 2-line branches at top of tree. In our manuscript, this value is equal to 2^r.
//' @param s Probability an individual is produced by self-fertilization. Value may range from 0 to 1, however it cannot be equal to one.
//' @param alphaA Probability of double reduction at locus A.  Value may range from 0 to 1.
//' @param alphaB Probability of double reduction at locus B.  Value may range from 0 to 1.
//' @param pa Population frequency of focal allele a at locus A.
//' @param pb Population frequency of focal allele b at locus B.
//' @examples
//' out <- tetraploid_2loci(numloci = 1,
//'                         max2line = 4,
//'                         s = 0.010000,
//'                         alphaA = 0.01,
//'                         alphaB = 0.01,
//'                         pa = 0.5,
//'                         pb = 0.5)
//' @returns List of values, including: numloci, max2lines, s, alphaA, alphaB, pa, pb, and DDs.
//' DDs is a list of three items: meanDvectA, meanDvectB, and meanDDmat.
// [[Rcpp::export]]
Rcpp::List tetraploid_2loci(int numloci,
                     int max2lines,
                     double s,
                     double alphaA,
                     double alphaB,
                     double pa,
                     double pb){

  auto start = std::chrono::steady_clock::now();
  Rcpp::Rcout  << "Starting now." << "\n";

  Rcpp::List DD = WriteMeanDDsSeriesAB(numloci, max2lines, alphaA, alphaB, pa, pb, s);

  auto elapsed = std::chrono::steady_clock::now() - start;
  Rcpp::Rcout << "Elapsed (seconds): "
              << std::chrono::duration_cast<std::chrono::seconds>(elapsed).count()
              << " s\n";
  return Rcpp::List::create(Rcpp::Named("numpedigrees") = numloci,
             Rcpp::Named("max2lines") = max2lines,
             Rcpp::Named("selfing") = s,
             Rcpp::Named("alphaA") = alphaA,
             Rcpp::Named("alphaB") = alphaB,
             Rcpp::Named("pa") = pa,
             Rcpp::Named("pb") = pb,
             Rcpp::Named("DDs") = DD);
}


//' @title Tetraploid two-locus genotype frequencies across 101 selfing rates
//' @description Simulate two unlinked loci backwards-in-time for a
//' population of tetraploids with tetrasomic inheritance, mixed mating (outcrossing and selfing), and double reduction.
//' See `tetraploid_sfs()` for more information on the simulation.
//' Here, we calculate the genotype frequencies for two biallelic loci and return the mean across all pedigrees for locus A and locus B for 101 selfing rates.
//'
//' @param numloci Number of loci to generate.
//' @param max2line Assumed number of 2-line branches at top of tree. In our manuscript, this value is equal to 2^r.
//' @param alphaA Probability of double reduction at locus A.  Value may range from 0 to 1.
//' @param alphaB Probability of double reduction at locus B.  Value may range from 0 to 1.
//' @param pa Population frequency of focal allele a at locus A.
//' @param pb Population frequency of focal allele b at locus B.
//' @examples
//' out <- more_tetraploid_2loci(numloci = 1,
//'                         max2line = 8,
//'                         alphaA = 0.01,
//'                         alphaB = 0.01,
//'                         pa = 0.5,
//'                         pb = 0.5)
//' @returns List of values, including: numloci, max2lines,  alphaA, alphaB, pa, pb, and DDs.
//' DDs is a list of three items: meanDvectA, meanDvectB, meanDDmat, and svec.
// [[Rcpp::export]]
Rcpp::List more_tetraploid_2loci(int numloci,
                                   int max2lines,
                                   double alphaA,
                                   double alphaB,
                                   double pa,
                                   double pb){

         auto start = std::chrono::steady_clock::now();
         Rcpp::Rcout  << "Starting now." << "\n";

         Rcpp::List DD = WriteMeanDDsSeriesABmanys(numloci, max2lines, alphaA, alphaB, pa, pb);

         auto elapsed = std::chrono::steady_clock::now() - start;
         Rcpp::Rcout << "Elapsed (seconds): "
                     << std::chrono::duration_cast<std::chrono::seconds>(elapsed).count()
                     << " s\n";
         return Rcpp::List::create(Rcpp::Named("numloci") = numloci,
                                   Rcpp::Named("max2lines") = max2lines,
                                   Rcpp::Named("alphaA") = alphaA,
                                   Rcpp::Named("alphaB") = alphaB,
                                   Rcpp::Named("pa") = pa,
                                   Rcpp::Named("pb") = pb,
                                   Rcpp::Named("DDs") = DD);
       }


// WriteMeanFFsSeriesAB
//
Rcpp::List WriteMeanFFsSeriesAB(const int numpedigrees, const int max2lines,
                                const double alphaA, const double alphaB,
                                const double s){

  arma::vec FvectA(5);
  arma::vec FvectB(5);
  arma::vec meanFvectA(5);
  arma::vec meanFvectB(5);
  arma::mat meanFFmat(5,5);

  for(int i=0;i<5;i++){
    meanFvectA(i) = 0.0;
    meanFvectB(i) = 0.0;
    for(int j=0;j<5;j++)
      meanFFmat(i,j) = 0.0;
  }

  int toplevel;
  if(max2lines < 0 || max2lines%2 != 0){
    Rcpp::Rcerr << "0, 2, 4, 8, 16, etc., are the only possible values for max2lines in ComputeCondFvect() \n";
  } if(max2lines==0){
    toplevel = 0;
  } else{
    double d = static_cast<double>(max2lines);
    double r = std::log2(d);
    toplevel = static_cast<int>(r);
  }

  arma::vec  numksthislevel(toplevel+1);
  for(int i=0;i<=toplevel;i++){
    numksthislevel(i) = (int)pow(2.0,(double)i);
  }
  auto kvals = allocate_kvals(toplevel, numksthislevel);
  arma::mat P2A = setP2(s, alphaA);
  arma::mat P2B = setP2(s, alphaB);

  arma::mat M2kA(4,4);
  arma::mat M2kB(4,4);

  arma::mat M2capA(4,4);
  arma::mat M2capB(4,4);

  arma::vec M4k1A(14);
  arma::vec M4k1B(14);

  arma::mat RA(14,5);
  arma::mat RB(14,5);

  for(int x = 0; x < numpedigrees; x++){

    if(s == 1.0){
      FvectA = {0.0, 0.0, 0.0, 0.0, 1.0};
      FvectB = {0.0, 0.0, 0.0, 0.0, 1.0};
    }else{
      refill_kvals(kvals, s, toplevel, numksthislevel);

      using Mat4 = arma::mat;                 // 4 × 4
      std::vector<std::vector<Mat4>> M2valsA; // M2vals[i][j] is a 4×4 matrix
      std::vector<std::vector<Mat4>> M2valsB; // M2vals[i][j] is a 4×4 matrix
      // Outer vector – one entry per level 0 … toplevel
      M2valsA.resize(toplevel + 1);
      M2valsB.resize(toplevel + 1);

      // The inner vector size depends on the level:
      for (int i = 0; i <= toplevel; ++i) {
        int n_j = static_cast<int>(numksthislevel(i));  // same as numksthislevel(i)
        M2valsA[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
        M2valsB[i].resize(n_j, arma::mat(4,4, arma::fill::eye)); // initialise each 4×4 with eye()
      }

      for(int i = toplevel; i >= 1; i--){
        for(int j = 0; j<numksthislevel[i];j++){
          M2kA = SetM2k(alphaA, kvals[i][j]);
          M2kB = SetM2k(alphaB, kvals[i][j]);
          if(i == toplevel){
            M2valsA[i][j] = Multiply4by4(M2kA, P2A);
            M2valsB[i][j] = Multiply4by4(M2kB, P2B);
          }else{
            M2capA = Average4by4(M2valsA[i+1][2*j],
                                 M2valsA[i+1][2*j+1]);
            M2capB = Average4by4(M2valsB[i+1][2*j],
                                 M2valsB[i+1][2*j+1]);
            M2valsA[i][j] = Multiply4by4(M2kA, M2capA);
            M2valsB[i][j] = Multiply4by4(M2kB, M2capB);


          }
        }
      }
      /* separately do the last case "i=0" for the 4-line part of the ancestry: */
      M4k1A = SetM4k1(alphaA, kvals[0][0]);
      M4k1B = SetM4k1(alphaB, kvals[0][0]);
      //M4cap = SetM4cap(M2vals[1][0], M2vals[1][1]);
      if(toplevel == 0){
        RA = SetR(P2A, P2A);
        RB = SetR(P2B, P2B);
      }else{
        RA = SetR(M2valsA[1][0], M2valsA[1][1]);
        RB = SetR(M2valsB[1][0], M2valsB[1][1]);
      }

      for(int i=0;i<5;i++) {
        FvectA(i) = 0.0;
        FvectB(i) = 0.0;
        for(int j=0;j<14;j++) {
          FvectA(i) += M4k1A(j)*RA(j,i);
          FvectB(i) += M4k1B(j)*RB(j,i);
        }
      }
    }

    for(int i=0;i<5;i++) {
      meanFvectA(i) += FvectA(i);
      meanFvectB(i) += FvectB(i);
      for(int j=0;j<5;j++){
        meanFFmat(i,j) += FvectA(i)*FvectB(j);
      }
    }
  }

  double n = static_cast<double>(numpedigrees);
  for(int i=0;i<5;i++) {
    meanFvectA(i) /= n;
    meanFvectB(i) /= n;
    for(int j=0;j<5;j++){
      meanFFmat(i,j) /= n;
      }
    }

  return Rcpp::List::create(Rcpp::Named("meanFvectA") = meanFvectA,
                            Rcpp::Named("meanFvectB") = meanFvectB,
                            Rcpp::Named("meanFFmat") = meanFFmat);
}


//' @title Tetraploid two-locus IBD frequencies
//' @description Simulate two unlinked loci backwards-in-time for a
//' population of tetraploids with tetrasomic inheritance, mixed mating (outcrossing and selfing), and double reduction.
//' Here, we calculate the frequencies for each IBD state for two biallelic loci and return the mean across all pedigrees for locus A and locus B.
//'
//' @param numloci Number of loci to generate.
//' @param max2line Assumed number of 2-line branches at top of tree. In our manuscript, this value is equal to 2^r.
//' @param s Probability an individual is produced by self-fertilization. Value may range from 0 to 1, however it cannot be equal to one.
//' @param alphaA Probability of double reduction at locus A.  Value may range from 0 to 1.
//' @param alphaB Probability of double reduction at locus B.  Value may range from 0 to 1.
//' @examples
//' out <- tetraploid_2ibd(numloci = 1,
//'                         max2line = 4,
//'                         s = 0.010000,
//'                         alphaA = 0.01,
//'                         alphaB = 0.01)
//' @returns List of values, including: numloci, max2lines, s, alphaA, alphaB, pa, pb, and DDs.
//' DDs is a list of three items: meanDvectA, meanDvectB, and meanDDmat.
// [[Rcpp::export]]
Rcpp::List tetraploid_2ibd(int numloci, int max2lines,  double s,
                     double alphaA,
                     double alphaB){
  srand48(12345);

  auto start = std::chrono::steady_clock::now();
  Rcpp::Rcout  << "Starting now." << "\n";

  Rcpp::List DD = WriteMeanFFsSeriesAB(numloci, max2lines, alphaA, alphaB, s);

  auto elapsed = std::chrono::steady_clock::now() - start;
  Rcpp::Rcout << "Elapsed (seconds): "
              << std::chrono::duration_cast<std::chrono::seconds>(elapsed).count()
              << " s\n";
  return Rcpp::List::create(Rcpp::Named("numpedigrees") = numloci,
             Rcpp::Named("max2lines") = max2lines,
             Rcpp::Named("selfing") = s,
             Rcpp::Named("alphaA") = alphaA,
             Rcpp::Named("alphaB") = alphaB,
             Rcpp::Named("FFs") = DD);
}

