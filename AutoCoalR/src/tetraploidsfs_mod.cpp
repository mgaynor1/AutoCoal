// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
#include <math.h>
#include <stdlib.h>
#include <chrono>
#include <stdio.h>
using std::pow;
using std::exp;
using std::log;



/* Helper Functions Here */
/* geometricdev */
int geometricdev(double p){
  int k;
  if(p==1) {
    k = 0;
  }else{
    k = int ((log(1.0 - drand48()))/log(1.0-p));
  }
  return(k);
 }

/* exponentialdev */
double exponentialdev(void){
  return(-log(1.0 - drand48()));
}

/* Trees Start here */
/* Tree structure */
 struct Tree{
   arma::vec id;        // 0 to numlineages
   arma::vec numtips;   // number of tips subtended
   arma::vec time;      // coalescent time
   arma::vec anc;      // ancestor index (-1 = root)
   int root = -1;
};

/* InitaializeTreeIdx */
Tree InitializeTreeIdx(int numlineages){
  int N = 2 * numlineages;
  Tree tr;
  tr.id      = arma::vec(N);
  tr.numtips = arma::vec(N);
  tr.time    = arma::vec(N, arma::fill::zeros);
  tr.anc    = arma::vec(N);   // -1 = no parent
  for (int x = 0; x < N; ++x) {
    tr.id(x) = x;
    if(x < numlineages){
      tr.numtips(x) = -1.0;
    }else{
      tr.numtips(x) = 0.0;
    }
    tr.anc(x) = -1;
  }
  return tr;
}

/* MakeKingmanTree */
Tree MakeKingmanTree(int numlineages, Tree intree){

  double t = 0.0;
  int x = numlineages;
  arma::vec list(numlineages);
  for(int i = 0; i < numlineages; ++i){
    list[i] = i;
  }

  int cnode = numlineages;
  while(x > 1){
    t += exponentialdev() * 2.0 / static_cast<double>(x * (x - 1.0));
    intree.time(cnode) = t;

    int pick = lrand48() % x;
    int child = list(pick);

    intree.anc(child) = cnode;
    intree.numtips(cnode) += intree.numtips(child);

    list(pick) = list(x-1);
    --x;
    int pick2 =  lrand48() % x;
    int child2 = list(pick2);

    intree.anc(child2) = cnode;
    intree.numtips(cnode) += intree.numtips(child2);

    list(pick2)=cnode;             // now one less active tip
    intree.anc(cnode)    = -1;
    if(x > 1){
      cnode += 1;
    }
  }
    intree.root = cnode;

    // The last node created (cnode) is the MRCA; its ancestor remains -1
    return intree;
  }

/* Tree to R Conversion */
Rcpp::List tree_to_R(const Tree& tr) {
    return Rcpp::List::create(
      Rcpp::Named("id")      = tr.id,
      Rcpp::Named("numtips") = tr.numtips,
      Rcpp::Named("time")    = tr.time,
      Rcpp::Named("anc")     = tr.anc,
      Rcpp::Named("root")     = tr.root
    );
}

// @title Initalize Tree for Simulations
// @param numlineages An integer indicating the number of lineages.
// @examples
// int_tree <- initialize_tree_idx(numlineages = 5)
// @returns List of tree information including id = id's, number of tips ("numtips"), time, and ancestor node ("anc").
 Rcpp::List initialize_tree_idx(int numlineages) {
   Tree tr = InitializeTreeIdx(numlineages);
   return tree_to_R(tr);
 }

// @title Make Kingman Tree
//  @param numlineages An integer indicating the number of lineages.
// @examples
// king_tree <- make_kingman_tree(numlineages = 5)
Rcpp::List make_kingman_tree(int numlineages) {
  Tree tr = InitializeTreeIdx(numlineages);
  Tree king = MakeKingmanTree(numlineages, tr);
  return  Rcpp::List::create(Rcpp::Named("Initial Tree") = tree_to_R(tr),
                             Rcpp::Named("Kingman Tree") =  tree_to_R(king));
}

/* CountSiteFreqLengths_idx */
/* This SFS is the number of tips */
arma::vec CountSiteFreqLengths(int numseqs, const Tree& intree) {
   arma::vec sitefreqlengths(numseqs, arma::fill::zeros); // 0..numseqs-1, with 0 unused
   int root = intree.root;

   for (int x = 0; x < root; ++x) {
     int k = intree.numtips(x);
     int p = intree.anc(x);
     sitefreqlengths(k) += (intree.time(p) - intree.time(x));
     }

   return sitefreqlengths;
 }


/* TotalTreeLength */
double TotalTreeLength(int numseqs, const Tree& intree){
  double Ttot = 0.0;
  int root = intree.root;

  for (int x = 0; x < root; ++x) {
    int p = intree.anc(x);

    Ttot += intree.time(p) - intree.time(x);
  }

  return Ttot;
}

/*

Rcpp::List functioncheck(int numlineages){
  int numseqs = 2*numlineages;
  Tree tr = InitializeTreeIdx(numlineages);
  Tree king = MakeKingmanTree(numlineages, tr);
  arma::vec sfl = CountSiteFreqLengths_idx(numseqs, king);
  double tt = TotalTreeLength(numseqs, king);
  return  Rcpp::List::create(Rcpp::Named("Initial Tree") = tree_to_R(tr),
                             Rcpp::Named("Kingman Tree") =  tree_to_R(king),
                             Rcpp::Named("sitefreqlength") =  sfl,
                             Rcpp::Named("Ttot") =  tt
);

}
*/

//' @title Identity by Decent Probability Calculation
//' @description The five absorbing states of IBD - Representing state
//' (1) four individuals, 1 descendant each.
//' (2) 3 individuals, with two descendants, one descendant, and one descendant.
//' (3) 1 individual with three descendants and one inidvidual with one descendant.
//' (4) 2 individuals with two descendants each.
//' (5) 1 individual with 4 descendants.
//' @param s selfing rate.
//' @param a probability of double reduction, or alpha.
//'
//' @examples
//' checkIBD <- IBDprobCalc(s = 0.5, a = 0.01)
//' @returns Vector of 5 probablities.
// [[Rcpp::export]]
arma::vec IBDprobCalc(double s, double a) {
 arma::vec probs(5);
 probs[0] = ((96.0*pow(s - 1.0, 3))*(pow(a - 1.0, 2)))/((-6.0 + (s*(pow(a-1.0, 2))))*(pow(4.0-(3.0*s)+(2.0*a), 2)));
 probs[1] = -(16.0*pow(s-1.0, 2)*(-1.0 + a)*(-36.0*a + s*(-14.0 + 9.0*s*pow(a-1.0, 2) + 2.0*a*(21.0 + (-6.0 + a)*a))))/ ((2.0+(s*(a-1.0)))*(-6.0 + (s*pow(a-1.0, 2)))*(pow(4.0-(3.0*s)+(2.0*a), 2)));
 probs[2] = (16.0*(s-1.0)*s*(a-1.0)*((s*pow(a-1.0, 2.0)) + (a*(5.0+a))))/((2.0 + s*(a-1.0))*(-6.0 + s*pow(a-1.0, 2))*((3.0*s) - (2.0*(2.0 + a))));
 probs[3] = ((2.0*(s-1.0)*((9.0*pow(s, 3))*pow(a-1.0, 3 ) + (216.0*pow(a,2)) + 2.0*pow(s, 2)*(a-1.0)*(-1.0 + a*(39.0 + a*(-42.0 + 13.0*a))) + (4.0*s*(4.0 + a*(20.0 + a*(-81.0 -2.0*(-16.0 + a)*a))))))/((2.0 + s*(a-1.0))*(-6.0 + (s*pow(-1.0 + a,2)))*(pow(4.0 - (3.0*s) + (2.0*a), 2))));
 probs[4] =  (s*(((-3.0*pow(s,2))*pow(a-1.0, 3)) +  (4.0*a*(1.0 + a* (7.0 + a))) - (2.0*s*(a-1.0)*(1.0 + a*(12.0 + a + pow(a, 2))))))/((2 + s*(a-1.0))*(-6.0 + s*pow(a-1.0, 2))*(3.0*s - (2.0*(2.0 + a))));
 return(probs);
}

// @title SetM2k
// @description Given k generations of self-fertilization and one generation of outcrossing,
// what is the probability of transition between the four states:
// (1) One individual, one gamete, not coalescenced.
// (2) One individual, two gametes, not coalescenced.
// (3) Two individuals, two gametes, not coalescenced. Absorbing state.
// (4) Coalescenced. Absorbing state.
// When k = 0, this matrix is equal to matrix A, solved for s = 0.
// @param a probability of double reduction, or alpha.
// @param k number of generations of selfing before an outcrossing event. Must be an integer.
arma::mat SetM2k(double a, int k){
  arma::mat M2k(4, 4);
  double term1, term2;
  double kin;

   if(k==0) {
     M2k.row(0) = arma::rowvec({((1.0-a)/3.0), (2.0*(1.0-a)/3.0), 0.0, a});
     M2k.row(1) = arma::rowvec({0.0, 0.0, 1.0, 0.0});
     M2k.row(2) = arma::rowvec({0.0, 0.0, 1.0, 0.0});
     M2k.row(3) = arma::rowvec({0.0, 0.0, 0.0, 1.0});

   } else {
     kin = (double)k;
     term1 = (((1.0-a)*(1.0-a))/9.0);
     term2 = pow(((5.0-(2.0*a))/6.0), kin-1.0);
     M2k.row(0) = arma::rowvec({(term1*term2), (2.0*term1*term2), ((2.0*(1.0-a)*term2)/3.0), (1.0 - 3.0*term1*term2 - 2.0*(1.0-a)*term2/3.0)});
     M2k.row(1) = arma::rowvec({((1.0-a)*term2/12.0),  ((1.0-a)*term2/6.0), (term2/2.0),  (1.0 - (((1.0-a)*term2)/4.0) - (term2/2.0))});
     M2k.row(2) = arma::rowvec({0.0, 0.0, 1.0, 0.0});
     M2k.row(3) = arma::rowvec({0.0, 0.0, 0.0, 1.0});
   }
   return(M2k);
 }


// @description Probability of coalescence for two lineages in the same gamete.
// @param a probability of double reduction, or alpha.
// @param s selfing rate.
 double setf1(double s, double a){
   return((s + (6.0*a)-(4.0*s*a))/(4.0-(3.0*s)+(2.0*a)));
 }

// @description Probability of coalescence for two lineages in the different gamete.
// @param a probability of double reduction, or alpha.
// @param s selfing rate.
double setf2(double s, double a){
 return((s + (2.0*s*a))/(4.0-(3.0*s)+(2.0*a)));
}

//' @title Bennett's F Calculation
//' @description Probability of identity by decent for two gene copies chosen uniformly
//' at random without replacement from the same individual.
//' 1/3 of the time the gametes are expected to be from the same gamete.
//' 2/3 of the time, the gametes are from different gametes.
//' This value can be used to calculate time to common ancestor, where Ne = 4N/1+3F.
//' @param a probability of double reduction, or alpha.
//' @param s selfing rate.
//' @examples
//' bF <- BennettF(s = 0.5, a = 0.01)
//' @returns Single value representing Bennet's F.
// [[Rcpp::export]]
double BennettF(double s, double a){
   double ff1 = (setf1(s, a)*(1.0/3.0));
   double ff2 = (setf2(s, a)*(2.0/3.0));
   return(ff1 + ff2);
 }

// @description Mohle's P for the 2-lined process.
// @param a probability of double reduction, or alpha.
// @param s selfing rate.
arma::mat setP2(double s, double a){
  arma::mat P2outT(4, 4);
  P2outT.row(0) = arma::rowvec({0.0, 0.0, (1.0 - setf1(s, a)), setf1(s, a)});
  P2outT.row(1) = arma::rowvec({0.0, 0.0, (1.0 - setf2(s, a)), setf2(s, a)});
  P2outT.row(2) = arma::rowvec({0.0, 0.0, 1.0, 0.0});
  P2outT.row(3) = arma::rowvec({0.0, 0.0, 0.0, 1.0});
  return(P2outT);
}

// @title M4cap or R
// @description An outcrossing event involving two distinct parents, whose
// ancestries are given by 2-line process, terminating the 4-line process.
// These matrix can be used to define a 14 x 5 transition matrix -
// this captures the transitions from the 14 destination states of 4-line outcrossing to
// the five IBD states.
// @param H matrix for parent H. 4 by 4 transition matrix from the 2-line process.
// @param J matrix for parent J.4 by 4 transition matrix from the 2-line process.
arma::mat SetM4cap(arma::mat H, arma::mat J){
  arma::mat M4cap(14, 5);
  M4cap.row(0) = arma::rowvec({H(0, 2)*J(0, 2), H(0, 3)*J(0, 2) + H(0, 2)*J(0, 3), 0.0, H(0, 3)*J(0, 3), 0.0});
  M4cap.row(1) = arma::rowvec({(((H(0, 2)*J(1, 2)+J(0, 2)*H(1, 2)))/2.0), ((((H(0, 3)*J(1, 2))+(H(0, 2)*J(1, 3))+(J(0, 3)*H(1, 2))+(J(0, 2)*H(1, 3))))/2.0), 0.0, (((H(0, 3)*J(1, 3))+(J(0, 3)*H(1, 3)))/2.0), 0.0});
  M4cap.row(2) = arma::rowvec({(H(1, 2)*J(1, 2)),((H(1, 3)*J(1, 2))+(H(1, 2)*J(1, 3))), 0.0, (H(1, 3)*J(1, 3)), 0.0});
  M4cap.row(3) = arma::rowvec({0.0, (H(0, 2)+J(0, 2))/2.0, (H(0, 3)+J(0, 3))/2.0, 0.0, 0.0});
  M4cap.row(4) = arma::rowvec({0.0, (H(1, 2)+J(1, 2))/2.0, (H(1, 3)+J(1, 3))/2.0, 0.0, 0.0});
  M4cap.row(5) = arma::rowvec( {0.0,(H(0, 2)+J(0, 2))/2.0,0.0,(H(0, 3)+J(0, 3))/2.0,0.0});
  M4cap.row(6) = arma::rowvec({0.0,(H(1, 2)+J(1, 2))/2.0,0.0,(H(1, 3)+J(1, 3))/2.0,0.0});
  M4cap.row(7) = arma::rowvec({0.0,0.0,(H(0, 2)+J(0, 2))/2.0,0.0,(H(0, 3)+J(0, 3))/2.0});
  M4cap.row(8) = arma::rowvec({0.0,0.0,(H(1, 2)+J(1, 2))/2.0,0.0,(H(1, 3)+J(1, 3))/2.0});
  M4cap.row(9) = arma::rowvec({0.0,0.0,0.0,(H(0, 2)+J(0, 2))/2.0,(H(0, 3)+J(0, 3))/2.0});
  M4cap.row(10) = arma::rowvec( {0.0,0.0,0.0,(H(1, 2)+J(1, 2))/2.0,(H(1, 3)+J(1, 3))/2.0});
  M4cap.row(11) = arma::rowvec({0.0, 0.0, 1.0, 0.0, 0.0});
  M4cap.row(12) = arma::rowvec({0.0, 0.0, 0.0, 1.0, 0.0});
  M4cap.row(13) = arma::rowvec({0.0, 0.0, 0.0, 0.0, 1.0});
  return(M4cap);
}

// @description First line of the 4-lined process.
// @param alpha probability of double reduction, or alpha.
// @param k sampling. Must be an interger.
arma::vec SetM4k1(double alpha, int k){
  arma::vec M4k1(14);
  if(k == 0){
    M4k1 =  arma::vec({ (1.0/9.0)*pow((1.0-alpha), 2), (4.0/9.0)*pow((1-alpha), 2), (4.0/9.0)*pow((1-alpha), 2),  0.0, 0.0, ((2.0/3.0)*alpha*(1-alpha)), ((4.0/3.0)*alpha*(1-alpha)), 0.0, 0.0, 0.0, 0.0, 0.0, pow(alpha, 2), 0.0});
  }else{

    double a = ((5.0 - (2.0*alpha))/6.0);
    double b = ((1.0 - alpha)/2.0);
    double c = ((1.0 - alpha)*(1.0 - alpha)/6.0);
    double kin = (double)k;

    /* which then appear repeatedly in M4k1 as */
    double ak = pow(a,kin);
    double bk = pow(b,kin);
    double ck = pow(c,kin);
    /* one by one: */

    M4k1[0] =  (ck*(1.0-alpha)*(1.0-alpha)/9.0);
    M4k1[1] = (4.0*M4k1[0]);
    M4k1[2] = (4.0*M4k1[0]);
    M4k1[3] = ((bk*4.0*(1.0-alpha)/9.0 )- ((ck*4.0*(1.0-alpha))/9.0));
    M4k1[4] = (2.0*M4k1[3]);
    M4k1[5] = (((bk*2.0*(1.0-alpha))/9.0) - ((ck*2.0*(1.0-alpha)*(1.0-3.0*alpha))/9.0));
    M4k1[6] = (2.0*M4k1[5]);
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
    for(int i=0;i<=12;i++)  /* to add up */
    M4k1[13] -= M4k1[i];  /* to one */
  }

  return(M4k1);
}

/* Multiply4by4 */
arma::mat Multiply4by4(const arma::mat& mat1,
                       const arma::mat& mat2){

  arma::mat matprod(4,4, arma::fill::zeros);

  for (int i = 0; i < 4; ++i){
    for (int j = 0; j < 4; ++j) {
      double termsum = 0.0;
      for (int k = 0; k < 4; ++k){
        termsum += mat1(i,k) * mat2(k,j);
       }
      matprod(i,j) = termsum;
      }
  }

    return matprod;
}

/*  Average4by4 */
arma::mat Average4by4(const arma::mat& mat1, const arma::mat& mat2) {
  return (0.5 * (mat1 + mat2));
}

// @title 4-line transition matrix
// @description An 8 by 14 matrix representing the 8 states expected when s = 0, and the 14 states after outcrossing.
// @param a probability of double reduction, or alpha.
// @param toplevel sampling. Must be an interger.
Rcpp::List makekvalues(double s, int toplevel, arma::vec numksthislevel){
  double p = (1.0 - s);
  Rcpp::List kvalues(toplevel + 1);

  for (int i = toplevel; i >= 0; --i) {
    Rcpp::NumericVector row(numksthislevel(i));

    for (int j = 0; j < numksthislevel(i); ++j)
      row[j] = geometricdev(p);

    kvalues[i] = row;
  }

  return kvalues;
}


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


std::vector<arma::vec> makeVectors(int numpedigrees, int numseqs) {

  std::vector<arma::vec> out(numpedigrees);

  for (int i = 0; i < numpedigrees; i++) {
    out[i] = arma::zeros<arma::vec>(numseqs);
  }

  return out;
}

arma::vec trimTrailingZeros(arma::vec v, double tol = 1e-12){
  arma::uword last = v.n_elem;

  while (last > 0 && std::abs(v(last - 1)) <= tol)
    --last;

  v.resize(last);
  return v;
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

  /* the aim being to write numpedigrees SFSs to file, formatted for Mathematica: */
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



//' @title Tetraploid Coalescence Simulation
//' @description Simulate backwards-in-time conditional and marginal site frequency spectrums (SFS) for a
//' population of tetraploids with tetrasomic inheritance, mixed mating (outcrossing and selfing), and double reduction.
//' Generations are non-overlapping and mixed-mating follows a Wright-Fisher model.
//' @param samplesize Sample size (n), or the number of autotetraploid individual to sample from the population (N).
//' Here we assume N, or population size, has gone to inifinity.
//' @param numpedigrees Number of pedigrees to generate.
//' @param numloci Number of gene genealogies to generate given each pedigree. Each individual has four alleles at each locus.
//' @param max2line Assumed number of 2-line branches at top of tree. In our manuscript, this is the r value.
//' @param s Probability an individual is produced by self-fertilization. Value may range from 0 to 1, however it cannot be equal to one.
//' @param alpha Probability of double reduction.  Value may range from 0 to 1.
//' @examples
//' out <- tetraploid_sfs(samplesize = 10,
//'                       numpedigrees = 1,
//'                       numloci = 100,
//'                       max2lines = 4,
//'                       s = 0.5,
//'                       alpha = 0.01)
//' @returns 	List of values, including: samplesize, numpedigrees, numloci, max2lines, s, alpha, SFSs: Conditional SFS for each pedigree, and margSFS.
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








