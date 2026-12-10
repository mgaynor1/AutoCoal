// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
#include <math.h>
#include <stdlib.h>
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
    /*k = int((log(1.0 - R::runif()))/log(1.0-p));*/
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
Tree InitializeTreeIdx(const int numlineages){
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
Tree MakeKingmanTree(const int numlineages, Tree intree){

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
Rcpp::List make_kingman_tree(const int numlineages) {
  Tree tr = InitializeTreeIdx(numlineages);
  Tree king = MakeKingmanTree(numlineages, tr);
  return  Rcpp::List::create(Rcpp::Named("Initial Tree") = tree_to_R(tr),
                             Rcpp::Named("Kingman Tree") =  tree_to_R(king));
}

/* CountSiteFreqLengths_idx */
/* This SFS is the number of tips */
arma::vec CountSiteFreqLengths(const int numseqs, const Tree& intree) {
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
double TotalTreeLength(const int numseqs, const Tree& intree){
  double Ttot = 0.0;
  int root = intree.root;

  for (int x = 0; x < root; ++x) {
    int p = intree.anc(x);
    Ttot += intree.time(p) - intree.time(x);
  }

  return Ttot;
}


//' @title Identity by decent probability calculation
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
 arma::vec IBDprobCalc(const double s, const double a) {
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
arma::mat SetM2k(const double a, const int k){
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
double setf1(const double s, const double a){
  return((s + (6.0*a)-(4.0*s*a))/(4.0-(3.0*s)+(2.0*a)));
}

// @description Probability of coalescence for two lineages in the different gamete.
// @param a probability of double reduction, or alpha.
// @param s selfing rate.
double setf2(const double s, const double a){
  return((s + (2.0*s*a))/(4.0-(3.0*s)+(2.0*a)));
}

//' @title Bennett's F calculation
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
double BennettF(const double s, const double a){
   double ff1 = (setf1(s, a)*(1.0/3.0));
   double ff2 = (setf2(s, a)*(2.0/3.0));
   return(ff1 + ff2);
 }

// @description Mohle's P for the 2-lined process.
// @param a probability of double reduction, or alpha.
// @param s selfing rate.
arma::mat setP2(const double s, const double a){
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
// @param J matrix for parent J. 4 by 4 transition matrix from the 2-line process.
arma::mat SetM4cap(const arma::mat H, const arma::mat J){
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
arma::vec SetM4k1(const double alpha, const int k){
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
  return mat1 * mat2;
}

/* arma::mat matprod(4,4, arma::fill::zeros);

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
} */

/*  Average4by4 */
arma::mat Average4by4(const arma::mat& mat1, const arma::mat& mat2) {
  return (0.5 * (mat1 + mat2));
}

// @title 4-line transition matrix
// @description An 8 by 14 matrix representing the 8 states expected when s = 0, and the 14 states after outcrossing.
// @param a probability of double reduction, or alpha.
// @param toplevel sampling. Must be an interger.
Rcpp::List makekvalues(const double s, const int toplevel, const arma::vec numksthislevel){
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

std::vector<arma::vec> makeVectors(const int numpedigrees, const int numseqs) {
  std::vector<arma::vec> out(numpedigrees);
  for (int i = 0; i < numpedigrees; i++) {
    out[i] = arma::zeros<arma::vec>(numseqs);
  }
  return out;
}


arma::vec trimTrailingZeros(arma::vec v, const double tol = 1e-12){
  arma::uword last = v.n_elem;
  while (last > 0 && std::abs(v(last - 1)) <= tol)
    --last;

  v.resize(last);
  return v;
}
