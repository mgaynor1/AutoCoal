#ifndef SHAREDTETRAPLOID_H
#define SHAREDTETRAPLOID_H


// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;

int geometricdev(double p);
double exponentialdev(void);
struct Tree;
Tree InitializeTreeIdx(int numlineages);
Tree MakeKingmanTree(int numlineages, Tree intree);
Rcpp::List tree_to_R(const Tree& tr);
Rcpp::List initialize_tree_idx(int numlineages);
Rcpp::List make_kingman_tree(int numlineages);
arma::vec CountSiteFreqLengths(int numseqs, const Tree& intree);
double TotalTreeLength(int numseqs, const Tree& intree);
arma::vec IBDprobCalc(double s, double a);
arma::mat SetM2k(double a, int k);
double setf1(double s, double a);
double setf2(double s, double a);
double BennettF(double s, double a);
arma::mat setP2(double s, double a);
arma::mat SetM4cap(arma::mat H, arma::mat J);;
arma::vec SetM4k1(double alpha, int k);
arma::mat Multiply4by4(const arma::mat& mat1, const arma::mat& mat2);
arma::mat Average4by4(const arma::mat& mat1, const arma::mat& mat2);
Rcpp::List makekvalues(double s, int toplevel, arma::vec numksthislevel);
std::vector<arma::vec> makeVectors(int numpedigrees, int numseqs);
arma::vec trimTrailingZeros(arma::vec v, double tol = 1e-12);

#endif
