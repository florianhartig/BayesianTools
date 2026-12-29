
// [[Rcpp::depends(Rcpp)]]
#include <Rcpp.h>
using namespace Rcpp;


// added to R_init_BayesianTools() by Rcpp: .Call() needs the registered R objects, not character strings (NOTE of the CRAN checks with R-devel)
// [[Rcpp::init]]
void forceSymbols(DllInfo *dll){
  R_forceSymbols(dll, TRUE);
}


//' Internal C++ implementation of the VSEM model
//' @description Internal C++ implementation used by \code{\link{VSEM}}; call \code{VSEM()} instead.
//' @param par parameter vector
//' @param PAR 	Photosynthetically active radiation (PAR) MJ /m2 /day
//' @return numeric matrix without column names, one row per day; the columns are NEE, Cv, Cs and Cr (named by VSEM())
//' @examples
//' vsemC(VSEMgetDefaults()$best, VSEMcreatePAR(1:5))
//' @seealso \code{\link{VSEM}}
//' @keywords internal
//' @export
// [[Rcpp::export]]
NumericMatrix vsemC(NumericVector par, NumericVector PAR){
    
  if (par.size() < 11) stop("vsemC needs 11 parameters, but par has %i", (int) par.size());

  int numObs = PAR.size();

  // Parameter definitions
  
  double KEXT  = par[0];
  double LAR   = par[1];
  double LUE   = par[2];
  double GAMMA = par[3];
  double tauV  = par[4];
  double tauS  = par[5];
  double tauR  = par[6]; // 1440;
  double Av    = par[7]; //0.5;
  double Cv    = par[8]; //3.0;
  double Cs    = par[9]; //15;
  double Cr    = par[10]; //3.0r;
  double G;
  double NEE;
  double NPP;
  double fV, fR, fS;
  
  NumericMatrix out(numObs, 4);
  
  for (int i = 0; i < numObs; ++i){
    G   = PAR[i] * LUE * (1 - exp(-KEXT*LAR*Cv)) ;
    NPP = (1-GAMMA)*G;
    // explicit Euler step: turnover from the pools at the start of the day, so the carbon balance closes
    fV  = Cv/tauV;
    fR  = Cr/tauR;
    fS  = Cs/tauS;
    Cv  = Cv + Av*NPP - fV;
    Cr  = Cr + (1.0-Av)*NPP - fR;
    Cs  = Cs + fR + fV - fS;
    NEE = (fS + GAMMA*G) - G;
    out(i,0) = NEE;
    out(i,1) = Cv;
    out(i,2) = Cs;
    out(i,3) = Cr;
  }
  
  return out;
}