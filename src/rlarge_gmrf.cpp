// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include <Rcpp.h>

#ifdef _OPENMP
#include <omp.h>
#endif

const double xieps = 0.0001;

// [[Rcpp::export(.rlargegmrfld0)]]
double rlargegmrfld0(arma::mat pars, arma::field<arma::mat> yc, arma::field<arma::mat> wc)
{
  
int n = yc.n_rows; // number of locations
int m, r;
    
double nllh = 0.0;

double mu, lpsi, txi, xi;
arma::mat yv, wv;
arma::rowvec y, w, ee1;

for (int j=0; j < n; j++) {
      
  mu = pars(0, j);
  lpsi = pars(1, j);
  txi = pars(2, j);
  xi = 1.5 / (1.0 + exp(-txi)) - 1.0;
  const double scale = exp(lpsi);
  const double inverse_shape = 1.0 / xi;
  const double log_coefficient = inverse_shape + 1.0;
  
  m = yc(j).n_rows; // number of obs
  r = yc(j).n_cols; // number of order statistics
  yv = yc(j);
  wv = wc(j);
  
  for (int k=0; k < m; k++) {
    
    y = yv.row(k);
    w = wv.row(k);
    // last finite order statistic in this block; skip blocks with none
    int rr = r - 1;
    while (rr >= 0 && !std::isfinite(y[rr])) rr--;
    if (rr < 0) continue;
    
    ee1 = xi * (y - mu) / scale;
    
    for (int l=0; l < r; l++) {
      
      if (std::isfinite(y(l))) {
      
        if (ee1(l) <= -1.0) {
        
          return 1e20;
        
        } else {
        
          nllh += w(l) * (lpsi + log_coefficient * log1p(ee1(l)));
        
        }

      }
    
    }
    
    nllh += w[rr] * R_pow(1 + ee1[rr], -inverse_shape);
    
  }
  
}

return(nllh);

}

// [[Rcpp::export(.rlargegmrfld12)]]
arma::mat rlargegmrfld12(arma::mat pars, arma::field<arma::mat> yc, arma::field<arma::mat> wc)
{
  
  int n = yc.n_rows; // number of locations
  int m, r;
  
  double mu, lpsi, txi;
  
  arma::mat yv, wv;
  arma::rowvec y, w, ee1;
  
  double ee7, ee8, ee9;
  double ee10, ee11, ee13, ee14, ee15, ee16, ee17, ee18;
  double ee20, ee25, ee26, ee29, ee32, ee33;
  
  arma::mat out = arma::mat(n, 9, arma::fill::zeros);
  
  for (int j=0; j < n; j++) {
    
    mu = pars(0, j);
    lpsi = pars(1, j);
    txi = pars(2, j);
    const double ee2 = exp(-txi);
    const double ee3 = 1 + ee2;
    const double ee5 = 1.5/ee3 - 1;
    const double ee6 = exp(lpsi);
    const double inverse_shape = 1/ee5;
    const double ee12 = 1 + inverse_shape;
    const double inverse_shape_plus_two = inverse_shape + 2;
    const double link_denom_squared = R_pow(ee3, 2);
    const double shape_squared = R_pow(ee5, 2);
    const double scale_squared = R_pow(ee6, 2);
    const double shape_weight = ee12 * ee5;
    const double ee24 = link_denom_squared * ee5;
    const double ee30 = ee3 * ee5;
    const double ee31 = link_denom_squared * ee6;
//    xi = 1.5 / (1.0 + exp(-txi)) - 1.0;
    
    m = yc(j).n_rows; // number of obs
    r = yc(j).n_cols; // number of order statistics
    yv = yc(j);
    wv = wc(j);
    
    for (int k=0; k < m; k++) {
      
      y = yv.row(k);
      w = wv.row(k);
      // last finite order statistic in this block; skip blocks with none
      int rr = r - 1;
      while (rr >= 0 && !std::isfinite(y[rr])) rr--;
      if (rr < 0) continue;
      
      for (int l=0; l < r; l++) {
        
      if (std::isfinite(y(l))) {

        ee7 = y(l) - mu;
        ee8 = ee5 * ee7;
        ee9 = ee8/ee6;
        ee10 = ee9 + 1;
        ee11 = ee10 * ee6;
        ee14 = ee8/ee11;
        ee17 = ee10 * link_denom_squared * ee6;
        ee18 = (ee12 * (1.5 - 1.5 * ee14) - 1.5/ee5) * ee2;
        ee20 = log1p(ee9);

        out(j, 0) += w(l) * (-(shape_weight/ee11));
        out(j, 1) += w(l) * (1 - shape_weight * ee7/ee11);
        out(j, 2) += w(l) * ((1.5 * (ee12 * ee7/ee11) - 1.5 * (ee20/shape_squared)) *
          ee2/link_denom_squared);
        out(j, 3) += w(l) * (-(ee12 * shape_squared/(R_pow(ee10, 2) * scale_squared)));
        out(j, 4) += w(l) * ((1 - ee14) * ee12 * ee5/ee11);
        out(j, 5) += w(l) * (-(ee18/ee17));
        out(j, 6) += w(l) * (-((ee14 - 1) * ee12 * ee5 * ee7/ee11));
        out(j, 7) += w(l) * (-(ee18 * ee7/ee17));
        out(j, 8) += w(l) * (-(((((2.25 * (ee7/(ee10 * ee3 * ee6)) - 3) * ee2/
          ee3 + 1.5) * ee12 + 2.25 * (ee2/(link_denom_squared * shape_squared))) * ee7/ee11 +
            (2.25 * (ee2 * ee7/ee17) - ((4.5/(ee3 * ee5) - 3) * ee2/ee3 +
            1.5) * ee20)/shape_squared) * ee2/link_denom_squared));
            
        }
    
      }
        
          ee7 = y[rr] - mu;
          ee9 = ee5 * ee7/ee6;
          ee11 = ee9 + 1;
          ee13 = R_pow(ee11, ee12);
          ee15 = log1p(ee9);
          ee16 = R_pow(ee11, inverse_shape_plus_two);
          ee17 = ee16 * ee6;
          ee18 = ee13 * ee6;
          ee20 = R_pow(ee11, inverse_shape);
          ee25 = (1.5 * (ee15/(ee13 * shape_squared)) - 1.5 * (ee12 * ee7/ee17)) * ee2;
          ee26 = ee7/ee18;
          ee29 = shape_weight * ee7/ee17;
          ee32 = (1.5 * (ee15/(ee20 * ee5)) - 1.5 * ee26) * ee2;
          ee33 = 1/ee13;

          out(j, 0) += w[rr] * (1/ee18);
          out(j, 1) += w[rr] * (ee26);
          out(j, 2) += w[rr] * (ee32/ee24);
          out(j, 3) += w[rr] * (shape_weight/(ee16 * scale_squared));
          out(j, 4) += w[rr] * ((ee29 - ee33)/ee6);
          out(j, 5) += w[rr] * (ee25/ee31);
          out(j, 6) += w[rr] * (-((ee33 - ee29) * ee7/ee6));
          out(j, 7) += w[rr] * (ee25 * ee7/ee31);
          out(j, 8) += w[rr] * (((((2.25/ee30 - 3) * ee2/ee3 + 1.5)/ee13 - 1.5 *
            (ee25/link_denom_squared)) * ee7/ee6 + ((2.25 * (ee2 * ee7/(ee11 * link_denom_squared *
            ee6)) - ((4.5/ee30 - 3) * ee2/ee3 + 1.5) * ee15)/ee20 + 1.5 *
            (ee32 * ee15/ee24))/ee5) * ee2/ee24);
          
    }
    
  }
  
  return out;
  
}

// [[Rcpp::export(.rlargegmrfld0_omp)]]
double rlargegmrfld0_omp(const arma::mat& pars, const arma::field<arma::mat>& yc, const arma::field<arma::mat>& wc, int threads = 0)
{
  
  int n = yc.n_rows; // number of locations

  // Set up OpenMP threads
#ifdef _OPENMP
  if (threads == 0) {
    threads = omp_get_max_threads();
  }
  omp_set_num_threads(threads);
#endif
  
  double nllh = 0.0;

#pragma omp parallel reduction(+:nllh)
{

  double mu, lpsi, txi, xi;
  arma::rowvec y, w, ee1;

  #pragma omp for schedule(static)
  for (int j=0; j < n; j++) {
    
    mu = pars(0, j);
    lpsi = pars(1, j);
    txi = pars(2, j);
    xi = 1.5 / (1.0 + exp(-txi)) - 1.0;
    const double scale = exp(lpsi);
    const double inverse_shape = 1.0 / xi;
    const double log_coefficient = inverse_shape + 1.0;
    const arma::mat& yv = yc(j);
    const arma::mat& wv = wc(j);
    int m = yv.n_rows; // number of obs
    int r = yv.n_cols; // number of order statistics
    
    double local_nllh = 0.0;

    for (int k=0; k < m; k++) {
      
      y = yv.row(k);
      w = wv.row(k);
      // last finite order statistic in this block; skip blocks with none
      int rr = r - 1;
      while (rr >= 0 && !std::isfinite(y[rr])) rr--;
      if (rr < 0) continue;
      bool bad = false;
      
      ee1 = xi * (y - mu) / scale;
      
      for (int l=0; l < r; l++) {
        
        if (std::isfinite(y[l])) {
          
          if (ee1[l] <= -1.0) {
            
            local_nllh += 1e20;
            bad = true;
            break;
            
          } else {
            
            local_nllh += w[l] * (lpsi + log_coefficient * std::log1p(ee1[l]));
            
          }
          
        }
        
      }
      
      if (!bad) local_nllh += w[rr] * std::pow(1 + ee1[rr], -inverse_shape);
      
    }
    
    nllh += local_nllh;
    
  }}
  
  return nllh;
  
}

// [[Rcpp::export(.rlargegmrfld12_omp)]]
arma::mat rlargegmrfld12_omp(const arma::mat& pars, const arma::field<arma::mat>& yc, const arma::field<arma::mat>& wc, int threads = 0)
{
  
  int n = yc.n_rows; // number of locations

  // Set up OpenMP threads
#ifdef _OPENMP
  if (threads == 0) {
    threads = omp_get_max_threads();
  }
  omp_set_num_threads(threads);
#endif
  
  arma::mat out = arma::mat(n, 9, arma::fill::zeros);
  
#pragma omp parallel
{
  
  double mu, lpsi, txi;
  arma::rowvec y, w, ee1;

  double ee7, ee8, ee9;
  double ee10, ee11, ee13, ee14, ee15, ee16, ee17, ee18;
  double ee20, ee25, ee26, ee29, ee32, ee33;
  
#pragma omp for schedule(static)
  for (int j=0; j < n; j++) {
    
    mu = pars(0, j);
    lpsi = pars(1, j);
    txi = pars(2, j);
    const double ee2 = exp(-txi);
    const double ee3 = 1 + ee2;
    const double ee5 = 1.5/ee3 - 1;
    const double ee6 = exp(lpsi);
    const double inverse_shape = 1/ee5;
    const double ee12 = 1 + inverse_shape;
    const double inverse_shape_plus_two = inverse_shape + 2;
    const double link_denom_squared = R_pow(ee3, 2);
    const double shape_squared = R_pow(ee5, 2);
    const double scale_squared = R_pow(ee6, 2);
    const double shape_weight = ee12 * ee5;
    const double ee24 = link_denom_squared * ee5;
    const double ee30 = ee3 * ee5;
    const double ee31 = link_denom_squared * ee6;
//    xi = 1.5 / (1.0 + exp(-txi)) - 1.0;
    
    const arma::mat& yv = yc(j);
    const arma::mat& wv = wc(j);
    int m = yv.n_rows; // number of obs
    int r = yv.n_cols; // number of order statistics
    
    for (int k=0; k < m; k++) {
      
      y = yv.row(k);
      w = wv.row(k);
      // last finite order statistic in this block; skip blocks with none
      int rr = r - 1;
      while (rr >= 0 && !std::isfinite(y[rr])) rr--;
      if (rr < 0) continue;
      
      for (int l=0; l < r; l++) {
        
        if (std::isfinite(y[l])) {
          
          ee7 = y(l) - mu;
          ee8 = ee5 * ee7;
          ee9 = ee8/ee6;
          ee10 = ee9 + 1;
          ee11 = ee10 * ee6;
          ee14 = ee8/ee11;
          ee17 = ee10 * link_denom_squared * ee6;
          ee18 = (ee12 * (1.5 - 1.5 * ee14) - 1.5/ee5) * ee2;
          ee20 = log1p(ee9);
          
          out(j, 0) += w[l] * (-(shape_weight/ee11));
          out(j, 1) += w[l] * (1 - shape_weight * ee7/ee11);
          out(j, 2) += w[l] * ((1.5 * (ee12 * ee7/ee11) - 1.5 * (ee20/shape_squared)) *
            ee2/link_denom_squared);
          out(j, 3) += w[l] * (-(ee12 * shape_squared/(R_pow(ee10, 2) * scale_squared)));
          out(j, 4) += w[l] * ((1 - ee14) * ee12 * ee5/ee11);
          out(j, 5) += w[l] * (-(ee18/ee17));
          out(j, 6) += w[l] * (-((ee14 - 1) * ee12 * ee5 * ee7/ee11));
          out(j, 7) += w[l] * (-(ee18 * ee7/ee17));
          out(j, 8) += w[l] * (-(((((2.25 * (ee7/(ee10 * ee3 * ee6)) - 3) * ee2/
            ee3 + 1.5) * ee12 + 2.25 * (ee2/(link_denom_squared * shape_squared))) * ee7/ee11 +
              (2.25 * (ee2 * ee7/ee17) - ((4.5/(ee3 * ee5) - 3) * ee2/ee3 +
              1.5) * ee20)/shape_squared) * ee2/link_denom_squared));
          
        }
        
      }
      
      ee7 = y[rr] - mu;
      ee9 = ee5 * ee7/ee6;
      ee11 = ee9 + 1;
      ee13 = R_pow(ee11, ee12);
      ee15 = log1p(ee9);
      ee16 = R_pow(ee11, inverse_shape_plus_two);
      ee17 = ee16 * ee6;
      ee18 = ee13 * ee6;
      ee20 = R_pow(ee11, inverse_shape);
      ee25 = (1.5 * (ee15/(ee13 * shape_squared)) - 1.5 * (ee12 * ee7/ee17)) * ee2;
      ee26 = ee7/ee18;
      ee29 = shape_weight * ee7/ee17;
      ee32 = (1.5 * (ee15/(ee20 * ee5)) - 1.5 * ee26) * ee2;
      ee33 = 1/ee13;
      
      out(j, 0) += w[rr] * (1/ee18);
      out(j, 1) += w[rr] * (ee26);
      out(j, 2) += w[rr] * (ee32/ee24);
      out(j, 3) += w[rr] * (shape_weight/(ee16 * scale_squared));
      out(j, 4) += w[rr] * ((ee29 - ee33)/ee6);
      out(j, 5) += w[rr] * (ee25/ee31);
      out(j, 6) += w[rr] * (-((ee33 - ee29) * ee7/ee6));
      out(j, 7) += w[rr] * (ee25 * ee7/ee31);
      out(j, 8) += w[rr] * (((((2.25/ee30 - 3) * ee2/ee3 + 1.5)/ee13 - 1.5 *
        (ee25/link_denom_squared)) * ee7/ee6 + ((2.25 * (ee2 * ee7/(ee11 * link_denom_squared *
        ee6)) - ((4.5/ee30 - 3) * ee2/ee3 + 1.5) * ee15)/ee20 + 1.5 *
        (ee32 * ee15/ee24))/ee5) * ee2/ee24);
      
    }
    
  }}
  
  return out;
  
}

