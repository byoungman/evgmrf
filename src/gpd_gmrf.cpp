// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include <array>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct ShapeScale {
  double log_scale;
  double scale;
  double shape_exp;
  double shape_denom;
  double shape_link;
  double shape;
  double inverse_shape;
  double exponent_plus_one;

  ShapeScale(double log_scale, double transformed_shape)
    : log_scale(log_scale), scale(std::exp(log_scale)),
      shape_exp(std::exp(-transformed_shape)), shape_denom(1.0 + shape_exp),
      shape_link(1.5 / shape_denom), shape(shape_link - 1.0),
      inverse_shape(1.0 / shape), exponent_plus_one(1.0 + inverse_shape) {}
};

struct ShapeDerivatives : ShapeScale {
  double shape_squared;
  double denom_squared;
  double shape_times_denom;
  double rank_curvature;
  double rank_curvature_term;

  ShapeDerivatives(double log_scale, double transformed_shape)
    : ShapeScale(log_scale, transformed_shape),
      shape_squared(shape * shape),
      denom_squared(shape_denom * shape_denom),
      shape_times_denom(shape * shape_denom),
      rank_curvature((4.5 / shape_times_denom - 3.0) * shape_exp / shape_denom + 1.5),
      rank_curvature_term(2.25 * (shape_exp / (denom_squared * shape_squared))) {}
};

constexpr double invalid_objective = 1e20;

#ifdef _OPENMP
int likelihood_threads(int threads) {
  return threads > 0 ? threads : omp_get_max_threads();
}
#endif

bool add_site_objective(const ShapeScale& terms, const arma::vec& y,
                        const arma::vec& w, double& nllh) {
  for (arma::uword obs = 0; obs < y.n_elem; ++obs) {
    if (!std::isfinite(y[obs])) continue;
    const double offset = terms.shape * y[obs] / terms.scale;
    if (offset <= -1.0) return false;
    nllh += w[obs] * (terms.log_scale + terms.exponent_plus_one * std::log1p(offset));
  }
  return true;
}

std::array<double, 5> observation_derivatives(
    double y, double weight, double shape_y, double offset, const ShapeDerivatives& terms) {
  const double support = 1.0 + offset;
  const double support_scale = support * terms.scale;
  const double y_weight = y * terms.exponent_plus_one;
  const double shape_weight = y_weight * terms.shape;
  const double log_support = std::log1p(offset);
  std::array<double, 5> out;
  out[0] = weight * (1.0 - shape_weight / support_scale);
  out[1] = weight * ((1.5 * (y_weight / support_scale) -
                      1.5 * (log_support / terms.shape_squared)) *
                     terms.shape_exp / terms.denom_squared);
  const double support_denom_scale = terms.denom_squared * support * terms.scale;
  const double shape_fraction = shape_y / support_scale;
  const double rank_shape =
    (2.25 * (y / (terms.shape_denom * support * terms.scale)) - 3.0) *
    terms.shape_exp / terms.shape_denom + 1.5;
  out[2] = weight * (-(shape_weight * (shape_fraction - 1.0) / support_scale));
  out[3] = weight *
    (-(y * (terms.exponent_plus_one * (1.5 - 1.5 * shape_fraction) - 1.5 / terms.shape) *
       terms.shape_exp / support_denom_scale));
  out[4] = weight *
    (-(((2.25 * (y * terms.shape_exp / support_denom_scale) -
         terms.rank_curvature * log_support) / terms.shape_squared +
        y * (rank_shape * terms.exponent_plus_one + terms.rank_curvature_term) / support_scale) *
       terms.shape_exp / terms.denom_squared));
  return out;
}

arma::mat derivatives(const arma::mat& pars, const arma::field<arma::vec>& yc,
                      const arma::field<arma::vec>& wc, int threads, bool check_support) {
  const arma::uword sites = yc.n_rows;
  arma::mat out(sites, 5, arma::fill::none);
  int invalid = 0;
#ifdef _OPENMP
  const int team_size = likelihood_threads(threads);
#pragma omp parallel for if(team_size > 1) num_threads(team_size) schedule(static) reduction(|:invalid)
#endif
  for (arma::uword site = 0; site < sites; ++site) {
    const ShapeDerivatives terms(pars(0, site), pars(1, site));
    const arma::vec& y = yc(site);
    const arma::vec& w = wc(site);
    std::array<double, 5> total{};
    for (arma::uword obs = 0; obs < y.n_elem; ++obs) {
      if (!std::isfinite(y[obs])) continue;
      const double shape_y = y[obs] * terms.shape;
      const double offset = shape_y / terms.scale;
      if (check_support && offset <= -1.0) {
        invalid = 1;
        break;
      }
      const auto values = observation_derivatives(y[obs], w[obs], shape_y, offset, terms);
      for (arma::uword col = 0; col < total.size(); ++col) total[col] += values[col];
    }
    for (arma::uword col = 0; col < total.size(); ++col) out(site, col) = total[col];
  }
  if (invalid) out.zeros();
  return out;
}

double parallel_objective(const arma::mat& pars, const arma::field<arma::vec>& yc,
                          const arma::field<arma::vec>& wc, int threads) {
  double nllh = 0.0;
  int invalid = 0;
#ifdef _OPENMP
  const int team_size = likelihood_threads(threads);
#pragma omp parallel for if(team_size > 1) num_threads(team_size) schedule(static) reduction(+:nllh) reduction(|:invalid)
#endif
  for (arma::uword site = 0; site < yc.n_rows; ++site) {
    double site_nllh = 0.0;
    if (!add_site_objective(ShapeScale(pars(0, site), pars(1, site)),
                            yc(site), wc(site), site_nllh)) invalid = 1;
    nllh += site_nllh;
  }
  return invalid ? invalid_objective : nllh;
}

} // namespace

// [[Rcpp::export(.tgpdgmrfld0)]]
double tgpdgmrfld0(arma::mat pars, arma::field<arma::vec> yc, arma::field<arma::vec> wc)
{
    
int n = yc.n_rows; // number of locations
int m;

double y, w, lpsi, txi, xi;
double ee1;
double nllh = 0.0;

arma::vec yv, wv;

for (int j=0; j < n; j++) {
  
  lpsi = pars(0, j);
  txi = pars(1, j);
  xi = 1.5 / (1.0 + exp(-txi)) - 1.0;
  const double scale = exp(lpsi);
  const double inverse_shape = 1.0 / xi;
  const double log_coefficient = inverse_shape + 1.0;
  
  m = yc(j).size(); // number of obs
  yv = yc(j);
  wv = wc(j);
  
  for (int k=0; k < m; k++) {

    y = yv(k);
    w = wv(k);
    
    if(std::isfinite(y)) {
      
      ee1 = xi * y / scale;
      
      if (ee1 <= -1.0) {
        
        nllh = 1e20;
        break;
        
      } else {
      
        nllh += w * (lpsi + log_coefficient * log1p(ee1));
        
      }
      
    }
    
  } 
  
}


return(nllh);

}

// [[Rcpp::export(.tgpdgmrfld12)]]
arma::mat tgpdgmrfld12(arma::mat pars, arma::field<arma::vec> yc, arma::field<arma::vec> wc)
{
  
  int n = yc.n_rows; // number of locations
  int m;
  
  double y, w, pars1, pars2;
  
  arma::mat out = arma::mat(n, 5, arma::fill::zeros);
  
  double ee7, ee8, ee9;
  double ee10, ee14, ee16, ee17, ee18, ee19;
  
  arma::vec yv, wv;
  
  for (int j=0; j < n; j++) {
    
    pars1 = pars(0, j);
    pars2 = pars(1, j);
    const double ee2 = exp(-pars2);
    const double ee3 = 1 + ee2;
    const double ee5 = 1.5/ee3 - 1;
    const double ee6 = exp(pars1);
    const double ee11 = R_pow(ee3, 2);
    const double ee12 = 1 + 1/ee5;
    const double ee13 = R_pow(ee5, 2);
    
    m = yc(j).size(); // number of obs
    yv = yc(j);
    wv = wc(j);
    
    for (int k=0; k < m; k++) {
      
      y = yv(k);
      w = wv(k);
      
      if(std::isfinite(y)) {
      
        ee7 = y * ee5;
        ee8 = ee7/ee6;
        ee9 = 1 + ee8;
        ee10 = ee9 * ee6;
        ee14 = y * ee12;
        ee16 = ee11 * ee9 * ee6;
        ee17 = log1p(ee8);
        ee18 = ee14 * ee5;
        ee19 = ee7/ee10;
        
        out(j, 0) += w * (1 - ee18/ee10);
        out(j, 1) += w * ((1.5 * (ee14/ee10) - 1.5 * (ee17/ee13)) * ee2/
          ee11);
        out(j, 2) += w * (-(ee18 * (ee19 - 1)/ee10));
        out(j, 3) += w * (-(y * (ee12 * (1.5 - 1.5 * ee19) - 1.5/ee5) * ee2/
          ee16));
        out(j, 4) += w * (-(((2.25 * (y * ee2/ee16) - ((4.5/(ee3 * ee5) -
          3) * ee2/ee3 + 1.5) * ee17)/ee13 + y * (((2.25 * (y/(ee3 *
          ee9 * ee6)) - 3) * ee2/ee3 + 1.5) * ee12 + 2.25 * (ee2/(ee11 *
          ee13)))/ee10) * ee2/ee11));
      
      }
      
    }
    
  }
  
  return out;
  
}

// [[Rcpp::export(.tgpdgmrfldJ)]]
arma::mat tgpdgmrfldJ(arma::mat pars, arma::field<arma::vec> yc, arma::field<arma::vec> wc)
{
  
  int n = yc.n_rows; // number of locations
  int m = yc(0).size();
  
  double y, w, pars1, pars2;
  
  arma::mat h = arma::mat(n, 3, arma::fill::zeros);
  arma::cube g = arma::cube(n, m, 2, arma::fill::zeros);

  
  double ee7, ee8, ee9;
  double ee10, ee14, ee16, ee17, ee18, ee19;
  
  arma::vec yv, wv;
  
  for (int j=0; j < n; j++) {
    
    pars1 = pars(0, j);
    pars2 = pars(1, j);
    const double ee2 = exp(-pars2);
    const double ee3 = 1 + ee2;
    const double ee5 = 1.5/ee3 - 1;
    const double ee6 = exp(pars1);
    const double ee11 = R_pow(ee3, 2);
    const double ee12 = 1 + 1/ee5;
    const double ee13 = R_pow(ee5, 2);
    
    m = yc(j).size(); // number of obs
    yv = yc(j);
    wv = wc(j);
    
    for (int k=0; k < m; k++) {
      
      y = yv(k);
      w = wv(k);
      
      if(std::isfinite(y)) {
      
        ee7 = y * ee5;
        ee8 = ee7/ee6;
        ee9 = 1 + ee8;
        ee10 = ee9 * ee6;
        ee14 = y * ee12;
        ee16 = ee11 * ee9 * ee6;
        ee17 = log1p(ee8);
        ee18 = ee14 * ee5;
        ee19 = ee7/ee10;
        
        g(j, k, 0) += w * (1 - ee18/ee10);
        g(j, k, 1) += w * ((1.5 * (ee14/ee10) - 1.5 * (ee17/ee13)) * ee2/
          ee11);
        h(j, 0) += w * (-(ee18 * (ee19 - 1)/ee10));
        h(j, 1) += w * (-(y * (ee12 * (1.5 - 1.5 * ee19) - 1.5/ee5) * ee2/
          ee16));
        h(j, 2) += w * (-(((2.25 * (y * ee2/ee16) - ((4.5/(ee3 * ee5) -
          3) * ee2/ee3 + 1.5) * ee17)/ee13 + y * (((2.25 * (y/(ee3 *
          ee9 * ee6)) - 3) * ee2/ee3 + 1.5) * ee12 + 2.25 * (ee2/(ee11 *
          ee13)))/ee10) * ee2/ee11));
      
      }
      
    }
    
  }
  
  arma::mat G = arma::mat(2 * n, 2 * n, arma::fill::zeros);
  arma::mat Gk;
  arma::vec Gk2;
    
  for (int k=0; k < m; k++) {  
    Gk = g.col(k);
    Gk2 = arma::vectorise(Gk);
    G += Gk2 * Gk2.t();
  }
    
  return G;
  
}

// [[Rcpp::export(.tgpdgmrfld0_omp)]]
double tgpdgmrfld0_omp(arma::mat pars, arma::field<arma::vec> yc,
                      arma::field<arma::vec> wc, int threads = 0) {
  return parallel_objective(pars, yc, wc, threads);
}

// [[Rcpp::export(.tgpdgmrfld0_omp2)]]
double tgpdgmrfld0_omp2(arma::mat pars, arma::field<arma::vec> yc,
                       arma::field<arma::vec> wc, int threads) {
  return parallel_objective(pars, yc, wc, threads);
}

// [[Rcpp::export(.tgpdgmrfld12_omp2)]]
arma::mat tgpdgmrfld12_omp2(arma::mat pars, arma::field<arma::vec> yc,
                           arma::field<arma::vec> wc, int threads) {
  return derivatives(pars, yc, wc, threads, false);
}

// [[Rcpp::export(.tgpdgmrfld0_omp3)]]
double tgpdgmrfld0_omp3(arma::mat pars, arma::field<arma::vec> yc,
                       arma::field<arma::vec> wc, int threads) {
  return parallel_objective(pars, yc, wc, threads);
}

// [[Rcpp::export(.tgpdgmrfld12_omp)]]
arma::mat tgpdgmrfld12_omp(arma::mat pars, arma::field<arma::vec> yc,
                          arma::field<arma::vec> wc, int threads = 0) {
  return derivatives(pars, yc, wc, threads, true);
}
