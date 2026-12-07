#' Control Parameters for evgmrf Model Optimization
#'
#' Define convergence thresholds, finite difference structures, and regularisation 
#' adjustments for the internal numerical solvers used by \code{\link{evgmrf}}.
#'
#' @param eps A numeric value specifying the convergence tolerance for the 
#'   inner optimization loop. Defaults to \code{5e-3}.
#' @param it0 An integer setting the maximum number of initial iterations 
#'   allowed for the primary optimization routine. Defaults to \code{20}.
#' @param step_size A numeric value defining the step size scaling factor 
#'   applied during optimization line searches. Defaults to \code{0.2}.
#' @param reml_eps A numeric value specifying the convergence tolerance for 
#'   the Restricted Maximum Likelihood (REML) outer loop. Defaults to \code{5e-3}.
#' @param reml_direction A character string or vector detailing the numerical 
#'   differentiation scheme used to evaluate REML parameter gradients. Supported 
#'   options are \code{"forward"}, \code{"backward"}, \code{"central"}, or 
#'   \code{"ad-hoc"}. If \code{"ad-hoc"} is selected, a backward difference is chosen 
#'   for parameters greater than 1, and a forward difference is applied otherwise. 
#'   Defaults to \code{"ad-hoc"}.
#' @param reml_steptol A numeric value defining the minimum step length tolerance 
#'   for REML updates. Defaults to \code{1e-4}.
#' @param reml_stepmax A numeric value specifying the maximum permissible step 
#'   length taken during a single REML update iteration. Defaults to \code{2.5}.
#' @param reml_itlim An integer setting the hard iteration limit for the REML 
#'   optimization process. Defaults to \code{100}.
#' @param reml_gradtol A scalar setting the gradient tolerance for the REML 
#'   optimization process. Defaults to \code{1e-2}.
#' @param reml_dgradtol A scalar setting the gradient tolerance difference 
#'   over four iterations for the REML optimization process. Defaults to \code{1e-4}.
#' @param reml_fntol A scalar setting the function tolerance for the REML 
#'   optimization process. Defaults to \code{1e-6}.
#' @param reml_safe Logical; if \code{TRUE} (the default), the outer BFGS
#'   iterations keep a step that lowers the REML criterion even if it fails the
#'   curvature condition for updating the inverse Hessian approximation,
#'   skipping the update, and, instead of stopping with a large gradient, reset
#'   the approximation to a scaled identity and continue, up to five times.
#'   With \code{FALSE}, such steps are rejected.
#' @param reml_probit_max A positive number: the probit-scale hyper-parameters
#'   (\code{rho}) are restricted to \eqn{[-m, m]} on the probit
#'   scale during the outer iterations, i.e. to \eqn{[\Phi(-m), \Phi(m)]}, with
#'   \eqn{m} this value. This stops them running off to a boundary, where the
#'   criterion is flat, and a parameter at a bound is treated as converged.
#'   Defaults to \code{6}; \code{Inf} removes the bounds.
#' @param reml_lognu_max A positive number: the weights \code{nu} of the higher
#'   orders in an additive combination of orders, which are estimated on the
#'   log scale, are restricted to \eqn{[-m, m]} on that scale during the outer
#'   iterations, i.e. to \eqn{[e^{-m}, e^{m}]}, with \eqn{m} this value.
#'   Defaults to \code{10}.
#' @param reml_hyperprior \code{NULL} (the default) or a numeric vector
#'   \code{c(a, b)} of values of at least 1: a Beta(a, b) prior on each
#'   \code{rho} hyper-parameter, which is added to the criterion minimised by the
#'   outer iterations, as a function of \code{rho} itself. Values close to 1,
#'   e.g. \code{c(1.01, 1.01)}, act as a weak barrier away from 0 and 1. The
#'   restricted log-likelihood returned and printed does not include it.
#' @param reml_alpha0 A scalar setting the initial line search multiplier for the REML 
#'   optimization process. Defaults to \code{1}.    
#' @param reml_rho0 A scalar setting the multiplicative rate at which the line search 
#'   multiplier is reduced for the REML optimization process. Defaults to \code{0.5}.    
#' @param line_search_mult A multiplier for the step when line searches take
#'   place. Defaults to \code{1}.
#' @param inner_optim A character string selecting the linear algebraic solver 
#'   for inner loop parameters; defaults to \code{"chol"} (which calls a wrapper
#'   to \code{Eigen::SimplicialLLT}). If explicitly set to \code{"Cholesky"}, 
#'   \code{super} is automatically forced to \code{TRUE} and \code{Matrix::Cholesky}
#'   is used with \code{super = TRUE}. Only recommended with \code{Matrix(>=1.8-0)}.
#' @param phi.tol Bounds the \code{rho} parameters of \code{"car"} and
#'   \code{"bym2"} models away from 0 and 1. Defaults to \code{1e-5}. (It no longer
#'   sets the small ridge that makes intrinsic structure matrices proper, which is
#'   now fixed at \code{1e-9}, so that it doesn't affect the restricted likelihood.)
#' @param grad_mult A numeric penalty coefficient applied during outer REML optimization. 
#'   If any unpenalised inner optimization gradient coordinate exceeds an absolute 
#'   threshold of 1, this value is added directly as a discrete penalty to the objective 
#'   function score. Defaults to \code{0}.
#' @param par_mult A numeric scaling factor controlling an L2 ridge regularisation penalty 
#'   that shrinks outer REML parameters toward their target baseline vectors. 
#'   Defaults to \code{0.1}.
#' @param update Logical; indicates whether spatial weight structures should be 
#'   iteratively updated during convergence passes. Defaults to \code{FALSE}.
#' @param openmp Logical; toggles whether matrix solving routines exploit multi-core 
#'   CPU parallelism via OpenMP extensions. Defaults to \code{FALSE}.
#' @param threads An integer specifying the target system CPU core thread allocation limit 
#'   used if \code{openmp = TRUE}. A value of \code{0} defaults to system automatic selection.
#' @param perturb.tol A numeric baseline ridge penalty added directly to the diagonal of 
#'   near-singular Hessian matrices to guarantee positive-definiteness during standard 
#'   Cholesky factorization loops. Defaults to \code{1e-2}.
#' @param perturb.mult A scaling multiplier used to exponentially step up the diagonal 
#'   \code{perturb.tol} ridge penalty during iterative Cholesky factorization failures. 
#'   Defaults to \code{5}.
#' @param refine.inits Logical; if \code{TRUE}, initial values for parameters are refined 
#'   using a diagonal quasi-Newton method. Defaults to \code{FALSE}.
#' 
#' @details 
#' Defining explicit arguments simplifies code verification and surfaces automatic 
#' variable completions during interactive package sessions.
#'
#' @return A structured, named \code{list} encompassing all validated logical indicators, 
#'   character frameworks, and numeric convergence boundaries.
#' 
#' @seealso \code{\link{evgmrf}}
#'
#' @examples
#' # Generate default tuning structures
#' config <- evgmrf.control()
#' 
#' # Configure custom parallel threads and adjust the parameter shrinkage weight
#' custom_config <- evgmrf.control(openmp = TRUE, threads = 4, par_mult = 0.5)
#' 
#' @export
evgmrf.control <- function(eps = 5e-3, it0 = 20, step_size = 0.2, reml_eps = 5e-3, 
                           reml_direction = 'ad-hoc', reml_steptol = 1e-4, 
                           reml_stepmax = 2.5, reml_itlim = 1e2, reml_gradtol = 1e-2,
                           reml_dgradtol = 1e-4, reml_fntol = 1e-6, reml_alpha0 = 1,
                           reml_rho0 = .1, reml_safe = TRUE, reml_probit_max = 6, reml_lognu_max = 10,
                           reml_hyperprior = NULL,
                           line_search_mult = 1,
                           inner_optim = 'chol',
                           phi.tol = 1e-5, grad_mult = 0, par_mult = .1, 
                           update = FALSE, openmp = FALSE, threads = 0, 
                           perturb.tol = 1e-2, perturb.mult = 5,
                           refine.inits = FALSE) {
  
  # 1. Gather all explicit configurations into a named list
  out <- list(
    eps = eps, it0 = it0, step_size = step_size, reml_eps = reml_eps, 
    reml_direction = reml_direction, reml_steptol = reml_steptol, 
    reml_stepmax = reml_stepmax, reml_itlim = reml_itlim, 
    reml_gradtol = reml_gradtol, reml_fntol = reml_fntol, reml_dgradtol = reml_dgradtol,
    reml_alpha0 = reml_alpha0, reml_rho0 = reml_rho0, reml_safe = reml_safe,
    reml_probit_max = reml_probit_max, reml_lognu_max = reml_lognu_max,
    reml_hyperprior = reml_hyperprior,
    line_search_mult = line_search_mult, inner_optim = inner_optim,
    phi.tol = phi.tol, grad_mult = grad_mult, par_mult = par_mult, 
    update = update, openmp = openmp, threads = threads, 
    perturb.tol = perturb.tol, perturb.mult = perturb.mult, 
    refine.inits = refine.inits
  )
  
  out
}
