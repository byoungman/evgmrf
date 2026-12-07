## Cross-validation as a criterion for the hyper-parameters (under development)
##
## Structure: evgmrf(..., criterion = "cv") reaches .evgmrf_cv() through
## .evgmrf_hyper_fit(), which returns what .evgmrf_reml() returns, so that
## the rest of evgmrf() is shared. All cross-validation code is in this file;
## with criterion = "reml", the default, none of it is used.
##
## Units, e.g. years, are held out together: the position of an observation
## within a location's data, i.e. its row in the array or matrix supplied, is
## its unit. Training fits use all observations, with those of the units held
## out down-weighted by holdout.weight, as in cvevgam() in evgam, which keeps
## held-out data within the support of the fitted distribution; the validation
## criterion uses only the held-out units, with weight 1.

#' Control parameters for cross-validation in \code{evgmrf}
#'
#' Options for \code{evgmrf(..., criterion = "cv")}, which is experimental.
#'
#' @param folds An integer: the number of folds if \code{ratio = NULL},
#'   otherwise the number of random training/validation splits. Defaults to
#'   \code{5}.
#' @param ratio \code{NULL} (the default), for K-fold cross-validation with
#'   \code{folds} folds, or a positive scalar giving the ratio of training to
#'   validation units, e.g. \code{4} for 80/20 splits, in which case each of the
#'   \code{folds} splits assigns a random proportion \code{ratio / (1 + ratio)}
#'   of the units to training.
#' @param seed An integer seed for forming the splits, or \code{NULL} (the
#'   default).
#' @param holdout.weight A number in \eqn{[0, 1)}: the weight, relative to their
#'   own, given to held-out observations in each training fit. A small positive
#'   value, such as the default \code{1e-2}, acts as a barrier that keeps
#'   held-out observations within the support of the fitted distribution, where
#'   the support depends on its parameters, as for the GEV with a negative shape.
#'   With \code{0}, held-out observations do not contribute to the training fits.
#' @param gradtol A positive number: the outer optimisation has converged if the
#'   largest absolute element of the criterion's gradient is at most this.
#'   Defaults to \code{5e-2}.
#' @param restarts An integer: the maximum number of times the outer optimisation
#'   is restarted if it stops with the gradient above \code{gradtol}. Defaults
#'   to \code{1}.
#' @param inner.itlim An integer: the iteration limit for retried inner fits.
#'   Defaults to \code{1000}.
#'
#' @return A \code{list} of the above, after checking them.
#'
#' @examples
#' evgmrf.cv.control(folds = 10, seed = 1)
#'
#' @export
evgmrf.cv.control <- function(folds = 5, ratio = NULL, seed = NULL,
                              holdout.weight = 1e-2, gradtol = 5e-2,
                              restarts = 1, inner.itlim = 1e3) {
  if (!is.numeric(folds) || length(folds) != 1 || folds < 2 || folds != round(folds))
    stop("'folds' must be a single integer of at least 2; got ", format(folds), ".")
  if (!is.null(ratio) && (!is.numeric(ratio) || length(ratio) != 1 || !(ratio > 0)))
    stop("'ratio' must be NULL or a single positive number.")
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1))
    stop("'seed' must be NULL or a single number.")
  if (!is.numeric(holdout.weight) || length(holdout.weight) != 1 ||
      holdout.weight < 0 || holdout.weight >= 1)
    stop("'holdout.weight' must be a single number in [0, 1); got ",
         format(holdout.weight), ".")
  if (!is.numeric(gradtol) || length(gradtol) != 1 || !(gradtol > 0))
    stop("'gradtol' must be a single positive number.")
  if (!is.numeric(restarts) || length(restarts) != 1 || restarts < 0)
    stop("'restarts' must be a single non-negative integer.")
  if (!is.numeric(inner.itlim) || length(inner.itlim) != 1 || inner.itlim < 1)
    stop("'inner.itlim' must be a single positive integer.")
  list(folds = folds, ratio = ratio, seed = seed, holdout.weight = holdout.weight,
       gradtol = gradtol, restarts = restarts, inner.itlim = inner.itlim)
}

## chooses the criterion that estimates the hyper-parameters; both return
## list(out, likdata), as .evgmrf_output() expects
.evgmrf_hyper_fit <- function(criterion, lambda0, likdata, likfns, Qd, outer,
                              control, trace, jitter, cv = list(), dat = NULL,
                              family = NULL) {
  if (criterion == 'cv')
    return(.evgmrf_cv(lambda0, likdata, likfns, Qd, outer, control, trace,
                      cv, dat, family))
  .evgmrf_reml(lambda0, likdata, likfns, Qd, outer, control, trace, jitter)
}

## the units of the data: the position of an observation within a location's
## data, which must be the same for all locations with data
.cv_units <- function(dat) {
  m <- unique(vapply(dat$zl[dat$here], NROW, 1L))
  if (length(m) != 1)
    stop("criterion = 'cv' needs data with a time dimension, the same for all ",
         "locations, e.g. a GEV array of annual maxima; ",
         "the data for each location have different numbers of observations.",
         call. = FALSE)
  m
}

## validation units for each split, as logical vectors over the units: K-fold,
## or repeated random splits with a ratio of training to validation units
.cv_splits <- function(m, cvc) {
  if (!is.null(cvc$seed))
    set.seed(cvc$seed)
  if (is.null(cvc$ratio)) {
    if (m < cvc$folds)
      stop("criterion = 'cv' has fewer units (", m, ") than folds (", cvc$folds, ").",
           call. = FALSE)
    fid <- sample(rep_len(seq_len(cvc$folds), m))
    return(lapply(seq_len(cvc$folds), function(f) fid == f))
  }
  nv <- round(m / (1 + cvc$ratio))
  if (nv < 1 || nv >= m)
    stop("'ratio' leaves an empty training or validation set.", call. = FALSE)
  replicate(cvc$folds, seq_len(m) %in% sample(m, nv), simplify = FALSE)
}

## one split's weights, for each location (or NA): for the training fit, those
## of held-out units scaled by holdout.weight; for the validation criterion,
## those of held-out units only. Weights are vectors or, for the r-largest
## family, matrices with a row for each unit
.cv_weights <- function(wl, valid, holdout.weight) {
  train <- ifelse(valid, holdout.weight, 1)
  ## locations with no data have a scalar NA, which is left as it is
  scale_w <- function(w, f) if (length(w) == 1 && is.na(w)) w else w * f
  list(train = lapply(wl, scale_w, f = train),
       valid = lapply(wl, scale_w, f = as.numeric(valid)))
}

## likelihood data for one split: the training fit's and the validation
## criterion's; only the weights differ from those of the fit to all data
.cv_likdata <- function(likdata, w) {
  ltrain <- lvalid <- likdata
  ltrain$w <- w$train
  lvalid$w <- w$valid
  list(train = ltrain, valid = lvalid)
}

## the options, the splits and each split's likelihood data
.cv_prepare <- function(likdata, cv, dat, family) {
  cvc <- replace(evgmrf.cv.control(), names(cv), cv)
  cvc <- do.call(evgmrf.cv.control, cvc)    # check the options
  if (!(family %in% c('gev', 'rlarge')))
    stop("criterion = 'cv' is only implemented for the 'gev' and 'rlarge' families.",
         call. = FALSE)
  m <- .cv_units(dat)
  valid <- .cv_splits(m, cvc)
  folds <- lapply(valid, function(v) {
    ld <- .cv_likdata(likdata, .cv_weights(likdata$w, v, cvc$holdout.weight))
    ## inner fits are judged by a tighter gradient tolerance than for REML,
    ## so that the criterion is less noisy
    ld$train$control$inner$gradtol <- min(ld$train$control$inner$gradtol, 1e-7)
    ld
  })
  list(cvc = cvc, m = m, valid = valid,
       cv = list(folds = folds, env = new.env(), itlim = cvc$inner.itlim))
}

## the penalty matrix at hyper-parameters pars, and the hyper-parameter list
.cv_Q <- function(pars, Qd, likdata) {
  hyper <- .pars2hyper(as.vector(pars), Qd$hyper, Qd$hyper_swap)
  list(Q = .mQ(hyper, Qd, likdata$control$phi.tol), hyper = hyper)
}

## the cross-validation criterion at hyper-parameters pars: the sum over splits
## of the held-out negative log-likelihood at each training fit, whose
## coefficients are found by penalised Newton iterations, starting from the
## last ones found for the split. The fits are kept for .cv1()
.cv0 <- function(pars, likfns, likdata, Qd, cv) {
  p <- as.vector(pars)
  qh <- .cv_Q(p, Qd, likdata)
  fits <- vector('list', length(cv$folds))
  val <- 0
  for (f in seq_along(cv$folds)) {
    ld <- cv$folds[[f]]
    fit <- NULL
    for (start in list(cv$env$beta[[f]], cv$beta0)) {
      if (is.null(start))
        next
      ctrl <- ld$train$control$inner
      ctrl$itlim <- max(ctrl$itlim, cv$itlim)
      fit <- try(.newton_step_inner(start, .d0_Q, .search_Q, likdata = ld$train,
                                    likfns = likfns, Q = qh$Q, hyper = qh$hyper,
                                    control = ctrl), silent = TRUE)
      if (!inherits(fit, 'try-error') && is.finite(max(abs(fit$gradient))))
        break
    }
    if (inherits(fit, 'try-error') || is.null(fit))
      return(structure(1e20, fail = paste('inner fit failed for split', f)))
    v <- attr(.d0_Q(fit$par, ld$valid, likfns, qh$Q, qh$hyper), 'unpenalized')
    if (!is.finite(v) || v >= 1e20)
      return(structure(1e20, fail = paste('held-out negative log-likelihood not finite for split', f)))
    val <- val + v
    fits[[f]] <- list(beta = fit$par, maxgrad = max(abs(fit$gradient)))
  }
  cv$env$beta <- lapply(fits, '[[', 'beta')
  cv$env$last <- list(pars = p, fits = fits, Q = qh$Q, hyper = qh$hyper)
  ## 'gradient': the splits' largest inner gradients, for .BFGS()'s trace
  structure(val, gradient = vapply(fits, '[[', 1, 'maxgrad'))
}

## the gradient of the criterion with respect to pars. With beta_f(pars) the
## penalised optimum for split f, d beta_f / d pars_j = -H_f^{-1} (dQ/dpars_j)
## beta_f, with H_f the penalised Hessian of the training fit, so the
## gradient is -sum_f (H_f^{-1} g_f)' (dQ/dpars_j) beta_f, with g_f the
## gradient of the held-out negative log-likelihood. dQ/dpars_j is found by
## central differences, which is exact up to O(h^2) as Q is smooth in the
## hyper-parameters, so that no model needs its own derivatives
.cv1 <- function(pars, likfns, likdata, Qd, cv, h = 1e-4) {
  p <- as.vector(pars)
  last <- cv$env$last
  if (is.null(last) || !identical(last$pars, p)) {
    .cv0(pars, likfns, likdata, Qd, cv)
    last <- cv$env$last
  }
  dQ <- lapply(seq_along(p), function(j) {
    (.cv_Q(replace(p, j, p[j] + h), Qd, likdata)$Q -
       .cv_Q(replace(p, j, p[j] - h), Qd, likdata)$Q) / (2 * h)
  })
  grad <- numeric(length(p))
  Qzero <- 0 * last$Q
  for (f in seq_along(cv$folds)) {
    ld <- cv$folds[[f]]
    beta <- last$fits[[f]]$beta
    gv <- .d12_Q(beta, ld$valid, likfns, Qzero, last$hyper)$g
    H <- .d12_Q(beta, ld$train, likfns, last$Q, last$hyper)$H
    w <- as.vector(Matrix::solve(Matrix::forceSymmetric(H), gv))
    for (j in seq_along(p))
      grad[j] <- grad[j] - sum(w * as.vector(dQ[[j]] %*% beta))
  }
  grad
}

## hyper-parameter estimation by cross-validation: returns what .evgmrf_reml()
## does, list(out, likdata). It starts from the REML estimates, and ends with a
## fit to all of the data at the selected hyper-parameters
.evgmrf_cv <- function(lambda0, likdata, likfns, Qd, outer, control, trace,
                       cv, dat, family) {
  prep <- .cv_prepare(likdata, cv, dat, family)
  cvc <- prep$cvc

  ## REML start, and a bound on the hyper-parameters on the probit scale
  start <- .evgmrf_reml(lambda0, likdata, likfns, Qd, outer, control, 0, FALSE)
  p0 <- as.vector(start$out$par)
  prep$cv$beta0 <- start$out$beta
  prep$cv$env$beta <- rep(list(start$out$beta), length(prep$valid))
  if (length(p0) == 0)
    stop("criterion = 'cv' needs hyper-parameters to estimate.", call. = FALSE)

  ctrl <- likdata$control$outer
  ctrl[c('stepmax', 'gradtol', 'steptol', 'itlim', 'dgradtol', 'fntol')] <-
    control[c('reml_stepmax', 'reml_gradtol', 'reml_steptol', 'reml_itlim',
              'reml_dgradtol', 'reml_fntol')]
  ctrl$gradtol <- cvc$gradtol
  ctrl$stall_gradtol <- cvc$gradtol
  ctrl$safe <- TRUE
  probit <- grepl("^(rho|nu)", rownames(Qd$hyper_swap))
  if (any(probit) && is.numeric(control$reml_probit_max) && is.finite(control$reml_probit_max)) {
    ctrl$lower <- ifelse(probit, -control$reml_probit_max, -Inf)
    ctrl$upper <- ifelse(probit, control$reml_probit_max, Inf)
  }
  f_start <- .cv0(p0, likfns, likdata, Qd, prep$cv)
  if (!is.null(attr(f_start, 'fail')))
    stop("cross-validation criterion not finite at the REML estimates: ",
         attr(f_start, 'fail'), call. = FALSE)
  opt <- .BFGS(p0, .cv0, .cv1, likfns = likfns, likdata = likdata, Qd = Qd,
               cv = prep$cv, control = ctrl, trace = trace > 0, attr2pass = NULL)
  if (max(abs(opt$gradient)) > cvc$gradtol)
    warning("cross-validation may not have converged: max |gradient| = ",
            signif(max(abs(opt$gradient)), 3), " > gradtol = ", cvc$gradtol,
            call. = FALSE)

  ## fit to all data at the selected hyper-parameters
  p <- as.vector(opt$par)
  fin <- .reml0(structure(p, beta = start$out$beta, first = FALSE),
                likdata = likdata, likfns = likfns, Qd = Qd, makeQ = .mQ)
  out <- c(list(par = p, objective = fin), attributes(fin))
  out$convergence <- 0
  out$report <- opt$report
  out$iterations <- opt$iterations
  out$gradient <- opt$gradient
  out$criterion <- 'cv'
  out$cv <- list(value = as.numeric(opt$objective), par = p, reml_par = p0,
                 splits = prep$valid, holdout.weight = cvc$holdout.weight,
                 resets = opt$resets, skipped_updates = opt$skipped_updates)
  list(out = out, likdata = likdata)
}
