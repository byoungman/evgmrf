# Moment starts on the link scale, followed by likelihood-only Newton steps.
.evgmrf_init_steps <- function(family, ld, likfns, here, steps, control) {
  if (!is.numeric(steps) || is.complex(steps) || length(steps) != 1L || !is.finite(steps) ||
      steps < 0 || steps != trunc(steps) || steps > .Machine$integer.max)
    stop("'init.newton.steps' must be a non-negative whole number.", call. = FALSE)

  sites <- which(here & vapply(ld$z, function(x) any(is.finite(x)), logical(1)))
  if (!length(sites))
    stop("No observed sites are available for 'steps' initialization.", call. = FALSE)

  samples <- lapply(ld$z[sites], function(x) {
    if (family == "rlarge") x <- x[, 1L]
    x[is.finite(x)]
  })
  pooled <- unlist(samples, use.names = FALSE)
  pooled_sd <- stats::sd(pooled)
  if (!is.finite(pooled_sd) || pooled_sd <= 0)
    pooled_sd <- max(1e-6, .1 * abs(mean(pooled)), 1)

  start_shape <- -log(.36)
  xi <- 1.5 * stats::plogis(start_shape) - 1
  moments <- vapply(seq_along(sites), function(j) {
    y <- samples[[j]]
    if (!length(y)) y <- pooled
    avg <- mean(y)
    sd <- stats::sd(y)
    if (!is.finite(sd) || sd <= 0) sd <- pooled_sd

    switch(family,
      gev =, rlarge = {
        scale <- sqrt(6) * sd / pi
        location <- avg - 0.57722 * scale
        # Check the support for all order statistics, including lower ranks.
        obs <- ld$z[[sites[j]]]
        scale <- max(scale, 1.05 * xi * (location - min(obs[is.finite(obs)])))
        c(location, log(scale), start_shape)
      },
      gpd = c(log(if (avg > 0) avg else pooled_sd), start_shape),
      ald = c(avg, log(sd)),
      poisgpd = {
        u <- ld$u[sites[j]]
        rate <- length(y) / ld$uw[sites[j]]
        threshold_scale <- (avg - u) * (1 - xi)
        if (!is.finite(threshold_scale) || threshold_scale <= 0)
          threshold_scale <- pooled_sd
        c(u + threshold_scale * expm1(xi * log(rate)) / xi,
          log(threshold_scale) + xi * log(rate), start_shape)
      },
      pproc = log((if (avg > 0) avg else .5) / ld$mult))
  }, numeric(ld$np))

  # Fill holes with a common finite start on the link scale.
  moments <- matrix(moments, nrow = ld$np)
  fallback <- apply(moments, 1L, stats::median)
  inits <- matrix(fallback, nrow = ld$n, ncol = ld$np, byrow = TRUE)
  inits[sites, ] <- t(moments)
  if (steps == 0L) return(inits)

  work <- ld
  work$n <- length(sites)
  work$z <- work$z[sites]
  work$w <- work$w[sites]
  work$u <- work$u[sites]
  work$uw <- work$uw[sites]
  work$openmp <- isTRUE(control$openmp)
  work$threads <- control$threads

  # Singleton likelihood calls give the line search independent site scores.
  # Use one thread for each score to avoid creating a team per site.
  score_data <- lapply(seq_along(sites), function(i) {
    site <- work
    site$z <- work$z[i]
    site$w <- work$w[i]
    site$u <- work$u[i]
    site$uw <- work$uw[i]
    site$n <- 1L
    site$openmp <- FALSE
    site
  })
  score <- function(p, ids) vapply(seq_along(ids), function(j)
    likfns$d0(matrix(p[j, ], ncol = 1L), score_data[[ids[j]]]), numeric(1))

  n <- length(sites)
  p <- ld$np
  pars <- t(moments)
  ids <- seq_len(n)
  current <- score(pars, ids)
  if (any(!is.finite(current) | current >= 1e20))
    stop("Could not form valid site moment starts for 'steps' initialization.", call. = FALSE)
  shape_index <- match("transshape", likfns$names$link, nomatch = 0L)

  # The parameter-major sparse matrix is a permutation of one block per site.
  upper_row <- rep(seq_len(p) - 1L, p:1)
  upper_col <- unlist(lapply(seq_len(p), function(i) seq.int(i, p) - 1L))
  diag_entries <- which(upper_row == upper_col)
  id <- rep(ids, length(upper_row))
  H <- Matrix::sparseMatrix(i = id + n * rep(upper_row, each = n),
                            j = id + n * rep(upper_col, each = n),
                            x = as.double(seq_along(id)), symmetric = TRUE,
                            dims = rep(n * p, 2L))
  value_order <- H@x
  factor <- .chol_analyze_simplicial(as(H, "generalMatrix"))

  for (iteration in seq_len(steps)) {
    derivatives <- likfns$d12(t(pars), work)
    gradient <- matrix(derivatives$g, nrow = n, ncol = p)
    hessian <- matrix(derivatives$H, nrow = n, ncol = length(upper_row))
    valid <- rowSums(!is.finite(gradient)) == 0L & rowSums(!is.finite(hessian)) == 0L
    if (!any(valid)) break
    # A site with unusable derivatives retains its last admissible start.
    gradient[!valid, ] <- 0
    hessian[!valid, ] <- 0
    hessian[!valid, diag_entries] <- 1
    H@x <- hessian[value_order]

    step <- .search_Q0(
      gH = list(g = as.vector(gradient), H = H), chol_factor = factor,
      perturb.tol = control$perturb.tol, perturb.mult = control$perturb.mult)
    direction <- matrix(-as.vector(step), nrow = n, ncol = p)
    active <- which(valid & rowSums(is.finite(direction)) == p &
                      rowSums(abs(direction), na.rm = TRUE) > 0)
    damping <- 1
    changed <- FALSE
    for (attempt in seq_len(12L)) {
      if (!length(active)) break
      proposal <- pars[active, , drop = FALSE] + damping * direction[active, , drop = FALSE]
      if (shape_index) proposal[, shape_index] <- pmax(proposal[, shape_index], .73)
      trial <- score(proposal, active)
      accept <- is.finite(trial) & trial < 1e20 & trial < current[active]
      if (any(accept)) {
        pars[active[accept], ] <- proposal[accept, , drop = FALSE]
        current[active[accept]] <- trial[accept]
        changed <- TRUE
      }
      active <- active[!accept]
      damping <- damping / 2
    }
    if (!changed) break
  }
  inits[sites, ] <- pars
  inits
}
