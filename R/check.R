## Input checks for evgmrf(), predict.evgmrf(), simulate.evgmrf() and the plot
## methods. Each check stops with a message that names the argument, says what
## was expected and says what was received.

.families <- c('gev', 'gpd', 'poisgpd', 'rlarge', 'ald', 'pproc')
.np_family <- c(gev = 3, gpd = 2, poisgpd = 3, rlarge = 3, ald = 2, pproc = 1)
.models <- c('icar', 'car', 'bym', 'bym2', 'bym3', 'random')
.outers <- c('newton', 'nelder-mead', 'bfgs')
.inits_methods <- c('different', 'same', 'steps')
.pred_types <- c('link', 'response', 'quantile')
.se_methods <- c('direct', 'simulation')

.stop <- function(...) stop(..., call. = FALSE)

## short description of what was supplied, for messages
.describe <- function(x) {
  if (is.null(x)) return('NULL')
  if (is.function(x)) return('a function')
  if (is.data.frame(x)) return('a data.frame')
  if (is.list(x)) return(paste0('a list of length ', length(x)))
  if (is.factor(x)) return('a factor')
  if (is.character(x)) {
    if (length(x) == 1) return(paste0("'", x, "'"))
    return(paste0('a character vector of length ', length(x)))
  }
  if (is.logical(x) && length(x) == 1) return(as.character(x))
  if (is.numeric(x)) {
    if (!is.null(dim(x)))
      return(paste0('a numeric array with dim ', paste(dim(x), collapse = ' x ')))
    if (length(x) == 1) return(paste0('the value ', format(x)))
    return(paste0('a numeric vector of length ', length(x)))
  }
  paste0('an object of class "', class(x)[1], '"')
}

.check_number <- function(x, name, expect, lower = -Inf, upper = Inf,
                          open_lower = FALSE, open_upper = FALSE,
                          whole = FALSE) {
  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) &&
    (if (open_lower) x > lower else x >= lower) &&
    (if (open_upper) x < upper else x <= upper) &&
    (!whole || x == round(x))
  if (!ok)
    .stop(sprintf("'%s' must be %s; got %s.", name, expect, .describe(x)))
  invisible(x)
}

.check_positive_whole <- function(x, name)
  .check_number(x, name, 'a single positive whole number', lower = 0,
                open_lower = TRUE, whole = TRUE)

.check_flag <- function(x, name) {
  if (!(is.logical(x) && length(x) == 1 && !is.na(x)))
    .stop(sprintf("'%s' must be TRUE or FALSE; got %s.", name, .describe(x)))
  invisible(x)
}

.check_choice <- function(x, choices, name) {
  if (!(is.character(x) && length(x) == 1 && x %in% choices))
    .stop(sprintf("'%s' must be one of %s; got %s.", name,
                  paste0("'", choices, "'", collapse = ', '), .describe(x)))
  invisible(x)
}

.check_list <- function(x, name, null_ok = FALSE) {
  if (is.null(x) && null_ok) return(invisible(x))
  if (!is.list(x) || is.data.frame(x))
    .stop(sprintf("'%s' must be a list%s; got %s.", name,
                  if (null_ok) ' or NULL' else '', .describe(x)))
  invisible(x)
}

.check_evgmrf_object <- function(object) {
  if (!inherits(object, 'evgmrf'))
    .stop(sprintf("'object' must be a fitted 'evgmrf' object; got %s.",
                  .describe(object)))
}

.check_probs <- function(prob, name = 'prob') {
  if (is.null(prob)) return(invisible(prob))
  if (!(is.numeric(prob) && length(prob) > 0 && !anyNA(prob) &&
        all(prob > 0 & prob < 1)))
    .stop(sprintf("'%s' must be a numeric vector of probabilities strictly between 0 and 1; got %s.",
                  name, .describe(prob)))
  invisible(prob)
}

## number of locations in z, and whether z is a full grid
.z_layout <- function(z, family) {
  if (is.list(z))
    return(list(n = length(z), full = FALSE))
  d <- dim(z)
  rl <- family == 'rlarge'
  if (rl) {
    if (length(d) == 4) return(list(n = prod(d[3:4]), full = TRUE))
    return(list(n = d[3], full = FALSE))
  }
  if (length(d) == 3) return(list(n = prod(d[2:3]), full = TRUE))
  list(n = d[2], full = FALSE)
}

.check_z <- function(z, family, has_grid) {
  rl <- family == 'rlarge'
  expect <- if (rl) {
    paste0("a T x r x nx x ny array, or a T x r x n array with 'W', 'index' ",
           "or 'nx' and 'ny' supplied, or a list with one element per location")
  } else {
    paste0("a T x nx x ny array, or a T x n matrix with 'W', 'index' or ",
           "'nx' and 'ny' supplied, or a list with one element per location")
  }
  bad <- function(why = NULL)
    .stop(paste0("'z' must be ", expect, "; got ",
                 if (is.null(why)) .describe(z) else why, "."))
  if (is.data.frame(z))
    bad("a data.frame (use as.matrix())")
  if (is.list(z)) {
    if (length(z) == 0)
      bad('an empty list')
    if (!all(vapply(z, function(x) is.numeric(x) || all(is.na(x)), TRUE)))
      .stop("Every element of 'z', when a list, must be numeric.")
    return(invisible(NULL))
  }
  if (!(is.numeric(z) || (is.logical(z) && all(is.na(z)))))
    bad()
  d <- dim(z)
  if (is.null(d))
    bad()
  ok_dim <- if (rl) length(d) %in% 3:4 else length(d) %in% 2:3
  if (!ok_dim)
    bad()
  full <- .z_layout(z, family)$full
  if (!full && !has_grid)
    .stop(paste0("'z' has dim ", paste(d, collapse = ' x '),
                 ", which does not define a grid, so it must be given: ",
                 "supply 'W', 'index', or 'nx' and/or 'ny'."))
  if (!any(is.finite(z)))
    .stop("'z' contains no finite values.")
  invisible(NULL)
}

.check_W <- function(W, n) {
  if (!(is.matrix(W) || methods::is(W, 'Matrix')))
    .stop(sprintf("'W' must be a square, symmetric matrix (or Matrix) of non-negative weights; got %s.",
                  .describe(W)))
  d <- dim(W)
  if (d[1] != d[2])
    .stop(sprintf("'W' must be square; got %d x %d.", d[1], d[2]))
  if (!(is.numeric(W) || is.logical(W) || methods::is(W, 'Matrix')))
    .stop("'W' must be numeric.")
  if (anyNA(W))
    .stop("'W' must not contain missing values.")
  if (min(W) < 0)
    .stop("'W' must have non-negative entries.")
  sym <- if (methods::is(W, 'Matrix')) Matrix::isSymmetric(W) else isSymmetric(unname(W))
  if (!sym)
    .stop("'W' must be symmetric.")
  if (d[1] != n)
    .stop(sprintf("'W' is %d x %d but 'z' has %d locations; they must match.",
                  d[1], d[2], n))
  invisible(W)
}

.check_index <- function(index, n) {
  if (!((is.matrix(index) || is.data.frame(index)) && ncol(index) == 2 &&
        is.numeric(as.matrix(index))))
    .stop(sprintf("'index' must be a two-column numeric matrix of row and column positions; got %s.",
                  .describe(index)))
  index <- as.matrix(index)
  if (anyNA(index) || any(index < 1) || any(index != round(index)))
    .stop("'index' must contain positive whole numbers (row and column positions) and no missing values.")
  if (anyDuplicated(index))
    .stop("'index' must not contain the same grid position more than once.")
  if (nrow(index) != n)
    .stop(sprintf("'index' has %d rows but 'z' has %d locations; they must match.",
                  nrow(index), n))
  invisible(index)
}

.check_evgmrf_inputs <- function(z, family, model, formula, covariates, weights,
                                 inits.method, W, order, args, control, trace,
                                 outer, gamma, nx, ny, index, auto.weights,
                                 bymfns, hyper, hyper_start, hyper.jitter,
                                 supernodal) {
  ## family, model and the number of parameters
  .check_choice(family, .families, 'family')
  np <- unname(.np_family[family])
  if (!(is.character(model) || (is.logical(model) && all(is.na(model)))) ||
      length(model) == 0)
    .stop(sprintf("'model' must be a character vector of GMRF models (or NA for a constant parameter); got %s.",
                  .describe(model)))
  model_l <- model
  model_l[!is.na(model_l)] <- tolower(model_l[!is.na(model_l)])
  if (!all(is.na(model_l) | model_l %in% .models))
    .stop(sprintf("'model' must be one of %s (or NA for a constant parameter); got %s.",
                  paste0("'", .models, "'", collapse = ', '),
                  paste0("'", model[!(is.na(model_l) | model_l %in% .models)][1], "'")))
  if (!(length(model) %in% c(1, np)))
    .stop(sprintf("'model' must have length 1 or %d, the number of parameters of family '%s'; got length %d.",
                  np, family, length(model)))

  ## data and grid
  has_grid <- !is.null(W) || !is.null(index) || !is.null(nx) || !is.null(ny)
  .check_z(z, family, has_grid)
  lay <- .z_layout(z, family)
  if (!is.null(nx)) .check_positive_whole(nx, 'nx')
  if (!is.null(ny)) .check_positive_whole(ny, 'ny')
  if (!is.null(W)) .check_W(W, lay$n)
  if (!is.null(index) && !lay$full) {
    .check_index(index, lay$n)
  } else if (!lay$full && !is.null(nx) && !is.null(ny) && nx * ny != lay$n) {
    .stop(sprintf("'nx' * 'ny' = %d, but 'z' has %d locations; they must match.",
                  nx * ny, lay$n))
  }

  ## weights
  if (!is.list(z)) {
    if (!(is.numeric(weights) && length(weights) >= 1 && !anyNA(weights) &&
          all(weights >= 0)))
      .stop(sprintf("'weights' must be a numeric vector, matrix or array of non-negative values; got %s.",
                    .describe(weights)))
    if (length(z) %% length(weights) != 0)
      .stop(sprintf("'weights' has length %d, which does not divide the length of 'z' (%d); supply a scalar or an object the same size as 'z'.",
                    length(weights), length(z)))
  }

  ## GMRF specification
  order_ok <- function(o) is.numeric(o) && length(o) >= 1 && !anyNA(o) &&
    all(o >= 1) && all(o == round(o))
  if (is.list(order)) {
    ok <- length(order) %in% c(1, np) && all(vapply(order, order_ok, TRUE))
  } else {
    ok <- order_ok(order) && length(order) %in% c(1, np)
  }
  if (!ok)
    .stop(sprintf("'order' must be a positive whole number or a vector (or list of vectors) of length %d, one per parameter; got %s.",
                  np, .describe(order)))
  if (!is.null(formula)) {
    ok <- inherits(formula, 'formula') ||
      (is.list(formula) && length(formula) %in% c(1, np) &&
         all(vapply(formula, inherits, TRUE, what = 'formula')))
    if (!ok)
      .stop(sprintf("'formula' must be a formula, or a list of %d formulas, one per parameter; got %s.",
                    np, .describe(formula)))
  }
  if (!is.null(covariates)) {
    if (!(is.list(covariates) && length(covariates) > 0 &&
          !is.null(names(covariates)) && all(nzchar(names(covariates)))))
      .stop(sprintf("'covariates' must be a named list (or data.frame) of covariates with the dimensions of the grid; got %s.",
                    .describe(covariates)))
  }
  .check_list(hyper, 'hyper')
  .check_list(hyper_start, 'hyper_start', null_ok = TRUE)
  if ('bym3' %in% model_l) {
    if (!(is.list(bymfns) && any(vapply(bymfns, is.function, TRUE))))
      .stop("'bymfns' must be a list of functions (NULL for parameters without model = 'bym3') when a model is 'bym3'.")
  }

  ## family-specific arguments
  .check_list(args, 'args')
  if (family == 'ald') {
    if (is.null(args$tau))
      .stop("'args$tau' must be supplied for family = 'ald'.")
    .check_number(args$tau, 'args$tau', 'a single number strictly between 0 and 1',
                  lower = 0, upper = 1, open_lower = TRUE, open_upper = TRUE)
  }
  if (family == 'poisgpd' && is.null(args$u) && is.null(args$r))
    .stop("For family = 'poisgpd', supply either 'args$u' (a threshold) or 'args$r' (the number of exceedances per period used to set it).")
  if (!is.null(args$nper))
    .check_number(args$nper, 'args$nper', 'a single positive number',
                  lower = 0, open_lower = TRUE)

  ## fitting controls
  .check_choice(inits.method, .inits_methods, 'inits.method')
  .check_choice(outer, .outers, 'outer')
  .check_list(control, 'control')
  if (length(control) > 0) {
    valid <- names(evgmrf.control())
    unknown <- setdiff(names(control), valid)
    if (is.null(names(control)) || length(unknown) > 0 || any(!nzchar(names(control))))
      .stop(sprintf("'control' must be a named list; unknown element(s): %s. See evgmrf.control() for those available.",
                    paste0("'", if (is.null(names(control))) '(unnamed)' else unknown,
                           "'", collapse = ', ')))
  }
  if (!is.logical(trace))
    .check_number(trace, 'trace', 'a single non-negative number', lower = 0)
  .check_number(gamma, 'gamma', 'a single positive number', lower = 0,
                open_lower = TRUE)
  .check_flag(auto.weights, 'auto.weights')
  .check_flag(hyper.jitter, 'hyper.jitter')
  .check_flag(supernodal, 'supernodal')
  invisible(NULL)
}

.check_predict_inputs <- function(object, type, se.fit, prob, index, nx, ny,
                                  set2NA, simplify2array, xid, yid, loop,
                                  progress, chunksize, se.method, nsim,
                                  decompose, random2zero, drop.parametric,
                                  supernodal) {
  .check_evgmrf_object(object)
  .check_choice(type, .pred_types, 'type')
  .check_probs(prob)
  if (type == 'quantile' && is.null(prob))
    .stop("'prob' must be supplied when type = 'quantile'.")
  .check_flag(se.fit, 'se.fit')
  .check_flag(set2NA, 'set2NA')
  .check_flag(simplify2array, 'simplify2array')
  .check_flag(loop, 'loop')
  .check_flag(progress, 'progress')
  .check_flag(decompose, 'decompose')
  .check_flag(drop.parametric, 'drop.parametric')
  .check_flag(supernodal, 'supernodal')
  if (!(is.logical(random2zero) && length(random2zero) == 2 && !anyNA(random2zero)))
    .stop(sprintf("'random2zero' must be a logical vector of length 2 (fitted values, standard errors); got %s.",
                  .describe(random2zero)))
  .check_choice(se.method, .se_methods, 'se.method')
  .check_positive_whole(chunksize, 'chunksize')
  .check_positive_whole(nsim, 'nsim')
  if (!is.null(index)) .check_index(index, nrow(index))
  if (!is.null(nx)) .check_positive_whole(nx, 'nx')
  if (!is.null(ny)) .check_positive_whole(ny, 'ny')
  .check_ids(xid, 'xid', if (is.null(index)) object$nx else max(index[, 1]))
  .check_ids(yid, 'yid', if (is.null(index)) object$ny else max(index[, 2]))
  invisible(NULL)
}

.check_ids <- function(id, name, upper) {
  if (is.null(id)) return(invisible(id))
  if (!(is.numeric(id) && length(id) > 0 && !anyNA(id) && all(id == round(id)) &&
        all(id >= 1 & id <= upper)))
    .stop(sprintf("'%s' must be a vector of whole numbers between 1 and %d; got %s.",
                  name, upper, .describe(id)))
  invisible(id)
}

.check_simulate_inputs <- function(object, nsim, seed, type, prob,
                                   simplify2array, decompose, supernodal) {
  .check_evgmrf_object(object)
  .check_positive_whole(nsim, 'nsim')
  if (!is.null(seed))
    .check_number(seed, 'seed', 'NULL or a single whole number', whole = TRUE)
  .check_choice(type, .pred_types, 'type')
  .check_probs(prob)
  if (type == 'quantile' && is.null(prob))
    .stop("'prob' must be supplied when type = 'quantile'.")
  .check_flag(simplify2array, 'simplify2array')
  .check_flag(decompose, 'decompose')
  .check_flag(supernodal, 'supernodal')
  invisible(NULL)
}

.check_plot_inputs <- function(which, n, nlev, mfrow, mfcol, show, plot.args,
                               names_out) {
  idx <- seq_len(n)
  if (!is.null(which)) {
    if (is.numeric(which)) {
      if (anyNA(which) || !all(which == round(which) & which >= 1 & which <= n))
        .stop(sprintf("'which' must be whole numbers between 1 and %d, the number of components; got %s.",
                      n, .describe(which)))
      idx <- which
    } else if (is.character(which)) {
      hit <- vapply(which, function(w) any(grepl(w, names_out)), TRUE)
      if (!all(hit))
        .stop(sprintf("'which' matches no component for %s; the components are %s.",
                      paste0("'", which[!hit], "'", collapse = ', '),
                      paste0("'", names_out, "'", collapse = ', ')))
      idx <- unlist(lapply(which, grep, names_out))
    } else {
      .stop(sprintf("'which' must be component numbers or names; got %s.",
                    .describe(which)))
    }
  }
  n_plot <- length(idx)
  if (!(is.numeric(nlev) && length(nlev) %in% c(1, n_plot) && !anyNA(nlev) &&
        all(nlev >= 1)))
    .stop(sprintf("'nlev' must be a positive number of levels, one or one per plotted component; got %s.",
                  .describe(nlev)))
  for (nm in c('mfrow', 'mfcol')) {
    v <- get(nm)
    if (is.null(v)) next
    if (!(is.numeric(v) && length(v) == 2 && !anyNA(v) && all(v >= 1) &&
          all(v == round(v))))
      .stop(sprintf("'%s' must be a vector of two positive whole numbers (rows, columns); got %s.",
                    nm, .describe(v)))
    if (prod(v) < n_plot)
      .stop(sprintf("'%s' = c(%d, %d) has room for %d panels, but there are %d to plot.",
                    nm, v[1], v[2], prod(v), n_plot))
  }
  .check_flag(show, 'show')
  if (!is.list(plot.args))
    .stop(sprintf("'plot.args' must be a list; got %s.", .describe(plot.args)))
  invisible(NULL)
}
