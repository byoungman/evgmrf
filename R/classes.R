## Classes for the objects returned by predict.evgmrf() and simulate.evgmrf().
##
## Both are the lists/arrays returned in earlier versions, with a class and
## grid attributes added, so x$fitted, x$se, x[[1]] etc. still work.

#' Methods for \code{predict.evgmrf} and \code{simulate.evgmrf} Objects
#'
#' \code{\link{predict.evgmrf}} returns an object of class
#' \code{"predict.evgmrf"} and \code{\link{simulate.evgmrf}} an object of class
#' \code{"simulate.evgmrf"}. These are the same \code{list}s (or, for
#' \code{simulate}, an \code{array} if a single \code{prob} is given) as returned by
#' earlier versions, with attributes recording the grid and the type of
#' prediction or simulation. Existing code that uses \code{x$fitted},
#' \code{x$se} or \code{x[[i]]} is unaffected.
#'
#' @param x,object An object returned by \code{\link{predict.evgmrf}}
#'   (\code{"predict.evgmrf"}) or \code{\link{simulate.evgmrf}}
#'   (\code{"simulate.evgmrf"}).
#' @param level Confidence level for \code{confint} and \code{as.data.frame}.
#'   Intervals are normal approximations: estimate \eqn{\pm}{+/-} quantile
#'   \eqn{\times}{*} standard error, on the scale of the prediction.
#'   Defaults to \code{0.95}.
#' @param parm Optional character vector of names, or integer vector of
#'   positions, of the components to include in \code{confint}.
#' @param se Logical; if \code{TRUE}, \code{as.array} and \code{as.matrix} return
#'   standard errors rather than estimates. Defaults to \code{FALSE}.
#' @param na.rm Logical; if \code{TRUE}, rows with a missing estimate or
#'   simulated value, e.g. grid cells without data, are dropped from
#'   \code{as.data.frame}. Defaults to \code{TRUE}.
#' @param probs Numeric vector of probabilities for the quantiles across
#'   simulations given by \code{summary}. Defaults to
#'   \code{c(0.025, 0.5, 0.975)}.
#' @param row.names,optional Unused; for compatibility with
#'   \code{\link{as.data.frame}}.
#' @param which,polygons,lims,nlev,edge.drop,mfrow,mfcol,show,plot.args
#'   See \code{\link{plot.evgmrf}}.
#' @param ... Unused, except for \code{plot}, where they are passed to
#'   \code{\link[lattice]{levelplot}} via \code{plot.args}.
#'
#' @details
#' \code{as.data.frame} returns a long-format \code{data.frame}. For
#' \code{"predict.evgmrf"} objects the columns are \code{i} and \code{j} (row and
#' column of the grid), \code{parameter}, \code{estimate} and, if
#' \code{se.fit = TRUE}, \code{se}, \code{lower} and \code{upper}. For
#' \code{"simulate.evgmrf"} objects the columns are \code{i}, \code{j},
#' \code{sim}, \code{parameter} and \code{value}, which has
#' \eqn{n_x n_y \times}{nx * ny *} \code{nsim} rows per component.
#'
#' @return
#' \itemize{
#'   \item \code{estimates}: a named \code{list} of matrices of estimates.
#'   \item \code{se}: a named \code{list} of matrices of standard errors.
#'   \item \code{confint}: a \code{list} with elements \code{lower} and
#'     \code{upper}, each a named \code{list} of matrices.
#'   \item \code{as.data.frame}: a \code{data.frame}; see Details.
#'   \item \code{as.array}: an \code{array} with dimensions
#'     \eqn{n_x}{nx}, \eqn{n_y}{ny} and the number of components (for
#'     predictions), or \eqn{n_x}{nx}, \eqn{n_y}{ny}, \code{nsim} and, if there
#'     is more than one component, the number of components (for simulations).
#'   \item \code{as.matrix}: a matrix with one row per grid cell and one column per
#'     component.
#'   \item \code{summary}: for simulations, an object of class
#'     \code{"summary.simulate.evgmrf"}: a \code{list}, one element per
#'     component, each an \code{array} of dimension \eqn{n_x}{nx}, \eqn{n_y}{ny}
#'     and \code{1 + length(probs)}, holding the mean and quantiles of the
#'     simulations in each grid cell.
#'   \item \code{print}, \code{plot}: the object, invisibly.
#' }
#'
#' @seealso \code{\link{predict.evgmrf}}, \code{\link{simulate.evgmrf}},
#'   \code{\link{plot.evgmrf}}
#'
#' @examples
#' \donttest{
#' data(COorder)
#' COmxprcp <- COorder$prcp[1:20, 1, 1:16, 1:14]
#' m_gev <- evgmrf(COmxprcp)
#'
#' p <- predict(m_gev, prob = 0.99, se.fit = TRUE)
#' p
#' estimates(p)
#' se(p)
#' confint(p, level = 0.9)
#' head(as.data.frame(p))
#' plot(p)
#'
#' s <- simulate(m_gev, nsim = 10, type = "response")
#' s
#' summary(s)
#' dim(as.array(s))
#' }
#'
#' @name evgmrf-classes
NULL

#' @rdname evgmrf-classes
#' @export
estimates <- function(x, ...) UseMethod("estimates")

#' @rdname evgmrf-classes
#' @export
se <- function(x, ...) UseMethod("se")

# ---- predict.evgmrf -------------------------------------------------------

.new_predict <- function(out, object, type, prob, se.fit, decompose, xid, yid) {
  structure(out, class = "predict.evgmrf", type = type, prob = prob,
            se.fit = se.fit, decompose = decompose,
            xid = xid, yid = yid)
}

## list(est = list of matrices, se = list of matrices or NULL)
.pred_parts <- function(x) {
  y <- unclass(x)
  if (isTRUE(attr(x, "se.fit"))) {
    list(est = y$fitted, se = y$se)
  } else {
    attributes(y) <- list(names = names(y))
    list(est = y, se = NULL)
  }
}

.pred_select <- function(l, parm) {
  if (missing(parm) || is.null(parm)) return(l)
  l[parm]
}

#' @rdname evgmrf-classes
#' @export
estimates.predict.evgmrf <- function(x, ...) {
  .pred_parts(x)$est
}

#' @rdname evgmrf-classes
#' @export
se.predict.evgmrf <- function(x, ...) {
  out <- .pred_parts(x)$se
  if (is.null(out))
    stop("No standard errors: use predict(..., se.fit = TRUE).")
  out
}

#' @rdname evgmrf-classes
#' @export
confint.predict.evgmrf <- function(object, parm, level = 0.95, ...) {
  p <- .pred_parts(object)
  if (is.null(p$se))
    stop("No standard errors: use predict(..., se.fit = TRUE).")
  z <- qnorm(1 - (1 - level) / 2)
  est <- .pred_select(p$est, if (missing(parm)) NULL else parm)
  s <- .pred_select(p$se, if (missing(parm)) NULL else parm)
  list(lower = Map(function(e, v) e - z * v, est, s),
       upper = Map(function(e, v) e + z * v, est, s))
}

#' @rdname evgmrf-classes
#' @export
as.data.frame.predict.evgmrf <- function(x, row.names = NULL, optional = FALSE,
                                         level = 0.95, na.rm = TRUE, ...) {
  p <- .pred_parts(x)
  ij <- expand.grid(i = attr(x, "xid"), j = attr(x, "yid"))
  z <- qnorm(1 - (1 - level) / 2)
  out <- lapply(seq_along(p$est), function(k) {
    est <- as.vector(p$est[[k]])
    d <- data.frame(ij, parameter = names(p$est)[k], estimate = est,
                    stringsAsFactors = FALSE)
    if (!is.null(p$se)) {
      s <- as.vector(p$se[[k]])
      d$se <- s
      d$lower <- est - z * s
      d$upper <- est + z * s
    }
    d
  })
  out <- do.call(rbind, out)
  out$parameter <- factor(out$parameter, levels = names(p$est))
  if (na.rm)
    out <- out[!is.na(out$estimate), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.pred_component <- function(x, se) {
  p <- .pred_parts(x)
  out <- if (se) p$se else p$est
  if (is.null(out))
    stop("No standard errors: use predict(..., se.fit = TRUE).")
  out
}

#' @rdname evgmrf-classes
#' @export
as.array.predict.evgmrf <- function(x, se = FALSE, ...) {
  comp <- .pred_component(x, se)
  array(unlist(comp), c(dim(comp[[1]]), length(comp)),
        dimnames = list(NULL, NULL, names(comp)))
}

#' @rdname evgmrf-classes
#' @export
as.matrix.predict.evgmrf <- function(x, se = FALSE, ...) {
  comp <- .pred_component(x, se)
  do.call(cbind, lapply(comp, as.vector))
}

#' @rdname evgmrf-classes
#' @export
print.predict.evgmrf <- function(x, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  p <- .pred_parts(x)
  type <- attr(x, "type")
  cat(" ** Predictions from an evgmrf object **\n")
  cat(" - Grid: ", length(attr(x, "xid")), " x ", length(attr(x, "yid")),
      "\n", sep = "")
  cat(" - Scale: ", type,
      if (type == "quantile")
        paste0(" (prob = ", paste(attr(x, "prob"), collapse = ", "), ")"),
      "\n", sep = "")
  cat(" - Standard errors: ", if (is.null(p$se)) "no" else "yes", "\n", sep = "")
  cat("\n ** Components **\n")
  for (nm in names(p$est)) {
    cat(" - ", nm, ": ", sep = "")
    cat("estimate range ", paste(format(range(p$est[[nm]], na.rm = TRUE),
                                       digits = 4), collapse = " to "), sep = "")
    if (!is.null(p$se))
      cat(", mean s.e. ", format(mean(p$se[[nm]], na.rm = TRUE), digits = 4),
          sep = "")
    cat("\n")
  }
  cat("\nUse estimates(), se(), confint(), as.data.frame(), as.array() or plot().\n")
  invisible(x)
}

#' @rdname evgmrf-classes
#' @export
plot.predict.evgmrf <- function(x, which, polygons, lims, nlev = 15L, edge.drop,
                                mfrow, mfcol, show = TRUE,
                                plot.args = list(asp = 1), ...) {
  out <- unclass(x)
  attributes(out) <- list(names = names(out))
  if (isTRUE(attr(x, "se.fit")))
    out <- unlist(out, recursive = FALSE)
  .check_plot_inputs(if (missing(which)) NULL else which, length(out), nlev,
                     if (missing(mfrow)) NULL else mfrow,
                     if (missing(mfcol)) NULL else mfcol,
                     show, plot.args, names(out))
  if (missing(which)) {
    which <- seq_along(out)
  } else {
    if (!is.numeric(which))
      which <- unlist(lapply(which, grep, names(out)))
  }
  out <- out[which]
  nms <- names(out)
  has_se <- grep('se.', nms)
  if (missing(polygons)) {
    if (!missing(edge.drop))
      out <- lapply(out, .drop.edge, edrop = edge.drop)
  }
  if (missing(lims)) {
    lims <- lapply(out, range, na.rm = TRUE)
  }
  if (length(nlev) == 1)
    nlev <- rep(nlev, length(out))
  plots <- list()
  if (length(plot.args) == 1)
    plot.args <- lapply(seq_along(out), function(.) plot.args)
  plot.args <- lapply(plot.args, function(x) {
    if (is.null(x$asp)) x$asp <- 1
    x
  })
  if (length(has_se)) {
    for (i in has_se) {
      if (is.null(plot.args[[i]]$col.regions))
        plot.args[[i]]$col.regions <- hcl.colors(100)
    }
  }
  if (missing(polygons)) {
    for (i in 1:length(out)) {
      plot.args.i <- plot.args[[i]]
      plot.args.i$at <- pretty(lims[[i]], nlev[i])
      plot.args.i$main <- nms[i]
      if (1 %in% dim(out[[i]])) {
        if (dim(out[[i]])[1] == 1) {
          xlab <- 'column'
        } else {
          xlab <- 'row'
        }
        plot.args.i$x <- data.frame(estimate = as.vector(out[[i]]),
                                    index = seq_len(length(out[[i]])))
        plot.args.i$formula <- estimate ~ index
        plot.args.i$xlab <- xlab
        plot.args.i$type <- 'l'
        plots[[i]] <- do.call(lattice::xyplot, plot.args.i)
      } else {
        plot.args.i$x <- out[[i]]
        plots[[i]] <- do.call(lattice::levelplot, plot.args.i)
      }
    }
  } else {
    for (i in 1:length(out)) {
      plot.args.i <- plot.args[[i]]
      plot.args.i$n <- nlev[i]
      plot.args.i$main <- nms[i]
      plot.args.i$polys <- polygons
      plot.args.i$values <- out[[i]]
      plots[[i]] <- do.call(.plot.polygons, plot.args.i)
    }
  }
  if (missing(mfrow) && missing(mfcol)) {
    nrc <- rev(n2mfrow(length(out)))
    lm <- matrix(1:(nrc[1] * nrc[2]), nrc[1], byrow = length(has_se))
  } else {
    if (!missing(mfrow)) {
      lm <- matrix(1:(mfrow[1] * mfrow[2]), mfrow[1], byrow = TRUE)
    } else {
      lm <- matrix(1:(mfcol[1] * mfcol[2]), mfcol[1])
    }
  }
  if (show) {
    gridExtra::grid.arrange(grobs = plots, layout_matrix = lm)
  }
  invisible(plots)
}

# ---- simulate.evgmrf ------------------------------------------------------

.new_simulate <- function(out, object, nsim, type, prob, decompose) {
  structure(out, class = "simulate.evgmrf", nx = object$nx, ny = object$ny,
            nsim = nsim, type = type, prob = prob, decompose = decompose)
}

## named list of nx x ny x nsim arrays, whatever the form of x
.sim_parts <- function(x) {
  nx <- attr(x, "nx")
  ny <- attr(x, "ny")
  nsim <- attr(x, "nsim")
  y <- unclass(x)
  if (is.list(y)) {
    attributes(y) <- list(names = names(y))
  } else {
    y <- list(y)
    names(y) <- paste('q', attr(x, "prob"), sep = '_')
  }
  lapply(y, function(z) array(z, c(nx, ny, nsim)))
}

#' @rdname evgmrf-classes
#' @export
print.simulate.evgmrf <- function(x, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  p <- .sim_parts(x)
  type <- attr(x, "type")
  cat(" ** Simulations from an evgmrf object **\n")
  cat(" - Grid: ", attr(x, "nx"), " x ", attr(x, "ny"), "\n", sep = "")
  cat(" - Simulations: ", attr(x, "nsim"), "\n", sep = "")
  cat(" - Scale: ", if (is.null(attr(x, "prob"))) type else "quantile",
      if (!is.null(attr(x, "prob")))
        paste0(" (prob = ", paste(attr(x, "prob"), collapse = ", "), ")"),
      "\n", sep = "")
  cat("\n ** Components **\n")
  for (nm in names(p))
    cat(" - ", nm, ": range ", paste(format(range(p[[nm]], na.rm = TRUE),
                                           digits = 4), collapse = " to "),
        "\n", sep = "")
  cat("\nUse summary(), as.array() or as.data.frame().\n")
  invisible(x)
}

#' @rdname evgmrf-classes
#' @export
as.array.simulate.evgmrf <- function(x, ...) {
  p <- .sim_parts(x)
  if (length(p) == 1)
    return(p[[1]])
  array(unlist(p), c(dim(p[[1]]), length(p)),
        dimnames = list(NULL, NULL, NULL, names(p)))
}

#' @rdname evgmrf-classes
#' @export
as.data.frame.simulate.evgmrf <- function(x, row.names = NULL, optional = FALSE,
                                          na.rm = TRUE, ...) {
  p <- .sim_parts(x)
  grid <- expand.grid(i = seq_len(attr(x, "nx")), j = seq_len(attr(x, "ny")),
                      sim = seq_len(attr(x, "nsim")))
  out <- lapply(seq_along(p), function(k)
    data.frame(grid, parameter = names(p)[k], value = as.vector(p[[k]]),
               stringsAsFactors = FALSE))
  out <- do.call(rbind, out)
  out$parameter <- factor(out$parameter, levels = names(p))
  if (na.rm)
    out <- out[!is.na(out$value), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname evgmrf-classes
#' @export
summary.simulate.evgmrf <- function(object, probs = c(0.025, 0.5, 0.975), ...) {
  p <- .sim_parts(object)
  nx <- attr(object, "nx")
  ny <- attr(object, "ny")
  nms <- c("mean", paste0(format(100 * probs, trim = TRUE), "%"))
  out <- lapply(p, function(a) {
    m <- matrix(a, nx * ny)
    q <- t(apply(m, 1, quantile, probs = probs, na.rm = TRUE))
    array(cbind(rowMeans(m), q), c(nx, ny, length(nms)),
          dimnames = list(NULL, NULL, nms))
  })
  structure(out, class = "summary.simulate.evgmrf", nx = nx, ny = ny,
            nsim = attr(object, "nsim"), probs = probs)
}

#' @rdname evgmrf-classes
#' @export
print.summary.simulate.evgmrf <- function(x, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  cat(" ** Summary of simulations from an evgmrf object **\n")
  cat(" - Grid: ", attr(x, "nx"), " x ", attr(x, "ny"), "\n", sep = "")
  cat(" - Simulations: ", attr(x, "nsim"), "\n", sep = "")
  cat(" - Quantiles: ", paste(attr(x, "probs"), collapse = ", "), "\n", sep = "")
  cat("\n ** Range across cells **\n")
  for (k in seq_along(x)) {
    cat(" - ", names(x)[k], ":\n", sep = "")
    r <- t(apply(x[[k]], 3, range, na.rm = TRUE))
    colnames(r) <- c("min", "max")
    rownames(r) <- paste0("    ", rownames(r))
    print(format(r, digits = 4), quote = FALSE)
  }
  cat("\n")
  invisible(x)
}
