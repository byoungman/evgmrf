#' Vectorised GEV Quantiles and Return Levels
#'
#' Quantiles of the generalised extreme value (GEV) distribution in which
#' every argument, including the shape, can be a vector, matrix or array.
#' This is useful for return-level maps built from GEV parameters that vary
#' over a grid, e.g. after adjusting fitted parameters for a trend.
#'
#' @param p probabilities, in (0, 1). For a \eqn{T}-year return level use
#'   \code{p = 1 - 1 / T}.
#' @param location,scale,shape GEV location, scale (> 0) and shape
#'   parameters.
#' @param lower.tail logical; if \code{FALSE}, \code{p} is taken as an
#'   upper-tail (exceedance) probability, so that \code{p = 1 / T} gives the
#'   \eqn{T}-year return level.
#'
#' @details
#'
#' The GEV quantile function is
#' \deqn{z_p = \mu - \sigma [1 - \{-\log(p)\}^{-\xi}] / \xi,}
#' with the Gumbel limit \eqn{z_p = \mu - \sigma \log\{-\log(p)\}} used when
#' \eqn{|\xi| < 10^{-8}}.
#'
#' The arguments are recycled to a common length. If an argument of that
#' length has dimensions (e.g. an \code{nx} by \code{ny} matrix of
#' parameters), the result has the same dimensions.
#'
#' Quantiles for a fitted model, with standard errors, are available
#' directly from \code{\link{predict.evgmrf}} through its \code{prob}
#' argument; \code{gev_quantile} is for parameters you have computed
#' yourself.
#'
#' @return A numeric vector, matrix or array of quantiles.
#'
#' @seealso \code{\link{predict.evgmrf}}
#'
#' @examples
#'
#' # 100-year return levels for a 2 x 3 grid of parameters
#' loc <- matrix(c(10, 11, 12, 10, 11, 12), 2)
#' scl <- matrix(2, 2, 3)
#' shp <- matrix(c(-0.1, 0, 0.1, 0.05, 0.1, 0.2), 2)
#' gev_quantile(1 - 1 / 100, loc, scl, shp)
#' gev_quantile(1 / 100, loc, scl, shp, lower.tail = FALSE)
#'
#' @export
#'
gev_quantile <- function(p, location, scale, shape, lower.tail = TRUE) {
  args <- list(p = p, location = location, scale = scale, shape = shape)
  for (nm in names(args)) {
    if (!is.numeric(args[[nm]]) || length(args[[nm]]) == 0)
      stop("`", nm, "` must be a non-empty numeric vector, matrix or array; ",
           "received ", if (length(args[[nm]]) == 0) "length 0" else class(args[[nm]])[1],
           ".", call. = FALSE)
  }
  if (!is.logical(lower.tail) || length(lower.tail) != 1 || is.na(lower.tail))
    stop("`lower.tail` must be TRUE or FALSE.", call. = FALSE)
  if (any(p <= 0 | p >= 1, na.rm = TRUE))
    stop("`p` must be in (0, 1).", call. = FALSE)
  if (any(scale <= 0, na.rm = TRUE))
    stop("`scale` must be positive.", call. = FALSE)
  n <- max(lengths(args))
  shaped <- Filter(function(x) length(x) == n && !is.null(dim(x)), args)
  args <- lapply(args, function(x) rep_len(as.vector(x), n))
  yp <- if (lower.tail) -log(args$p) else -log1p(-args$p)
  xi <- args$shape
  gumbel <- !is.na(xi) & abs(xi) < 1e-8
  out <- args$location - args$scale * (1 - yp^(-xi)) / xi
  out[gumbel] <- (args$location - args$scale * log(yp))[gumbel]
  if (length(shaped)) {
    dim(out) <- dim(shaped[[1]])
    dimnames(out) <- dimnames(shaped[[1]])
  }
  out
}
