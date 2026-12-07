#' Reducing Array Dimensions to Drop NA-Filled Dimensions
#'
#' Function \code{tighten} takes a three-dimensional array with NAs in, and reduces 
#' dimension, if possible.
#'
#' @param x an array, or matrix if W supplied, or array if W supplied and r-largest
#' 
#' @details
#' 
#' To do.
#' 
#' @examples
#'
#' # To follow
#'
#' @return An \code{array}
#' 
#' @export
#' 
tighten <- function(x) {
  x <- apply(x, 2:3, sort, decreasing = TRUE, na.last = TRUE)
  end <- max(apply(x, 2:3, function(x) min(which(!is.finite(x)))))
  x[1:end, , ]
}

# index2W <- function(ind) {
#   n <- nrow(ind)
#   k <- paste(ind[, 1], ind[, 2])
#   right <- match(paste(ind[, 1] + 1, ind[, 2]), k)
#   up    <- match(paste(ind[, 1], ind[, 2] + 1), k)
#   i <- c(which(!is.na(right)), which(!is.na(up)))
#   j <- c(right[!is.na(right)], up[!is.na(up)])
#   Matrix::sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(n, n))
# }
