# ==============================================================================
# fun_poly.R  --  Polynomial time-course function specification
# ==============================================================================

#' Polynomial time-course function
#'
#' Specifies a polynomial time-course model of the form:
#'   D_k(t) = d_{k,1} * t + d_{k,2} * t^2 + ... + d_{k,p} * t^p
#'
#' where D_k(t) is the effect of treatment k relative to the reference at time t.
#' All coefficients are estimated as relative (treatment-specific) effects.
#'
#' @param degree Integer. Polynomial degree (1 = linear, 2 = quadratic, etc.).
#'   Degree 1 is recommended as a starting point; higher degrees risk overfitting
#'   and may cause convergence issues with sparse data.
#' @param method Character. "random" (random-effects, default) or "common" (fixed-effect).
#'   Currently, a single tau^2 is shared across all polynomial coefficients.
#'
#' @return A list of class "tc_fun" describing the time-course model.
#' @export
#'
#' @examples
#' tpoly(degree = 1)          # linear
#' tpoly(degree = 2)          # quadratic
#' tpoly(degree = 1, method = "common")  # fixed-effect linear
tpoly <- function(degree = 1, method = "random") {
  if (!is.numeric(degree) || length(degree) != 1 || degree < 1 || degree > 6)
    stop("'degree' must be a single integer between 1 and 6.")
  degree <- as.integer(degree)
  if (!method %in% c("common", "random"))
    stop("'method' must be 'common' or 'random'.")

  basis_fn <- function(time) {
    # Returns an n x degree matrix with columns time^1, time^2, ..., time^degree
    t_mat <- outer(as.numeric(time), seq_len(degree), `^`)
    colnames(t_mat) <- paste0("t", seq_len(degree))
    t_mat
  }

  structure(
    list(
      type        = "poly",
      degree      = degree,
      method      = method,
      n_params    = degree,
      param_names = paste0("d.", seq_len(degree)),
      knots       = NULL,
      basis_fn    = basis_fn
    ),
    class = "tc_fun"
  )
}

#' @export
print.tc_fun <- function(x, ...) {
  if (x$type == "poly") {
    cat(sprintf("Polynomial time-course (degree = %d, method = %s)\n",
                x$degree, x$method))
    cat(sprintf("  Model: D_k(t) = %s\n",
                paste0("d_{k,", seq_len(x$degree), "} * t^", seq_len(x$degree),
                       collapse = " + ")))
  } else {
    cat(sprintf("Spline time-course (type = %s, basis functions = %s, method = %s)\n",
                x$spline_type,
                if (is.null(x$n_params)) "TBD at fit time" else x$n_params,
                x$method))
  }
  invisible(x)
}
