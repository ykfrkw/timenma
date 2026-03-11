# ==============================================================================
# fun_spline.R  --  Spline time-course function specification
# ==============================================================================

#' Spline time-course function
#'
#' Specifies a spline-based time-course model. The basis is evaluated at fit
#' time using the observed time range and specified knot placement.
#'
#' Supported spline types:
#' \describe{
#'   \item{"bs"}{B-spline (default). Flexible, allows extrapolation. Use
#'     `degree = 3` (cubic) in most cases.}
#'   \item{"ns"}{Natural cubic spline. Constrained to be linear outside the
#'     boundary knots — safer for extrapolation.}
#'   \item{"ls"}{Piecewise linear spline. Simpler, fewer parameters.}
#' }
#'
#' @param type Character. Spline type: "bs" (B-spline, default), "ns" (natural
#'   cubic spline), or "ls" (piecewise linear spline).
#' @param knots Numeric vector. Explicit interior knot positions (on the time
#'   scale). If NULL, knots are placed at equally spaced quantiles of the
#'   observed time distribution.
#' @param nknots Integer. Number of interior knots when `knots = NULL`.
#'   Default 2.
#' @param degree Integer. Spline polynomial degree (only used for "bs").
#'   Default 3 (cubic). For "ns" and "ls", this argument is ignored.
#' @param method Character. "random" (random-effects, default) or "common".
#'
#' @return A list of class "tc_fun".
#' @export
#'
#' @examples
#' tspline()                          # B-spline, 2 interior knots
#' tspline(type = "ns", nknots = 3)   # natural cubic spline, 3 knots
#' tspline(knots = c(4, 12))          # B-spline with knots at t=4 and t=12
tspline <- function(type    = "bs",
                    knots   = NULL,
                    nknots  = 2,
                    degree  = 3,
                    method  = "random") {

  if (!type %in% c("bs", "ns", "ls"))
    stop("'type' must be 'bs', 'ns', or 'ls'.")
  if (!is.null(knots) && !is.numeric(knots))
    stop("'knots' must be a numeric vector or NULL.")
  if (!method %in% c("common", "random"))
    stop("'method' must be 'common' or 'random'.")

  # n_params and param_names are determined at fit time when knots are set
  basis_fn_factory <- function(knots_actual, Boundary.knots = NULL) {
    force(knots_actual)
    force(Boundary.knots)
    function(time) {
      time <- as.numeric(time)
      if (type == "bs") {
        mat <- splines::bs(time,
                           knots           = knots_actual,
                           degree          = degree,
                           Boundary.knots  = Boundary.knots,
                           intercept       = FALSE)
      } else if (type == "ns") {
        mat <- splines::ns(time,
                           knots           = knots_actual,
                           Boundary.knots  = Boundary.knots,
                           intercept       = FALSE)
      } else {  # "ls": piecewise linear
        mat <- cbind(time,
                     do.call(cbind,
                             lapply(knots_actual, function(k) pmax(time - k, 0))))
        colnames(mat) <- c("t", paste0("t_knot", seq_along(knots_actual)))
      }
      mat
    }
  }

  structure(
    list(
      type        = "spline",
      spline_type = type,
      degree      = degree,
      knots       = knots,      # user-specified knots (may be NULL)
      nknots      = nknots,     # used when knots = NULL
      method      = method,
      n_params    = NULL,       # filled in by timenma() at fit time
      param_names = NULL,       # filled in by timenma() at fit time
      basis_fn_factory = basis_fn_factory,
      basis_fn    = NULL        # filled in by timenma() at fit time
    ),
    class = "tc_fun"
  )
}
