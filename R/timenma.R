# ==============================================================================
# timenma.R  --  Main fitting function for time-course network meta-analysis
# ==============================================================================

#' Time-Course Network Meta-Analysis (Frequentist)
#'
#' Fits a frequentist time-course NMA model using a netmeta-style interface.
#' Supports polynomial and spline time-course functions. Handles:
#'   - Change-from-baseline and absolute-value outcomes (mixed within a network)
#'   - Within-study temporal correlation (compound symmetry)
#'   - Multi-arm studies (covariance between comparisons sharing a reference arm)
#'   - Pairwise meta-analysis as a special case (K=2 treatments)
#'
#' Statistical model:
#'   TE_{i,kk',t} = D_k(t) - D_{k'}(t) + delta_{i,kk'} + epsilon_{i,kk',t}
#'
#'   D_k(t)       = sum_j d_{k,j} * phi_j(t)   [time-course for treatment k]
#'   D_{ref}(t)   = 0                            [reference = 0 by convention]
#'   delta_{i,kk'}~ N(0, tau^2)                 [between-study heterogeneity]
#'   epsilon       ~ N(0, V_i)                   [sampling error; V_i known]
#'
#' Estimation: REML (or ML) via metafor::rma.mv().
#'
#' NMA consistency is built into the design matrix (Lu-Ades framework):
#' d_{A,C} = d_{A,B} + d_{B,C} is satisfied by construction.
#'
#' Works for pairwise data (K=2) as well as networks (K>2).
#'
#' @param TE     Pairwise treatment effect (contrast).
#' @param seTE   Standard error of TE.
#' @param treat1 Reference arm label for this comparison (usually the control).
#' @param treat2 Active arm label for this comparison.
#' @param studlab Study label.
#' @param time   Time point (numeric).
#' @param data   Optional data frame. If provided, the above can be unquoted
#'   column names. Passing the output of \code{tc_pairwise()} here is the
#'   recommended workflow.
#' @param fun    Time-course function specification: \code{\link{tpoly}()} or
#'   \code{\link{tspline}()}. Default: \code{tpoly(degree = 1)}.
#' @param rho    Within-study temporal correlation (scalar, compound symmetry
#'   assumed). Set to 0 (default) for independence. Reasonable range: 0-0.9.
#'   Note: this is the correlation of arm-level errors across time; the implied
#'   correlation of pairwise contrasts is typically lower.
#' @param method.tau Heterogeneity estimation method: "REML" (default), "ML",
#'   "DL" (DerSimonian-Laird, moment estimator, fast), or "none" (no
#'   heterogeneity = common-effect model).
#' @param reference.group Reference treatment label. If NULL, inferred as the
#'   most frequent treat1 value (or first alphabetically from treat1).
#' @param sm    Summary measure label (e.g., "MD", "SMD", "OR"). Stored for
#'   display purposes only; does not affect computation.
#' @param se_ref Optional column name or vector of reference-arm SEs for
#'   multi-arm covariance. If data comes from \code{tc_pairwise()}, this is
#'   included automatically as the "se_ref" column.
#' @param ...   Additional arguments passed to \code{metafor::rma.mv()}.
#'
#' @return An object of class "timenma" with components:
#' \describe{
#'   \item{fit}{The fitted \code{rma.mv} object.}
#'   \item{data}{The processed contrast-level data frame.}
#'   \item{fun}{The time-course function specification.}
#'   \item{X}{NMA design matrix (fixed effects).}
#'   \item{V}{Sampling covariance matrix.}
#'   \item{active_treats}{Non-reference treatment labels.}
#'   \item{reference.group}{Reference treatment label.}
#'   \item{p}{Number of time-course basis functions.}
#'   \item{K}{Number of non-reference treatments.}
#'   \item{basis_fn}{The evaluated basis function.}
#'   \item{knots}{Knot positions (spline models only).}
#' }
#'
#' @export
#'
#' @examples
#' # --- Example: 3 treatments, 2 time points, linear time-course ---
#' dat <- data.frame(
#'   studlab = c("S1","S1","S1","S1","S2","S2","S2","S2","S2","S2"),
#'   treat   = c("A","A","B","B","A","A","B","B","C","C"),
#'   time    = c(4, 8, 4, 8, 4, 8, 4, 8, 4, 8),
#'   y       = c(2.0, 3.5, 4.2, 6.5, 1.8, 3.1, 4.0, 6.2, 5.1, 7.8),
#'   se      = c(0.30, 0.40, 0.35, 0.45, 0.25, 0.35, 0.30, 0.40, 0.32, 0.42)
#' )
#' p <- tc_pairwise(treat, y, se, time, studlab, data = dat, reference = "A")
#' tc <- timenma(TE, seTE, treat1, treat2, studlab, time,
#'              data = p, fun = tpoly(degree = 1))
#' print(tc)
timenma <- function(TE, seTE, treat1, treat2, studlab, time,
                   data            = NULL,
                   fun             = tpoly(degree = 1),
                   rho             = 0,
                   method.tau      = "REML",
                   reference.group = NULL,
                   sm              = "MD",
                   se_ref          = NULL,
                   ...) {

  if (!inherits(fun, "tc_fun"))
    stop("'fun' must be a tc_fun object (e.g., tpoly(1) or tspline()).")

  # ---- 1. Parse data -------------------------------------------------------
  if (!is.null(data)) {
    TE      <- .eval_col(substitute(TE),      data, parent.frame())
    seTE    <- .eval_col(substitute(seTE),    data, parent.frame())
    treat1  <- .eval_col(substitute(treat1),  data, parent.frame())
    treat2  <- .eval_col(substitute(treat2),  data, parent.frame())
    studlab <- .eval_col(substitute(studlab), data, parent.frame())
    time    <- .eval_col(substitute(time),    data, parent.frame())
    # se_ref: from data frame if present, otherwise from argument
    if ("se_ref" %in% names(data) && is.null(se_ref)) {
      se_ref <- data$se_ref
    }
  }

  df <- data.frame(
    studlab    = as.character(studlab),
    treat1     = as.character(treat1),
    treat2     = as.character(treat2),
    time       = as.numeric(time),
    TE         = as.numeric(TE),
    seTE       = as.numeric(seTE),
    stringsAsFactors = FALSE
  )
  if (!is.null(se_ref)) df$se_ref <- as.numeric(se_ref)

  # ---- 2. Validate ---------------------------------------------------------
  if (any(is.na(df$TE)))   stop("'TE' contains missing values.")
  if (any(is.na(df$seTE))) stop("'seTE' contains missing values.")
  if (any(df$seTE <= 0))   stop("'seTE' must be strictly positive.")
  if (!is.numeric(rho) || rho < -1 || rho > 1)
    stop("'rho' must be a scalar in [-1, 1].")
  if (!method.tau %in% c("REML", "ML", "DL", "none"))
    stop("'method.tau' must be 'REML', 'ML', 'DL', or 'none'.")

  # ---- 3. Reference and treatment labels -----------------------------------
  all_treats <- sort(unique(c(df$treat1, df$treat2)))

  if (is.null(reference.group)) {
    reference.group <- names(sort(table(df$treat1), decreasing = TRUE))[1]
    message(sprintf("reference.group not specified; using '%s'.", reference.group))
  }
  if (!reference.group %in% all_treats)
    stop(sprintf("reference.group '%s' not found in treat1/treat2.", reference.group))

  active_treats <- all_treats[all_treats != reference.group]
  K <- length(active_treats)
  if (K == 0) stop("No non-reference treatments found.")

  # ---- 4. Time-course basis function ---------------------------------------
  all_times <- sort(unique(df$time))

  if (fun$type == "spline") {
    # Left boundary = min(0, min_time) so that ns(0) = 0 for CFB data.
    # This means the spline is anchored at zero at t=0 (treatment effect = 0
    # at baseline), which is appropriate for change-from-baseline outcomes.
    # Right boundary = max observed time.
    boundary <- c(min(0, min(all_times)), max(all_times))
    if (is.null(fun$knots)) {
      # Place interior knots at equally-spaced quantiles of the observed times
      probs        <- seq(0, 1, length.out = fun$nknots + 2)[c(-1, -(fun$nknots + 2))]
      knots_actual <- as.numeric(quantile(all_times, probs = probs))
    } else {
      knots_actual <- fun$knots
    }
    basis_fn <- fun$basis_fn_factory(knots_actual, Boundary.knots = boundary)
    test_basis     <- basis_fn(all_times[1])
    p              <- ncol(test_basis)
    fun$n_params   <- p
    fun$param_names <- paste0("d.", seq_len(p))
    fun$basis_fn   <- basis_fn
    fun$knots      <- knots_actual
  } else {
    basis_fn <- fun$basis_fn
    p        <- fun$n_params
    knots_actual <- NULL
  }

  # ---- 5. NMA design matrix X ----------------------------------------------
  X <- build_X(df, active_treats, reference.group, basis_fn, p)

  # ---- 6. Sampling covariance matrix V -------------------------------------
  df$comparison       <- paste0(df$treat2, " vs ", df$treat1)
  df$study_comparison <- paste0(df$studlab, "::", df$comparison)

  V <- build_V(df, rho = rho)
  V <- ensure_pd(V)

  # ---- 7. Fit via metafor::rma.mv ------------------------------------------
  if (!requireNamespace("metafor", quietly = TRUE))
    stop("Package 'metafor' is required. Install with: install.packages('metafor')")

  metafor_method <- switch(method.tau,
    "REML" = "REML",
    "ML"   = "ML",
    "DL"   = "DL",
    "none" = "FE"
  )

  # Construct random-effects structure
  if (method.tau == "none") {
    # Common-effect model (no heterogeneity term)
    fit <- metafor::rma.mv(
      yi        = df$TE,
      V         = V,
      mods      = X,
      intercept = FALSE,
      method    = "FE",
      ...
    )
  } else {
    # Random-effects: one random intercept per study-comparison
    # This captures between-study heterogeneity in overall treatment level.
    # For richer heterogeneity structure (per-parameter tau), see the
    # 'random_basis' argument (not yet implemented; future work).
    fit <- metafor::rma.mv(
      yi        = df$TE,
      V         = V,
      mods      = X,
      intercept = FALSE,
      random    = list(~ 1 | study_comparison),
      data      = df,
      method    = metafor_method,
      ...
    )
  }

  # ---- 8. Detect retained columns (rma.mv may drop collinear columns) -------
  # rma.mv silently drops redundant predictors; we record which columns of X
  # were kept so that predict() can build contrast vectors correctly.
  retained_cols <- which(colnames(X) %in% names(stats::coef(fit)))
  if (length(retained_cols) < ncol(X)) {
    dropped <- setdiff(colnames(X), names(stats::coef(fit)))
    warning(sprintf(
      paste0("%d basis column(s) dropped by rma.mv due to rank deficiency: %s.\n",
             "  This often happens with splines when boundary knots coincide\n",
             "  with observed time points. Consider fewer knots or tpoly()."),
      length(dropped), paste(dropped, collapse = ", ")),
      call. = FALSE)
  }

  # ---- 9. Return timenma object ----------------------------------------------
  structure(
    list(
      fit             = fit,
      data            = df,
      fun             = fun,
      rho             = rho,
      reference.group = reference.group,
      active_treats   = active_treats,
      all_treats      = all_treats,
      p               = p,
      K               = K,
      X               = X,
      V               = V,
      basis_fn        = basis_fn,
      knots           = knots_actual,
      retained_cols   = retained_cols,  # columns of X kept by rma.mv
      sm              = sm,
      method.tau      = method.tau,
      call            = match.call()
    ),
    class = "timenma"
  )
}
