# ==============================================================================
# methods.R  --  S3 methods for timenma objects
# ==============================================================================

# Suppress R CMD CHECK "no visible binding" notes for ggplot2 aes() columns
utils::globalVariables(c("time", "estimate", "treat", "lower", "upper",
                          "is_ref", "TE", "treat2"))

# ---- Internal helpers -------------------------------------------------------

.is_binary <- function(sm) sm %in% c("OR", "RR")

# Labels and back-transformation for each sm
.sm_label <- function(sm, backtransf = FALSE) {
  if (!backtransf) {
    switch(sm, MD = "MD", SMD = "SMD", OR = "log(OR)", RR = "log(RR)", sm)
  } else {
    switch(sm, OR = "OR", RR = "RR", sm)  # MD/SMD unchanged
  }
}

.backtransf_df <- function(df, sm) {
  if (.is_binary(sm)) {
    df$estimate <- exp(df$estimate)
    df$lower    <- exp(df$lower)
    df$upper    <- exp(df$upper)
    # SE is on log scale; on original scale it's no longer symmetric
    df$se       <- NA_real_
  }
  df
}

# ---- Coefficient table ------------------------------------------------------

.coef_table <- function(x) {
  beta   <- stats::coef(x$fit)
  se_vec <- sqrt(diag(stats::vcov(x$fit)))
  z      <- beta / se_vec
  pval   <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  ci_lo  <- beta - 1.96 * se_vec
  ci_hi  <- beta + 1.96 * se_vec

  data.frame(
    Parameter = names(beta),
    Estimate  = round(beta,   4),
    SE        = round(se_vec, 4),
    CI_lo     = round(ci_lo,  4),
    CI_hi     = round(ci_hi,  4),
    z         = round(z,      3),
    p         = round(pval,   4),
    row.names = NULL,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# ---- print ------------------------------------------------------------------

#' @export
print.timenma <- function(x, digits = 4, ...) {
  cat("Time-Course Network Meta-Analysis\n")
  cat("==================================\n\n")
  cat("Call:\n "); cat(paste(deparse(x$call), collapse = "\n "), "\n\n")

  n_studies <- length(unique(x$data$studlab))
  cat("Network:\n")
  cat(sprintf("  Treatments  : %s\n", paste(x$all_treats, collapse = ", ")))
  cat(sprintf("  Reference   : %s\n", x$reference.group))
  cat(sprintf("  Studies     : %d\n", n_studies))
  cat(sprintf("  Time points : %s\n",
              paste(sort(unique(x$data$time)), collapse = ", ")))
  cat(sprintf("  Observations: %d (contrast \u00d7 timepoint rows)\n\n",
              nrow(x$data)))

  if (x$fun$type == "poly") {
    cat(sprintf("Time-course : Polynomial (degree %d)\n", x$fun$degree))
  } else {
    cat(sprintf("Time-course : Spline (%s, %d basis fns, knots: %s)\n",
                x$fun$spline_type, x$p,
                if (!is.null(x$knots)) paste(round(x$knots, 2), collapse = ", ")
                else "auto"))
  }
  cat(sprintf("Summary meas: %s\n", .sm_label(x$sm)))
  cat(sprintf("Method      : %s\n", x$method.tau))
  if (.is_binary(x$sm))
    cat("  (Coefficients are on the log scale; use backtransf=TRUE in predict()/tc_effects() for OR/RR)\n")
  cat(sprintf("rho (temporal corr): %.3f\n\n", x$rho))

  cat("Fixed effects (time-course parameters):\n")
  ct <- .coef_table(x)
  print(ct, row.names = FALSE, digits = digits)

  if (!is.null(x$fit$sigma2) && length(x$fit$sigma2) > 0) {
    tau2 <- x$fit$sigma2[1]
    cat(sprintf("\nBetween-study variance tau^2 = %.4f  (tau = %.4f)\n",
                tau2, sqrt(tau2)))
  }
  invisible(x)
}

# ---- summary ----------------------------------------------------------------

#' @export
summary.timenma <- function(object, ...) {
  print(object, ...)
  cat("\n--- Model Fit ---\n")
  cat(sprintf("  Log-likelihood : %.3f\n", stats::logLik(object$fit)))
  if (!is.null(object$fit$fit.stats)) {
    aic_col <- if ("REML" %in% colnames(object$fit$fit.stats)) "REML" else "ML"
    cat(sprintf("  AIC            : %.3f\n", object$fit$fit.stats["AIC", aic_col]))
    cat(sprintf("  BIC            : %.3f\n", object$fit$fit.stats["BIC", aic_col]))
  }
  invisible(object)
}

# ---- coef and vcov ----------------------------------------------------------

#' @export
coef.timenma <- function(object, ...) stats::coef(object$fit)

#' @export
vcov.timenma <- function(object, ...) stats::vcov(object$fit)

# ---- predict ----------------------------------------------------------------

#' Predict treatment effects over time
#'
#' Computes predicted treatment effects (with CIs) at arbitrary time points.
#' For binary outcomes (OR, RR), estimates are on the log scale by default;
#' set `backtransf = TRUE` to obtain OR/RR on the original ratio scale.
#'
#' @param object  A fitted `timenma` object.
#' @param times   Numeric vector of time points.
#' @param treats  Character vector of treatments to predict. Default: all active.
#' @param level   Confidence level. Default 0.95.
#' @param backtransf Logical. If `TRUE` and `sm %in% c("OR","RR")`, exponentiate
#'   estimates and CI bounds to return OR or RR on the ratio scale. Default FALSE.
#' @param ...     Unused.
#'
#' @return Data frame of class `c("timenma_predict","data.frame")` with columns
#'   `treat, time, estimate, se, lower, upper`.
#'
#' @export
predict.timenma <- function(object, times = NULL, treats = NULL,
                           level = 0.95, backtransf = FALSE, ...) {
  if (is.null(times))
    times <- seq(min(object$data$time), max(object$data$time), length.out = 100)
  if (is.null(treats))
    treats <- object$active_treats

  unknown <- setdiff(treats, c(object$active_treats, object$reference.group))
  if (length(unknown) > 0)
    warning(sprintf("Unknown treatments (skipped): %s", paste(unknown, collapse=", ")))
  treats <- intersect(treats, object$active_treats)
  if (length(treats) == 0) stop("No valid active treatments to predict.")

  z_crit <- stats::qnorm(1 - (1 - level) / 2)
  beta   <- stats::coef(object$fit)
  V_beta <- stats::vcov(object$fit)
  n_full <- object$K * object$p          # full X columns (before dropping)
  rc     <- object$retained_cols         # indices into full X kept by rma.mv

  result <- do.call(rbind, lapply(treats, function(k) {
    k_idx <- which(object$active_treats == k)
    do.call(rbind, lapply(times, function(t) {
      phi <- as.numeric(object$basis_fn(t))

      # Build full contrast vector, then restrict to retained columns
      c_full            <- numeric(n_full)
      col_idx           <- (k_idx - 1L) * object$p + seq_len(object$p)
      c_full[col_idx]   <- phi
      c_vec             <- c_full[rc]    # length = length(beta)

      est <- sum(c_vec * beta)
      se  <- sqrt(as.numeric(crossprod(c_vec, V_beta %*% c_vec)))
      data.frame(treat = k, time = t,
                 estimate = est, se = se,
                 lower = est - z_crit * se,
                 upper = est + z_crit * se,
                 stringsAsFactors = FALSE)
    }))
  }))

  rownames(result) <- NULL
  result$treat <- factor(result$treat, levels = object$active_treats)

  if (backtransf && .is_binary(object$sm))
    result <- .backtransf_df(result, object$sm)

  attr(result, "reference.group") <- object$reference.group
  attr(result, "level")           <- level
  attr(result, "sm")              <- object$sm
  attr(result, "backtransf")      <- backtransf
  class(result) <- c("timenma_predict", "data.frame")
  result
}

# ---- plot.timenma_predict -----------------------------------------------------

#' Plot predicted time-course treatment effects
#'
#' Two display styles:
#' \describe{
#'   \item{"effect"}{(default) Y-axis = treatment effect vs reference. Reference
#'     is always at 0. Shows the DIFFERENCE between treatments.}
#'   \item{"trajectory"}{Y-axis = outcome value. Both the reference arm and each
#'     active arm are plotted together. Useful for showing clinical trajectories
#'     (e.g., "this is what the placebo group does, and this is what the treated
#'     group does"). Requires `ref_traj` to specify the reference arm trajectory.}
#' }
#'
#' @param x          A `timenma_predict` object from `predict.timenma()`.
#' @param style      `"effect"` (default) or `"trajectory"`.
#' @param ref_traj   Reference arm trajectory for `style = "trajectory"`. Can be:
#'   \describe{
#'     \item{Scalar (e.g., `0`)}{Flat horizontal line at this value. Reasonable
#'       default for CFB data where the reference arm is assumed unchanged.}
#'     \item{Function `f(t)`}{Called at each prediction time point.}
#'     \item{Data frame with columns `time` and `y`}{Linearly interpolated at
#'       prediction times. Typical use: paste in the reference arm's observed
#'       mean values.}
#'   }
#' @param ref_label  Label for the reference arm line in `"trajectory"` plots.
#'   Default: the reference treatment name.
#' @param add_points Logical. Overlay observed contrasts? Default FALSE.
#'   (Only works with `style = "effect"`.)
#' @param obs_data   Data frame with columns `treat2, time, TE` for raw contrasts.
#' @param ...        Unused.
#'
#' @export
plot.timenma_predict <- function(x,
                                style      = "effect",
                                ref_traj   = 0,
                                ref_label  = NULL,
                                add_points = FALSE,
                                obs_data   = NULL,
                                xlim       = NULL,
                                ylim       = NULL,
                                ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required. install.packages('ggplot2')")
  if (!style %in% c("effect", "trajectory"))
    stop("'style' must be 'effect' or 'trajectory'.")

  ref  <- attr(x, "reference.group")
  lev  <- round(attr(x, "level") * 100)
  sm   <- attr(x, "sm")
  bt   <- isTRUE(attr(x, "backtransf"))
  if (is.null(ref_label)) ref_label <- ref

  df <- as.data.frame(x)

  if (style == "effect") {
    # ---- Effect plot (current behaviour) ------------------------------------
    sm_lbl <- .sm_label(sm, bt)
    ylab <- if (.is_binary(sm) && bt) {
      sprintf("%s (ratio scale) vs %s", sm_lbl, ref)
    } else {
      sprintf("Effect vs %s (%s)", ref, sm_lbl)
    }

    g <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = estimate,
                                           color = treat, fill = treat)) +
         ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                              alpha = 0.15, color = NA) +
         ggplot2::geom_line(linewidth = 1) +
         ggplot2::geom_hline(
           yintercept = if (.is_binary(sm) && bt) 1 else 0,
           linetype = "dashed", color = "grey50") +
         ggplot2::labs(x = "Time", y = ylab,
                       color = "Treatment", fill = "Treatment",
                       title = "Time-Course NMA: Treatment Effects",
                       subtitle = sprintf("%d%% confidence intervals", lev)) +
         ggplot2::theme_bw() +
         ggplot2::theme(legend.position = "bottom")

    if (add_points && !is.null(obs_data)) {
      g <- g + ggplot2::geom_point(
                 data = obs_data,
                 ggplot2::aes(x = time, y = TE, color = treat2),
                 inherit.aes = FALSE, shape = 16, alpha = 0.6, size = 2)
    }

  } else {
    # ---- Trajectory plot (both arms) ----------------------------------------

    times_vec <- sort(unique(df$time))

    # Evaluate reference arm trajectory at each time point
    ref_y <- .eval_ref_traj(ref_traj, times_vec)

    # Build reference arm data frame
    ref_df <- data.frame(
      treat    = ref_label,
      time     = times_vec,
      estimate = ref_y,
      lower    = ref_y,
      upper    = ref_y,
      is_ref   = TRUE,
      stringsAsFactors = FALSE
    )

    # Add reference arm trajectory to each treatment's predictions
    trt_df <- df
    trt_df$is_ref <- FALSE

    # Compute treatment trajectory = reference trajectory + effect
    trt_df <- do.call(rbind, lapply(levels(x$treat), function(k) {
      sub <- trt_df[as.character(trt_df$treat) == k, ]
      # Interpolate ref_y at sub$time
      ref_at_t <- stats::approx(times_vec, ref_y, xout = sub$time, rule = 2)$y
      sub$estimate <- sub$estimate + ref_at_t
      sub$lower    <- sub$lower    + ref_at_t
      sub$upper    <- sub$upper    + ref_at_t
      sub
    }))
    trt_df$treat <- as.character(trt_df$treat)

    # Combine
    all_df <- rbind(
      ref_df[, c("treat","time","estimate","lower","upper","is_ref")],
      trt_df[, c("treat","time","estimate","lower","upper","is_ref")]
    )
    all_df$treat <- factor(all_df$treat,
                            levels = c(ref_label, levels(x$treat)))

    # Separate: reference (dashed) vs active (solid) lines
    ref_line <- all_df[all_df$is_ref, ]
    act_line <- all_df[!all_df$is_ref, ]

    sm_lbl <- .sm_label(sm, isTRUE(attr(x, "backtransf")))
    ylab <- sprintf("Outcome (%s)", sm_lbl)

    g <- ggplot2::ggplot(act_line,
                          ggplot2::aes(x = time, y = estimate,
                                       color = treat, fill = treat)) +
         ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
                              alpha = 0.15, color = NA) +
         ggplot2::geom_line(linewidth = 1) +
         # Reference arm: grey dashed line (no CI ribbon, since ref_traj is assumed)
         ggplot2::geom_line(data = ref_line,
                            ggplot2::aes(x = time, y = estimate),
                            inherit.aes = FALSE,
                            color = "grey30", linewidth = 1,
                            linetype = "dashed") +
         ggplot2::annotate("text",
                           x    = max(times_vec),
                           y    = ref_y[length(ref_y)],
                           label = ref_label,
                           hjust = -0.1, color = "grey30", size = 3.5) +
         ggplot2::labs(x = "Time", y = ylab,
                       color = "Treatment", fill = "Treatment",
                       title = "Time-Course NMA: Arm Trajectories",
                       subtitle = sprintf(
                         "%d%% CI for active arms; reference arm = %s (dashed)",
                         lev, ref_label)) +
         ggplot2::theme_bw() +
         ggplot2::theme(legend.position = "bottom",
                        plot.margin = ggplot2::margin(5, 30, 5, 5, "pt"))
  }

  if (!is.null(xlim) || !is.null(ylim))
    g <- g + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)

  g
}

# Helper: evaluate reference trajectory at given times
.eval_ref_traj <- function(ref_traj, times) {
  if (is.numeric(ref_traj) && length(ref_traj) == 1) {
    # Scalar: flat line
    rep(ref_traj, length(times))
  } else if (is.function(ref_traj)) {
    as.numeric(ref_traj(times))
  } else if (is.data.frame(ref_traj)) {
    if (!all(c("time","y") %in% names(ref_traj)))
      stop("ref_traj data frame must have columns 'time' and 'y'.")
    stats::approx(ref_traj$time, ref_traj$y, xout = times, rule = 2)$y
  } else {
    stop("'ref_traj' must be a scalar, a function, or a data.frame with columns 'time' and 'y'.")
  }
}

# ---- tc_effects: forest-table at a given time point -------------------------

#' Effect estimates at a specific time point
#'
#' Returns a tidy table of estimates and CIs for all active treatments vs
#' reference at a single time, suitable for a forest plot.
#'
#' @param x          A fitted `timenma` object.
#' @param time       A single numeric time point.
#' @param level      Confidence level. Default 0.95.
#' @param backtransf Logical. Back-transform OR/RR to ratio scale? Default FALSE.
#'
#' @return Data frame with one row per active treatment.
#' @export
tc_effects <- function(x, time, level = 0.95, backtransf = FALSE) {
  if (!inherits(x, "timenma")) stop("'x' must be a timenma object.")
  if (length(time) != 1)     stop("'time' must be a single value.")
  pred <- predict(x, times = time, level = level, backtransf = backtransf)
  pred$treat <- as.character(pred$treat)
  pred
}
