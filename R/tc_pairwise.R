# ==============================================================================
# tc_pairwise.R  --  Convert arm-level longitudinal data to pairwise contrasts
# ==============================================================================

#' Convert arm-level longitudinal data to pairwise contrast format
#'
#' Computes pairwise treatment contrasts (TE, seTE) from arm-level aggregate
#' data, handling change-from-baseline (CFB) and endpoint (absolute value)
#' outcomes, including mixtures of both within the same network.
#'
#' ## Mixing CFB and endpoint outcomes
#'
#' In randomised trials, the expected treatment effect is the same whether
#' computed from CFB or endpoint data:
#'
#'   E[CFB contrast] = E[endpoint contrast]
#'
#' However, their **variances differ** by a factor of 2(1 - rho), where rho is the
#' within-person correlation between baseline and follow-up:
#'
#'   SE_cfb ~= SE_endpoint x sqrt(2(1 - rho))
#'
#' When rho > 0.5, CFB has a smaller SE (more precise); when rho < 0.5, endpoint
#' is more precise. The `rho_bl` argument allows you to convert endpoint SEs to
#' a CFB-equivalent scale so that all studies contribute on the same precision
#' metric. If `rho_bl = NULL` (default), SEs are used as reported (still valid
#' but the implicit weighting may favour whichever type happens to be more
#' precise in your data).
#'
#' **For SMD**: the pooled SD denominator also differs between CFB and endpoint.
#' Supplying `sd_bl` (baseline SD per arm) standardises all studies to the same
#' denominator, making mixed SMDs directly comparable.
#'
#' ## Supported summary measures
#'
#' \describe{
#'   \item{MD}{Mean difference. Requires `y` and `se` per arm.}
#'   \item{SMD}{Standardised MD. Requires `y`, `n`, and either `sd` or `se`;
#'     also accepts `sd_bl` for a baseline-SD denominator.}
#'   \item{OR}{Log odds ratio. Requires `r` and `n` per arm.}
#'   \item{RR}{Log risk ratio. Requires `r` and `n` per arm.}
#' }
#'
#' @param treat  Arm-level treatment label.
#' @param y      Mean outcome per arm (MD/SMD: mean; for OR/RR computed internally).
#' @param se     SE of `y` (SE of the mean). For SMD: SD is derived as
#'   `se * sqrt(n)` if `sd` is not supplied.
#' @param time   Follow-up time (numeric; any unit).
#' @param studlab Study label.
#' @param r      Event count per arm (binary outcomes).
#' @param n      Sample size per arm (binary outcomes, SMD, and MD when `sd` is given).
#' @param sd     Follow-up SD per arm (MD/SMD). When supplied together with `n`,
#'   SE is automatically computed as `se = sd / sqrt(n)`. This allows `y + sd + n`
#'   as an alternative to `y + se`.
#' @param sd_bl  **Baseline** SD per arm (SMD only). When provided, the pooled
#'   baseline SD is used as the SMD denominator, making CFB and endpoint SMDs
#'   directly comparable. Recommended when mixing outcome types.
#' @param data   Optional data frame; column names can be unquoted.
#' @param sm     Summary measure: `"MD"` (default), `"SMD"`, `"OR"`, `"RR"`.
#' @param reference Reference treatment label.
#' @param type   Outcome type per arm: `"cfb"` (change from baseline, default)
#'   or `"endpoint"` (absolute value). Can be a scalar applied to all rows or
#'   a column name/vector with one value per arm-row. The value `"abs"` is
#'   accepted as a synonym for `"endpoint"`.
#' @param rho_bl Within-person baseline-to-follow-up correlation used to convert
#'   **endpoint** SEs to CFB-equivalent scale. Scalar applied to all endpoint
#'   studies, or a column/vector with one value per arm-row. Range: [0, 1].
#'   `NULL` (default) = no conversion; SEs used as reported.
#'   Typical assumed value when unknown: 0.5 (Cochrane Handbook recommendation).
#'
#' @return Data frame of class `c("tc_pairwise", "data.frame")` with columns:
#' \describe{
#'   \item{studlab, treat1, treat2, time}{Identifiers.}
#'   \item{TE}{Pairwise contrast (log scale for OR/RR; standardised for SMD).}
#'   \item{seTE}{SE of TE. For endpoint rows with `rho_bl` given, this is
#'     CFB-equivalent (multiplied by sqrt(2(1-rho))).}
#'   \item{se_ref}{Per-arm SE of reference (for multi-arm covariance).}
#'   \item{comparison, study_comparison}{Labels.}
#'   \item{type_study}{Outcome type at study level.}
#'   \item{rho_bl_used}{The rho_bl value applied (NA if not applicable).}
#' }
#'
#' @export
tc_pairwise <- function(treat,
                        y         = NULL,
                        se        = NULL,
                        time,
                        studlab,
                        r         = NULL,
                        n         = NULL,
                        sd        = NULL,
                        sd_bl     = NULL,
                        data      = NULL,
                        sm        = "MD",
                        reference = NULL,
                        type      = "cfb",
                        rho_bl    = NULL) {

  if (!sm %in% c("MD", "SMD", "OR", "RR"))
    stop("'sm' must be one of 'MD', 'SMD', 'OR', 'RR'.")

  # ---- Standard evaluation --------------------------------------------------
  if (!is.null(data)) {
    treat   <- .eval_col(substitute(treat),   data, parent.frame())
    time    <- .eval_col(substitute(time),    data, parent.frame())
    studlab <- .eval_col(substitute(studlab), data, parent.frame())
    if (!missing(y))     y     <- .eval_col(substitute(y),     data, parent.frame())
    if (!missing(se))    se    <- .eval_col(substitute(se),    data, parent.frame())
    if (!missing(r))     r     <- .eval_col(substitute(r),     data, parent.frame())
    if (!missing(n))     n     <- .eval_col(substitute(n),     data, parent.frame())
    if (!missing(sd))    sd    <- .eval_col(substitute(sd),    data, parent.frame())
    if (!missing(sd_bl)) sd_bl <- .eval_col(substitute(sd_bl), data, parent.frame())
    if (!missing(rho_bl))
      rho_bl <- tryCatch(.eval_col(substitute(rho_bl), data, parent.frame()),
                         error = function(e) rho_bl)
    if (!missing(type))
      type <- tryCatch(.eval_col(substitute(type), data, parent.frame()),
                       error = function(e) type)
  }

  # ---- Input validation by sm -----------------------------------------------
  if (sm %in% c("OR", "RR")) {
    if (is.null(r) || is.null(n))
      stop("For sm='OR'/'RR', supply 'r' (events) and 'n' (sample size) per arm.")
    r <- as.numeric(r); n <- as.numeric(n)
    if (any(r < 0) || any(r > n)) stop("'r' must satisfy 0 <= r <= n.")
    needs_corr <- (r == 0 | r == n)
    r[needs_corr] <- r[needs_corr] + 0.5
    n[needs_corr] <- n[needs_corr] + 1
    if (sm == "OR") {
      y  <- log(r / (n - r))
      se <- sqrt(1/r + 1/(n - r))
    } else {
      y  <- log(r / n)
      se <- sqrt((n - r) / (r * n))
    }
  } else if (sm == "SMD") {
    if (is.null(y)) stop("For sm='SMD', 'y' (mean) is required.")
    if (is.null(n)) stop("For sm='SMD', 'n' (sample size) is required.")
    y <- as.numeric(y); n <- as.numeric(n)
    if (is.null(sd)) {
      if (is.null(se)) stop("For sm='SMD', supply 'sd' or 'se' (SE of mean).")
      sd <- as.numeric(se) * sqrt(n)
    } else {
      sd <- as.numeric(sd)
    }
    if (is.null(se)) se <- sd / sqrt(n)
    se <- as.numeric(se)
    if (!is.null(sd_bl)) sd_bl <- as.numeric(sd_bl)
  } else {
    # MD
    if (is.null(y)) stop("For sm='MD', 'y' (mean) is required.")
    if (is.null(se)) {
      if (!is.null(sd) && !is.null(n))
        se <- as.numeric(sd) / sqrt(as.numeric(n))
      else
        stop("For sm='MD', supply 'se' (SE of mean) or both 'sd' and 'n'.")
    }
    y  <- as.numeric(y)
    se <- as.numeric(se)
  }

  # ---- Normalise type values ------------------------------------------------
  # Accept "abs" as a synonym for "endpoint" (backward compatibility)
  type <- if (length(type) == 1) rep(type, length(treat)) else as.character(type)
  type[type == "abs"] <- "endpoint"
  if (!all(type %in% c("cfb", "endpoint")))
    stop("'type' values must be 'cfb' or 'endpoint' (or 'abs' as synonym for endpoint).")

  # ---- rho_bl: expand to per-row vector ------------------------------------
  rho_bl_vec <- if (is.null(rho_bl)) {
    rep(NA_real_, length(treat))
  } else {
    rho_v <- as.numeric(rho_bl)
    if (length(rho_v) == 1) rep(rho_v, length(treat)) else rho_v
  }
  if (any(!is.na(rho_bl_vec) & (rho_bl_vec < 0 | rho_bl_vec > 1)))
    stop("'rho_bl' must be in [0, 1].")

  # ---- Build internal data frame --------------------------------------------
  df <- data.frame(
    studlab   = as.character(studlab),
    treat     = as.character(treat),
    time      = as.numeric(time),
    y         = y,
    se        = se,
    type_arm  = type,
    rho_bl    = rho_bl_vec,
    stringsAsFactors = FALSE
  )
  if (sm == "SMD") {
    df$sd    <- sd
    if (!is.null(sd_bl)) df$sd_bl <- sd_bl
  }
  if (!is.null(n)) df$n <- as.numeric(n)

  if (any(is.na(df$y)))    stop("Computed/supplied 'y' contains NA values.")
  if (any(is.na(df$se)))   stop("Computed/supplied 'se' contains NA values.")
  if (any(df$se <= 0))     stop("'se' must be strictly positive.")
  if (any(is.na(df$time))) stop("'time' contains missing values.")

  # ---- Diagnose mixing -------------------------------------------------------
  type_by_study <- tapply(df$type_arm, df$studlab, function(x) unique(x))
  has_cfb      <- any(sapply(type_by_study, function(x) "cfb"      %in% x))
  has_endpoint <- any(sapply(type_by_study, function(x) "endpoint" %in% x))

  if (has_cfb && has_endpoint) {
    if (sm %in% c("MD", "SMD") && all(is.na(rho_bl_vec))) {
      warning(paste0(
        "Mixed CFB and endpoint outcomes detected.\n",
        "  For MD: TE estimates are comparable (same estimand under randomisation),\n",
        "    but endpoint studies have larger seTE (less weight). Specify 'rho_bl'\n",
        "    to convert endpoint SEs to CFB-equivalent (Cochrane recommended: 0.5).\n",
        if (sm == "SMD")
          "  For SMD: the pooled-SD denominators differ. Supply 'sd_bl' (baseline SD)\n    to standardise the denominator across outcome types."
        else ""
      ), call. = FALSE)
    }
    if (sm == "SMD" && !("sd_bl" %in% names(df))) {
      warning(paste0(
        "Mixed CFB/endpoint SMD: pooled-SD denominator is from follow-up (sd),\n",
        "  which differs between types. Providing 'sd_bl' (baseline SD per arm)\n",
        "  makes the SMD denominator consistent across CFB and endpoint studies."),
        call. = FALSE)
    }
  }

  # ---- Reference treatment --------------------------------------------------
  all_treats <- sort(unique(df$treat))
  if (is.null(reference)) {
    reference <- all_treats[1]
    message(sprintf("Reference treatment not specified; using '%s'.", reference))
  }
  if (!reference %in% all_treats)
    stop(sprintf("Reference treatment '%s' not found in data.", reference))

  # ---- Compute pairwise contrasts per study ---------------------------------
  studies <- unique(df$studlab)

  result_list <- lapply(studies, function(s) {

    d_s      <- df[df$studlab == s, ]
    treats_s <- unique(d_s$treat)

    ref_s <- if (reference %in% treats_s) {
      reference
    } else {
      r_fb <- sort(treats_s)[1]
      warning(sprintf("Reference '%s' absent in study '%s'; using '%s'.",
                      reference, s, r_fb), call. = FALSE)
      r_fb
    }

    active_s <- treats_s[treats_s != ref_s]
    if (length(active_s) == 0) {
      warning(sprintf("Study '%s' has only one arm; skipping.", s), call. = FALSE)
      return(NULL)
    }

    ref_data <- d_s[d_s$treat == ref_s, ]

    rows <- lapply(active_s, function(k) {
      k_data       <- d_s[d_s$treat == k, ]
      common_times <- sort(intersect(ref_data$time, k_data$time))
      if (length(common_times) == 0) {
        warning(sprintf("Study '%s', %s vs %s: no common time points.", s, k, ref_s),
                call. = FALSE)
        return(NULL)
      }

      lapply(common_times, function(t) {
        i_ref <- which(ref_data$time == t)[1]
        i_k   <- which(k_data$time   == t)[1]

        y_ref  <- ref_data$y[i_ref];   se_ref  <- ref_data$se[i_ref]
        y_k    <- k_data$y[i_k];       se_k    <- k_data$se[i_k]
        type_s <- d_s$type_arm[1]       # all arms in one study share the same type
        rho_s  <- d_s$rho_bl[1]         # same for all arms in study

        if (sm == "SMD") {
          n_ref <- ref_data$n[i_ref]; n_k <- k_data$n[i_k]
          df_pool <- n_k + n_ref - 2

          # Use baseline SD as denominator if available (makes cfb/endpoint comparable)
          if ("sd_bl" %in% names(d_s)) {
            sd_ref <- ref_data$sd_bl[i_ref]; sd_k <- k_data$sd_bl[i_k]
          } else {
            sd_ref <- ref_data$sd[i_ref];    sd_k <- k_data$sd[i_k]
          }
          sd_pool <- sqrt(((n_k - 1) * sd_k^2 + (n_ref - 1) * sd_ref^2) / df_pool)
          TE          <- (y_k - y_ref) / sd_pool
          seTE        <- sqrt((n_k + n_ref) / (n_k * n_ref) + TE^2 / (2 * df_pool))
          se_ref_cov  <- se_ref / sd_pool

          # --- ANCOVA adjustment for endpoint SMD (without sd_bl) -------------
          # CFB SD ~= endpoint SD x sqrt(2(1-rho)), so CFB SMD = endpoint SMD / sqrt(2(1-rho)).
          # When sd_bl is not supplied, use rho_bl to convert to CFB-scale SMD.
          # Note: se_ref_cov is unchanged because the sqrt(2(1-rho)) factors cancel
          # (numerator se_ref also scales by the same factor in CFB units).
          if (type_s == "endpoint" && !is.na(rho_s) && !("sd_bl" %in% names(d_s))) {
            adj         <- sqrt(2 * (1 - rho_s))
            sd_pool_cfb <- sd_pool * adj
            TE          <- (y_k - y_ref) / sd_pool_cfb
            seTE        <- sqrt((n_k + n_ref) / (n_k * n_ref) + TE^2 / (2 * df_pool))
            # se_ref_cov: (se_ref * adj) / (sd_pool * adj) = se_ref / sd_pool (unchanged)
          }

        } else {
          # MD, OR, RR: simple difference on (possibly log) scale
          TE         <- y_k - y_ref
          seTE       <- sqrt(se_k^2 + se_ref^2)
          se_ref_cov <- se_ref

          # --- ANCOVA adjustment for endpoint studies -------------------------
          # If type == "endpoint" and rho_bl is given, convert seTE (and se_ref)
          # to CFB-equivalent: seTE_cfb ~= seTE_endpoint x sqrt(2(1-rho)).
          # This makes endpoint and CFB studies comparable in precision.
          if (sm == "MD" && type_s == "endpoint" && !is.na(rho_s)) {
            adj        <- sqrt(2 * (1 - rho_s))
            seTE       <- seTE       * adj
            se_ref_cov <- se_ref_cov * adj
          }
        }

        data.frame(
          studlab          = s,
          treat1           = ref_s,
          treat2           = k,
          time             = t,
          TE               = TE,
          seTE             = seTE,
          se_ref           = se_ref_cov,
          comparison       = paste0(k, " vs ", ref_s),
          study_comparison = paste0(s, "::", k, "_vs_", ref_s),
          type_study       = type_s,
          rho_bl_used      = if (!is.na(rho_s) && type_s == "endpoint") rho_s
                             else NA_real_,
          stringsAsFactors = FALSE
        )
      })
    })

    do.call(rbind, do.call(c, rows))
  })

  result <- do.call(rbind, result_list)
  if (is.null(result) || nrow(result) == 0)
    stop("No valid pairwise contrasts could be computed.")
  rownames(result) <- NULL

  attr(result, "reference")  <- reference
  attr(result, "sm")         <- sm
  attr(result, "all_treats") <- all_treats
  attr(result, "has_mixed")  <- has_cfb && has_endpoint
  class(result) <- c("tc_pairwise", "data.frame")
  result
}

# ---- Internal helper --------------------------------------------------------
.eval_col <- function(x_sym, data, env) {
  x <- tryCatch(eval(x_sym, data, env), error = function(e) NULL)
  if (is.null(x)) x <- eval(x_sym, env)
  x
}

#' @export
print.tc_pairwise <- function(x, ...) {
  sm       <- attr(x, "sm")
  is_mixed <- isTRUE(attr(x, "has_mixed"))
  cat(sprintf("tc_pairwise [%s]: %d rows, %d studies, %d comparisons%s\n",
              sm, nrow(x), length(unique(x$studlab)),
              length(unique(x$comparison)),
              if (is_mixed) "  [MIXED cfb/endpoint]" else ""))
  cat(sprintf("Time points: %s\n", paste(sort(unique(x$time)), collapse = ", ")))
  cat(sprintf("Reference:   %s\n", attr(x, "reference")))
  cat(sprintf("Comparisons: %s\n", paste(unique(x$comparison), collapse = " | ")))

  # Show type breakdown
  type_tab <- table(x$type_study)
  cat(sprintf("Outcome type: %s\n\n",
              paste(names(type_tab), type_tab, sep = " = ", collapse = ", ")))

  # Show rho_bl adjustment if applied
  if ("rho_bl_used" %in% names(x) && any(!is.na(x$rho_bl_used))) {
    rho_vals <- unique(x$rho_bl_used[!is.na(x$rho_bl_used)])
    cat(sprintf("  ANCOVA adjustment (rho_bl): applied to endpoint studies (rho = %s)\n",
                paste(round(rho_vals, 3), collapse = ", ")))
    cat("  seTE for endpoint rows scaled by sqrt(2*(1-rho_bl)) to CFB-equivalent\n\n")
  }

  print(utils::head(as.data.frame(x[, c("studlab","treat1","treat2","time",
                                          "TE","seTE","type_study","rho_bl_used")]),
                    6), row.names = FALSE)
  invisible(x)
}
