# ==============================================================================
# utils.R  --  Internal helpers
# ==============================================================================

#' Build block-diagonal sampling covariance matrix
#'
#' For each study, constructs the covariance matrix of pairwise contrasts
#' accounting for:
#'   1. Diagonal: seTE^2 (known sampling variance of each TE)
#'   2. Within-comparison, across-time: temporal correlation rho (compound symmetry)
#'   3. Across-comparison, within-time: shared reference arm variance se_ref^2
#'      (multi-arm correction; set to 0 if se_ref not in data)
#'   4. Across-comparison, across-time: 0 (conservative approximation)
#'
#' @param df Data frame from tc_pairwise (or timenma internal), with columns
#'   studlab, comparison, time, seTE, and optionally se_ref.
#' @param rho Scalar temporal correlation (compound symmetry). 0 = independence.
#'
#' @return Dense symmetric positive-definite matrix of dimension nrow(df) x nrow(df).
#'
#' @keywords internal
build_V <- function(df, rho = 0) {
  n   <- nrow(df)
  V   <- matrix(0.0, n, n)
  has_se_ref <- "se_ref" %in% names(df)

  for (s in unique(df$studlab)) {
    idx_s   <- which(df$studlab == s)
    d_s     <- df[idx_s, , drop = FALSE]
    comps_s <- unique(d_s$comparison)
    ns      <- length(idx_s)
    V_s     <- matrix(0.0, ns, ns)

    # Local index (1-based within study block)
    local_idx <- function(global_i) which(idx_s == global_i)

    # 1. Within-comparison blocks
    for (comp in comps_s) {
      ci <- which(d_s$comparison == comp)   # local indices within study block
      seTE_ci <- d_s$seTE[ci]
      times_ci <- d_s$time[ci]

      for (a in seq_along(ci)) {
        for (b in seq_along(ci)) {
          if (a == b) {
            V_s[ci[a], ci[b]] <- seTE_ci[a]^2
          } else {
            # Compound-symmetry temporal correlation
            if (rho != 0) {
              V_s[ci[a], ci[b]] <- seTE_ci[a] * seTE_ci[b] * rho
            }
          }
        }
      }
    }

    # 2. Across-comparison, same time: shared reference arm variance
    if (has_se_ref && length(comps_s) > 1) {
      for (ci_idx in seq_along(comps_s)) {
        for (cj_idx in seq_along(comps_s)) {
          if (ci_idx >= cj_idx) next
          ci <- which(d_s$comparison == comps_s[ci_idx])
          cj <- which(d_s$comparison == comps_s[cj_idx])
          times_ci <- d_s$time[ci]
          times_cj <- d_s$time[cj]

          for (a in seq_along(ci)) {
            for (b in seq_along(cj)) {
              if (times_ci[a] == times_cj[b]) {
                # Covariance = Var(reference arm) at this time point
                se_ref_val <- d_s$se_ref[ci[a]]
                cov_val    <- se_ref_val^2
                V_s[ci[a], cj[b]] <- cov_val
                V_s[cj[b], ci[a]] <- cov_val
              }
            }
          }
        }
      }
    }

    V[idx_s, idx_s] <- V_s
  }

  # Ensure symmetry (numeric noise guard)
  V <- 0.5 * (V + t(V))
  V
}

#' Construct NMA design matrix for time-course model
#'
#' For a list of observations (treat1, treat2, time), constructs the fixed-effects
#' design matrix X such that:
#'   E[TE] = X %*% beta
#' where beta = c(d_{A,1}, d_{A,2}, ..., d_{A,p}, d_{B,1}, ..., d_{Z,p})
#' and d_{k,j} is the j-th time-course parameter for treatment k vs reference.
#'
#' For observation "treat2=A vs treat1=ref" at time t:
#'   row = +basis(t) for treatment A's columns
#' For observation "treat2=B vs treat1=A" at time t:
#'   row = +basis(t) for treatment B's columns, -basis(t) for treatment A's columns
#'
#' @param df Data frame with treat1, treat2, time columns.
#' @param active_treats Character vector of non-reference treatments (ordered).
#' @param reference Character. Reference treatment name.
#' @param basis_fn Function taking numeric time vector; returns n x p matrix.
#' @param p Integer. Number of basis functions (columns from basis_fn).
#'
#' @return Matrix of dimension nrow(df) x (length(active_treats) * p).
#'
#' @keywords internal
build_X <- function(df, active_treats, reference, basis_fn, p) {
  K     <- length(active_treats)
  n_obs <- nrow(df)
  X     <- matrix(0.0, nrow = n_obs, ncol = K * p)

  # NOTE: use t() before c() so order is B.d1,B.d2,...,C.d1,C.d2,... (row-first)
  # as.vector(outer(...)) would give B.d1,C.d1,B.d2,C.d2,... (column-first) -- WRONG
  col_names <- c(t(outer(active_treats, paste0(".d", seq_len(p)), paste0)))
  colnames(X) <- col_names

  for (i in seq_len(n_obs)) {
    t1  <- df$treat1[i]
    t2  <- df$treat2[i]
    t   <- df$time[i]
    phi <- as.numeric(basis_fn(t))   # length-p basis vector at this time point

    # treat2 contributes positively
    if (t2 != reference && t2 %in% active_treats) {
      k2      <- which(active_treats == t2)
      col_idx <- (k2 - 1L) * p + seq_len(p)
      X[i, col_idx] <- X[i, col_idx] + phi
    }

    # treat1 contributes negatively (if non-reference)
    if (t1 != reference && t1 %in% active_treats) {
      k1      <- which(active_treats == t1)
      col_idx <- (k1 - 1L) * p + seq_len(p)
      X[i, col_idx] <- X[i, col_idx] - phi
    }
  }

  X
}

#' Validate that V is positive definite (with small jitter if needed)
#' @keywords internal
ensure_pd <- function(V, jitter = 1e-8) {
  eig <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (any(eig <= 0)) {
    V <- V + diag(jitter, nrow(V))
  }
  V
}
