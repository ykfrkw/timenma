# ==============================================================================
# example_usage.R  --  Demonstration of timenma package
# ==============================================================================
# Load package (choose one method):
#   devtools::load_all(".")           # during development
#   devtools::install_local(".")      # install then:  library(timenma)
# Or source directly:
source("R/fun_poly.R"); source("R/fun_spline.R")
source("R/utils.R");    source("R/tc_pairwise.R")
source("R/timenma.R");   source("R/methods.R")

suppressPackageStartupMessages(library(metafor))

# ==============================================================================
# EXAMPLE 1: Continuous outcome (Mean Difference), three treatments, NMA
# ==============================================================================
cat("=== EXAMPLE 1: MD, three treatments (A=ref, B, C), linear time-course ===\n\n")

dat_cont <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2",
               "S3","S3","S3","S3","S4","S4","S4","S4","S4","S4"),
  treat   = c("A","A","B","B","A","A","B","B",
               "A","A","C","C","A","A","B","B","C","C"),
  time    = c(4,8,4,8, 4,8,4,8, 4,8,4,8, 4,8,4,8,4,8),
  y       = c(0,0,1.2,2.4, 0,0,1.0,2.6, 0,0,2.1,4.0, 0,0,1.3,2.5,2.0,3.9),
  se      = c(.25,.30,.28,.33, .22,.28,.26,.31, .20,.25,.22,.27,
               .18,.22,.20,.25,.19,.24)
)

p_md <- tc_pairwise(treat, y, se, time, studlab, data = dat_cont,
                    sm = "MD", reference = "A")
print(p_md)

tc_md <- timenma(TE, seTE, treat1, treat2, studlab, time,
                data = p_md, fun = tpoly(degree = 1), sm = "MD",
                rho = 0, method.tau = "REML", reference.group = "A")
print(tc_md)

cat("Effects at week 8:\n")
print(tc_effects(tc_md, time = 8))

# --- Plot 1a: Effect style (difference from reference) ---
if (requireNamespace("ggplot2", quietly = TRUE)) {
  pred_md <- predict(tc_md, times = seq(0, 10, by = 0.2))

  g1a <- plot(pred_md, style = "effect",
              add_points = TRUE, obs_data = p_md)
  print(g1a)
  cat("[Plot 1a: Effect style -- treatment difference over time]\n\n")

  # --- Plot 1b: Trajectory style, flat reference (CFB data, ref ~ 0) ---
  g1b <- plot(pred_md, style = "trajectory",
              ref_traj   = 0,
              ref_label  = "A (reference)")
  print(g1b)
  cat("[Plot 1b: Trajectory style -- flat reference at 0]\n\n")

  # --- Plot 1c: Trajectory style, reference arm also declining ---
  #     Suppose the reference arm (placebo) improves by 0.5 units/week
  g1c <- plot(pred_md, style = "trajectory",
              ref_traj  = function(t) 0.5 * t,
              ref_label = "A (reference, 0.5/wk)")
  print(g1c)
  cat("[Plot 1c: Trajectory style -- reference arm also changes over time]\n\n")

  # --- Plot 1d: Trajectory style, reference arm from observed means ---
  ref_obs <- data.frame(time = c(0, 4, 8), y = c(0, 0.4, 0.7))
  g1d <- plot(pred_md, style = "trajectory",
              ref_traj  = ref_obs,
              ref_label = "A (observed mean)")
  print(g1d)
  cat("[Plot 1d: Trajectory style -- reference arm from observed means]\n\n")
}

# ==============================================================================
# EXAMPLE 2: Binary outcome (Odds Ratio)
# ==============================================================================
cat("=== EXAMPLE 2: Binary outcome, OR ===\n\n")

dat_bin <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2","S3","S3","S3","S3"),
  treat   = c("Pl","Pl","Drug","Drug","Pl","Pl","Drug","Drug","Pl","Pl","Drug","Drug"),
  time    = c(4, 8, 4, 8,    4, 8, 4, 8,    4, 8,  4,  8),
  r       = c(40,35, 25, 18,  45,38,  28, 20,  38,32,  22, 16),
  n       = c(100,100,100,100, 110,110,110,110, 95,95,  95, 95)
)

p_or <- tc_pairwise(treat, time = time, studlab = studlab,
                    r = r, n = n, data = dat_bin,
                    sm = "OR", reference = "Pl")
cat("log(OR) contrasts:\n"); print(p_or)

tc_or <- timenma(TE, seTE, treat1, treat2, studlab, time,
                data = p_or, fun = tpoly(degree = 1),
                sm = "OR", reference.group = "Pl")
print(tc_or)

cat("\nEffects at week 8 (log scale):\n")
print(tc_effects(tc_or, time = 8))

cat("\nEffects at week 8 (OR scale, backtransf = TRUE):\n")
print(tc_effects(tc_or, time = 8, backtransf = TRUE))

if (requireNamespace("ggplot2", quietly = TRUE)) {
  pred_or_log <- predict(tc_or, times = seq(0, 10, by = 0.2))
  pred_or_bt  <- predict(tc_or, times = seq(0, 10, by = 0.2),
                          backtransf = TRUE)

  g2a <- plot(pred_or_log, style = "effect")
  print(g2a)
  cat("[Plot 2a: OR effect -- log(OR) scale]\n\n")

  g2b <- plot(pred_or_bt, style = "effect")
  print(g2b)
  cat("[Plot 2b: OR effect -- OR ratio scale (backtransf)]\n\n")
}

# ==============================================================================
# EXAMPLE 3: Binary outcome (Risk Ratio)
# ==============================================================================
cat("=== EXAMPLE 3: Binary outcome, RR ===\n\n")

p_rr <- tc_pairwise(treat, time = time, studlab = studlab,
                    r = r, n = n, data = dat_bin,
                    sm = "RR", reference = "Pl")
tc_rr <- timenma(TE, seTE, treat1, treat2, studlab, time,
                data = p_rr, fun = tpoly(degree = 1),
                sm = "RR", reference.group = "Pl")

cat("RR at week 4 and week 8:\n")
print(rbind(tc_effects(tc_rr, time = 4, backtransf = TRUE),
            tc_effects(tc_rr, time = 8, backtransf = TRUE)))

# ==============================================================================
# EXAMPLE 4: Continuous outcome, SMD
# ==============================================================================
cat("\n=== EXAMPLE 4: SMD ===\n\n")

dat_smd <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2"),
  treat   = c("A","A","B","B","A","A","B","B"),
  time    = c(4, 8, 4, 8,  4, 8, 4, 8),
  y       = c(10,12,13,16,  9,11,12,15),   # group means
  se      = c(.5,.6,.5,.6,  .4,.5,.4,.5),  # SE of the mean
  n       = c(50,50,50,50, 60,60,60,60)
)

p_smd <- tc_pairwise(treat, y, se, time, studlab, n = n,
                     data = dat_smd, sm = "SMD", reference = "A")
tc_smd <- timenma(TE, seTE, treat1, treat2, studlab, time,
                 data = p_smd, fun = tpoly(degree = 1),
                 sm = "SMD", reference.group = "A")
print(tc_smd)

# ==============================================================================
# EXAMPLE 5: Natural cubic spline time-course (restricted cubic spline)
# ==============================================================================
cat("\n=== EXAMPLE 5: Natural cubic spline (= restricted cubic spline) ===\n\n")

tc_ns <- timenma(TE, seTE, treat1, treat2, studlab, time,
                data = p_md, fun = tspline(type = "ns", nknots = 1),
                sm = "MD", reference.group = "A")
print(tc_ns)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  pred_ns <- predict(tc_ns, times = seq(0, 10, by = 0.2))
  g5a <- plot(pred_ns, style = "effect")
  print(g5a)
  cat("[Plot 5a: Natural spline -- effect style]\n\n")

  g5b <- plot(pred_ns, style = "trajectory", ref_traj = 0)
  print(g5b)
  cat("[Plot 5b: Natural spline -- trajectory style]\n\n")
}

# ==============================================================================
# EXAMPLE 6: Pairwise (K=2) as a special case of NMA
# ==============================================================================
cat("\n=== EXAMPLE 6: Pairwise meta-analysis (K=2) ===\n\n")

dat_pw <- dat_cont[dat_cont$treat %in% c("A","B"), ]
p_pw   <- tc_pairwise(treat, y, se, time, studlab, data = dat_pw,
                      sm = "MD", reference = "A")
tc_pw  <- timenma(TE, seTE, treat1, treat2, studlab, time,
                 data = p_pw, fun = tpoly(degree = 1),
                 reference.group = "A")
print(tc_pw)
cat("(Pairwise = NMA with K=2 treatments; code identical to NMA)\n")

cat("\n=== All examples complete ===\n")
