# timenma: Time-Course Network Meta-Analysis (Frequentist)

> **Beta Software**: This package is under active development. The API may change without notice. Please report bugs and feedback via [GitHub Issues](https://github.com/ykfrkw/timenma/issues).

## Overview

**timenma** fits frequentist time-course network meta-analysis (TC-NMA) models using a `netmeta`-style input grammar. Unlike standard NMA, which pools a single effect estimate per comparison, TC-NMA explicitly models how treatment effects evolve over time, enabling:

- Comparison of treatments at any arbitrary time point
- Visualization of time-varying treatment trajectories
- Synthesis of trials with different follow-up schedules

The package is built on top of `metafor::rma.mv()` for robust REML/ML estimation and supports the full Lu-Ades NMA framework, so indirect comparisons are handled automatically through the design matrix.

## Features

- Polynomial time-course functions (`tpoly()`: linear, quadratic, etc.)
- Spline time-course functions (`tspline()`: B-spline, natural cubic spline, piecewise linear)
- Supports MD, SMD, OR, and RR summary measures
- Handles change-from-baseline (CFB) and endpoint (absolute value) outcomes, including mixed networks
- Multi-arm trial covariance via shared reference-arm variance
- Within-study temporal correlation via compound symmetry (`rho` parameter)
- ANCOVA adjustment for endpoint-to-CFB SE conversion (`rho_bl`)
- Works for pairwise meta-analysis (K=2) as a special case of NMA
- Visualization of treatment effects and arm trajectories via `ggplot2`
- Load without installation via `source("load.R")`

## Installation

```r
# Install from GitHub (recommended)
# install.packages("remotes")
remotes::install_github("ykfrkw/timenma")

# Or load directly without installation (development mode)
source("load.R")
```

## Quick Start

```r
library(metafor)
source("load.R")  # or library(timenma)

# Step 1: Prepare arm-level data
dat <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2"),
  treat   = c("A","A","B","B","A","A","B","B"),
  time    = c(4, 8, 4, 8,  4, 8, 4, 8),
  y       = c(0, 0, 1.2, 2.4, 0, 0, 1.0, 2.6),
  se      = c(.25,.30,.28,.33, .22,.28,.26,.31)
)

# Step 2: Convert to pairwise contrasts
p <- tc_pairwise(treat, y, se, time, studlab,
                 data = dat, sm = "MD", reference = "A")

# Step 3: Fit the TC-NMA model
fit <- timenma(TE, seTE, treat1, treat2, studlab, time,
              data = p, fun = tpoly(degree = 1),
              sm = "MD", reference.group = "A")
print(fit)

# Step 4: Predict and visualize
pred <- predict(fit, times = seq(0, 10, by = 0.5))
plot(pred, style = "effect")
```

## Core Functions

### `tc_pairwise()` — Convert arm-level data to pairwise format

Converts arm-level aggregate data to the pairwise contrast format required by `timenma()`. Handles:

- **MD**: requires `y` (mean) and `se` (SE of the mean) per arm
- **SMD**: requires `y`, `n`, and `sd` or `se`; optionally `sd_bl` for baseline-SD standardisation
- **OR / RR**: requires `r` (event count) and `n` (sample size) per arm

Key arguments:
| Argument | Description |
|----------|-------------|
| `treat`  | Arm-level treatment label |
| `y`, `se` | Mean and SE per arm (continuous outcomes) |
| `r`, `n` | Event count and sample size (binary outcomes) |
| `time`   | Follow-up time (any numeric unit) |
| `studlab` | Study identifier |
| `sm`     | Summary measure: `"MD"`, `"SMD"`, `"OR"`, `"RR"` |
| `reference` | Reference treatment label |
| `type`   | Outcome type: `"cfb"` (change from baseline) or `"endpoint"` |
| `rho_bl` | Baseline-to-follow-up correlation for endpoint-to-CFB SE conversion |

Returns a data frame of class `tc_pairwise` with columns `TE`, `seTE`, `treat1`, `treat2`, `studlab`, `time`, `se_ref`, etc.

### `timenma()` — Fit the TC-NMA model

Fits the time-course NMA model via `metafor::rma.mv()`.

Key arguments:
| Argument | Description |
|----------|-------------|
| `TE`, `seTE` | Pairwise contrast and its SE |
| `treat1`, `treat2` | Treatment labels for each comparison |
| `studlab`, `time` | Study and time identifiers |
| `data` | Data frame (typically output of `tc_pairwise()`) |
| `fun` | Time-course specification: `tpoly()` or `tspline()` |
| `rho` | Within-study temporal correlation (compound symmetry) |
| `method.tau` | Heterogeneity method: `"REML"` (default), `"ML"`, `"DL"`, `"none"` |
| `reference.group` | Reference treatment |
| `sm` | Summary measure label (display only) |

Returns an object of class `timenma`.

### `predict.timenma()` — Predict treatment effects at arbitrary time points

```r
pred <- predict(fit, times = seq(0, 12, by = 0.1), level = 0.95)
pred <- predict(fit, times = 8, backtransf = TRUE)  # OR/RR on ratio scale
```

Returns a data frame of class `timenma_predict` with columns `treat`, `time`, `estimate`, `se`, `lower`, `upper`.

### `tc_effects()` — Point estimates at a specific time

```r
tc_effects(fit, time = 8)
tc_effects(fit, time = 8, backtransf = TRUE)  # for OR/RR
```

### `plot.timenma_predict()` — Visualize results

Two display styles:

```r
# Effect style: treatment difference vs reference over time
plot(pred, style = "effect")

# Trajectory style: full arm trajectories (requires reference arm data)
plot(pred, style = "trajectory", ref_traj = 0)           # flat reference
plot(pred, style = "trajectory", ref_traj = function(t) 0.5 * t)  # linear
plot(pred, style = "trajectory",
     ref_traj = data.frame(time = c(0,4,8), y = c(0,0.4,0.7)))    # observed
```

## Time-Course Functions

### `tpoly()` — Polynomial time-course

```r
tpoly(degree = 1)          # linear (recommended starting point)
tpoly(degree = 2)          # quadratic
tpoly(degree = 1, method = "common")  # fixed-effect model
```

The model for treatment k vs reference at time t:

```
D_k(t) = d_{k,1} * t + d_{k,2} * t^2 + ... + d_{k,p} * t^p
```

Higher degrees risk overfitting with sparse data. Start with degree 1.

### `tspline()` — Spline time-course

```r
tspline()                          # B-spline, 2 interior knots (default)
tspline(type = "ns", nknots = 1)   # natural cubic spline, 1 knot
tspline(type = "ns", nknots = 3)   # natural cubic spline, 3 knots
tspline(knots = c(4, 12))          # B-spline with explicit knots at t=4 and t=12
tspline(type = "ls", nknots = 2)   # piecewise linear spline
```

Supported types:
- `"bs"`: B-spline (default). Flexible; allows extrapolation.
- `"ns"`: Natural cubic spline. Constrained to be linear outside the boundary knots — safer for extrapolation beyond observed follow-up.
- `"ls"`: Piecewise linear spline. Simplest form with fewest parameters.

## Examples

### Example 1: Continuous outcome (MD), linear time-course

```r
dat <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2",
              "S3","S3","S3","S3","S4","S4","S4","S4","S4","S4"),
  treat   = c("A","A","B","B","A","A","B","B",
              "A","A","C","C","A","A","B","B","C","C"),
  time    = c(4,8,4,8, 4,8,4,8, 4,8,4,8, 4,8,4,8,4,8),
  y       = c(0,0,1.2,2.4, 0,0,1.0,2.6, 0,0,2.1,4.0, 0,0,1.3,2.5,2.0,3.9),
  se      = c(.25,.30,.28,.33, .22,.28,.26,.31, .20,.25,.22,.27,
              .18,.22,.20,.25,.19,.24)
)

p_md <- tc_pairwise(treat, y, se, time, studlab,
                    data = dat, sm = "MD", reference = "A")

fit <- timenma(TE, seTE, treat1, treat2, studlab, time,
              data = p_md, fun = tpoly(degree = 1),
              sm = "MD", reference.group = "A")
print(fit)

# Point estimates at week 8
tc_effects(fit, time = 8)

# Plot
pred <- predict(fit, times = seq(0, 10, by = 0.2))
plot(pred, style = "effect", add_points = TRUE, obs_data = p_md)
```

### Example 2: Binary outcome (OR)

```r
dat_bin <- data.frame(
  studlab = c("S1","S1","S1","S1","S2","S2","S2","S2","S3","S3","S3","S3"),
  treat   = c("Pl","Pl","Drug","Drug","Pl","Pl","Drug","Drug","Pl","Pl","Drug","Drug"),
  time    = c(4, 8, 4, 8, 4, 8, 4, 8, 4, 8, 4, 8),
  r       = c(40,35,25,18, 45,38,28,20, 38,32,22,16),
  n       = c(100,100,100,100, 110,110,110,110, 95,95,95,95)
)

p_or <- tc_pairwise(treat, time = time, studlab = studlab,
                    r = r, n = n, data = dat_bin,
                    sm = "OR", reference = "Pl")

fit_or <- timenma(TE, seTE, treat1, treat2, studlab, time,
                 data = p_or, fun = tpoly(degree = 1),
                 sm = "OR", reference.group = "Pl")

# OR at week 8 (back-transformed from log scale)
tc_effects(fit_or, time = 8, backtransf = TRUE)
```

### Example 3: Spline time-course

```r
fit_ns <- timenma(TE, seTE, treat1, treat2, studlab, time,
                 data = p_md,
                 fun = tspline(type = "ns", nknots = 1),
                 sm = "MD", reference.group = "A")

pred_ns <- predict(fit_ns, times = seq(0, 10, by = 0.2))
plot(pred_ns, style = "effect")
plot(pred_ns, style = "trajectory", ref_traj = 0)
```

## Statistical Background

timenma implements the frequentist time-course extension of the standard NMA model. The core model is:

```
TE_{i,kk',t} = D_k(t) - D_{k'}(t) + delta_{i,kk'} + epsilon_{i,kk',t}
```

where:
- `D_k(t) = sum_j d_{k,j} * phi_j(t)` is the time-course for treatment k (relative to reference)
- `D_ref(t) = 0` by convention (reference treatment)
- `delta_{i,kk'} ~ N(0, tau^2)` captures between-study heterogeneity
- `epsilon_{i,kk',t} ~ N(0, V_i)` is sampling error with known covariance

NMA consistency (d_{A,C} = d_{A,B} + d_{B,C}) is enforced by construction in the design matrix (Lu-Ades framework). Estimation is performed via `metafor::rma.mv()` (REML by default).

Key references:
- Lu, G. & Ades, A.E. (2004). Combination of direct and indirect evidence in mixed treatment comparisons. *Statistics in Medicine*, 23(20), 3105-3124.
- Jansen, J.P. (2011). Network meta-analysis of individual and aggregate level data. *Research Synthesis Methods*, 3(2), 177-190.
- Papakonstantinou, T. et al. (2020). Estimating the time-course of outcomes in clinical trials: approaches to handle missing data in time-course network meta-analysis. *BMC Medical Research Methodology*, 20, 240.

## Dependencies

**Required:**
- `metafor` (>= 3.0.0): Mixed-effects model estimation via `rma.mv()`
- `splines` (base R): Spline basis construction

**Suggested:**
- `ggplot2`: Visualization via `plot.timenma_predict()` and `plot.timenma()`
- `testthat`: Unit testing

## Citation

```r
citation("timenma")
```

Or cite manually:

> Furukawa Y (2026). *timenma: Time-Course Network Meta-Analysis (Frequentist)*. R package version 0.1.0-beta. https://github.com/ykfrkw/timenma

## License

This package is released under the [GPL-3 license](LICENSE).

## Contributing

Bug reports and feature requests are welcome via [GitHub Issues](https://github.com/ykfrkw/timenma/issues).

When reporting a bug, please include:
1. A minimal reproducible example
2. The output of `sessionInfo()`
3. The full error message or unexpected behavior

Pull requests are also welcome. Please open an issue first to discuss the proposed change.

## Acknowledgements

This package was developed in the context of the **SLEEPI** (Systematic Living Evidence Evaluation of Psychotherapies for Insomnia) project, a living database of randomised controlled trials of psychological interventions for insomnia. Full details at https://osf.io/c82xu/.

---

*Author: Yuuki Furukawa (ORCID: 0000-0001-7868-7543)*
