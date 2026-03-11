# ==============================================================================
# load.R  --  Load timenma without installing the package
# ==============================================================================
#
# Usage:
#   From your R project root (RStudio default):
#     source("scripts/timenma/load.R")
#
#   If your working directory is scripts/:
#     source("timenma/load.R")
#
#   If auto-detection fails (rare):
#     options(timenma_dir = "/absolute/path/to/timenma")
#     source("scripts/timenma/load.R")
#
# ==============================================================================

local({

  # ---- Auto-detect directory -------------------------------------------------
  # When called via source(), the parent frame's $ofile holds this file's path
  timenma_dir <- getOption("timenma_dir")

  if (is.null(timenma_dir)) {
    ofile <- NULL
    for (i in sys.nframe():1) {
      f <- sys.frame(i)$ofile
      if (!is.null(f) && nzchar(f)) { ofile <- f; break }
    }
    timenma_dir <- if (!is.null(ofile)) {
      dirname(normalizePath(ofile, mustWork = FALSE))
    } else {
      warning("timenma: could not auto-detect directory.",
              " Run options(timenma_dir = '/path/to/timenma') first.")
      getwd()
    }
  }

  # ---- Source files in dependency order --------------------------------------
  files <- c(
    "R/fun_poly.R",
    "R/fun_spline.R",
    "R/utils.R",
    "R/tc_pairwise.R",
    "R/timenma.R",
    "R/methods.R"
  )
  for (f in files) source(file.path(timenma_dir, f))

  message("timenma loaded from: ", timenma_dir)
})
