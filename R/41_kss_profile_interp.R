# ===========================================================================
# PAPER 2 - STEP 6d: interpolated Kss minimum from the R/40 profile grid.
# Read this block first.
#
#   No new fits. Reads results_summary/kss_profile_d_or_all.csv (R/40):
#   grid dOFV (grid OFV - polished OFV) at Kss 0.5 ... 5.0 nM, D_OR, 20 trials.
#   Why: most R/40 polish fits stayed at their grid start, so the polished
#   Kss mostly equals a grid value.
#   Per trial: parabola in log(Kss) through the lowest grid point and its two
#   neighbours; vertex = interpolated minimum. Lowest point at 0.5 or 5.0 =
#   "edge", not interpolated.
#   Class vs truth 1.56: "near" if within +/-10%, else "above" / "below".
#   Summary: median interpolated Kss and bias vs 1.56, excluding edge trials
#   and including them (at the edge value); counts above / near / below.
#   Output: results_summary/kss_profile_d_or_interp.csv; summary lines
#   appended to results_summary/kss_profile_d_or_summary.txt (any earlier
#   R/41 section there is replaced).
#   USAGE (project root): Rscript R/41_kss_profile_interp.R
# ===========================================================================

TRUE_KSS <- 1.56; NEAR <- 0.10
tab  <- read.csv("results_summary/kss_profile_d_or_all.csv", check.names = FALSE)
dcol <- grep("^dOFV_kss", names(tab), value = TRUE)
grid <- as.numeric(sub("dOFV_kss", "", dcol))
stopifnot(!is.unsorted(grid), all(!is.na(tab[, dcol])))

vertex <- function(x, y) {   # x = log Kss, 3 points
  a <- ((y[3] - y[2]) / (x[3] - x[2]) - (y[2] - y[1]) / (x[2] - x[1])) / (x[3] - x[1])
  b <- (y[2] - y[1]) / (x[2] - x[1]) - a * (x[1] + x[2])
  c(x = unname(-b / (2 * a)), a = unname(a))
}

rows <- lapply(seq_len(nrow(tab)), function(i) {
  d <- unlist(tab[i, dcol]); j <- which.min(d); edge <- j == 1 || j == length(grid)
  if (edge) { k <- grid[j]; curv <- NA } else {
    v <- vertex(log(grid[(j - 1):(j + 1)]), d[(j - 1):(j + 1)]); k <- exp(v[["x"]]); curv <- v[["a"]] }
  r <- k / TRUE_KSS - 1
  data.frame(trial = tab$trial[i], kss_grid_min = grid[j], dOFV_grid_min = d[j], edge = edge,
             kss_interp = if (edge) NA else k, kss_used = k, curvature = curv, bias_pct = 100 * r,
             vs_truth = if (abs(r) <= NEAR) "near" else if (r > 0) "above" else "below",
             kss_polished = tab$kss_polished[i])
})
out <- do.call(rbind, rows)
stopifnot(all(is.na(out$curvature) | out$curvature > 0))
write.csv(out, "results_summary/kss_profile_d_or_interp.csv", row.names = FALSE)

ne <- out[!out$edge, ]
med <- function(v) sprintf("%.4f nM, median bias %+.1f%%", median(v), 100 * (median(v) / TRUE_KSS - 1))
lines <- c("", "INTERPOLATED MINIMUM (R/41: parabola in log Kss through lowest grid point and neighbours)",
  sprintf("%5s %10s %8s %12s %9s %7s", "trial", "grid_min", "edge", "Kss_interp", "bias", "vs 1.56"),
  sprintf("%5d %10.2f %8s %12s %8.1f%% %7s", out$trial, out$kss_grid_min, ifelse(out$edge, "edge", ""),
          ifelse(out$edge, "-", sprintf("%.4f", out$kss_interp)), out$bias_pct, out$vs_truth),
  sprintf("  median interpolated Kss, edge trials excluded (n = %d): %s", nrow(ne), med(ne$kss_used)),
  sprintf("  median interpolated Kss, edge trials at edge value (n = %d): %s", nrow(out), med(out$kss_used)),
  sprintf("  edge trials: %d (at 0.5: %d; at 5.0: %d)", sum(out$edge), sum(out$edge & out$kss_grid_min == min(grid)),
          sum(out$edge & out$kss_grid_min == max(grid))),
  sprintf("  vs 1.56 (+/-10%%), all %d: above %d, near %d, below %d", nrow(out),
          sum(out$vs_truth == "above"), sum(out$vs_truth == "near"), sum(out$vs_truth == "below")),
  sprintf("  vs 1.56 (+/-10%%), non-edge %d: above %d, near %d, below %d", nrow(ne),
          sum(ne$vs_truth == "above"), sum(ne$vs_truth == "near"), sum(ne$vs_truth == "below")))
writeLines(lines)

sf <- "results_summary/kss_profile_d_or_summary.txt"
old <- readLines(sf); cut <- grep("^INTERPOLATED MINIMUM", old)
if (length(cut)) old <- old[seq_len(cut[1] - 2)]
writeLines(c(old, lines), sf)
cat("Wrote results_summary/kss_profile_d_or_interp.csv; appended to", sf, "\n")
