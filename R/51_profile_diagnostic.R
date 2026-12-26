# ===========================================================================
# PAPER 2 - STEP 7f: Kss profile diagnostic, A_R vs A_M1. Read this block first.
#
#   No fits. Reads grid OFVs (12 points, Kss 0.5 ... 10 nM, 20 trials):
#     A_M1: results_summary/kss_profile_arms_grid.csv (R/42)
#     A_R : results_summary/kss_profile_a_r_grid.csv (R/48)      [arg r48]
#           results_summary/kss_profile_a_r_sweep_grid.csv (R/53) [arg r53]
#   ofv_selected in each grid file = OFV of the trial's selected fit.
#   Per arm x trial:
#     shortfall = selected OFV - lowest grid OFV, and Kss at that point;
#     dips = steps where OFV goes DOWN while walking away from the grid
#       minimum (either side); largest dip; largest |OFV jump| between
#       neighbouring grid points;
#     R/43 interpolation dry run: parabola (R/43 parab(), unchanged) through
#       the lowest point and its neighbours opens upward / downward / edge.
#   Counts: shortfall > 3.84; any dip > 3.84.
#   Output: results_summary/profile_diagnostic_<r48|r53>.csv and .txt.
#   USAGE (project root): Rscript R/51_profile_diagnostic.R r48   (or r53)
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
SRC <- if (length(args) >= 1) args[1] else "r48"
stopifnot(SRC %in% c("r48", "r53"))
CRIT <- 3.84
s43 <- readLines("R/43_kss_profile_interp_arms.R")
eval(parse(text = s43[grep("^parab <-", s43):(grep("^prof_ci <-", s43) - 1)]))   # R/43 parabola, unchanged

files <- c(A_R = if (SRC == "r48") "results_summary/kss_profile_a_r_grid.csv" else "results_summary/kss_profile_a_r_sweep_grid.csv",
           A_M1 = "results_summary/kss_profile_arms_grid.csv")
smooth <- function(o) {   # change walking away from the minimum; a negative step is a dip
  j <- which.min(o); st <- c(if (j > 1) diff(o[j:1]), if (j < length(o)) diff(o[j:length(o)]))
  c(n_dips = sum(st < 0), max_dip = if (any(st < 0)) max(-st[st < 0]) else 0, max_jump = max(abs(diff(o))))
}
rows <- list()
for (arm in names(files)) {
  g <- read.csv(files[[arm]], check.names = FALSE); g <- g[g$arm == arm, ]; g <- g[order(g$trial), ]
  ocol <- grep("^OFV_kss", names(g), value = TRUE); grid <- as.numeric(sub("OFV_kss", "", ocol))
  stopifnot(identical(g$trial, 1:20), length(grid) == 12)
  for (i in 1:20) {
    o <- unname(unlist(g[i, ocol])); stopifnot(!anyNA(o)); j <- which.min(o); sm <- smooth(o)
    edge <- j == 1 || j == length(o)
    curv <- if (edge) NA else parab(log(grid[(j - 1):(j + 1)]), o[(j - 1):(j + 1)])[3]   # unnamed: x, y, a
    rows[[length(rows) + 1]] <- data.frame(arm = arm, trial = g$trial[i], ofv_sel = g$ofv_selected[i],
      kss_sel = g$kss_selected[i], ofv_grid_min = min(o), shortfall = g$ofv_selected[i] - min(o), kss_grid_min = grid[j],
      n_dips = sm[["n_dips"]], max_dip = sm[["max_dip"]], max_jump = sm[["max_jump"]], edge = edge,
      interp = if (edge) "edge" else if (curv > 0) "opens up" else "opens down")
  }
}
d <- do.call(rbind, rows)
L <- sprintf("Profile diagnostic (R/51, A_R from %s), %s. Dip = OFV falls while walking away from the grid minimum.",
             if (SRC == "r48") "R/48" else "R/53 sweep", format(Sys.time(), "%d %b %Y %H:%M"))
for (arm in names(files)) {
  x <- d[d$arm == arm, ]
  L <- c(L, "", arm, capture.output(print(format(x[, -1], digits = 6), row.names = FALSE)),
    sprintf("  shortfall > %.2f: %d of 20; any dip > %.2f: %d of 20; any dip: %d of 20; median largest jump %.2f",
            CRIT, sum(x$shortfall > CRIT), CRIT, sum(x$max_dip > CRIT), sum(x$n_dips > 0), median(x$max_jump)),
    sprintf("  R/43 interpolation dry run: opens up %d, opens down %d, edge %d", sum(x$interp == "opens up"),
            sum(x$interp == "opens down"), sum(x$interp == "edge")))
}
op <- options(width = 200); writeLines(L)
writeLines(L, sprintf("results_summary/profile_diagnostic_%s.txt", SRC))
write.csv(d, sprintf("results_summary/profile_diagnostic_%s.csv", SRC), row.names = FALSE)
cat(sprintf("Wrote results_summary/profile_diagnostic_%s.csv and .txt\n", SRC))
