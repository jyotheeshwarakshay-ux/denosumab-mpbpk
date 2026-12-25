# ===========================================================================
# PAPER 2 - STEP 6f: interpolated Kss minimum and profile interval, three
# arms (A_M1, D_M1, D_OR). Read this block first.
#
#   No new fits. Reads results_summary/kss_profile_arms_grid.csv (R/42):
#   OFV at Kss 0.5 ... 10.0 nM, 20 trials per arm.
#   Minimum: R/41 method - parabola in log(Kss) through the lowest grid point
#   and its two neighbours; vertex = interpolated Kss. Lowest point at 0.5 or
#   10.0 = "edge", not interpolated (edge value used where stated).
#   Reference OFV = parabola value at the vertex (edge: the edge grid OFV).
#   No polish fits: R/40's polish fits stayed at their grid start.
#   Interval: profile = grid points + vertex, dOFV = OFV - reference; approx.
#   95% interval where dOFV crosses 3.84, linear in log Kss, walking out from
#   the minimum (as R/40); "open" if not crossed by 0.5 or 10.0.
#   Class vs truth 1.56: "near" if within +/-10%, else "above" / "below".
#   Summary per arm: median interpolated Kss and bias (edge trials excluded;
#   included at the edge value); above / near / below; open intervals;
#   intervals containing 1.56.
#   Output: results_summary/kss_profile_arms_interp.csv,
#           results_summary/kss_profile_arms_summary.txt.
#   USAGE (project root): Rscript R/43_kss_profile_interp_arms.R
# ===========================================================================

TRUE_KSS <- 1.56; NEAR <- 0.10; CRIT <- 3.84
tab  <- read.csv("results_summary/kss_profile_arms_grid.csv", check.names = FALSE)
ocol <- grep("^OFV_kss", names(tab), value = TRUE)
grid <- as.numeric(sub("OFV_kss", "", ocol)); stopifnot(!is.unsorted(grid))

parab <- function(x, y) {   # 3 points; returns vertex x, value there, curvature
  a <- ((y[3] - y[2]) / (x[3] - x[2]) - (y[2] - y[1]) / (x[2] - x[1])) / (x[3] - x[1])
  b <- (y[2] - y[1]) / (x[2] - x[1]) - a * (x[1] + x[2]); c0 <- y[1] - a * x[1]^2 - b * x[1]
  xv <- -b / (2 * a); unname(c(x = xv, y = a * xv^2 + b * xv + c0, a = a))
}
prof_ci <- function(k, d) {   # as R/40
  k <- unname(k); d <- unname(d); o <- order(k); x <- log(k[o]); d <- d[o]; i0 <- which.min(d); lo <- hi <- NA
  if (i0 > 1) for (i in (i0 - 1):1) if (d[i] >= CRIT) {
    lo <- exp(x[i + 1] + (CRIT - d[i + 1]) / (d[i] - d[i + 1]) * (x[i] - x[i + 1])); break }
  if (i0 < length(x)) for (i in (i0 + 1):length(x)) if (d[i] >= CRIT) {
    hi <- exp(x[i - 1] + (CRIT - d[i - 1]) / (d[i] - d[i - 1]) * (x[i] - x[i - 1])); break }
  c(lo = lo, hi = hi)
}

rows <- lapply(seq_len(nrow(tab)), function(i) {
  o <- unname(unlist(tab[i, ocol])); ok <- !is.na(o); g <- grid[ok]; o <- o[ok]
  j <- which.min(o); edge <- j == 1 || j == length(g)   # grid end (or no fitted neighbour)
  if (edge) { k <- g[j]; ref <- o[j]; curv <- NA } else {
    v <- parab(log(g[(j - 1):(j + 1)]), o[(j - 1):(j + 1)]); k <- exp(v[1]); ref <- v[2]; curv <- v[3] }
  ci <- prof_ci(c(g, if (!edge) k), c(o, if (!edge) ref) - ref)
  r <- k / TRUE_KSS - 1
  data.frame(arm = tab$arm[i], trial = tab$trial[i], n_grid_ok = sum(ok), kss_selected = tab$kss_selected[i],
             kss_grid_min = g[j], edge = edge, kss_interp = if (edge) NA else k, kss_used = k, ofv_ref = ref,
             curvature = curv, bias_pct = 100 * r,
             vs_truth = if (abs(r) <= NEAR) "near" else if (r > 0) "above" else "below",
             ci95_lo = ci[["lo"]], ci95_hi = ci[["hi"]], open_lo = is.na(ci[["lo"]]), open_hi = is.na(ci[["hi"]]),
             contains_1.56 = (is.na(ci[["lo"]]) || ci[["lo"]] <= TRUE_KSS) && (is.na(ci[["hi"]]) || ci[["hi"]] >= TRUE_KSS))
})
out <- do.call(rbind, rows)
stopifnot(all(is.na(out$curvature) | out$curvature > 0))
write.csv(out, "results_summary/kss_profile_arms_interp.csv", row.names = FALSE)

med <- function(v) sprintf("%.4f nM, median bias %+.1f%%", median(v), 100 * (median(v) / TRUE_KSS - 1))
cnt <- function(s) sprintf("above %d, near %d, below %d", sum(s == "above"), sum(s == "near"), sum(s == "below"))
lines <- c(sprintf("Kss profile, interpolated minimum (R/43 on R/42 grid), %s. Truth %.2f nM; grid %s nM.",
                   format(Sys.time(), "%d %b %Y %H:%M"), TRUE_KSS, paste(grid, collapse = ", ")))
for (a in unique(out$arm)) {
  x <- out[out$arm == a, ]; ne <- x[!x$edge, ]
  lines <- c(lines, "", a,
    sprintf("%5s %6s %9s %6s %11s %9s %7s %18s", "trial", "grid", "Kss_grid", "edge", "Kss_interp", "bias", "vs1.56", "95% interval"),
    sprintf("%5d %6s %9.2f %6s %11s %8.1f%% %7s %8s-%-9s", x$trial, sprintf("%d/%d", x$n_grid_ok, length(grid)),
            x$kss_grid_min, ifelse(x$edge, "edge", ""), ifelse(x$edge, "-", sprintf("%.4f", x$kss_interp)),
            x$bias_pct, x$vs_truth, ifelse(x$open_lo, "<0.5", sprintf("%.3f", x$ci95_lo)),
            ifelse(x$open_hi, ">10.0", sprintf("%.3f", x$ci95_hi))),
    sprintf("  median interpolated Kss, edge excluded (n = %d): %s", nrow(ne), if (nrow(ne)) med(ne$kss_used) else "-"),
    sprintf("  median interpolated Kss, edge at edge value (n = %d): %s", nrow(x), med(x$kss_used)),
    sprintf("  edge trials: %d (at %.1f: %d; at %.1f: %d)", sum(x$edge), min(grid), sum(x$edge & x$kss_grid_min == min(grid)),
            max(grid), sum(x$edge & x$kss_grid_min == max(grid))),
    sprintf("  vs 1.56 (+/-10%%), all %d: %s; non-edge %d: %s", nrow(x), cnt(x$vs_truth), nrow(ne), cnt(ne$vs_truth)),
    sprintf("  open intervals: %d of %d (open at 0.5: %d; open at 10.0: %d)", sum(x$open_lo | x$open_hi), nrow(x),
            sum(x$open_lo), sum(x$open_hi)),
    sprintf("  intervals containing 1.56: %d of %d", sum(x$contains_1.56), nrow(x)),
    if (any(x$n_grid_ok < length(grid))) sprintf("  WARNING: %d trials with missing grid fits", sum(x$n_grid_ok < length(grid))))
}
writeLines(lines); writeLines(lines, "results_summary/kss_profile_arms_summary.txt")
cat("Wrote results_summary/kss_profile_arms_interp.csv and kss_profile_arms_summary.txt\n")
