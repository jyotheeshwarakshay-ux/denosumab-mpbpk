# ===========================================================================
# PAPER 2 - STEP 6b FINAL SUMMARY: best of two starts per fit.
# Read this block first.
#
#   Reads results/step6b_v2 (R/29, random starts) and
#   results/step6b_v2_lowstart (R/31 + R/32, Kss start 0.78). For every job
#   and replicate with BOTH fits finished and error-free, keeps the fit with
#   the lower objective function value (same data and model -> comparable).
#   A fit whose Kss ended within 1% of its start is flagged STUCK and is only
#   used if the other start is also stuck (counted separately).
#
#   Reports per job (truth Kss 1.56): n, median Kss and bias, IQR, share
#   within +/-30%, rRMSE, SD of log estimates (empirical precision),
#   bias/rRMSE of all 8 structural parameters, and
#   "ridge" cases: the two starts end > 20% apart in Kss with < 4 objf apart.
#   Paired comparisons by replicate. PopED (FO, CRAN 0.7.0) Kss RSE:
#   A 78.9%, D 33.6%.
#   Safe to run at any time. Writes no files. Run from the project root.
# ===========================================================================

dirs <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
rd <- function(d) { f <- list.files(d, pattern = "\\.rds$", full.names = TRUE); setNames(lapply(f, readRDS), basename(f)) }
A <- rd(dirs["R29"]); B <- rd(dirs["LOW"])
keys <- intersect(names(A), names(B))
cat(sprintf("Fits: R/29 %d, low-start %d, pairs with both %d\n", length(A), length(B), length(keys)))
stuck <- function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01
rows <- lapply(keys, function(k) {
  a <- A[[k]]; b <- B[[k]]
  if (!is.null(a$error) || !is.null(b$error)) return(NULL)
  sa <- stuck(a); sb <- stuck(b)
  pick <- if (sa && !sb) b else if (sb && !sa) a else if (b$objf < a$objf) b else a
  list(job = a$job, rep = a$rep, best = pick, from = if (identical(pick, b)) "LOW" else "R29",
       both_stuck = sa && sb, any_stuck = sa || sb,
       ridge = abs(log(a$est[["lkss"]] / b$est[["lkss"]])) > log(1.2) && abs(a$objf - b$objf) < 4)
})
rows <- Filter(Negate(is.null), rows)
truth <- rows[[1]]$best$truth; pn <- names(rows[[1]]$best$est)
cat("versions:", paste(names(rows[[1]]$best$versions), rows[[1]]$best$versions, collapse = ", "), "\n\n")

jobs <- sort(unique(vapply(rows, `[[`, "", "job")))
for (j in jobs) {
  R <- Filter(function(x) x$job == j, rows)
  E <- t(vapply(R, function(x) unname(x$best$est / x$best$truth), numeric(length(pn))))
  k <- E[, which(pn == "lkss")] * truth[["KSS"]]
  cat(sprintf("=== %s: n = %d | from LOW start %d | ridge cases %d | a start stuck %d (both %d) ===\n", j, length(R),
              sum(vapply(R, function(x) x$from == "LOW", TRUE)), sum(vapply(R, `[[`, TRUE, "ridge")),
              sum(vapply(R, `[[`, TRUE, "any_stuck")), sum(vapply(R, `[[`, TRUE, "both_stuck"))))
  cat(sprintf("  Kss: median %.2f (bias %+.0f%%) | IQR %.2f-%.2f | within +/-30%% %d/%d | rRMSE %.0f%% | SD(log) %.0f%%\n",
              median(k), 100 * (median(k) / truth[["KSS"]] - 1), quantile(k, .25), quantile(k, .75),
              sum(abs(k / truth[["KSS"]] - 1) <= 0.3), length(k),
              100 * sqrt(mean((k / truth[["KSS"]] - 1)^2)), 100 * sd(log(k))))
  print(data.frame(`bias%` = round(100 * apply(E - 1, 2, median), 1), `rRMSE%` = round(100 * sqrt(colMeans((E - 1)^2)), 1),
                   `SDlog%` = round(100 * apply(log(E), 2, sd), 1), row.names = toupper(sub("^l", "", pn)), check.names = FALSE))
  cat("\n")
}
K <- do.call(rbind, lapply(rows, function(x) data.frame(job = x$job, rep = x$rep, kss = x$best$est[["lkss"]])))
W <- reshape(K, idvar = "rep", timevar = "job", direction = "wide"); W <- W[stats::complete.cases(W), ]
cat(sprintf("Paired replicates with all jobs: %d\n", nrow(W)))
if (all(c("kss.A_M1", "kss.D_M1") %in% names(W))) cat(sprintf("  D_M1 > A_M1 in %d of %d\n", sum(W$kss.D_M1 > W$kss.A_M1), nrow(W)))
if (all(c("kss.D_M5", "kss.D_M1") %in% names(W))) cat(sprintf("  D_M5 < D_M1 in %d of %d\n", sum(W$kss.D_M5 < W$kss.D_M1), nrow(W)))
if (all(c("kss.D_M5", "kss.A_M1") %in% names(W))) cat(sprintf("  D_M5 > A_M1 in %d of %d\n", sum(W$kss.D_M5 > W$kss.A_M1), nrow(W)))
cat("\nPopED (FO) expected Kss RSE: A 78.9%, D 33.6%. Compare with SD(log) above.\n")
