# ===========================================================================
# PAPER 2 - STEP 6g: paired comparison of interpolated Kss between arms.
# Read this block first.
#
#   No new fits. Reads results_summary/kss_profile_arms_interp.csv (R/43):
#   interpolated Kss minimum per arm x trial (20 trials; no edge trials).
#   Pairs by trial number: D_OR vs A_M1 (design effect, BLQ ~ none in both)
#   and D_M1 vs D_OR (effect of dropping BLQ on design D).
#   Per pair: trials where the first arm is higher / lower / tied; median of
#   the per-trial ratio (first / second); exact two-sided sign test
#   (binom.test, p = 0.5, ties dropped).
#   Per arm: exact two-sided sign test of profile maxima (interpolated Kss)
#   above vs below the truth 1.56 nM, leaving out those within +/-10%.
#   Output: results_summary/kss_profile_paired.csv (per-trial Kss and
#   ratios), results_summary/kss_profile_paired_summary.txt.
#   USAGE (project root): Rscript R/44_kss_paired.R
# ===========================================================================

d <- read.csv("results_summary/kss_profile_arms_interp.csv")
stopifnot(!any(d$edge), !anyNA(d$kss_interp))
w <- reshape(d[, c("arm", "trial", "kss_interp")], idvar = "trial", timevar = "arm", direction = "wide")
names(w) <- sub("kss_interp.", "", names(w), fixed = TRUE); w <- w[order(w$trial), ]
stopifnot(nrow(w) == 20, all(c("A_M1", "D_OR", "D_M1") %in% names(w)))
PAIRS <- list(c("D_OR", "A_M1"), c("D_M1", "D_OR"))

lines <- sprintf("Paired comparison of interpolated Kss (R/44 on R/43), %s. Pairs by trial; ratio = first / second.",
                 format(Sys.time(), "%d %b %Y %H:%M"))
for (p in PAIRS) {
  a <- p[1]; b <- p[2]; r <- w[[a]] / w[[b]]
  w[[paste0(a, "/", b)]] <- r
  n_hi <- sum(r > 1); n_lo <- sum(r < 1); n_tie <- sum(r == 1)
  pv <- binom.test(n_hi, n_hi + n_lo, 0.5)$p.value
  lines <- c(lines, sprintf("%s vs %s: %s higher in %d of %d (lower %d, ties %d); median paired ratio %.4f; exact two-sided sign test p = %.3g",
                            a, b, a, n_hi, nrow(w), n_lo, n_tie, median(r), pv))
}
TRUE_KSS <- 1.56; NEAR <- 0.10
lines <- c(lines, "", sprintf("Per arm: profile maxima above vs below %.2f nM (within +/-%d%% left out)", TRUE_KSS, 100 * NEAR))
for (a in c("A_M1", "D_OR", "D_M1")) {
  r <- w[[a]] / TRUE_KSS - 1; n_hi <- sum(r > NEAR); n_lo <- sum(r < -NEAR); n_near <- sum(abs(r) <= NEAR)
  pv <- binom.test(n_hi, n_hi + n_lo, 0.5)$p.value
  lines <- c(lines, sprintf("%s: above %d, below %d (near %d left out); exact two-sided sign test p = %.3g",
                            a, n_hi, n_lo, n_near, pv))
}
out <- w[, c("trial", "A_M1", "D_OR", "D_M1", "D_OR/A_M1", "D_M1/D_OR")]
write.csv(out, "results_summary/kss_profile_paired.csv", row.names = FALSE)
tb <- capture.output(print(format(out, digits = 5, nsmall = 4), row.names = FALSE))
lines <- c(lines, "", "Per-trial interpolated Kss (nM) and ratios", tb)
writeLines(lines); writeLines(lines, "results_summary/kss_profile_paired_summary.txt")
cat("Wrote results_summary/kss_profile_paired.csv and kss_profile_paired_summary.txt\n")
