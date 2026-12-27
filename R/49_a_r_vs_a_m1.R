# ===========================================================================
# PAPER 2 - STEP 7d: does adding total RANKL (A_R) improve Kss over PK only
# (A_M1)? Same design A, same 20 trials, same PK data. Read this block first.
#
#   No new fits. Reads
#     results_summary/kss_profile_a_r_sweep_interp.csv (R/53 sweep profile
#     from the R/52 polished selection; R/48 superseded) and the A_M1 rows of
#     results_summary/kss_profile_arms_interp.csv (R/43): Kss at the stopping
#     point (selected fit, "kss_selected"), profile maximum ("kss_used":
#     parabola vertex, edge value if at the grid edge), dOFV 3.84 interval.
#     omega(Kss): A_R from results_summary/a_r_estimates_polished.csv (R/52),
#     A_M1 from results_summary/omega_kss_by_arm.csv (R/45).
#   Headline Kss = profile maximum (interpolated), both arms; all
#   comparisons use it. Stopping-point Kss is a diagnostic only (A_R: FOCEi
#   did not reliably move Kss on the joint model).
#   Per arm (truth 1.56 nM):
#     median Kss at profile maximum (headline) and at stopping point
#     (diagnostic), + bias;
#     profile maximum above / near (+/-10%) / below, exact two-sided sign
#     test (near left out, as R/44); within +/-30% with Clopper-Pearson 95%
#     CI; coverage (interval contains 1.56) with Clopper-Pearson 95% CI;
#     median interval width (nM; an open end is set to the grid limit 0.5
#     or 10, so that width is a lower bound); open intervals; median
#     omega(Kss) CV%.
#   Paired by trial: |log(Kss_max / 1.56)|, A_R closer in n of 20, exact
#     two-sided sign test; width ratio A_R / A_M1, median, sign test.
#   Fit diagnostics, per arm (no new fits):
#     start gap = |OFV_R29 - OFV_LOW| (A_R: a_r_estimates.csv; A_M1:
#     step6b_best_estimates.csv): median, max, n trials with gap > 10;
#     shortfall = selected-fit OFV - lowest grid OFV of the profile (A_R:
#     kss_profile_a_r_sweep_grid.csv; A_M1: kss_profile_arms_grid.csv); trials
#     with shortfall > 3.84 listed with selected and profile-maximum Kss;
#     trials with BOTH starts stuck; stuck starts excluded. One stuck
#     definition for both arms (NEW rule: every omega and sigma at start):
#     A_R from a_r_estimates.csv (R/47), A_M1 from
#     results_summary/stuck_rule_recheck.csv (R/50).
#   Output: results_summary/a_r_vs_a_m1.csv (per trial),
#           results_summary/step6f_rankl_summary.txt.
#   USAGE (project root): Rscript R/49_a_r_vs_a_m1.R
# ===========================================================================

TRUE_KSS <- 1.56; NEAR <- 0.10; WITHIN <- 0.30; GLO <- 0.5; GHI <- 10.0; CRIT_SF <- 3.84
ar <- read.csv("results_summary/kss_profile_a_r_sweep_interp.csv")
am <- read.csv("results_summary/kss_profile_arms_interp.csv"); am <- am[am$arm == "A_M1", ]
stopifnot(nrow(ar) == 20, nrow(am) == 20, identical(sort(ar$trial), 1:20), identical(sort(am$trial), 1:20),
          all(ar$n_grid_ok == 12), all(am$n_grid_ok == 12))
ar <- ar[order(ar$trial), ]; am <- am[order(am$trial), ]
est <- read.csv("results_summary/a_r_estimates_polished.csv"); est <- est[order(est$trial), ]   # R/52 selection
om <- read.csv("results_summary/omega_kss_by_arm.csv"); om <- om[om$arm == "A_M1" & !is.na(om$trial), ]
om <- om[order(om$trial), ]
stopifnot(nrow(est) == 20, nrow(om) == 20, max(abs(est$Kss / ar$kss_selected - 1)) < 1e-12)

# fit diagnostics: OFV per start, stuck flags, lowest profile grid OFV
ea <- read.csv("results_summary/a_r_estimates.csv")
st_ar <- data.frame(trial = 1:20,
  ofv_R29 = ea$objf[ea$start == "R29"][order(ea$trial[ea$start == "R29"])],
  ofv_LOW = ea$objf[ea$start == "LOW"][order(ea$trial[ea$start == "LOW"])],
  stuck_R29 = ea$stuck[ea$start == "R29"][order(ea$trial[ea$start == "R29"])],
  stuck_LOW = ea$stuck[ea$start == "LOW"][order(ea$trial[ea$start == "LOW"])])
bm <- read.csv("results_summary/step6b_best_estimates.csv"); bm <- bm[bm$job == "A_M1", ]; bm <- bm[order(bm$rep), ]
rc <- read.csv("results_summary/stuck_rule_recheck.csv"); rc <- rc[rc$arm == "A_M1", ]; rc <- rc[order(rc$trial), ]
stopifnot(identical(rc$trial, 1:20), all(rc$sel_new == bm$chosen_start))   # NEW rule keeps A_M1 selection
st_am <- data.frame(trial = bm$rep, ofv_R29 = bm$objf_R29, ofv_LOW = bm$objf_LOW,
                    stuck_R29 = rc$new_R29, stuck_LOW = rc$new_LOW)   # NEW stuck rule (R/50), as A_R (R/47)
stopifnot(identical(st_am$trial, 1:20), "stuck_kss_old" %in% names(ea))   # a_r_estimates.csv from new-rule R/47
grid_min <- function(f, arm) { g <- read.csv(f, check.names = FALSE); g <- g[g$arm == arm, ]; g <- g[order(g$trial), ]
  stopifnot(identical(g$trial, 1:20)); data.frame(ofv_sel = g$ofv_selected,
  ofv_grid_min = apply(g[, grep("^OFV_kss", names(g))], 1, min, na.rm = TRUE)) }
gm_ar <- grid_min("results_summary/kss_profile_a_r_sweep_grid.csv", "A_R")
gm_am <- grid_min("results_summary/kss_profile_arms_grid.csv", "A_M1")

width <- function(x) ifelse(is.na(x$ci95_hi), GHI, x$ci95_hi) - ifelse(is.na(x$ci95_lo), GLO, x$ci95_lo)
cp <- function(k, n) { ci <- binom.test(k, n)$conf.int; sprintf("%d/%d = %.0f%% (95%% CI %.0f-%.0f%%)", k, n, 100 * k / n,
                                                               100 * ci[1], 100 * ci[2]) }
sp <- function(k, n) if (n > 0) binom.test(k, n, 0.5)$p.value else NA   # exact sign test; NA if all tied
pct <- function(v) sprintf("%.4f nM (bias %+.1f%%)", median(v), 100 * (median(v) / TRUE_KSS - 1))

w <- data.frame(trial = 1:20,
  kss_stop_A_M1 = am$kss_selected, kss_stop_A_R = ar$kss_selected,
  kss_max_A_M1 = am$kss_used, kss_max_A_R = ar$kss_used, edge_A_M1 = am$edge, edge_A_R = ar$edge,
  lo_A_M1 = am$ci95_lo, hi_A_M1 = am$ci95_hi, lo_A_R = ar$ci95_lo, hi_A_R = ar$ci95_hi,
  width_A_M1 = width(am), width_A_R = width(ar),
  covers_A_M1 = am$contains_1.56, covers_A_R = ar$contains_1.56,
  abslog_A_M1 = abs(log(am$kss_used / TRUE_KSS)), abslog_A_R = abs(log(ar$kss_used / TRUE_KSS)),
  omega_cv_A_M1 = om$cv_pct, omega_cv_A_R = est$omega_Kss_CV)
w$A_R_closer <- w$abslog_A_R < w$abslog_A_M1
w$width_ratio <- w$width_A_R / w$width_A_M1
w$start_gap_A_M1 <- abs(st_am$ofv_R29 - st_am$ofv_LOW); w$start_gap_A_R <- abs(st_ar$ofv_R29 - st_ar$ofv_LOW)
w$shortfall_A_M1 <- gm_am$ofv_sel - gm_am$ofv_grid_min; w$shortfall_A_R <- gm_ar$ofv_sel - gm_ar$ofv_grid_min
w$both_stuck_A_M1 <- st_am$stuck_R29 & st_am$stuck_LOW; w$both_stuck_A_R <- st_ar$stuck_R29 & st_ar$stuck_LOW
write.csv(w, "results_summary/a_r_vs_a_m1.csv", row.names = FALSE)

L <- c(sprintf("A_R (design A PK + total RANKL) vs A_M1 (design A PK only), R/49, %s. Truth Kss %.2f nM; 20 paired trials.",
               format(Sys.time(), "%d %b %Y %H:%M"), TRUE_KSS))
for (a in c("A_M1", "A_R")) {
  x <- if (a == "A_R") ar else am; k <- x$kss_used; r <- k / TRUE_KSS - 1
  hi <- sum(r > NEAR); lo <- sum(r < -NEAR); nr <- sum(abs(r) <= NEAR)
  L <- c(L, "", a,
    sprintf("  median Kss at profile maximum (HEADLINE):     %s", pct(k)),
    sprintf("  median Kss at stopping point (diagnostic):    %s%s", pct(x$kss_selected),
            if (a == "A_R") " [FOCEi did not reliably move Kss on the joint model]" else ""),
    sprintf("  edge trials (profile minimum at 0.5 or 10): %d", sum(x$edge)),
    sprintf("  profile maximum vs 1.56: above %d, near (+/-10%%) %d, below %d; sign test (near left out) p = %.3g",
            hi, nr, lo, sp(hi, hi + lo)),
    sprintf("  within +/-30%% of 1.56: %s", cp(sum(abs(r) <= WITHIN), 20)),
    sprintf("  coverage (interval contains 1.56): %s", cp(sum(x$contains_1.56), 20)),
    sprintf("  median interval width: %.3f nM (open ends at grid limit = lower bound)", median(width(x))),
    sprintf("  open intervals: %d of 20 (open at 0.5: %d; open at 10.0: %d)", sum(x$open_lo | x$open_hi),
            sum(x$open_lo), sum(x$open_hi)),
    sprintf("  median omega(Kss) CV: %.2f%% (truth 58.12%%)", median(if (a == "A_R") est$omega_Kss_CV else om$cv_pct)))
}
nc <- sum(w$A_R_closer); nf <- sum(w$abslog_A_R > w$abslog_A_M1)
wl <- sum(w$width_ratio < 1); wh <- sum(w$width_ratio > 1)
L <- c(L, "", "Paired (by trial)",
  sprintf("  |log(Kss_max / 1.56)|: A_R closer in %d of 20 (farther %d, ties %d); sign test p = %.3g",
          nc, nf, 20 - nc - nf, sp(nc, nc + nf)),
  sprintf("  median |log(Kss_max / 1.56)|: A_M1 %.4f, A_R %.4f", median(w$abslog_A_M1), median(w$abslog_A_R)),
  sprintf("  interval width A_R / A_M1: median ratio %.4f; A_R narrower in %d of 20 (wider %d); sign test p = %.3g",
          median(w$width_ratio), wl, wh, sp(wl, wl + wh)))
ex_am <- sum(xor(st_am$stuck_R29, st_am$stuck_LOW)); ex_ar <- sum(ea$excluded)   # stuck start dropped (NEW rule)
stopifnot(ex_ar == sum(xor(st_ar$stuck_R29, st_ar$stuck_LOW)))
L <- c(L, "", sprintf("A_R selection: R/47 two-start fits, polished (R/52) in %d trials; selected from polish in %d (trials %s)",
  sum(est$polished), sum(est$selected_from == "POLISH"), paste(est$trial[est$selected_from == "POLISH"], collapse = ", ")))
L <- c(L, "", "Fit diagnostics",
  sprintf("  stuck starts excluded (NEW rule: all omegas+sigmas at start; other start used): A_M1 %d, A_R %d (of 40 fits each)", ex_am, ex_ar))
for (a in c("A_M1", "A_R")) {
  g <- w[[paste0("start_gap_", a)]]; s <- w[[paste0("shortfall_", a)]]; bs <- w[[paste0("both_stuck_", a)]]
  fl <- which(s > CRIT_SF)
  L <- c(L, sprintf("  %s start gap |OFV_R29 - OFV_LOW|: median %.3f, max %.3f (trial %d); gap > 10 in %d of 20",
                    a, median(g), max(g), which.max(g), sum(g > 10)),
    sprintf("  %s shortfall (selected OFV - lowest profile grid OFV): median %.3f, max %.3f; > %.2f in %d of 20",
            a, median(s), max(s), CRIT_SF, length(fl)),
    if (length(fl)) sprintf("    trial %2d: shortfall %.3f; Kss selected %.4f, profile maximum %.4f", fl, s[fl],
                            w[[paste0("kss_stop_", a)]][fl], w[[paste0("kss_max_", a)]][fl]),
    sprintf("  %s trials with BOTH starts stuck: %s", a, if (any(bs)) paste(which(bs), collapse = ", ") else "none"))
}
L <- c(L, "", "Per trial", capture.output(print(format(w[, c("trial", "kss_stop_A_M1", "kss_stop_A_R", "kss_max_A_M1",
  "kss_max_A_R", "width_A_M1", "width_A_R", "covers_A_M1", "covers_A_R", "A_R_closer", "omega_cv_A_M1",
  "omega_cv_A_R", "start_gap_A_M1", "start_gap_A_R", "shortfall_A_M1", "shortfall_A_R")], digits = 4),
  row.names = FALSE)))
writeLines(L); writeLines(L, "results_summary/step6f_rankl_summary.txt")
cat("Wrote results_summary/a_r_vs_a_m1.csv and step6f_rankl_summary.txt\n")
