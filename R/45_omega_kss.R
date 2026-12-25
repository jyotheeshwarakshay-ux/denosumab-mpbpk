# ===========================================================================
# PAPER 2 - STEP 6h: estimated IIV on Kss, omega(Kss), by arm.
# Read this block first.
#
#   No new fits. Reads the selected (R/33 best-of-two) fit per arm x trial:
#   chosen_start in results_summary/step6b_best_estimates.csv (R/35), fit
#   files results/step6b_v2 (R29 start) and results/step6b_v2_lowstart (LOW).
#   Arms: A_M1, D_OR, D_M5, D_M1; 20 trials each.
#   omega(Kss) = estimated variance of eta.kss (fit$om). CV% = 100 *
#   sqrt(exp(omega) - 1). Truth: om_true[["KSS"]] stored in each fit
#   (0.291022 = 58.12%).
#   Per arm: median omega and its CV%, min-max CV%.
#   Output: results_summary/omega_kss_by_arm.csv (per arm x trial and a
#   summary row per arm).
#   USAGE (project root): Rscript R/45_omega_kss.R
# ===========================================================================

ARMS <- c("A_M1", "D_OR", "D_M5", "D_M1")
b <- read.csv("results_summary/step6b_best_estimates.csv")
dir <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
cv <- function(w) 100 * sqrt(exp(w) - 1)

rows <- list(); truth <- NULL
for (a in ARMS) {
  x <- b[b$job == a, ]; stopifnot(nrow(x) == 20)
  for (i in seq_len(nrow(x))) {
    f <- readRDS(file.path(dir[[x$chosen_start[i]]], sprintf("%s_rep%03d.rds", a, x$rep[i])))
    stopifnot(abs(f$est[["lkss"]] / x$KSS[i] - 1) < 1e-12)   # rds = selected fit
    truth <- c(truth, f$om_true[["KSS"]])
    rows[[length(rows) + 1]] <- data.frame(arm = a, trial = x$rep[i], chosen_start = x$chosen_start[i],
                                           omega_kss = f$om[["eta.kss"]], cv_pct = cv(f$om[["eta.kss"]]))
  }
}
stopifnot(length(unique(truth)) == 1); TRUE_OM <- truth[1]
tab <- do.call(rbind, rows)
summ <- do.call(rbind, lapply(ARMS, function(a) { v <- tab$omega_kss[tab$arm == a]
  data.frame(arm = a, trial = NA, chosen_start = "MEDIAN", omega_kss = median(v), cv_pct = cv(median(v)),
             cv_min = cv(min(v)), cv_max = cv(max(v)), omega_true = TRUE_OM, cv_true = cv(TRUE_OM)) }))
tab$cv_min <- tab$cv_max <- tab$omega_true <- tab$cv_true <- NA
write.csv(rbind(tab, summ), "results_summary/omega_kss_by_arm.csv", row.names = FALSE)

for (i in seq_len(nrow(summ))) with(summ[i, ], cat(sprintf(
  "%-5s n=20  median omega_Kss %.4f -> CV %.2f%%  (range %.1f-%.1f%%)\n", arm, omega_kss, cv_pct, cv_min, cv_max)))
cat(sprintf("true omega_Kss %.6f -> CV %.2f%%\n", TRUE_OM, cv(TRUE_OM)))
cat("Wrote results_summary/omega_kss_by_arm.csv\n")
