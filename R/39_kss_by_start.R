# ===========================================================================
# PAPER 2 - STEP 6b: Kss by start (random vs Kss 0.78) vs selected fit.
# Read this block first.
#
#   WHAT CHANGED: nothing in the analysis. Reads existing fits only:
#   results/step6b_v2 (random starts; R/29, R/34 for D_OR) and
#   results/step6b_v2_lowstart (Kss start 0.78; R/32, R/34 for D_OR), plus
#   results_summary/step6b_best_estimates.csv (R/35, selected fit).
#   Per job (A_M1, D_OR; truth Kss 1.56): median Kss and bias per start and
#   for the selected fit; stuck count per start (|log(est/start)| < 0.01,
#   as R/33); trials where the selected fit had the higher Kss.
#   EXPECTED (22 Dec 2026): A_M1 random 2.2555 (+44.6%), 0.78 1.7671
#     (+13.3%), selected 2.2170 (+42.1%), higher 12/20, stuck 0/1;
#     D_OR random 2.4281 (+55.6%), 0.78 1.7838 (+14.3%), selected 2.1927
#     (+40.6%), higher 14/20, stuck 1/0.
#   Output: results_summary/kss_by_start.csv
#   USAGE (project root): Rscript R/39_kss_by_start.R
# ===========================================================================

dirs <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
rd <- function(d) { f <- list.files(d, pattern = "\\.rds$", full.names = TRUE); setNames(lapply(f, readRDS), basename(f)) }
A <- rd(dirs["R29"]); B <- rd(dirs["LOW"])
tr <- 1.56
for (j in c("A_M1", "D_OR")) {
  ka <- grep(paste0("^", j, "_"), names(A), value = TRUE); kb <- grep(paste0("^", j, "_"), names(B), value = TRUE)
  ea <- sum(!vapply(A[ka], function(r) is.null(r$error), TRUE)); eb <- sum(!vapply(B[kb], function(r) is.null(r$error), TRUE))
  g <- function(L, k) vapply(L[k], function(r) r$est[["lkss"]], 0)
  s <- function(L, k) vapply(L[k], function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01, TRUE)
  st <- function(L, k) vapply(L[k], function(r) r$start[["KSS"]], 0)
  xa <- g(A, ka); xb <- g(B, kb)
  cat(sprintf("%s: n R29 %d (errors %d), n LOW %d (errors %d); LOW start values: %s\n", j, length(ka), ea, length(kb), eb,
              paste(unique(st(B, kb)), collapse = ",")))
  cat(sprintf("  R29  median Kss %.4f bias %+.1f%% stuck %d\n", median(xa), 100*(median(xa)/tr-1), sum(s(A, ka))))
  cat(sprintf("  LOW  median Kss %.4f bias %+.1f%% stuck %d\n", median(xb), 100*(median(xb)/tr-1), sum(s(B, kb))))
}
cat("\n--- from results_summary/step6b_best_estimates.csv ---\n")
d <- read.csv("results_summary/step6b_best_estimates.csv")
for (j in c("A_M1", "D_OR")) {
  x <- d[d$job == j, ]
  hi <- ifelse(x$chosen_start == "LOW", x$kss_LOW >= x$kss_R29, x$kss_R29 >= x$kss_LOW)
  cat(sprintf("%s n %d | R29 med %.4f (%+.1f%%) | LOW med %.4f (%+.1f%%) | selected med %.4f (%+.1f%%) | selected = higher Kss %d/%d | chosen LOW %d | stuck R29 %d LOW %d | ties %d\n",
    j, nrow(x), median(x$kss_R29), 100*(median(x$kss_R29)/1.56-1), median(x$kss_LOW), 100*(median(x$kss_LOW)/1.56-1),
    median(x$KSS), 100*(median(x$KSS)/1.56-1), sum(hi), nrow(x), sum(x$chosen_start=="LOW"), sum(x$stuck_R29), sum(x$stuck_LOW),
    sum(x$kss_LOW == x$kss_R29)))
}

# --- table -> CSV -----------------------------------------------------------
tab <- do.call(rbind, lapply(c("A_M1", "D_OR"), function(j) {
  x <- d[d$job == j, ]
  hi <- ifelse(x$chosen_start == "LOW", x$kss_LOW >= x$kss_R29, x$kss_R29 >= x$kss_LOW)
  k <- list(random = x$kss_R29, low_0.78 = x$kss_LOW, selected = x$KSS)
  data.frame(job = j, start = names(k), n = nrow(x),
             median_kss = vapply(k, median, 0),
             median_bias_pct = vapply(k, function(v) 100 * (median(v) / tr - 1), 0),
             n_stuck = c(sum(x$stuck_R29), sum(x$stuck_LOW), NA),
             n_selected_higher_kss = c(NA, NA, sum(hi)),
             n_selected_from_low = c(NA, NA, sum(x$chosen_start == "LOW")),
             source = c("results/step6b_v2 (kss_R29)", "results/step6b_v2_lowstart (kss_LOW)",
                        "results_summary/step6b_best_estimates.csv (KSS)"), row.names = NULL)
}))
print(tab, digits = 6)
write.csv(tab, "results_summary/kss_by_start.csv", row.names = FALSE)
cat("Wrote results_summary/kss_by_start.csv\n")
