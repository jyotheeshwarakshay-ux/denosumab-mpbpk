# ===========================================================================
# PAPER 2 - STEP 7e: re-check the two-start selection of A_M1, D_OR, D_M5,
# D_M1 under the new STUCK rule. Diagnostic only. Read this block first.
#
#   No new fits; no result file changed. Reads the R/29 (R29 start,
#   results/step6b_v2) and R/32 / R/34 (LOW start, results/step6b_v2_lowstart)
#   fits and the current selection, chosen_start in
#   results_summary/step6b_best_estimates.csv (R/33 / R/35).
#   OLD rule (R/33): STUCK if |log(Kss_est / Kss_start)| < 0.01; if exactly
#     one start is stuck use the other, else the lower OFV.
#   NEW rule (as R/47): STUCK = every omega and sigma within |log(final /
#     start)| < 0.01 of its start (ini of R/22's f_model). Lower OFV, unless
#     that fit is STUCK, then the other start. Both stuck = FAIL.
#   Per arm: starts stuck under old vs new rule, trials with both starts
#   stuck (new), and every trial whose selected fit changes (old vs new
#   start, Kss, OFV).
#   Output: results_summary/stuck_rule_recheck.txt and
#   results_summary/stuck_rule_recheck.csv (per arm x trial flags, both rules).
#   USAGE (project root): Rscript R/50_stuck_rule_recheck.R
# ===========================================================================

ARMS <- c("A_M1", "D_OR", "D_M5", "D_M1")
dir <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
INI_OM <- c(eta.ka = 0.277644, eta.vc = 0.322493, eta.vp = 0.0238925, eta.cl = 0.0673251, eta.kint = 0.00619024,
            eta.kss = 0.291022, eta.ksyn = 0.049214, eta.r0 = 1.25444)    # ini of R/22 f_model
INI_SG <- c(add.sd = 0.72, prop.sd = 0.07)
stuck_new <- function(r) all(abs(log(r$om[names(INI_OM)] / INI_OM)) < 0.01) &&
  all(abs(log(r$sigma[names(INI_SG)] / INI_SG)) < 0.01)
stuck_old <- function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01   # R/33
pick_new <- function(a, b, sa, sb) { lo <- if (b$objf < a$objf) "LOW" else "R29"
  if (sa && sb) NA else if ((lo == "LOW" && sb) || (lo == "R29" && sa)) setdiff(c("R29", "LOW"), lo) else lo }

best <- read.csv("results_summary/step6b_best_estimates.csv")
L <- sprintf("Stuck-rule re-check (R/50), %s. OLD = R/33 Kss-only test; NEW = every omega and sigma |log(final/start)| < 0.01.",
             format(Sys.time(), "%d %b %Y %H:%M"))
tot <- 0; all_x <- list()
for (arm in ARMS) {
  bb <- best[best$job == arm, ]; bb <- bb[order(bb$rep), ]; stopifnot(identical(bb$rep, 1:20))
  rows <- lapply(1:20, function(rep) {
    f <- lapply(dir, function(d) readRDS(file.path(d, sprintf("%s_rep%03d.rds", arm, rep))))
    stopifnot(is.null(f$R29$error), is.null(f$LOW$error))
    b <- bb[bb$rep == rep, ]
    so <- c(R29 = stuck_old(f$R29), LOW = stuck_old(f$LOW)); sn <- c(R29 = stuck_new(f$R29), LOW = stuck_new(f$LOW))
    stopifnot(so[["R29"]] == b$stuck_R29, so[["LOW"]] == b$stuck_LOW)   # old flags reproduce step6b
    pn <- pick_new(f$R29, f$LOW, sn[["R29"]], sn[["LOW"]])
    data.frame(trial = rep, old_R29 = so[["R29"]], old_LOW = so[["LOW"]], new_R29 = sn[["R29"]], new_LOW = sn[["LOW"]],
               sel_old = b$chosen_start, sel_new = pn,
               kss_old = f[[b$chosen_start]]$est[["lkss"]], ofv_old = f[[b$chosen_start]]$objf,
               kss_new = if (is.na(pn)) NA else f[[pn]]$est[["lkss"]], ofv_new = if (is.na(pn)) NA else f[[pn]]$objf)
  })
  x <- do.call(rbind, rows); all_x[[arm]] <- cbind(arm = arm, x)
  ch <- x[is.na(x$sel_new) | x$sel_new != x$sel_old, ]; tot <- tot + nrow(ch)
  both <- x$trial[x$new_R29 & x$new_LOW]
  L <- c(L, "", arm,
    sprintf("  starts stuck: OLD %d (R29 %d, LOW %d); NEW %d (R29 %d, LOW %d)", sum(x$old_R29 + x$old_LOW),
            sum(x$old_R29), sum(x$old_LOW), sum(x$new_R29 + x$new_LOW), sum(x$new_R29), sum(x$new_LOW)),
    sprintf("  stuck under OLD: %s", if (any(x$old_R29 | x$old_LOW)) paste(c(sprintf("trial %d R29", x$trial[x$old_R29]),
            sprintf("trial %d LOW", x$trial[x$old_LOW])), collapse = "; ") else "none"),
    sprintf("  stuck under NEW: %s", if (any(x$new_R29 | x$new_LOW)) paste(c(sprintf("trial %d R29", x$trial[x$new_R29]),
            sprintf("trial %d LOW", x$trial[x$new_LOW])), collapse = "; ") else "none"),
    sprintf("  trials with BOTH starts stuck (NEW): %s", if (length(both)) paste(both, collapse = ", ") else "none"),
    sprintf("  selected fit changes: %d", nrow(ch)),
    if (nrow(ch)) sprintf("    trial %2d: OLD %s Kss %.4f OFV %.3f -> NEW %s Kss %s OFV %s", ch$trial, ch$sel_old, ch$kss_old,
                          ch$ofv_old, ifelse(is.na(ch$sel_new), "FAIL", ch$sel_new),
                          ifelse(is.na(ch$kss_new), "-", sprintf("%.4f", ch$kss_new)),
                          ifelse(is.na(ch$ofv_new), "-", sprintf("%.3f", ch$ofv_new))))
}
L <- c(L, "", sprintf("Total selected-fit changes across the 4 arms: %d", tot))
writeLines(L); writeLines(L, "results_summary/stuck_rule_recheck.txt")
write.csv(do.call(rbind, all_x), "results_summary/stuck_rule_recheck.csv", row.names = FALSE)
cat("Wrote results_summary/stuck_rule_recheck.txt and stuck_rule_recheck.csv\n")
