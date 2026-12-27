# ===========================================================================
# PAPER 2 - STEP 8e: D_M3 summary beside D_OR, D_M5, D_M1, A_M1.
# Read this block first.
#
#   PRE-SPECIFIED RULE (user, written before the R/58 results):
#     a start FAILS if STUCK (every omega and sigma |log(final/start)| <
#     0.01) OR STALLED (Kss and R0 both |log(final/start)| < 0.01).
#     Selection = lower OFV among non-failed starts; both fail = ESTIMATION
#     FAILURE (no stopping-point Kss for that trial).
#     If > 5 of 20 D_M3 trials are estimation failures, D_M3 stopping-point
#     results are labelled UNRELIABLE (still printed) and conclusions rest
#     on the profile only.
#   DECISION (results_summary/m3_decision_note.txt, during R/58): D_M3
#   stopping-point rows are "DIAGNOSTIC ONLY - not used for conclusions"
#   (stall signature SE(log Kss) < 0.01 in fits that pass the rule); all M3
#   conclusions rest on the R/59 profile. Per trial printed beside them:
#   |log(final/start)| Kss and R0, SE(log Kss); count of selected fits
#   with SE(log Kss) < 0.01. Rule unchanged.
#   Inputs (no new estimation):
#     selected fits: D_M3 results_summary/d_m3_estimates.csv (R/58);
#       others results_summary/step6b_best_estimates.csv (R/33 selection,
#       unchanged).
#     profiles: D_M3 kss_profile_d_m3_interp.csv (R/59); A_M1, D_M1, D_OR
#       kss_profile_arms_interp.csv (R/43); D_M5 was never profiled.
#   Per arm: median selected Kss and bias; within +/-30% of 1.56 with
#   Clopper-Pearson 95% CI (binom.test); profile-maximum median and bias;
#   intervals containing 1.56 (CI); open intervals.
#   Paired exact sign tests (R/44 method: per trial higher vs lower, ties
#   dropped, binom.test p = 0.5): D_M3 vs D_OR, D_M3 vs D_M1, on profile
#   maxima and on selected fits (D_M3 estimation failures dropped).
#   Stall flag (Kss and R0 within 1% of start) and SE(log Kss) < 0.01
#   counts per arm, selected fits and all starts (A_M1, D_OR, D_M5, D_M1
#   from results/step6b_v2 (R29) and step6b_v2_lowstart (LOW)).
#   OFV check (R/54 method, FOCEi maxOuterIterations = 0, covMethod ""):
#   D_M3 trials 1-3 at the selected fit's final estimates (estimation
#   failure: lower-OFV start): (a) inner etas from 0, (b) from (a)'s EBEs
#   (etaMat), (c) from 0 again.
#   Output: results_summary/d_m3_summary.txt, d_m3_ofv_check.csv.
#   USAGE (project root): Rscript R/60_d_m3_summary.R
# ===========================================================================

suppressMessages(library(parallel))
TRUE_KSS <- 1.56; W30 <- 0.30; REPS <- 1:20
L <- character(); say <- function(...) { x <- sprintf(...); cat(x, "\n"); L <<- c(L, x) }
cp <- function(x, n) if (n == 0) c(NA, NA) else binom.test(x, n)$conf.int
bias <- function(k) 100 * (median(k) / TRUE_KSS - 1)
sign_test <- function(a, b) { ok <- !is.na(a) & !is.na(b); r <- a[ok] / b[ok]; hi <- sum(r > 1); lo <- sum(r < 1)
  sprintf("higher %d, lower %d, ties %d (n %d); median ratio %.4f; exact sign test p = %.3g",
          hi, lo, sum(r == 1), sum(ok), median(r), if (hi + lo) binom.test(hi, hi + lo, 0.5)$p.value else NA) }

# selected fits
m3 <- read.csv("results_summary/d_m3_estimates.csv"); stopifnot(identical(sort(unique(m3$trial)), REPS))
ef <- sort(unique(m3$trial[m3$est_failure])); n_ef <- length(ef); UNREL <- n_ef > 5
sel <- data.frame(trial = REPS, D_M3 = vapply(REPS, function(r) { x <- m3[m3$trial == r & m3$selected, ]
  if (nrow(x)) x$Kss else NA_real_ }, 0))
be <- read.csv("results_summary/step6b_best_estimates.csv")
for (a in c("D_OR", "D_M5", "D_M1", "A_M1")) sel[[a]] <- be$KSS[be$job == a][match(REPS, be$rep[be$job == a])]
# profiles
pm <- read.csv("results_summary/kss_profile_d_m3_interp.csv"); pa <- read.csv("results_summary/kss_profile_arms_interp.csv")
prof <- rbind(pm[, c("arm", "trial", "kss_used", "edge", "open_lo", "open_hi", "contains_1.56")],
              pa[, c("arm", "trial", "kss_used", "edge", "open_lo", "open_hi", "contains_1.56")])
stopifnot(all(table(prof$arm) == 20))
ARMS <- c("D_M3", "D_OR", "D_M5", "D_M1", "A_M1")

say("D_M3 summary (R/60), %s. Truth Kss %.2f nM; 20 trials per arm.", format(Sys.time(), "%d %b %Y %H:%M"), TRUE_KSS)
say("D_M3 estimation failures (both starts failed; pre-specified rule): %d of 20 (%s)%s", n_ef,
    if (n_ef) paste(ef, collapse = ", ") else "none",
    if (UNREL) " -> > 5: D_M3 stopping-point results UNRELIABLE; conclusions on the profile only" else "")
say("D_M3 failed starts: %d of 40 (stuck %d, stalled %d)", sum(m3$failed), sum(m3$stuck), sum(m3$stall_kss_r0))

say(""); say("1. SELECTED FIT (stopping point)")
say("  %-5s %3s %10s %8s %22s", "arm", "n", "median", "bias", "within +/-30% [95% CI]")
DIAG <- "DIAGNOSTIC ONLY - not used for conclusions"
for (a in ARMS) { k <- sel[[a]][!is.na(sel[[a]])]; w <- sum(abs(k / TRUE_KSS - 1) <= W30); ci <- cp(w, length(k))
  say("  %-5s %3d %10.4f %+7.1f%% %6d/%-2d [%.2f, %.2f]%s", a, length(k), median(k), bias(k), w, length(k), ci[1], ci[2],
      if (a == "D_M3") paste0("  ", DIAG, if (UNREL) "; UNRELIABLE" else "") else "") }
say("  D_M3 per trial (%s):", DIAG)
say("  %5s %5s %9s %9s %10s %9s %11s %s", "trial", "start", "Kss_start", "Kss_final", "|log| Kss", "|log| R0", "SE(logKss)", "note")
dm <- do.call(rbind, lapply(REPS, function(r) { x <- m3[m3$trial == r, ]
  s0 <- if (any(x$selected)) x$start[x$selected] else x$start[which.min(x$objf)]
  f <- readRDS(sprintf("results/step8c_d_m3/D_M3_rep%03d_%s.rds", r, s0))
  data.frame(trial = r, start = s0, ks = f$start[["KSS"]], kf = f$est[["lkss"]], lk = abs(log(f$est[["lkss"]] / f$start[["KSS"]])),
             lr = abs(log(f$est[["lr0"]] / f$start[["R0"]])), se = f$se_log[which(names(f$est) == "lkss")], ef = !any(x$selected)) }))
for (i in seq_len(nrow(dm))) say("  %5d %5s %9.4f %9.4f %10.4f %9.4f %11.3g %s", dm$trial[i], dm$start[i], dm$ks[i], dm$kf[i],
  dm$lk[i], dm$lr[i], dm$se[i], if (dm$ef[i]) "estimation failure (lower-OFV start shown)" else "")
say("  selected D_M3 fits with SE(log Kss) < 0.01: %d of %d", sum(dm$se[!dm$ef] < 0.01), sum(!dm$ef))

say(""); say("2. PROFILE MAXIMUM (interpolated; edge trials at edge value)")
say("  %-5s %10s %8s %5s %24s %6s", "arm", "median", "bias", "edge", "contain 1.56 [95% CI]", "open")
for (a in ARMS) { x <- prof[prof$arm == a, ]
  if (!nrow(x)) { say("  %-5s not profiled", a); next }
  cv <- sum(x$contains_1.56); ci <- cp(cv, nrow(x))
  say("  %-5s %10.4f %+7.1f%% %5d %8d/%-2d [%.2f, %.2f] %6d", a, median(x$kss_used), bias(x$kss_used), sum(x$edge),
      cv, nrow(x), ci[1], ci[2], sum(x$open_lo | x$open_hi)) }

say(""); say("3. PAIRED EXACT SIGN TESTS (first arm vs second, per trial)")
pk <- function(a) { x <- prof[prof$arm == a, ]; x$kss_used[match(REPS, x$trial)] }
for (b in c("D_OR", "D_M1")) {
  say("  D_M3 vs %s, profile maxima: %s", b, sign_test(pk("D_M3"), pk(b)))
  say("  D_M3 vs %s, selected fits:  %s  [%s]", b, sign_test(sel$D_M3, sel[[b]]), DIAG) }

say(""); say("4. STALL FLAG (Kss and R0 within 1%% of start) AND SE(log Kss) < 0.01")
fl <- function(r) c(stall = abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01 && abs(log(r$est[["lr0"]] / r$start[["R0"]])) < 0.01,
                    se = isTRUE(r$se_log[which(names(r$est) == "lkss")] < 0.01))
dirs <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
say("  %-5s %22s %22s", "arm", "stall: selected / all", "SE<0.01: selected / all")
for (a in ARMS) {
  f <- do.call(rbind, lapply(REPS, function(r) do.call(rbind, lapply(c("R29", "LOW"), function(s) {
    p <- if (a == "D_M3") sprintf("results/step8c_d_m3/D_M3_rep%03d_%s.rds", r, s) else file.path(dirs[[s]], sprintf("%s_rep%03d.rds", a, r))
    x <- readRDS(p); v <- fl(x)
    issel <- if (a == "D_M3") any(m3$selected[m3$trial == r & m3$start == s]) else be$chosen_start[be$job == a & be$rep == r] == s
    data.frame(trial = r, start = s, stall = v[["stall"]], se = v[["se"]], selected = issel) }))))
  say("  %-5s %10d/%-2d %8d/%-2d %10d/%-2d %8d/%-2d", a, sum(f$stall & f$selected), sum(f$selected), sum(f$stall), nrow(f),
      sum(f$se & f$selected), sum(f$selected), sum(f$se), nrow(f)) }

say(""); say("5. OFV AT FIXED FINAL ESTIMATES (R/54 method), D_M3 trials 1-3")
s58 <- readLines("R/58_fit_d_m3.R")
setup_all <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]), envir = globalenv())))
  eval(parse(text = s58[grep("^make_m3 <-", s58):(grep("^run_job <-", s58) - 1)]), envir = globalenv())
}
pick <- function(r) { x <- m3[m3$trial == r, ]; if (any(x$selected)) x$start[x$selected] else x$start[which.min(x$objf)] }
cases <- data.frame(trial = 1:3, start = vapply(1:3, pick, ""))
run_case <- function(i) {
  cs <- cases[i, ]; x <- readRDS(sprintf("results/step8c_d_m3/D_M3_rep%03d_%s.rds", cs$trial, cs$start))
  d <- make_m3(cs$trial); stopifnot(sum(d$EVID == 0) == x$n_obs)
  th <- log(x$est)
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("%s ~ %.15g", names(x$om), x$om), sprintf("%s = %.15g", names(x$sigma), x$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui, %s)", paste(txt, collapse = ", "))))
  ev <- function(etaMat = NULL) {
    ctl <- if (is.null(etaMat)) foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
           else foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", etaMat = etaMat)
    tm <- system.time(f <- suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = ctl))))[["elapsed"]]
    list(f = f, objf = f$objf, t = tm, dth = max(abs(fixef(f)[names(th)] - th)))
  }
  a <- ev(); eM <- as.matrix(a$f$eta[, -1]); b <- ev(eM); cc <- ev()
  data.frame(trial = cs$trial, start = cs$start, ofv_saved = x$objf, ofv_a_eta0 = a$objf, ofv_b_ebe = b$objf,
             ofv_c_eta0 = cc$objf, a_minus_saved = a$objf - x$objf, b_minus_a = b$objf - a$objf, c_minus_a = cc$objf - a$objf,
             max_dtheta = max(a$dth, b$dth, cc$dth), max_debe_b_vs_a = max(abs(as.matrix(b$f$eta[, -1]) - eM)),
             time_s = a$t + b$t + cc$t)
}
cl <- makeCluster(2); clusterCall(cl, setwd, getwd())
clusterExport(cl, c("cases", "setup_all", "run_case", "s58")); invisible(clusterEvalQ(cl, setup_all()))
rr <- do.call(rbind, parLapplyLB(cl, seq_len(nrow(cases)), run_case, chunk.size = 1)); stopCluster(cl)
write.csv(rr, "results_summary/d_m3_ofv_check.csv", row.names = FALSE)
op <- options(width = 200); L <- c(L, capture.output(print(format(rr, digits = 7), row.names = FALSE))); print(format(rr, digits = 7), row.names = FALSE)
say("  (a) inner etas from 0; (b) from (a)'s EBEs; (c) from 0 again. |difference| > 0.1 flags a non-reproducible OFV.")
writeLines(L, "results_summary/d_m3_summary.txt")
cat("Wrote results_summary/d_m3_summary.txt and d_m3_ofv_check.csv\n")
