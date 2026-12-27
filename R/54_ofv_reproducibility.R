# ===========================================================================
# PAPER 2 - STEP 7i: is the A_R OFV reproducible at fixed parameters?
# Diagnostic only, NO estimation. Read this block first.
#
#   Cases: A_R trials 18, 15 (rugged profiles) and 8 (smooth), R/48 grid fit
#   (results/step7c_profile_a_r) at the trial's lowest-OFV grid point;
#   control: A_M1 trial 8, R/42 grid fit (results/step6e_profile_arms) at
#   its lowest-OFV grid point.
#   At exactly the saved final estimates (lkss fixed at the grid value), OFV
#   evaluated 3 times, FOCEi with maxOuterIterations = 0 (as the stuck
#   diagnostic), covMethod = "":
#     (a) inner etas start at 0;
#     (b) inner etas start at EBEs - the grid fits saved no EBEs, so (user
#         decision) the EBEs from (a) are used, via foceiControl(etaMat);
#     (c) inner etas start at 0 again.
#   Model/data: A_R from R/47 setup_code (make_ar, ui_r); A_M1 from R/42
#   make_data and ui (R/23 setup).
#   Output: results_summary/ofv_reproducibility.csv (+ printed table).
#   Mode "closeout" (no evaluation): writes results_summary/a_r_closeout.txt
#     from profile_diagnostic_r53.csv (R/51), kss_profile_a_r_sweep_detail.csv
#     (R/53; best grid point = argmin of min(R/48, R/53)) and
#     ofv_reproducibility.csv.
#   USAGE (project root): Rscript R/54_ofv_reproducibility.R [closeout]
# ===========================================================================

MODE <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "eval"
suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0)
low_k <- function(f, arm, rep) { g <- read.csv(f, check.names = FALSE); g <- g[g$arm == arm & g$trial == rep, ]
  o <- unlist(g[, sprintf("OFV_kss%.2f", GRID)]); GRID[which.min(o)] }
cases <- data.frame(arm = c("A_R", "A_R", "A_R", "A_M1"), trial = c(18, 15, 8, 8))
cases$kss <- mapply(function(a, r) low_k(if (a == "A_R") "results_summary/kss_profile_a_r_grid.csv"
                                         else "results_summary/kss_profile_arms_grid.csv", a, r), cases$arm, cases$trial)
cases$file <- sprintf("results/%s/%s_rep%03d_kss%.2f.rds", ifelse(cases$arm == "A_R", "step7c_profile_a_r",
                      "step6e_profile_arms"), cases$arm, cases$trial, cases$kss)
stopifnot(all(file.exists(cases$file)))

setup_all <- function() {
  s47 <- readLines("R/47_fit_rankl_arm.R")
  eval(parse(text = s47[grep("^setup_code <-", s47):(grep("^run_job <-", s47) - 1)]), envir = globalenv())
  invisible(capture.output(setup_code()))
  s42 <- readLines("R/42_kss_profile_arms.R")
  eval(parse(text = s42[grep("^make_data <-", s42):(grep("^run_job <-", s42) - 1)]), envir = globalenv())
}

run_case <- function(i) {
  cs <- cases[i, ]; x <- readRDS(cs$file); stopifnot(is.null(x$error))
  if (cs$arm == "A_R") { d <- make_ar(cs$trial)$d; d$DVID <- NULL; ui0 <- ui_r } else { d <- make_data("A_M1", cs$trial); ui0 <- ui }
  stopifnot(sum(d$EVID == 0) == x$n_obs)
  th <- log(x$est[setdiff(names(x$est), "lkss")])
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("lkss = fix(%.15g)", log(cs$kss)),
           sprintf("%s ~ %.15g", names(x$om), x$om), sprintf("%s = %.15g", names(x$sigma), x$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui0, %s)", paste(txt, collapse = ", "))))
  ev <- function(etaMat = NULL) {
    ctl <- if (is.null(etaMat)) foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
           else foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", etaMat = etaMat)
    tm <- system.time(f <- suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = ctl))))[["elapsed"]]
    dth <- max(abs(fixef(f)[names(th)] - th))   # 0 = no outer step
    list(f = f, objf = f$objf, t = tm, dth = dth)
  }
  a <- ev(); eM <- as.matrix(a$f$eta[, -1]); b <- ev(eM); cc <- ev()
  data.frame(arm = cs$arm, trial = cs$trial, kss = cs$kss, ofv_saved = x$objf,
             ofv_a_eta0 = a$objf, ofv_b_ebe = b$objf, ofv_c_eta0 = cc$objf,
             a_minus_saved = a$objf - x$objf, b_minus_a = b$objf - a$objf, c_minus_a = cc$objf - a$objf,
             max_dtheta = max(a$dth, b$dth, cc$dth), max_debe_b_vs_a = max(abs(as.matrix(b$f$eta[, -1]) - eM)),
             time_s = a$t + b$t + cc$t)
}

if (MODE == "eval") {
cl <- makeCluster(2); clusterCall(cl, setwd, getwd())
clusterExport(cl, c("cases", "setup_all", "run_case")); invisible(clusterEvalQ(cl, setup_all()))
res <- do.call(rbind, parLapplyLB(cl, seq_len(nrow(cases)), run_case, chunk.size = 1)); stopCluster(cl)
write.csv(res, "results_summary/ofv_reproducibility.csv", row.names = FALSE)
cat("OFV at fixed final estimates, no outer optimisation (R/54)\n")
print(format(res, digits = 7), row.names = FALSE)
cat("\nWrote results_summary/ofv_reproducibility.csv\n")
}

# close-out
dg0 <- read.csv("results_summary/profile_diagnostic_r53.csv"); dg <- dg0[dg0$arm == "A_R", ]; dm <- dg0[dg0$arm == "A_M1", ]
dt <- read.csv("results_summary/kss_profile_a_r_sweep_detail.csv")
bk <- do.call(rbind, lapply(1:20, function(r) { x <- dt[dt$trial == r, ]; j <- which.min(x$ofv_used)
  data.frame(trial = r, kss_best = x$kss[j], ofv_best = x$ofv_used[j], source = x$source[j]) }))
rr <- read.csv("results_summary/ofv_reproducibility.csv")
nd <- sum(dg$max_dip > 3.84); stopifnot(nd == 12)
k <- bk$kss_best; rel <- k / 1.56 - 1
L <- c(sprintf("A_R close-out (R/54), %s. A_R fitting CLOSED; R/49 not run.", format(Sys.time(), "%d %b %Y %H:%M")),
  "", "Stop rule (R/51 on R/53 sweep profiles): trials with any dip > 3.84:",
  sprintf("  %d of 20 (rule: run R/49 only if <= 3) -> STOP. Shortfall > 3.84: %d of 20; median largest jump %.2f",
          nd, sum(dg$shortfall > 3.84), median(dg$max_jump)),
  sprintf("  A_M1 (R/42 profiles): dips > 3.84 %d of 20; shortfall > 3.84 %d of 20; median largest jump %.2f",
          sum(dm$max_dip > 3.84), sum(dm$shortfall > 3.84), median(dm$max_jump)),
  "", "Best grid point per trial (lowest of min(R/48, R/53) OFV; grid Kss, nM; no interpolation):",
  capture.output(print(format(bk, digits = 7), row.names = FALSE)),
  "", "Distribution of best-grid-point Kss (truth 1.56 nM):",
  sprintf("  median %.2f, IQR %.2f-%.2f, range %.2f-%.2f", median(k), quantile(k, .25), quantile(k, .75), min(k), max(k)),
  sprintf("  counts: %s", paste(sprintf("%s: %d", names(table(k)), table(k)), collapse = "; ")),
  sprintf("  at 1.56: %d; above: %d; below: %d; within +/-30%% of 1.56 (grid 1.17-2.0): %d of 20",
          sum(k == 1.56), sum(k > 1.56), sum(k < 1.56), sum(abs(rel) <= 0.30)),
  "", "R/54: OFV at fixed final estimates (saved grid fit at lowest grid point), FOCEi maxOuterIterations = 0:",
  "  (a) inner etas from 0; (b) inner etas from (a)'s EBEs (grid fits saved no EBEs); (c) from 0 again.",
  capture.output(print(format(rr[, c("arm", "trial", "kss", "ofv_saved", "ofv_a_eta0", "ofv_b_ebe", "ofv_c_eta0", "max_debe_b_vs_a")], digits = 7), row.names = FALSE)),
  "", "Reading: (a) = (c) exactly, so the evaluation is deterministic. In A_R trials 18 and 15 the OFV at the same",
  "  parameters depends on where the inner (eta) optimisation starts: from 0 it is 2655 and 1040 above the saved",
  "  OFV; restarted from (a)'s EBEs it returns to the saved OFV (EBEs then move by up to 1.3 and 2.6). A_R trial 8",
  "  (smooth profile) and A_M1 trial 8 (control) agree within 0.05. The inner (EBE) problem of the joint PK + total RANKL model appears to have",
  "  multiple modes; the OFV FOCEi sees is then not reliable, consistent with the rugged A_R",
  "  profiles. A_R Kss estimates are not reported as a comparison with A_M1.")
writeLines(L); writeLines(L, "results_summary/a_r_closeout.txt")
