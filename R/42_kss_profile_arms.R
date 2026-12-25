# ===========================================================================
# PAPER 2 - STEP 6e: Kss profile likelihood for A_M1 and D_M1, and D_OR
# extended to Kss 10 nM. Read this block first.
#
#   Same method as R/40 (FOCEi, R/23 setup incl. CHECK 0, Q fixed, only lkss
#   fixed, eta.kss kept, covMethod "" = no covariance step). Grid starts:
#   every other parameter from the trial's SELECTED fit (R/33/R/35 rule,
#   results_summary/step6b_best_estimates.csv). No polish fits (R/40's did
#   not move from their grid start; R/43 interpolates the grid instead).
#   Arms (data built as R/34 / R/29):
#     A_M1 : design A, BLQ rows dropped
#     D_M1 : design D, BLQ rows dropped
#     D_OR : design D, every simulated value kept
#   Grid: Kss fixed at 0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3,
#     8.0, 10.0 nM; trials 1-20. D_OR: only 6.3, 8.0, 10.0 run here; its 9
#     lower points are R/40's fits in results/step6c_profile_d_or/.
#   Output: one .rds per fit in results/step6e_profile_arms/
#     (ARM_rep001_kss6.30.rds ...), skipped if it exists; progress.log there.
#   REPORT: results_summary/kss_profile_arms_grid.csv, one row per arm x
#     trial: selected start, Kss, OFV, and OFV at each grid point (NA if the
#     fit failed or is missing). Index of the fit files (results/ is
#     gitignored) in results_summary/kss_profile_arms_fit_index.csv.
#   USAGE (project root; source() reads the whole file before running):
#     Rscript -e 'source("R/42_kss_profile_arms.R")' test 4   # 4 fits, timing
#     Rscript -e 'source("R/42_kss_profile_arms.R")' all 4
#     Rscript -e 'source("R/42_kss_profile_arms.R")' report
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "report"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 4
stopifnot(MODE %in% c("test", "all", "report"))

suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0); REPS <- 1:20
ARMS <- c("A_M1", "D_M1", "D_OR")
NEW_GRID <- list(A_M1 = GRID, D_M1 = GRID, D_OR = c(6.3, 8.0, 10.0))
out_dir <- "results/step6e_profile_arms"; r40_dir <- "results/step6c_profile_d_or"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

best <- read.csv("results_summary/step6b_best_estimates.csv")
best <- best[best$job %in% ARMS & best$rep %in% REPS, ]
best$objf_sel <- ifelse(best$chosen_start == "LOW", best$objf_LOW, best$objf_R29)
sel_dir <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")

fname <- function(arm, rep, kss) {
  f <- sprintf("%s_rep%03d_kss%.2f.rds", arm, rep, kss)
  if (arm == "D_OR" && !(kss %in% NEW_GRID$D_OR)) file.path(r40_dir, f) else file.path(out_dir, f)
}
rd_ok <- function(f) if (file.exists(f)) { x <- readRDS(f); if (is.null(x$error)) x }

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}

make_data <- function(arm, rep) {   # as R/34 (OR) and R/29 (M1)
  obs <- sim_obs(designs[[substr(arm, 1, 1)]], rep)
  if (substr(arm, 3, 4) == "M1") obs <- obs[!obs$BLQ, ]
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA)
  orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot", DV = obs$DV)
  d <- rbind(dr, orows); d[order(d$ID, d$TIME, -d$EVID), ]
}

run_job <- function(job) {
  arm <- job$arm; rep <- job$rep; kfix <- job$kss
  d <- make_data(arm, rep)
  b <- best[best$job == arm & best$rep == rep, ]
  s <- readRDS(file.path(sel_dir[[b$chosen_start]], sprintf("%s_rep%03d.rds", arm, rep)))
  stopifnot(abs(s$est[["lkss"]] / b$KSS - 1) < 1e-12)   # rds = CSV selected fit
  th <- log(s$est[setdiff(names(s$est), "lkss")])
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("lkss = fix(%.15g)", log(kfix)),
           sprintf("%s ~ %.15g", names(s$om), s$om), sprintf("%s = %.15g", names(s$sigma), s$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0, covMethod = "")))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = arm, type = "grid", kss_fixed = kfix, kss_start = kfix, time_s = tm,
            start_from = b$chosen_start, n_obs = sum(d$EVID == 0), start_theta = exp(th), start_om = s$om,
            start_sigma = s$sigma, objf_selected = s$objf, kss_selected = s$est[["lkss"]],
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")),
                         rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) {
    r$error <- conditionMessage(fit)
  } else {
    r$est <- exp(fit$theta[pn]); r$objf <- fit$objf; r$cov <- if (is.null(fit$covMethod)) "" else fit$covMethod
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$sigma <- fit$theta[c("add.sd", "prop.sd")]
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
  }
  saveRDS(r, job$file)
  msg <- sprintf("%s rep %d Kss fixed %.2f: %s (%.0f s)%s", arm, rep, kfix, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f (selected %.3f at Kss %.3f)", r$objf, s$objf,
                                               s$est[["lkss"]]) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

report <- function() {
  rows <- list()
  for (a in ARMS) for (r in REPS) {
    b <- best[best$job == a & best$rep == r, ]
    o <- vapply(GRID, function(k) { x <- rd_ok(fname(a, r, k)); if (is.null(x)) NA_real_ else x$objf }, 0)
    rows[[length(rows) + 1]] <- data.frame(arm = a, trial = r, selected_start = b$chosen_start,
      kss_selected = b$KSS, ofv_selected = b$objf_sel, n_grid_ok = sum(!is.na(o)),
      t(setNames(o, sprintf("OFV_kss%.2f", GRID))), check.names = FALSE)
  }
  tab <- do.call(rbind, rows)
  write.csv(tab, "results_summary/kss_profile_arms_grid.csv", row.names = FALSE)
  nz <- function(v, d = NA) if (is.null(v)) d else v
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  idx <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(
    file = basename(f), arm = x$job, trial = x$rep, kss_fixed = x$kss_fixed, objf = nz(x$objf), msg = nz(x$msg, ""),
    cov = nz(x$cov, ""), time_s = x$time_s, error = nz(x$error, ""), bytes = file.size(f),
    md5 = unname(tools::md5sum(f))) }))
  if (!is.null(idx)) write.csv(idx, "results_summary/kss_profile_arms_fit_index.csv", row.names = FALSE)
  for (a in ARMS) cat(sprintf("%s: %d of %d grid fits OK\n", a, sum(tab$n_grid_ok[tab$arm == a]), length(GRID) * length(REPS)))
  cat("Wrote results_summary/kss_profile_arms_grid.csv, kss_profile_arms_fit_index.csv\n")
}

if (MODE == "report") { report(); quit(save = "no") }

gj <- do.call(rbind, lapply(ARMS, function(a) {
  g <- expand.grid(kss = NEW_GRID[[a]], rep = REPS); data.frame(arm = a, rep = g$rep, kss = g$kss) }))
gj$file <- mapply(fname, gj$arm, gj$rep, gj$kss)
todo <- gj[!file.exists(gj$file), ]
if (MODE == "test")   # timing: one fit per arm (trial 1, Kss 2.0/4.0/6.3/8.0)
  todo <- todo[match(c("A_M1_rep001_kss2.00.rds", "D_M1_rep001_kss4.00.rds", "D_OR_rep001_kss6.30.rds",
                       "D_OR_rep001_kss8.00.rds"), basename(todo$file), nomatch = 0), ]
cat(sprintf("Kss profile arms (%s): %d fits in total, %d done, %d to run now, on %d workers\n",
            MODE, nrow(gj), sum(file.exists(gj$file)), nrow(todo), N_WORKERS))
cat("Started:", format(Sys.time()), "\n\n")
if (nrow(todo)) {
  cl <- makeCluster(N_WORKERS)
  clusterCall(cl, setwd, getwd())
  clusterExport(cl, c("setup_code", "make_data", "out_dir", "best", "sel_dir"))
  invisible(clusterEvalQ(cl, setup_code()))
  msgs <- parLapplyLB(cl, split(todo, seq_len(nrow(todo))), run_job, chunk.size = 1)
  stopCluster(cl)
  cat(unlist(msgs), sep = "\n")
}
cat("\nFinished:", format(Sys.time()), "\n\n")
report()
