# ===========================================================================
# PAPER 2 - STEP 6c: profile likelihood for Kss, design D_OR (no data lost).
# Read this block first.
#
#   Adapts Paper 1's stage9_profile_likelihood.R (denosumab-tmdd-qss): fix
#   Kss on a grid, refit everything else, record the objective (OFV).
#   Differences from Paper 1, to stay the same as R/34:
#     - estimator FOCEi, foceiControl(print = 0), full data (80 subjects),
#       same model (R/22 via R/23 setup, incl. CHECK 0), Q fixed;
#     - only lkss is fixed; eta.kss (IIV on Kss) is kept and re-estimated
#       (Paper 1 dropped the eta on the profiled parameter).
#     - covariance step skipped: foceiControl(covMethod = "") (nlmixr2est's
#       documented switch; there is no covariance = FALSE). EXCEPTION: the
#       first timing fit (trial 1, Kss 1.56, 23 Dec 2026) ran with the R/34
#       default covMethod "r,s". The covariance step runs after estimation
#       and does not change the objective.
#   Data: D_OR, i.e. design D with every simulated value kept (as R/34).
#   Trials 1-20. Grid: Kss fixed at 0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1,
#     4.0, 5.0 nM. Trial 1's first 7 points ran on 23 Dec 2026 (modes
#     "one"/"trial1", since removed; table in kss_profile_d_or_trial1.csv)
#     and are reused.
#   Grid starts: every other parameter (7 thetas, 8 omegas, add.sd,
#     prop.sd) from that trial's SELECTED fit (R/33/R/35 rule;
#     chosen_start in results_summary/step6b_best_estimates.csv).
#   POLISH: per trial, one free fit (Kss estimated) started from all
#     parameters of the trial's lowest-OFV grid point, to find the minimum.
#   Output: one .rds per fit in results/step6c_profile_d_or/
#     (D_OR_rep001_kss1.56.rds ..., D_OR_rep001_polish.rds), skipped if it
#     already exists; progress.log in the same folder.
#   REPORT (per trial): selected Kss/OFV; polished Kss/OFV; dOFV = selected
#     - polished; profile dOFV = grid OFV - polished OFV; approx. 95%
#     interval = where the profile (grid + polished point) crosses 3.84,
#     linear in log Kss, walking out from the minimum; "open" if it never
#     crosses before 0.5 or 5.0. Flag if a grid point is below the polished
#     OFV. Summary across trials: median polished Kss and bias vs 1.56;
#     intervals containing 1.56; open-ended; polished beats selected by
#     > 0.1. Files: results_summary/kss_profile_d_or_all.csv,
#     results_summary/kss_profile_d_or_summary.txt; index of the fit files
#     (results/ is gitignored) in results_summary/kss_profile_d_or_fit_index.csv.
#   USAGE (project root; source() reads the whole file before running):
#     Rscript -e 'source("R/40_kss_profile_d_or.R")' all 2
#     Rscript -e 'source("R/40_kss_profile_d_or.R")' report
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "report"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "report"))

suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0); REPS <- 1:20; TRUE_KSS <- 1.56; CRIT <- 3.84
out_dir <- "results/step6c_profile_d_or"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# selected fit per trial (rule of R/33, as exported by R/35)
best <- read.csv("results_summary/step6b_best_estimates.csv")
best <- best[best$job == "D_OR" & best$rep %in% REPS, ]
best$objf_sel <- ifelse(best$chosen_start == "LOW", best$objf_LOW, best$objf_R29)
sel_dir <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")

fname <- function(rep, kss) file.path(out_dir, sprintf("D_OR_rep%03d_kss%.2f.rds", rep, kss))
pname <- function(rep) file.path(out_dir, sprintf("D_OR_rep%03d_polish.rds", rep))
rd_ok <- function(f) if (file.exists(f)) { x <- readRDS(f); if (is.null(x$error)) x }

# lowest-OFV grid point of a trial (start of its polish fit)
best_grid <- function(rep) {
  g <- Filter(Negate(is.null), lapply(GRID, function(k) rd_ok(fname(rep, k))))
  if (length(g)) g[[which.min(vapply(g, `[[`, 0, "objf"))]]
}

# profile interval: points (log Kss, OFV - polished OFV), walk out from the minimum to 3.84
prof_ci <- function(k, d) {
  o <- order(k); x <- log(k[o]); d <- d[o]; i0 <- which.min(d); lo <- hi <- NA
  if (i0 > 1) for (i in (i0 - 1):1) if (d[i] >= CRIT) {
    lo <- exp(x[i + 1] + (CRIT - d[i + 1]) / (d[i] - d[i + 1]) * (x[i] - x[i + 1])); break }
  if (i0 < length(x)) for (i in (i0 + 1):length(x)) if (d[i] >= CRIT) {
    hi <- exp(x[i - 1] + (CRIT - d[i - 1]) / (d[i] - d[i - 1]) * (x[i] - x[i - 1])); break }
  c(lo = lo, hi = hi)
}

report <- function() {
  rows <- list()
  for (r in REPS) {
    b <- best[best$rep == r, ]; p <- rd_ok(pname(r))
    g <- lapply(GRID, function(k) rd_ok(fname(r, k))); ok <- !vapply(g, is.null, TRUE)
    if (is.null(p) || !any(ok)) next
    pk <- p$est[["lkss"]]; dg <- vapply(g[ok], `[[`, 0, "objf") - p$objf
    ci <- prof_ci(c(GRID[ok], pk), c(dg, 0))
    dcol <- setNames(rep(NA_real_, length(GRID)), sprintf("dOFV_kss%.2f", GRID)); dcol[ok] <- dg
    rows[[length(rows) + 1]] <- data.frame(
      trial = r, selected_start = b$chosen_start, kss_selected = b$KSS, ofv_selected = b$objf_sel,
      kss_polished = pk, ofv_polished = p$objf, dOFV_selected_minus_polished = b$objf_sel - p$objf,
      ci95_lo = ci[["lo"]], ci95_hi = ci[["hi"]], open_lo = is.na(ci[["lo"]]), open_hi = is.na(ci[["hi"]]),
      contains_1.56 = (is.na(ci[["lo"]]) || ci[["lo"]] <= TRUE_KSS) && (is.na(ci[["hi"]]) || ci[["hi"]] >= TRUE_KSS),
      polish_start_kss = p$kss_start, grid_below_polished = any(dg < 0), n_grid_ok = sum(ok),
      polish_msg = p$msg, t(dcol), check.names = FALSE)
  }
  if (!length(rows)) { cat("No polished trials yet.
"); return(invisible()) }
  tab <- do.call(rbind, rows)
  write.csv(tab, "results_summary/kss_profile_d_or_all.csv", row.names = FALSE)
  f2 <- function(v) ifelse(is.na(v), NA, sprintf("%.3f", v))
  lines <- c(sprintf("Kss profile likelihood, design D_OR (R/40), %s. Truth Kss %.2f nM; grid %s nM.",
                     format(Sys.time(), "%d %b %Y %H:%M"), TRUE_KSS, paste(GRID, collapse = ", ")),
             sprintf("Trials with a polished fit: %d of %d", nrow(tab), length(REPS)), "",
             sprintf("%5s %8s %10s %10s %10s %10s %8s %16s %s", "trial", "start", "Kss_sel", "OFV_sel", "Kss_pol",
                     "OFV_pol", "dOFV", "95% interval", "flags"))
  for (i in seq_len(nrow(tab))) with(tab[i, ], lines <<- c(lines, sprintf(
    "%5d %8s %10.4f %10.3f %10.4f %10.3f %8.3f %7s-%-8s %s", trial, selected_start, kss_selected, ofv_selected,
    kss_polished, ofv_polished, dOFV_selected_minus_polished,
    if (open_lo) "<0.5" else sprintf("%.3f", ci95_lo), if (open_hi) ">5.0" else sprintf("%.3f", ci95_hi),
    paste(c(if (open_lo || open_hi) "OPEN", if (grid_below_polished) "GRID<POLISH",
            if (n_grid_ok < length(GRID)) sprintf("grid %d/%d", n_grid_ok, length(GRID))), collapse = " "))))
  m <- median(tab$kss_polished)
  lines <- c(lines, "", "SUMMARY",
    sprintf("  median polished Kss %.4f nM, median bias %+.1f%% vs %.2f", m, 100 * (m / TRUE_KSS - 1), TRUE_KSS),
    sprintf("  intervals containing %.2f: %d of %d", TRUE_KSS, sum(tab$contains_1.56), nrow(tab)),
    sprintf("  open-ended intervals: %d of %d (open at 0.5: %d; open at 5.0: %d)", sum(tab$open_lo | tab$open_hi),
            nrow(tab), sum(tab$open_lo), sum(tab$open_hi)),
    sprintf("  polished OFV beats selected by > 0.1: %d of %d", sum(tab$dOFV_selected_minus_polished > 0.1), nrow(tab)),
    sprintf("  a grid point below the polished OFV: %d of %d", sum(tab$grid_below_polished), nrow(tab)))
  writeLines(lines); writeLines(lines, "results_summary/kss_profile_d_or_summary.txt")
  # index of the fit files (results/ is not in git)
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  nz <- function(v, d = NA) if (is.null(v)) d else v
  idx <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(
    file = basename(f), trial = nz(x$rep), type = nz(x$type, if (grepl("polish", f)) "polish" else "grid"), kss_fixed = nz(x$kss_fixed),
    kss_start = nz(x$kss_start), kss_est = if (is.null(x$est)) NA else x$est[["lkss"]], objf = nz(x$objf),
    msg = nz(x$msg, ""), cov = nz(x$cov, ""), time_s = nz(x$time_s), error = nz(x$error, ""),
    bytes = file.size(f), md5 = unname(tools::md5sum(f))) }))
  write.csv(idx, "results_summary/kss_profile_d_or_fit_index.csv", row.names = FALSE)
  cat("Wrote results_summary/kss_profile_d_or_all.csv, kss_profile_d_or_summary.txt, kss_profile_d_or_fit_index.csv\n")
}
if (MODE == "report") { report(); quit(save = "no") }

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}

make_data <- function(rep) {
  obs <- sim_obs(designs[["D"]], rep)
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA)
  orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot", DV = obs$DV)  # as R/34 "OR"
  d <- rbind(dr, orows); d[order(d$ID, d$TIME, -d$EVID), ]
}

run_job <- function(job) {
  rep <- job$rep; polish <- job$type == "polish"; kfix <- job$kss
  d <- make_data(rep)
  b <- best[best$rep == rep, ]
  s <- readRDS(file.path(sel_dir[[b$chosen_start]], sprintf("D_OR_rep%03d.rds", rep)))
  stopifnot(abs(s$est[["lkss"]] / b$KSS - 1) < 1e-12)   # rds = CSV selected fit
  st <- if (polish) best_grid(rep) else s                # start values
  th <- log(st$est[setdiff(names(st$est), "lkss")])
  k0 <- if (polish) st$kss_fixed else kfix
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf(if (polish) "lkss = %.15g" else "lkss = fix(%.15g)", log(k0)),
           sprintf("%s ~ %.15g", names(st$om), st$om), sprintf("%s = %.15g", names(st$sigma), st$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0, covMethod = "")))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "D_OR", type = job$type, kss_fixed = if (polish) NA else kfix, kss_start = k0,
            time_s = tm, start_from = if (polish) sprintf("grid Kss %.2f", k0) else b$chosen_start,
            start_theta = exp(th), start_om = st$om, start_sigma = st$sigma, objf_selected = s$objf,
            kss_selected = s$est[["lkss"]],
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
  msg <- sprintf("D_OR rep %d %s: %s (%.0f s)%s", rep, if (polish) sprintf("POLISH from Kss %.2f", k0) else sprintf("Kss fixed %.2f", kfix),
                 if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f Kss %.4f (selected %.3f at Kss %.3f)", r$objf, r$est[["lkss"]],
                                               s$objf, s$est[["lkss"]]) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

gj <- expand.grid(kss = GRID, rep = REPS)
gj <- data.frame(type = "grid", rep = gj$rep, kss = gj$kss, file = fname(gj$rep, gj$kss))
todo_g <- gj[!file.exists(gj$file), ]
n_pol <- sum(!file.exists(pname(REPS)))
cat(sprintf("Kss profile D_OR: grid %d fits (%d done, %d to run) + polish %d to run, on %d workers\n",
            nrow(gj), nrow(gj) - nrow(todo_g), nrow(todo_g), n_pol, N_WORKERS))
cat("Started:", format(Sys.time()), "\n\n")

cl <- makeCluster(N_WORKERS)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("setup_code", "make_data", "best_grid", "rd_ok", "fname", "GRID", "out_dir", "best", "sel_dir"))
invisible(clusterEvalQ(cl, setup_code()))
msgs <- if (nrow(todo_g)) parLapplyLB(cl, split(todo_g, seq_len(nrow(todo_g))), run_job, chunk.size = 1)
cat(unlist(msgs), sep = "\n"); cat("\nGrid finished:", format(Sys.time()), "\n\n")
pj <- data.frame(type = "polish", rep = REPS, kss = NA, file = pname(REPS))
pj <- pj[!file.exists(pj$file) & vapply(REPS, function(r) !is.null(best_grid(r)), TRUE), ]
msgs <- if (nrow(pj)) parLapplyLB(cl, split(pj, seq_len(nrow(pj))), run_job, chunk.size = 1)
stopCluster(cl)
cat(unlist(msgs), sep = "\n")
cat("\nFinished:", format(Sys.time()), "\n\n")
report()
