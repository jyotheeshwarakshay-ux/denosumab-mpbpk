# ===========================================================================
# PAPER 2 - STEP 7c: Kss profile likelihood for arm A_R (design A PK + total
# RANKL), grid fits + interpolated minimum and interval. Read this block first.
#
#   Grid fits: same method as R/42 (FOCEi, Q fixed, only lkss fixed, eta.kss
#   kept, covMethod "" = no covariance step). Model, data and setup from
#   R/47 (setup_code: R/23 setup incl. CHECK 0, R/46 make_ar in memory,
#   f_model + rtot ~ prop(prop.rtot), model checks). Grid starts: every
#   other parameter, omega and sigma (incl. prop.rtot) from the trial's
#   SELECTED fit (R/33 rule, results_summary/a_r_estimates.csv).
#   Grid: Kss fixed at 0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3,
#     8.0, 10.0 nM (as R/42); trials 1-20.
#   Output: one .rds per fit in results/step7c_profile_a_r/
#     (A_R_rep001_kss0.50.rds ...), skipped if it exists; progress.log there.
#   REPORT: results_summary/kss_profile_a_r_grid.csv (columns as R/42),
#     results_summary/kss_profile_a_r_fit_index.csv (MD5; results/ is
#     gitignored). Then R/43's code is run unchanged except its file names
#     (kss_profile_arms_ -> kss_profile_a_r_): parabola vertex in log Kss,
#     dOFV 3.84 interval, near = +/-10%. Writes
#     results_summary/kss_profile_a_r_interp.csv and _summary.txt.
#   USAGE (project root; source() reads the whole file before running):
#     Rscript -e 'source("R/48_kss_profile_a_r.R")' all 2
#     Rscript -e 'source("R/48_kss_profile_a_r.R")' report
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "report"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "report"))

suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0); REPS <- 1:20
out_dir <- "results/step7c_profile_a_r"; fit_dir <- "results/step6f_rankl_arm"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

best <- read.csv("results_summary/a_r_estimates.csv")
best <- best[best$selected, ]; stopifnot(nrow(best) == 20, setequal(best$trial, REPS))

fname <- function(rep, kss) file.path(out_dir, sprintf("A_R_rep%03d_kss%.2f.rds", rep, kss))
rd_ok <- function(f) if (file.exists(f)) { x <- readRDS(f); if (is.null(x$error)) x }

s47 <- readLines("R/47_fit_rankl_arm.R")   # setup_code (model + data) from R/47, unchanged
eval(parse(text = s47[grep("^setup_code <-", s47):(grep("^run_job <-", s47) - 1)]))

run_job <- function(job) {
  rep <- job$rep; kfix <- job$kss
  d <- make_ar(rep)$d; d$DVID <- NULL
  b <- best[best$trial == rep, ]
  s <- readRDS(file.path(fit_dir, sprintf("A_R_rep%03d_%s.rds", rep, b$start)))
  stopifnot(abs(s$est[["lkss"]] / b$Kss - 1) < 1e-12)   # rds = CSV selected fit
  th <- log(s$est[setdiff(names(s$est), "lkss")])
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("lkss = fix(%.15g)", log(kfix)),
           sprintf("%s ~ %.15g", names(s$om), s$om), sprintf("%s = %.15g", names(s$sigma), s$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui_r, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0, covMethod = "")))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "A_R", type = "grid", kss_fixed = kfix, kss_start = kfix, time_s = tm,
            start_from = b$start, n_obs = sum(d$EVID == 0), start_theta = exp(th), start_om = s$om,
            start_sigma = s$sigma, objf_selected = s$objf, kss_selected = s$est[["lkss"]],
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")),
                         rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) {
    r$error <- conditionMessage(fit)
  } else {
    r$est <- exp(fit$theta[pn]); r$objf <- fit$objf; r$cov <- if (is.null(fit$covMethod)) "" else fit$covMethod
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$sigma <- fit$theta[c("add.sd", "prop.sd", "prop.rtot")]
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
  }
  saveRDS(r, job$file)
  msg <- sprintf("A_R rep %d Kss fixed %.2f: %s (%.0f s)%s", rep, kfix, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f (selected %.3f at Kss %.3f)", r$objf, s$objf,
                                               s$est[["lkss"]]) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

report <- function() {
  rows <- lapply(REPS, function(r) {
    b <- best[best$trial == r, ]
    o <- vapply(GRID, function(k) { x <- rd_ok(fname(r, k)); if (is.null(x)) NA_real_ else x$objf }, 0)
    data.frame(arm = "A_R", trial = r, selected_start = b$start, kss_selected = b$Kss, ofv_selected = b$objf,
               n_grid_ok = sum(!is.na(o)), t(setNames(o, sprintf("OFV_kss%.2f", GRID))), check.names = FALSE)
  })
  tab <- do.call(rbind, rows)
  write.csv(tab, "results_summary/kss_profile_a_r_grid.csv", row.names = FALSE)
  nz <- function(v, d = NA) if (is.null(v)) d else v
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  idx <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(
    file = basename(f), arm = x$job, trial = x$rep, kss_fixed = x$kss_fixed, objf = nz(x$objf), msg = nz(x$msg, ""),
    cov = nz(x$cov, ""), time_s = x$time_s, error = nz(x$error, ""), bytes = file.size(f),
    md5 = unname(tools::md5sum(f))) }))
  if (!is.null(idx)) write.csv(idx, "results_summary/kss_profile_a_r_fit_index.csv", row.names = FALSE)
  cat(sprintf("A_R: %d of %d grid fits OK\n", sum(tab$n_grid_ok), length(GRID) * length(REPS)))
  cat("Wrote results_summary/kss_profile_a_r_grid.csv, kss_profile_a_r_fit_index.csv\n\n")
  s43 <- gsub("kss_profile_arms_", "kss_profile_a_r_", readLines("R/43_kss_profile_interp_arms.R"), fixed = TRUE)
  s43 <- sub("(R/43 on R/42 grid)", "(R/48: R/43 method on A_R grid)", s43, fixed = TRUE)
  eval(parse(text = s43), envir = new.env())   # R/43 interpolation, unchanged method
}

if (MODE == "report") { report(); quit(save = "no") }

gj <- expand.grid(kss = GRID, rep = REPS); gj$file <- fname(gj$rep, gj$kss)
todo <- gj[!file.exists(gj$file), ]
cat(sprintf("Kss profile A_R (%s): %d fits in total, %d done, %d to run now, on %d workers\n",
            MODE, nrow(gj), sum(file.exists(gj$file)), nrow(todo), N_WORKERS))
cat("Started:", format(Sys.time()), "\n\n")
if (nrow(todo)) {
  cl <- makeCluster(N_WORKERS)
  clusterCall(cl, setwd, getwd())
  clusterExport(cl, c("setup_code", "out_dir", "fit_dir", "best"))
  invisible(clusterEvalQ(cl, setup_code()))
  msgs <- parLapplyLB(cl, split(todo, seq_len(nrow(todo))), run_job, chunk.size = 1)
  stopCluster(cl)
  cat(unlist(msgs), sep = "\n")
}
cat("\nFinished:", format(Sys.time()), "\n\n")
report()
