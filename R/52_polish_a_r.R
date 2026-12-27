# ===========================================================================
# PAPER 2 - STEP 7g: POLISH the A_R fits whose selected fit stopped short of
# the R/48 profile minimum. Read this block first.
#
#   Trials: shortfall > 3.84 in results_summary/profile_diagnostic_r48.csv
#   (R/51): 2, 4, 5, 7, 9, 11, 14, 17, 18.
#   Fit: Kss FREE, every parameter (thetas incl. Kss, omegas, sigmas incl.
#   prop.rtot) started from that trial's lowest-OFV R/48 grid fit. Model,
#   data and setup from R/47 (setup_code, unchanged); FOCEi,
#   foceiControl(print = 0), covariance on - identical to the R/47 fits.
#   NO stuck rule for polish fits (they start from converged estimates, so
#   not moving is expected). A polish fit is ACCEPTED if (a) no error and
#   (b) OFV <= OFV of the grid fit it started from + 0.01; fits failing (b)
#   are reported. The R/47 two-start fits keep the omega+sigma stuck rule
#   (their selection is taken from a_r_estimates.csv unchanged).
#   New selected fit per trial = lowest OFV among {R/47 selected, accepted
#   polish}. Trials not polished keep the R/47 selection.
#   Output: results/step7g_polish_a_r/A_R_rep<NNN>_POLISH.rds (+ progress.log),
#     results_summary/a_r_estimates_polished.csv (one row per trial; fit_file
#     = the selected fit), results_summary/a_r_polish_fit_index.csv (MD5).
#   USAGE (project root): Rscript -e 'source("R/52_polish_a_r.R")' all 2
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "summary"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "summary"))
suppressMessages(library(parallel))
CRIT <- 3.84; GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0)
out_dir <- "results/step7g_polish_a_r"; fit_dir <- "results/step6f_rankl_arm"; grid_dir <- "results/step7c_profile_a_r"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cv <- function(w) 100 * sqrt(exp(w) - 1)

dg <- read.csv("results_summary/profile_diagnostic_r48.csv"); dg <- dg[dg$arm == "A_R", ]
TRIALS <- dg$trial[dg$shortfall > CRIT]
stopifnot(identical(TRIALS, c(2L, 4L, 5L, 7L, 9L, 11L, 14L, 17L, 18L)))
grid_file <- function(rep, k) file.path(grid_dir, sprintf("A_R_rep%03d_kss%.2f.rds", rep, k))
best_grid <- function(rep) {   # lowest-OFV R/48 grid fit
  o <- vapply(GRID, function(k) readRDS(grid_file(rep, k))$objf, 0); grid_file(rep, GRID[which.min(o)]) }
fname <- function(rep) file.path(out_dir, sprintf("A_R_rep%03d_POLISH.rds", rep))

s47 <- readLines("R/47_fit_rankl_arm.R")   # setup_code (model + data) from R/47, unchanged
eval(parse(text = s47[grep("^setup_code <-", s47):(grep("^run_job <-", s47) - 1)]))

run_job <- function(rep) {
  d <- make_ar(rep)$d; d$DVID <- NULL
  gf <- best_grid(rep); g <- readRDS(gf); stopifnot(is.null(g$error))
  th <- log(g$est)                                     # all 8 thetas incl. lkss (= grid value), now free
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("%s ~ %.15g", names(g$om), g$om),
           sprintf("%s = %.15g", names(g$sigma), g$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui_r, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0)))),
    error = function(e) e))[["elapsed"]]
  st <- setNames(g$est, c("KA", "VC", "VP", "CL", "KINT", "KSS", "KSYN", "R0"))
  stopifnot(identical(names(g$est), c("lka", "lvc", "lvp", "lcl", "lkint", "lkss", "lksyn", "lr0")))
  r <- list(rep = rep, job = "A_R", start_mode = "POLISH", start_from = basename(gf), time_s = tm, start = st,
            start_om = g$om, start_sigma = g$sigma, start_objf = g$objf, om_true = om_true, truth = truth,
            n_obs_pk = sum(d$CMT == "ctot"), n_obs_rtot = sum(d$CMT == "rtot"),
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")),
                         rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) {
    r$error <- conditionMessage(fit)
  } else {
    r$est <- exp(fixef(fit)[pn]); r$se_log <- fit$parFixedDf[pn, "SE"]
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$cov <- if (is.null(fit$covMethod)) "" else fit$covMethod; r$objf <- fit$objf
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
    r$sigma <- fit$theta[c("add.sd", "prop.sd", "prop.rtot")]
  }
  saveRDS(r, fname(rep))
  msg <- sprintf("A_R [POLISH] rep %d: %s (%.0f s)%s", rep, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f (start %.3f at Kss %.2f) Kss %.4f cov %s", r$objf, g$objf,
                                               st[["KSS"]], r$est[["lkss"]], r$cov) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

if (MODE == "all") {
  todo <- TRIALS[!file.exists(fname(TRIALS))]
  cat(sprintf("A_R polish: %d trials, %d to run on %d workers\nStarted: %s\n\n", length(TRIALS), length(todo),
              N_WORKERS, format(Sys.time())))
  if (length(todo)) {
    cl <- makeCluster(N_WORKERS)
    clusterCall(cl, setwd, getwd())
    clusterExport(cl, c("setup_code", "out_dir", "grid_dir", "GRID", "grid_file", "best_grid", "fname"))
    invisible(clusterEvalQ(cl, setup_code()))
    msgs <- parLapplyLB(cl, as.list(todo), run_job, chunk.size = 1)
    stopCluster(cl)
    cat(unlist(msgs), sep = "\n")
  }
  cat("\nFinished:", format(Sys.time()), "\n\n")
}

# ---- selection ----
stuck_from <- function(r, om0, sg0) all(abs(log(r$om[names(om0)] / om0)) < 0.01) &&
  all(abs(log(r$sigma[names(sg0)] / sg0)) < 0.01)
INI_OM <- c(eta.ka = 0.277644, eta.vc = 0.322493, eta.vp = 0.0238925, eta.cl = 0.0673251, eta.kint = 0.00619024,
            eta.kss = 0.291022, eta.ksyn = 0.049214, eta.r0 = 1.25444)    # = R/47
INI_SG <- c(add.sd = 0.72, prop.sd = 0.07, prop.rtot = 0.15)
old <- read.csv("results_summary/a_r_estimates.csv"); old <- old[old$selected, ]; old <- old[order(old$trial), ]
stopifnot(identical(old$trial, 1:20))
row_of <- function(r, src, file, stuck) data.frame(selected_from = src, objf = r$objf, Kss = r$est[["lkss"]],
  R0 = r$est[["lr0"]], kint = r$est[["lkint"]], ksyn = r$est[["lksyn"]], omega_Kss_CV = cv(r$om[["eta.kss"]]),
  prop_rtot = r$sigma[["prop.rtot"]], cov = r$cov, stuck = stuck, fit_file = file)
rows <- lapply(1:20, function(t) {
  of <- file.path(fit_dir, sprintf("A_R_rep%03d_%s.rds", t, old$start[t])); o <- readRDS(of)
  stopifnot(abs(o$est[["lkss"]] / old$Kss[t] - 1) < 1e-12)
  so <- stuck_from(o, INI_OM, INI_SG)
  base <- data.frame(trial = t, polished = t %in% TRIALS, old_start = old$start[t], old_objf = o$objf, old_Kss = o$est[["lkss"]])
  stopifnot(!so)   # R/47 selection is never a stuck fit
  if (!(t %in% TRIALS)) return(cbind(base, polish_start_objf = NA, polish_objf = NA, polish_Kss = NA, polish_error = "",
                                     polish_accepted = NA, polish_cov = "", row_of(o, old$start[t], of, so)))
  p <- readRDS(fname(t)); err <- !is.null(p$error)
  acc <- !err && p$objf <= p$start_objf + 0.01                    # (a) no error, (b) not worse than its start
  sel <- if (acc && p$objf < o$objf) row_of(p, "POLISH", fname(t), FALSE) else row_of(o, old$start[t], of, so)
  cbind(base, polish_start_objf = p$start_objf, polish_objf = if (err) NA else p$objf,
        polish_Kss = if (err) NA else p$est[["lkss"]], polish_error = if (err) p$error else "",
        polish_accepted = acc, polish_cov = if (err) "" else p$cov, sel)
})
tab <- do.call(rbind, rows)
write.csv(tab, "results_summary/a_r_estimates_polished.csv", row.names = FALSE)
fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
write.csv(data.frame(file = basename(fs), bytes = file.size(fs), md5 = unname(tools::md5sum(fs))),
          "results_summary/a_r_polish_fit_index.csv", row.names = FALSE)
x <- tab[tab$polished, ]
print(data.frame(trial = x$trial, old_start = x$old_start, old_OFV = round(x$old_objf, 3), old_Kss = round(x$old_Kss, 4),
                 start_OFV = round(x$polish_start_objf, 3), polish_OFV = round(x$polish_objf, 3), polish_Kss = round(x$polish_Kss, 4),
                 dOFV_vs_old = round(x$polish_objf - x$old_objf, 3), accepted = x$polish_accepted, cov = x$polish_cov,
                 selected = x$selected_from), row.names = FALSE)
for (i in which(!x$polish_accepted)) cat(sprintf("NOT ACCEPTED: trial %d: %s\n", x$trial[i], if (nzchar(x$polish_error[i]))
  paste("error:", x$polish_error[i]) else sprintf("polish OFV %.3f > start (grid) OFV %.3f + 0.01", x$polish_objf[i], x$polish_start_objf[i])))
cat(sprintf("Selected from polish: %d of %d polished trials. Wrote results_summary/a_r_estimates_polished.csv and a_r_polish_fit_index.csv\n",
            sum(x$selected_from == "POLISH"), nrow(x)))
