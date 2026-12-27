# ===========================================================================
# PAPER 2 - STEP 8c: D_M3 (design D, Beal M3 censoring) FOCEi fits for
# trials 1-20, two starts each. Read this block first.
#
#   Data: as R/55 make_m3(): BLQ rows DV = LLOQ, CENS = 1; other rows CENS
#   0; no LIMIT column. Model ui (R/22), FOCEi, foceiControl(print = 0).
#   STARTS (as R/29 / R/32 / R/55): seed 900000 + rep; structural x
#   exp(U(-0.4, 0.4)), Kss x exp(U(-0.7, 0.7)) = "R29"; "LOW" = same draws,
#   Kss 0.78. Omega/sigma starts = ini (truth).
#   Trial 1 reused from R/55 (rds copied into out_dir, not refitted).
#   PRE-SPECIFIED RULE (user, before results; R/57 showed the omega+sigma
#   rule misses the Kss/R0 stall):
#     a start FAILS if STUCK (every omega and sigma |log(final/start)| <
#     0.01, R/47) OR STALLED (Kss and R0 both |log(final/start)| < 0.01).
#     Selection = lower OFV among non-failed starts. Both starts fail =
#     ESTIMATION FAILURE (reported; no stopping-point Kss for that trial).
#   The run in progress at the time of this edit (started 8870d3c) used the
#   old summary code: rerun "summary" afterwards (no refits).
#   Output: results/step8c_d_m3/D_M3_rep<NNN>_<R29|LOW>.rds + progress.log;
#   results_summary/d_m3_estimates.csv, d_m3_fit_index.csv.
#   End CHECK: FAIL if any fit missing or errored; else PASS. Estimation
#   failures are reported, not a CHECK failure (R/59 profiles all trials).
#   USAGE (project root; source() reads the whole file first):
#     Rscript -e 'source("R/58_fit_d_m3.R")' all 2
#     Rscript -e 'source("R/58_fit_d_m3.R")' summary
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "summary"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "summary"))
suppressMessages(library(parallel))
REPS <- 1:20
out_dir <- "results/step8c_d_m3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fname <- function(rep, st) file.path(out_dir, sprintf("D_M3_rep%03d_%s.rds", rep, st))
cv <- function(w) 100 * sqrt(exp(w) - 1)
for (s in c("R29", "LOW")) {   # reuse R/55 trial 1
  src <- sprintf("results/step8a_m3_test/D_M3_rep001_%s.rds", s)
  if (!file.exists(fname(1, s))) stopifnot(file.copy(src, fname(1, s)))
}

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")   # R/20 + R/22 setup incl. CHECK 0, sim_obs
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}
make_m3 <- function(rep) {   # = R/55
  obs <- sim_obs(designs[["D"]], rep)
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA, CENS = 0)
  orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot",
                      DV = ifelse(obs$BLQ, LLOQ, obs$DV), CENS = as.integer(obs$BLQ))
  d <- rbind(dr, orows); d <- d[order(d$ID, d$TIME, -d$EVID), ]
  stopifnot(!"LIMIT" %in% names(d), all(d$DV[d$CENS == 1] == LLOQ), all(d$DV[d$EVID == 0 & d$CENS == 0] >= LLOQ))
  d
}

run_job <- function(job) {   # = R/55 run_start, other trials
  rep <- job$rep; sm <- job$start
  d <- make_m3(rep)
  set.seed(900000 + rep); u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)
  if (sm == "LOW") uk <- log(0.5)
  st <- c(KA = bpop[["KA"]] * exp(u[1]), VC = bpop[["VC"]] * exp(u[2]), VP = bpop[["VP"]] * exp(u[3]),
          CL = bpop[["CL"]] * exp(u[4]), KINT = bpop[["KINT"]] * exp(u[5]), KSS = bpop[["KSS"]] * exp(uk),
          KSYN = bpop[["KSYN"]] * exp(u[6]), R0 = bpop[["R0"]] * exp(u[7]))
  m0 <- ui |> ini(lka = log(st[["KA"]]), lvc = log(st[["VC"]]), lvp = log(st[["VP"]]), lcl = log(st[["CL"]]),
                  lkint = log(st[["KINT"]]), lkss = log(st[["KSS"]]), lksyn = log(st[["KSYN"]]), lr0 = log(st[["R0"]]))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0)))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "D_M3", start_mode = sm, time_s = tm, n_obs = sum(d$EVID == 0), n_cens = sum(d$CENS),
            start = st, om_start = diag(ui$omega), sigma_start = ui$theta[c("add.sd", "prop.sd")], om_true = om_true,
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")), rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) r$error <- conditionMessage(fit) else {
    r$est <- exp(fixef(fit)[pn]); r$se_log <- fit$parFixedDf[pn, "SE"]
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$sigma <- fit$theta[c("add.sd", "prop.sd")]; r$cov <- if (is.null(fit$covMethod)) "" else fit$covMethod
    r$objf <- fit$objf; r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
  }
  saveRDS(r, job$file)
  msg <- sprintf("D_M3 [%s] rep %d: %s (%.0f s)%s", sm, rep, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f Kss %.3f (start %.3f) cov %s", r$objf, r$est[["lkss"]],
                                               st[["KSS"]], r$cov) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

INI_OM <- c(eta.ka = 0.277644, eta.vc = 0.322493, eta.vp = 0.0238925, eta.cl = 0.0673251, eta.kint = 0.00619024,
            eta.kss = 0.291022, eta.ksyn = 0.049214, eta.r0 = 1.25444)    # ini of R/22 f_model
INI_SG <- c(add.sd = 0.72, prop.sd = 0.07)
stuck <- function(r) all(abs(log(r$om[names(INI_OM)] / INI_OM)) < 0.01) &&
  all(abs(log(r$sigma[names(INI_SG)] / INI_SG)) < 0.01)
stall_kss_r0 <- function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01 &&
  abs(log(r$est[["lr0"]] / r$start[["R0"]])) < 0.01
failed <- function(r) stuck(r) || stall_kss_r0(r)   # pre-specified rule
summarise <- function(reps) {
  rows <- list()
  for (rep in reps) {
    f <- lapply(c(R29 = "R29", LOW = "LOW"), function(s) if (file.exists(fname(rep, s))) readRDS(fname(rep, s)))
    ok <- vapply(f, function(x) !is.null(x) && is.null(x$error), TRUE)
    if (!all(ok)) next
    fl <- vapply(f, failed, TRUE); ofv <- vapply(f, function(x) x$objf, 0)
    pick <- if (all(fl)) NA else names(which.min(ofv[!fl]))   # lower OFV among non-failed
    for (s in c("R29", "LOW")) { x <- f[[s]]
      rows[[length(rows) + 1]] <- data.frame(trial = rep, start = s, objf = x$objf, Kss = x$est[["lkss"]],
        se_log_kss = x$se_log[which(names(x$est) == "lkss")], R0 = x$est[["lr0"]], kint = x$est[["lkint"]],
        ksyn = x$est[["lksyn"]], omega_Kss_CV = cv(x$om[["eta.kss"]]), cov = x$cov, stuck = stuck(x),
        stall_kss_r0 = stall_kss_r0(x), failed = failed(x), time_s = x$time_s, kss_start = x$start[["KSS"]],
        selected = !is.na(pick) && s == pick, est_failure = all(fl)) }
  }
  do.call(rbind, rows)
}

if (MODE == "all") {
  jobs <- expand.grid(start = c("R29", "LOW"), rep = REPS, stringsAsFactors = FALSE)
  jobs$file <- fname(jobs$rep, jobs$start)
  todo <- jobs[!file.exists(jobs$file), ]
  cat(sprintf("D_M3 fits: %d fits, %d done, %d to run on %d workers\nStarted: %s\n\n", nrow(jobs),
              nrow(jobs) - nrow(todo), nrow(todo), N_WORKERS, format(Sys.time())))
  if (nrow(todo)) {
    cl <- makeCluster(N_WORKERS)
    clusterCall(cl, setwd, getwd())
    clusterExport(cl, c("setup_code", "make_m3", "out_dir"))
    invisible(clusterEvalQ(cl, setup_code()))
    msgs <- parLapplyLB(cl, split(todo, seq_len(nrow(todo))), run_job, chunk.size = 1)
    stopCluster(cl)
    cat(unlist(msgs), sep = "\n")
  }
  cat("\nFinished:", format(Sys.time()), "\n\n")
}

tab <- summarise(REPS)
if (!is.null(tab)) {
  print(format(tab, digits = 5), row.names = FALSE)
  write.csv(tab, "results_summary/d_m3_estimates.csv", row.names = FALSE)
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  write.csv(data.frame(file = basename(fs), bytes = file.size(fs), md5 = unname(tools::md5sum(fs))),
            "results_summary/d_m3_fit_index.csv", row.names = FALSE)
  cat("Wrote results_summary/d_m3_estimates.csv and d_m3_fit_index.csv\n")
}

# end-of-run check (R/47)
fl <- fname(rep(REPS, each = 2), c("R29", "LOW"))
n_miss <- sum(!file.exists(fl))
n_err <- sum(vapply(fl[file.exists(fl)], function(f) !is.null(readRDS(f)$error), TRUE))
ef <- if (is.null(tab)) integer(0) else unique(tab$trial[tab$est_failure])
pass <- n_miss == 0 && n_err == 0
cat(sprintf("\nCHECK: %d/%d fits present, %d errored\n", length(fl) - n_miss, length(fl), n_err))
if (!is.null(tab)) cat(sprintf("  failed starts %d (stuck %d, stalled %d); estimation failures (both starts failed): %d (%s)\n",
  sum(tab$failed), sum(tab$stuck), sum(tab$stall_kss_r0), length(ef), if (length(ef)) paste(ef, collapse = ", ") else "none"))
cat(sprintf("CHECK %s\n", if (pass) "PASS" else "FAIL"))
