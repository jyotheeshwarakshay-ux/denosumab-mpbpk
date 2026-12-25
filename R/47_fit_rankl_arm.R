# ===========================================================================
# PAPER 2 - STEP 7b: fit arm A_R (design A PK + total RANKL) with FOCEi,
# two starts per trial, best OFV. Read this block first.
#
#   Data: rebuilt IN MEMORY with R/46's make_ar() (never read from the CSVs;
#   PK rows bit-identical to A_M1). DVID column dropped: endpoints are
#   matched by CMT ("ctot", "rtot"), as in the rxode2 syntax doc.
#   Model: f_model copied from R/22 (same parameters, etas, ini = truth,
#   Q fixed) + second endpoint rtot ~ prop(prop.rtot), prop.rtot start 0.15
#   (= the simulated 15% CV). CHECK: ini equals R/22's ui; typical ctot and
#   rtot equal R/20 deSolve.
#   Estimation, identical to the A_M1 fits: FOCEi,
#   foceiControl(print = 0) (covariance on, default).
#   STARTS (as R/29 / R/32): seed 900000 + rep; structural x exp(U(-0.4,
#   0.4)), Kss x exp(U(-0.7, 0.7)) = "R29"; "LOW" = same draws but Kss =
#   0.5 x truth = 0.78. Omega/sigma starts = ini (truth; prop.rtot 0.15).
#   Selection: STUCK = every omega and sigma within |log(final/start)| <
#   0.01 of its start (ini). Lower OFV, unless that fit is STUCK, then the
#   other start. (Replaces R/33's Kss-only test; old flag kept as
#   stuck_kss_old.)
#   Output: results/step6f_rankl_arm/A_R_rep<NNN>_<R29|LOW>.rds +
#   progress.log; reruns skip finished fits.
#   MODES: trial1 = trial 1, both starts (timing); all = trials 1-20 x 2
#   starts; summary = selection, results_summary/a_r_estimates.csv and
#   results_summary/a_r_fit_index.csv (MD5 of the fit files).
#   a_r_estimates.csv: excluded = stuck start dropped (other start used).
#   End-of-run CHECK (all mode): FAIL if any fit missing or errored, or a
#   trial has both starts stuck; else PASS.
#   USAGE (project root; source() reads the whole file first):
#     Rscript -e 'source("R/47_fit_rankl_arm.R")' trial1 2
#     Rscript -e 'source("R/47_fit_rankl_arm.R")' all 2
#     Rscript -e 'source("R/47_fit_rankl_arm.R")' summary
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "summary"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("trial1", "all", "summary"))
suppressMessages(library(parallel))
REPS <- if (MODE == "trial1") 1 else 1:20
out_dir <- "results/step6f_rankl_arm"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fname <- function(rep, st) file.path(out_dir, sprintf("A_R_rep%03d_%s.rds", rep, st))
cv <- function(w) 100 * sqrt(exp(w) - 1)

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")   # R/20 + R/22 setup incl. CHECK 0, sim_obs (as R/29)
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
  s46 <- readLines("R/46_simulate_rankl_arm.R")   # rtot_fun, sim_rtot, am1_data, make_ar (no file writing)
  e <- new.env(); eval(parse(text = s46[grep("^REPS <- 1:20; RTOT_CV", s46)]), envir = e)
  assign("RTOT_CV", e$RTOT_CV, envir = globalenv())   # only RTOT_CV (keeps this script's REPS, out_dir)
  eval(parse(text = s46[grep("^rtot_fun <-", s46):(grep("^for \\(rep in REPS\\)", s46) - 1)]), envir = globalenv())

  # f_model from R/22 + Rtot endpoint
  f_model_r <- function() {
    ini({
      lka   <- -4.853632   # log(0.0078)
      lvc   <- 0.457425    # log(1.58)
      lvp   <- 1.801710    # log(6.06)
      lcl   <- -5.115996   # log(0.006)
      lq    <- fixed(-1.609438)  # log(0.20), fixed as in Paper 1 v2
      lkint <- -3.816713   # log(0.022)
      lkss  <- 0.444686    # log(1.56)
      lksyn <- -4.605170   # log(0.01)
      lr0   <- 2.723267    # log(15.23)
      eta.ka   ~ 0.277644
      eta.vc   ~ 0.322493
      eta.vp   ~ 0.0238925
      eta.cl   ~ 0.0673251
      eta.kint ~ 0.00619024
      eta.kss  ~ 0.291022
      eta.ksyn ~ 0.049214
      eta.r0   ~ 1.25444
      add.sd  <- 0.72
      prop.sd <- 0.07
      prop.rtot <- 0.15     # NEW: Rtot proportional error (simulated 15% CV)
    })
    model({
      ka   <- exp(lka + eta.ka)
      vc   <- exp(lvc + eta.vc)
      vp   <- exp(lvp + eta.vp)
      cl   <- exp(lcl + eta.cl)
      q    <- exp(lq)
      kint <- exp(lkint + eta.kint)
      kss  <- exp(lkss + eta.kss)
      ksyn <- exp(lksyn + eta.ksyn)
      r0   <- exp(lr0 + eta.r0)
      kdeg <- ksyn / r0
      b    <- ctot - rtot - kss
      disc <- b * b + 4 * kss * ctot
      if (disc < 0) disc <- 0
      cfree <- 0.5 * (b + sqrt(disc))
      rc   <- ctot - cfree
      rtot(0) <- r0
      d/dt(depot) <- -ka * depot
      d/dt(ctot)  <- ka * depot / vc - (cl + q) * cfree / vc - kint * rc + q * cp / vp
      d/dt(cp)    <- q / vc * cfree - q / vp * cp
      d/dt(rtot)  <- ksyn - kdeg * rtot - (kint - kdeg) * rc
      ctot ~ add(add.sd) + prop(prop.sd)
      rtot ~ prop(prop.rtot)  # NEW: second endpoint (CMT "rtot")
    })
  }
  ui_r <- nlmixr2(f_model_r)
  stopifnot(identical(ui_r$theta[names(ui$theta)], ui$theta), identical(ui_r$omega, ui$omega),
            ui_r$theta[["prop.rtot"]] == 0.15)
  tt <- c(300, 2160, 4683, 9066, 10926)
  s1 <- rxSolve(ui_r, et(amt = dose_nmol, time = dose_times, cmt = "depot") |> et(tt, cmt = "ctot"), omega = NA, sigma = NA,
                returnType = "data.frame"); s1 <- s1[s1$time %in% tt, ]
  stopifnot(max(abs(s1$ctot - c(38.3063, 8.5498, 40.1514, 40.2174, 9.0170))) < 1e-3,
            max(abs(s1$rtot / rtot_fun(tt, bpop) - 1)) < 1e-4)
  assign("ui_r", ui_r, envir = globalenv())
  invisible(TRUE)
}

run_job <- function(job) {
  rep <- job$rep; sm <- job$start
  d <- make_ar(rep)$d; d$DVID <- NULL
  set.seed(900000 + rep)
  u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)     # same draws as R/29
  if (sm == "LOW") uk <- log(0.5)                         # same as R/31/R/32
  st <- c(KA = bpop[["KA"]] * exp(u[1]), VC = bpop[["VC"]] * exp(u[2]), VP = bpop[["VP"]] * exp(u[3]),
          CL = bpop[["CL"]] * exp(u[4]), KINT = bpop[["KINT"]] * exp(u[5]), KSS = bpop[["KSS"]] * exp(uk),
          KSYN = bpop[["KSYN"]] * exp(u[6]), R0 = bpop[["R0"]] * exp(u[7]))
  m0 <- ui_r |> ini(lka = log(st[["KA"]]), lvc = log(st[["VC"]]), lvp = log(st[["VP"]]), lcl = log(st[["CL"]]),
                    lkint = log(st[["KINT"]]), lkss = log(st[["KSS"]]), lksyn = log(st[["KSYN"]]), lr0 = log(st[["R0"]]))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0)))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "A_R", start_mode = sm, time_s = tm, n_obs_pk = sum(d$CMT == "ctot"),
            n_obs_rtot = sum(d$CMT == "rtot"), truth = truth, start = st, om_true = om_true,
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
  saveRDS(r, job$file)
  msg <- sprintf("A_R [%s] rep %d: %s (%.0f s)%s", sm, rep, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f Kss %.3f (start %.3f) cov %s", r$objf, r$est[["lkss"]],
                                               st[["KSS"]], r$cov) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

INI_OM <- c(eta.ka = 0.277644, eta.vc = 0.322493, eta.vp = 0.0238925, eta.cl = 0.0673251, eta.kint = 0.00619024,
            eta.kss = 0.291022, eta.ksyn = 0.049214, eta.r0 = 1.25444)    # ini of f_model_r (= R/22)
INI_SG <- c(add.sd = 0.72, prop.sd = 0.07, prop.rtot = 0.15)
stuck <- function(r) all(abs(log(r$om[names(INI_OM)] / INI_OM)) < 0.01) &&      # every omega and sigma at start
  all(abs(log(r$sigma[names(INI_SG)] / INI_SG)) < 0.01)
stuck_kss_old <- function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01   # R/33 rule (old)
summarise <- function(reps) {
  rows <- list()
  for (rep in reps) {
    f <- lapply(c(R29 = "R29", LOW = "LOW"), function(s) if (file.exists(fname(rep, s))) readRDS(fname(rep, s)))
    ok <- vapply(f, function(x) !is.null(x) && is.null(x$error), TRUE)
    if (!all(ok)) next
    a <- f$R29; b <- f$LOW; sa <- stuck(a); sb <- stuck(b)
    lo <- if (b$objf < a$objf) "LOW" else "R29"
    pick <- if (sa && sb) NA else if ((lo == "LOW" && sb) || (lo == "R29" && sa)) setdiff(c("R29", "LOW"), lo) else lo
    for (s in c("R29", "LOW")) { x <- f[[s]]
      rows[[length(rows) + 1]] <- data.frame(trial = rep, start = s, objf = x$objf, Kss = x$est[["lkss"]],
        R0 = x$est[["lr0"]], kint = x$est[["lkint"]], ksyn = x$est[["lksyn"]], omega_Kss_CV = cv(x$om[["eta.kss"]]),
        prop_rtot = x$sigma[["prop.rtot"]], cov = x$cov, stuck = stuck(x), stuck_kss_old = stuck_kss_old(x), time_s = x$time_s, kss_start = x$start[["KSS"]],
        selected = !is.na(pick) && s == pick, excluded = stuck(x) && !(sa && sb)) }   # stuck start dropped
  }
  do.call(rbind, rows)
}

if (MODE != "summary") {
  jobs <- expand.grid(start = c("R29", "LOW"), rep = REPS, stringsAsFactors = FALSE)
  jobs$file <- fname(jobs$rep, jobs$start)
  todo <- jobs[!file.exists(jobs$file), ]
  cat(sprintf("A_R fits (%s): %d fits, %d done, %d to run on %d workers\nStarted: %s\n\n", MODE, nrow(jobs),
              nrow(jobs) - nrow(todo), nrow(todo), N_WORKERS, format(Sys.time())))
  if (nrow(todo)) {
    cl <- makeCluster(N_WORKERS)
    clusterCall(cl, setwd, getwd())
    clusterExport(cl, c("setup_code", "out_dir"))
    invisible(clusterEvalQ(cl, setup_code()))   # each worker: setup + model checks
    msgs <- parLapplyLB(cl, split(todo, seq_len(nrow(todo))), run_job, chunk.size = 1)
    stopCluster(cl)
    cat(unlist(msgs), sep = "\n")
  }
  cat("\nFinished:", format(Sys.time()), "\n\n")
}

tab <- summarise(REPS)
if (!is.null(tab)) {
  print(format(tab, digits = 5), row.names = FALSE)
  if (MODE != "trial1") {
    write.csv(tab, "results_summary/a_r_estimates.csv", row.names = FALSE)
    fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
    write.csv(data.frame(file = basename(fs), bytes = file.size(fs), md5 = unname(tools::md5sum(fs))),
              "results_summary/a_r_fit_index.csv", row.names = FALSE)
    cat("Wrote results_summary/a_r_estimates.csv and a_r_fit_index.csv\n")
  }
}

if (MODE == "all") {   # end-of-run check (R/33 rule)
  fl <- fname(rep(REPS, each = 2), c("R29", "LOW"))
  n_miss <- sum(!file.exists(fl))
  n_err <- sum(vapply(fl[file.exists(fl)], function(f) !is.null(readRDS(f)$error), TRUE))
  both <- if (is.null(tab)) integer(0) else unique(tab$trial[tab$stuck & !tab$excluded])
  pass <- n_miss == 0 && n_err == 0 && !length(both)
  cat(sprintf("\nCHECK: %d/%d fits present, %d errored; stuck starts (omega+sigma rule) excluded %d; trials with both starts stuck: %s; old Kss-rule stuck starts %d\nCHECK %s\n",
              length(fl) - n_miss, length(fl), n_err, if (is.null(tab)) 0 else sum(tab$excluded),
              if (length(both)) paste(both, collapse = ", ") else "none",
              if (is.null(tab)) 0 else sum(tab$stuck_kss_old), if (pass) "PASS" else "FAIL"))
}
