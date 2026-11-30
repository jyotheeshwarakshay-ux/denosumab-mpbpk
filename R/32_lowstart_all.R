# ===========================================================================
# PAPER 2 - STEP 6b: LOW-START fits for ALL three jobs (A_M1, D_M1, D_M5),
# to pair with the R/29 (random-start) fits -> best-of-two starts per fit.
# Read this block first.
#
#   WHY (R/31, reps 1-8, A_M1 and D_M1): the low start (Kss 0.78) reached a
#   lower objf in 8 of 16 fits, Kss differed a lot between starts for small
#   objf differences (several local optima / flat ridge), and best-of-two
#   did NOT remove the upward bias (D_M1 median 4.18 vs truth 1.56).
#   One low-start fit (A_M1 rep 6) never moved (Kss = start, objf +475)
#   although its covariance step reported r,s.
#   -> FINAL RULE: every fit is run from two starts (R/29 random start and
#      this low start); the lower objf is kept (summary: R/33).
#
#   SAME code, data and starts as R/31, plus D_M5. Output goes to the same
#   folder as R/31 (results/step6b_v2_lowstart/), so R/31's 16 finished
#   fits are skipped automatically.
#   USAGE (project root): Rscript R/32_lowstart_all.R [N_REP] [N_WORKERS]
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
N_REP     <- if (length(args) >= 1) as.integer(args[1]) else 20
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2

suppressMessages(library(parallel))
out_dir <- "results/step6b_v2_lowstart"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

jobs <- do.call(rbind, lapply(seq_len(N_REP), function(r)
  data.frame(rep = r, job = c("A_M1", "D_M1", "D_M5"))))
jobs$file <- file.path(out_dir, sprintf("%s_rep%03d.rds", jobs$job, jobs$rep))
todo <- jobs[!file.exists(jobs$file), ]
cat(sprintf("Step 6b low-start (all jobs): %d replicates x 3 jobs = %d fits; %d already done; %d to run on %d workers\n",
            N_REP, nrow(jobs), nrow(jobs) - nrow(todo), nrow(todo), N_WORKERS))
cat("Started:", format(Sys.time()), "\n\n")

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}

run_job <- function(i) {
  rep <- todo$rep[i]; job <- todo$job[i]; dn <- substr(job, 1, 1); meth <- substr(job, 3, 4)
  obs <- sim_obs(designs[[dn]], rep)
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA)
  if (meth == "M5") {
    orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot",
                        DV = ifelse(obs$BLQ, LLOQ / 2, obs$DV))
  } else if (meth == "M1") {
    o <- obs[!obs$BLQ, ]
    orows <- data.frame(ID = o$ID, TIME = o$TIME, EVID = 0, AMT = 0, CMT = "ctot", DV = o$DV)
  } else {
    dr$CENS <- 0
    orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot",
                        DV = ifelse(obs$BLQ, LLOQ, obs$DV), CENS = as.integer(obs$BLQ))
  }
  d <- rbind(dr, orows); d <- d[order(d$ID, d$TIME, -d$EVID), ]
  set.seed(900000 + rep)
  u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)   # same draws as R/29
  uk <- log(0.5)                                         # ONLY change: Kss starts at 0.5x truth
  st <- c(KA = bpop[["KA"]] * exp(u[1]), VC = bpop[["VC"]] * exp(u[2]), VP = bpop[["VP"]] * exp(u[3]),
          CL = bpop[["CL"]] * exp(u[4]), KINT = bpop[["KINT"]] * exp(u[5]), KSS = bpop[["KSS"]] * exp(uk),
          KSYN = bpop[["KSYN"]] * exp(u[6]), R0 = bpop[["R0"]] * exp(u[7]))
  m0 <- ui |> ini(lka = log(st[["KA"]]), lvc = log(st[["VC"]]), lvp = log(st[["VP"]]), lcl = log(st[["CL"]]),
                  lkint = log(st[["KINT"]]), lkss = log(st[["KSS"]]), lksyn = log(st[["KSYN"]]), lr0 = log(st[["R0"]]))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0)))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = job, design = dn, method = meth, time_s = tm,
            n_obs = nrow(obs), n_blq = sum(obs$BLQ), truth = truth, start = st, om_true = om_true,
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")),
                         rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) {
    r$error <- conditionMessage(fit)
  } else {
    r$est <- exp(fixef(fit)[pn]); r$se_log <- fit$parFixedDf[pn, "SE"]
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$cov <- fit$covMethod; r$objf <- fit$objf
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
    r$sigma <- fit$theta[c("add.sd", "prop.sd")]
  }
  saveRDS(r, todo$file[i])
  msg <- sprintf("%s rep %d: %s (%.0f s)%s", job, rep, if (is.null(r$error)) "done" else "FAILED",
          tm, if (is.null(r$error)) sprintf(" Kss %.3f (start %.3f) cov %s", r$est[["lkss"]], st[["KSS"]], r$cov) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

if (nrow(todo) > 0) {
  cl <- makeCluster(N_WORKERS)
  clusterCall(cl, setwd, getwd())
  clusterExport(cl, c("setup_code", "todo", "out_dir"))
  invisible(clusterEvalQ(cl, setup_code()))   # each worker: R/23 setup incl. CHECK 0 and data checks
  msgs <- parLapplyLB(cl, seq_len(nrow(todo)), run_job, chunk.size = 1)
  stopCluster(cl)
  
  cat(unlist(msgs), sep = "\n")
  cat("\nFinished:", format(Sys.time()), "- comparison below\n")
}

# --- comparison with R/29 (same replicate, same data) ----------------------
cmp <- do.call(rbind, lapply(seq_len(N_REP), function(k) do.call(rbind, lapply(c("A_M1", "D_M1", "D_M5"), function(j) {
  f1 <- file.path("results/step6b_v2", sprintf("%s_rep%03d.rds", j, k)); f2 <- file.path(out_dir, sprintf("%s_rep%03d.rds", j, k))
  if (!file.exists(f1) || !file.exists(f2)) return(NULL)
  a <- readRDS(f1); b <- readRDS(f2)
  if (!is.null(a$error) || !is.null(b$error)) return(NULL)
  data.frame(job = j, rep = k, start_R29 = round(a$start[["KSS"]], 3), kss_R29 = round(a$est[["lkss"]], 3), objf_R29 = round(a$objf, 2),
             start_low = round(b$start[["KSS"]], 3), kss_low = round(b$est[["lkss"]], 3), objf_low = round(b$objf, 2),
             d_objf = round(b$objf - a$objf, 2), best = ifelse(b$objf < a$objf - 0.01, "LOW", "R29"))
}))))
cat("\n=== Same data, two starts (truth Kss 1.56); d_objf = low - R29 (negative = low start better) ===\n")
print(cmp, row.names = FALSE)
if (!is.null(cmp)) for (j in unique(cmp$job)) {
  x <- cmp[cmp$job == j, ]; best <- ifelse(x$best == "LOW", x$kss_low, x$kss_R29)
  cat(sprintf("%s: low start better in %d of %d | median Kss R29 %.2f, low %.2f, best-of-two %.2f\n",
              j, sum(x$best == "LOW"), nrow(x), median(x$kss_R29), median(x$kss_low), median(best)))
}

