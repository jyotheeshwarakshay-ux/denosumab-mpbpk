# ===========================================================================
# PAPER 2 - STEP 6b control: design D with NOTHING lost to BLQ ("ORACLE").
# Read this block first.
#
#   R/33 (20 replicates, best of two starts): Kss median bias A_M1 +42%,
#   D_M5 +123%, D_M1 +191%. Design A has ~0.2% BLQ, so its +42% is NOT a
#   BLQ effect (FOCEi on a flat Kss ridge). To split design D's bias into
#   "estimator/design" vs "BLQ handling", fit design D with every simulated
#   concentration kept, including those below the LLOQ (impossible in a real
#   trial; the reference that BLQ methods try to approach).
#     D_OR : design D, all simulated DV kept, no CENS column.
#   READING (vs R/33):
#     D_OR bias ~ A_M1 (~+40%) or smaller -> D's extra bias (+80 to +150
#        points) comes from BLQ handling (M1/M5), not from the design.
#     D_OR bias ~ D_M1 -> the design itself, not BLQ, drives the bias.
#
#   Same simulated trials, model, estimator (FOCEi) and starts as R/29/R/32:
#   each replicate is fitted twice - the R/29 random start and the R/32 low
#   start (Kss 0.78) - and saved as D_OR_repNNN.rds in results/step6b_v2 and
#   results/step6b_v2_lowstart respectively, so R/33 picks it up as a 4th job
#   (best of two starts) without changes.
#   USAGE (project root): Rscript R/34_design_d_oracle.R [N_REP] [N_WORKERS]
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
N_REP     <- if (length(args) >= 1) as.integer(args[1]) else 20
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2

suppressMessages(library(parallel))
out_dir <- "results/step6b_d_oracle"     # progress.log of this run only
dirs <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
for (d in c(dirs, out_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

jobs <- do.call(rbind, lapply(seq_len(N_REP), function(r)
  data.frame(rep = r, job = "D_OR", start_mode = c("R29", "LOW"))))
jobs$file <- file.path(dirs[jobs$start_mode], sprintf("%s_rep%03d.rds", jobs$job, jobs$rep))
todo <- jobs[!file.exists(jobs$file), ]
cat(sprintf("Step 6b D_OR control: %d replicates x 2 starts = %d fits; %d already done; %d to run on %d workers\n",
            N_REP, nrow(jobs), nrow(jobs) - nrow(todo), nrow(todo), N_WORKERS))
cat("Started:", format(Sys.time()), "\n\n")
if (nrow(todo) == 0) quit(save = "no")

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
  if (meth == "OR") {   # ORACLE: every simulated value kept, even below LLOQ
    orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot", DV = obs$DV)
  } else if (meth == "M5") {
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
  if (todo$start_mode[i] == "LOW") uk <- log(0.5)        # same as R/31/R/32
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
  msg <- sprintf("%s [%s] rep %d: %s (%.0f s)%s", job, todo$start_mode[i], rep, if (is.null(r$error)) "done" else "FAILED",
          tm, if (is.null(r$error)) sprintf(" Kss %.3f (start %.3f) cov %s", r$est[["lkss"]], st[["KSS"]], r$cov) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

cl <- makeCluster(N_WORKERS)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("setup_code", "todo", "out_dir", "dirs"))
invisible(clusterEvalQ(cl, setup_code()))   # each worker: R/23 setup incl. CHECK 0 and data checks
msgs <- parLapplyLB(cl, seq_len(nrow(todo)), run_job, chunk.size = 1)
stopCluster(cl)

cat(unlist(msgs), sep = "\n")
cat("\nFinished:", format(Sys.time()), "- summarise with: Rscript R/33_sse_best_of_two.R\n")
