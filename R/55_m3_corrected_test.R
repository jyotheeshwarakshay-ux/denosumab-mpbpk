# ===========================================================================
# PAPER 2 - STEP 8a: M3 censoring check + ONE-trial M3 refit (design D,
# trial 1, both starts). Diagnostic, not a result. Read this block first.
#
#   Part 1 (no fit): prints how CENS / LIMIT / DV are set for BLQ records in
#   every nlmixr2 M3 data builder (R/23, R/25, R/27, R/28, R/29, R/32, R/34).
#   A LIMIT column equal to DV = LLOQ would be a zero-width interval.
#   Part 2 (fit): D_M3, trial 1, pure Beal M3: BLQ rows DV = LLOQ, CENS = 1;
#   other rows CENS = 0; NO LIMIT column (left-censored, lower bound -Inf).
#   Starts: R29 (seed 900000 + rep) and LOW (same draws, Kss 0.5 x truth).
#   FOCEi, foceiControl(print = 0), as R/29. Setup (model, CHECK 0, data
#   simulation) from R/23.
#   Stuck = every omega and sigma |log(final/start)| < 0.01 (R/47 rule);
#   |log(final/start)| for Kss and R0 also printed (known M3 failure).
#   Compared with D_OR trial 1 (R/29 + R/32 fits; R/40-41 profile maximum).
#   Output: results/step8a_m3_test/D_M3_rep001_<start>.rds,
#           results_summary/m3_corrected_test.txt
#   USAGE (project root): Rscript R/55_m3_corrected_test.R
# ===========================================================================

suppressMessages(library(parallel))
out_dir <- "results/step8a_m3_test"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
REP <- 1; L <- character()
say <- function(...) { x <- sprintf(...); cat(x, "\n"); L <<- c(L, x) }

# Part 1: censoring code in the M3 builders
say("Part 1: BLQ record coding in nlmixr2 M3 data builders")
for (f in c("R/23_blq_diagnostic.R", "R/25_sse_focei.R", "R/27_start_value_test.R", "R/28_blq_method_test.R",
            "R/29_sse_focei_v2.R", "R/32_lowstart_all.R", "R/34_design_d_oracle.R")) {
  s <- readLines(f); h <- grep("CENS = |CENS <-|LIMIT", s)
  say("  %s: %s", f, if (length(h)) "" else "no CENS/LIMIT code")
  for (i in h) say("    %4d: %s", i, trimws(s[i]))
}
# column assignment only (LIMIT = / $LIMIT / "LIMIT"); this script excluded
other_r <- setdiff(list.files("R", "[.]R$", full.names = TRUE), "R/55_m3_corrected_test.R")
say("  LIMIT column set anywhere in R/ (excl. R/55): %s", if (any(grepl('\\bLIMIT *=|\\$LIMIT|"LIMIT"', unlist(lapply(other_r, readLines)))))
  "YES" else "NO")

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}
make_m3 <- function(rep) {
  obs <- sim_obs(designs[["D"]], rep)
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA, CENS = 0)
  orows <- data.frame(ID = obs$ID, TIME = obs$TIME, EVID = 0, AMT = 0, CMT = "ctot",
                      DV = ifelse(obs$BLQ, LLOQ, obs$DV), CENS = as.integer(obs$BLQ))
  d <- rbind(dr, orows); d <- d[order(d$ID, d$TIME, -d$EVID), ]
  stopifnot(!"LIMIT" %in% names(d), all(d$DV[d$CENS == 1] == LLOQ), all(d$DV[d$EVID == 0 & d$CENS == 0] >= LLOQ))
  list(d = d, obs = obs)
}
run_start <- function(mode) {
  f <- file.path(out_dir, sprintf("D_M3_rep%03d_%s.rds", REP, mode)); if (file.exists(f)) return(readRDS(f))
  m <- make_m3(REP); d <- m$d
  set.seed(900000 + REP); u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)
  if (mode == "LOW") uk <- log(0.5)
  st <- c(KA = bpop[["KA"]] * exp(u[1]), VC = bpop[["VC"]] * exp(u[2]), VP = bpop[["VP"]] * exp(u[3]),
          CL = bpop[["CL"]] * exp(u[4]), KINT = bpop[["KINT"]] * exp(u[5]), KSS = bpop[["KSS"]] * exp(uk),
          KSYN = bpop[["KSYN"]] * exp(u[6]), R0 = bpop[["R0"]] * exp(u[7]))
  m0 <- ui |> ini(lka = log(st[["KA"]]), lvc = log(st[["VC"]]), lvp = log(st[["VP"]]), lcl = log(st[["CL"]]),
                  lkint = log(st[["KINT"]]), lkss = log(st[["KSS"]]), lksyn = log(st[["KSYN"]]), lr0 = log(st[["R0"]]))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0)))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = REP, job = "D_M3", start_mode = mode, time_s = tm, n_obs = sum(d$EVID == 0), n_cens = sum(d$CENS),
            start = st, om_start = diag(ui$omega), sigma_start = ui$theta[c("add.sd", "prop.sd")], om_true = om_true,
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")), rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) r$error <- conditionMessage(fit) else {
    r$est <- exp(fixef(fit)[pn]); r$se_log <- fit$parFixedDf[pn, "SE"]
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$sigma <- fit$theta[c("add.sd", "prop.sd")]; r$cov <- fit$covMethod; r$objf <- fit$objf
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
  }
  saveRDS(r, f); r
}

# Part 2: one-trial refit
cl <- makeCluster(2); clusterCall(cl, setwd, getwd())
clusterExport(cl, c("setup_code", "make_m3", "run_start", "out_dir", "REP")); invisible(clusterEvalQ(cl, setup_code()))
res <- parLapply(cl, c("R29", "LOW"), run_start); names(res) <- c("R29", "LOW"); stopCluster(cl)
setup_code(); m <- make_m3(REP)
say(""); say("Part 2: D_M3 trial %d, pure M3 (DV = LLOQ = %g, CENS = 1, no LIMIT): %d obs, %d censored (%.1f%%)",
             REP, LLOQ, sum(m$d$EVID == 0), sum(m$d$CENS), 100 * mean(m$obs$BLQ))
or <- list(R29 = readRDS(sprintf("results/step6b_v2/D_OR_rep%03d.rds", REP)),
           LOW = readRDS(sprintf("results/step6b_v2_lowstart/D_OR_rep%03d.rds", REP)))
pi <- read.csv("results_summary/kss_profile_d_or_interp.csv"); pi <- pi[pi$trial == REP, ]
for (s in c("R29", "LOW")) {
  r <- res[[s]]
  if (!is.null(r$error)) { say("  %s: FAILED (%.0f s): %s", s, r$time_s, r$error); next }
  dom <- abs(log(r$om / r$om_start[names(r$om)])); dsg <- abs(log(r$sigma / r$sigma_start))
  stuck <- all(dom < 0.01) && all(dsg < 0.01)
  say("  %s start: time %.0f s (%.2f h); OFV %.3f; Kss %.4f (start %.4f, |log| %.4f, SE(log) %s); R0 %.4f (start %.4f, |log| %.4f); cov %s",
      s, r$time_s, r$time_s / 3600, r$objf, r$est[["lkss"]], r$start[["KSS"]], abs(log(r$est[["lkss"]] / r$start[["KSS"]])),
      format(signif(r$se_log[which(pn == "lkss")], 3)), r$est[["lr0"]], r$start[["R0"]], abs(log(r$est[["lr0"]] / r$start[["R0"]])), r$cov)
  say("    stuck (omega+sigma rule): %s; max |log(final/start)| omega %.4f, sigma %.4f", stuck, max(dom), max(dsg))
  say("    D_OR trial %d, %s start: OFV %.3f; Kss %.4f; R0 %.4f", REP, s, or[[s]]$objf, or[[s]]$est[["lkss"]], or[[s]]$est[["lr0"]])
}
say("  D_OR trial %d profile maximum (R/41): Kss %.4f; truth 1.56", REP, pi$kss_used)
say("  Note: M3 and D_OR OFVs are different likelihoods (censored vs all values) and are not comparable.")
writeLines(L, "results_summary/m3_corrected_test.txt")
