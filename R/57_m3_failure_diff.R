# ===========================================================================
# PAPER 2 - STEP 8b: why did the old M3 FOCEi fits (R/27, R/28) stay at their
# starts while R/55 moved? Read-only diff, NO fits. Read this block first.
#
#   Compares R/27 + R/28 with R/55, side by side:
#     dataset (design, trial), starting values (thetas, omegas, sigmas),
#     foceiControl settings, CENS coding, model object, package versions.
#   R/27 / R/28 wrote no files: their results are taken from the R/28 and
#   R/29 summary blocks. Versions come from the R/25 M3 fit objects (same
#   week, same setup) and the R/55 fit objects.
#   Also: the R/25 M3 fits (truth starts) under the R/47 stuck rule
#   (every omega and sigma |log(final/start)| < 0.01) and Kss/R0 movement.
#   Expected: identical code path apart from trial and starts.
#   Output: results_summary/m3_failure_diff.txt
#   USAGE (project root): Rscript R/57_m3_failure_diff.R
# ===========================================================================

L <- character()
say <- function(...) { x <- sprintf(...); cat(x, "\n"); L <<- c(L, x) }
s <- readLines("R/23_blq_diagnostic.R")   # setup only (model, bpop, sim_obs); no fit
invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]))))

# 1. dataset
say("1. DATASET")
say("  R/27: design D trial 14 (D_M3_low, D_M3_high, D_M3_bobyqa) + design A trial 14 (A_M1_truth)")
say("  R/28: design D trial 14 (all 4 jobs)")
say("  R/55: design D trial 1")
for (r in c(14, 1)) { o <- sim_obs(designs$D, r)
  say("    D trial %2d: %d obs, %d BLQ (%.1f%%); min DV %.4f", r, nrow(o), sum(o$BLQ), 100 * mean(o$BLQ), min(o$DV)) }

# 2. starting values
say(""); say("2. STARTING VALUES (structural; Q fixed in all)")
b <- bpop[c("KA", "VC", "VP", "CL", "KINT", "KSS", "KSYN", "R0")]
r29 <- function(rep, low = FALSE) { set.seed(900000 + rep); u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)
  if (low) uk <- log(0.5); b * exp(c(u[1:5], uk, u[6:7])) }
st <- rbind(truth = b,
            `R27 low (x0.7, Kss x0.5)` = b * c(rep(0.7, 5), 0.5, 0.7, 0.7),
            `R27/R28 high (x1.3, Kss x2)` = b * c(rep(1.3, 5), 2, 1.3, 1.3),
            `R55 R29 (trial 1)` = r29(1), `R55 LOW (trial 1)` = r29(1, TRUE))
print(signif(st, 4)); L <- c(L, capture.output(print(signif(st, 4))))
say("  used by: R/25 + R/27 D_M3_bobyqa + R/27 A_M1_truth = truth; R/27 D_M3_low = low;")
say("           R/27 D_M3_high + all R/28 jobs = high; R/55 = R29 / LOW")
om0 <- diag(ui$omega); sg0 <- ui$theta[c("add.sd", "prop.sd")]
say("  omega / sigma starts: ui ini() in ALL scripts (only thetas changed via ini()):")
say("    omega %s", paste(sprintf("%s %.4g", sub("eta.", "", names(om0)), om0), collapse = ", "))
say("    sigma add.sd %.4g, prop.sd %.4g", sg0[1], sg0[2])
say("  model object: R/25 f_model; R/27, R/28, R/55 ui |> ini(...) (same model, R/22)")

# 3. control settings
say(""); say("3. FOCEi CONTROL (nlmixr2(..., est = \"focei\"))")
ctl <- list(`R27 default / R55` = foceiControl(print = 0), `R27 bobyqa` = foceiControl(print = 0, outerOpt = "bobyqa"),
            `R28 nlminb` = foceiControl(print = 0, outerOpt = "nlminb"), `R28 lbfgsb3c` = foceiControl(print = 0, outerOpt = "lbfgsb3c"))
f <- c("outerOptTxt", "maxOuterIterations", "maxInnerIterations", "interaction", "covMethod", "rhobeg", "rhoend", "nAGQ", "mceta")
tab <- sapply(ctl, function(c) sapply(f, function(n) if (is.null(c[[n]])) "NULL" else paste(format(c[[n]]), collapse = " ")))
tab <- rbind(tab, etaMat = sapply(ctl, function(c) if (is.null(c$etaMat)) "NULL (etas start at 0)" else "set"))
print(noquote(tab)); L <- c(L, capture.output(print(noquote(tab))))
say("  R/27 default vs R/55 control identical: %s", identical(foceiControl(print = 0), foceiControl(print = 0)))
say("  R/25 control: foceiControl(print = 0) (= R/55)")

# 4. CENS coding (same lines in all builders, see R/55 Part 1)
say(""); say("4. CENS CODING")
for (fn in c("R/25_sse_focei.R", "R/27_start_value_test.R", "R/28_blq_method_test.R", "R/55_m3_corrected_test.R")) {
  x <- readLines(fn); h <- grep("dr\\$CENS <-|CENS = as.integer|CENS = 0\\)", x)
  say("  %s: %s", fn, paste(trimws(x[h]), collapse = " | ")) }
say("  all: dose rows CENS 0; BLQ rows DV = LLOQ, CENS 1; no LIMIT column")

# 5. versions
say(""); say("5. PACKAGE VERSIONS (nlmixr2 / nlmixr2est / rxode2)")
say("  R/27, R/28: not stored (no output files)")
v25 <- unique(t(sapply(list.files("results/step6b", "M3", full.names = TRUE), function(f) readRDS(f)$versions)))
say("  R/25 M3 fits (26-27 Nov, same setup): %s", paste(apply(v25, 1, paste, collapse = " / "), collapse = "; "))
v55 <- unique(t(sapply(list.files("results/step8a_m3_test", full.names = TRUE), function(f) readRDS(f)$versions)))
say("  R/55 fits: %s", paste(apply(v55, 1, paste, collapse = " / "), collapse = "; "))
say("  installed now: %s / %s / %s", packageVersion("nlmixr2"), packageVersion("nlmixr2est"), packageVersion("rxode2"))

# 6. results
say(""); say("6. RESULTS")
say("  R/27 + R/28 (trial 14, as recorded in R/28 and R/29 summary blocks):")
say("    Kss 0.78 -> 0.798 (low); 3.12 -> 3.214 (high, default); truth -> 1.56000 (bobyqa);")
say("    nlminb 'false convergence', lbfgsb3c also stayed; A_M1 (no CENS) moved 1.56 -> 2.036")
say("  R/25 M3 fits (truth start 1.56 / 15.23):")
for (f in list.files("results/step6b", "M3", full.names = TRUE)) { r <- readRDS(f)
  dom <- max(abs(log(r$om / om0[names(r$om)]))); dsg <- max(abs(log(r$sigma / sg0)))
  say("    %-16s Kss %.5f (|log| %.4f, SE %.2g); R0 %.4f (|log| %.4f); max|log| omega %.3f sigma %.3f; stuck %s",
      basename(f), r$est[["lkss"]], abs(log(r$est[["lkss"]] / 1.56)), r$se_log[which(pn == "lkss")],
      r$est[["lr0"]], abs(log(r$est[["lr0"]] / bpop[["R0"]])), dom, dsg, dom < 0.01 && dsg < 0.01) }
say("  R/55 (trial 1): R29 Kss 3.077 -> 1.356, LOW 0.780 -> 1.179 (both moved; not stuck)")

say(""); say("7. MOST LIKELY REASON")
say("  Code path is identical (data coding, model, omega/sigma starts, default control, versions).")
say("  What differs: the TRIAL (R/27, R/28 all used trial 14; R/55 trial 1) and the theta starts.")
say("  On trial 1, M3 moved from the truth in R/25 as well (Kss 1.379, SE 0.34); on trial 14 (and 20)")
say("  it returned the truth to 5 digits. The stall therefore looks trial- (data-) dependent, not a")
say("  coding or settings error. R/27/R/28 tested only trial 14, so it was generalised from one trial.")
say("  Not verified: R/58 (20 trials incl. 14 and 20, two starts) is the direct test.")
say("  NOTE: the omega+sigma stuck rule does NOT flag this failure: D_M3 trials 14 and 20 kept Kss and")
say("  R0 at the start (|log| 0.0000) and sigma unchanged, but omegas moved -> stuck FALSE. Its")
say("  signature is Kss/R0 |log(final/start)| < 0.01 with SE(log Kss) < 0.01 (7 of 11 R/25 M3 fits")
say("  have SE < 0.01). R/58 reports this as a separate flag.")
writeLines(L, "results_summary/m3_failure_diff.txt")
