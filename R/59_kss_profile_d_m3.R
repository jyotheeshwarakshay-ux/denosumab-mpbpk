# ===========================================================================
# PAPER 2 - STEP 8d: Kss profile likelihood for D_M3 + interpolation +
# smoothness diagnostic. Read this block first.
#
#   Grid fits as R/42: FOCEi, R/23 setup incl. CHECK 0, Q fixed, only lkss
#   fixed, eta.kss kept, covMethod "" (no covariance step), single start
#   per grid point = every other parameter (thetas, omegas, sigmas) from the
#   trial's selected R/58 fit. Data as R/58 make_m3 (M3: BLQ DV = LLOQ,
#   CENS = 1, no LIMIT).
#   Grid: Kss fixed at 0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3,
#   8.0, 10.0 nM; trials 1-20.
#   Pre-specified rule (R/58): all 20 trials are profiled; for an
#   ESTIMATION FAILURE trial (both starts failed) the grid starts from the
#   lower-OFV start (Kss is fixed on the grid, so the stall does not matter).
#   report mode: grid CSV in R/42 format; interpolation, interval, class vs
#   truth with R/43's parab() and prof_ci() (code read from R/43, unchanged);
#   R/51 smoothness diagnostic with R/51's smooth() (read from R/51,
#   unchanged): shortfall, dips, largest jump, interpolation dry run.
#   Output: results/step8d_profile_d_m3/D_M3_rep<NNN>_kss<k>.rds +
#   progress.log; results_summary/kss_profile_d_m3_grid.csv,
#   kss_profile_d_m3_interp.csv, kss_profile_d_m3_fit_index.csv,
#   profile_diagnostic_d_m3.csv / .txt.
#   USAGE (project root; source() reads the whole file first):
#     Rscript -e 'source("R/59_kss_profile_d_m3.R")' all 2
#     Rscript -e 'source("R/59_kss_profile_d_m3.R")' report
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "report"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "report"))
suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0); REPS <- 1:20
TRUE_KSS <- 1.56; NEAR <- 0.10; CRIT <- 3.84
out_dir <- "results/step8d_profile_d_m3"; fit_dir <- "results/step8c_d_m3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fname <- function(rep, kss) file.path(out_dir, sprintf("D_M3_rep%03d_kss%.2f.rds", rep, kss))
rd_ok <- function(f) if (file.exists(f)) { x <- readRDS(f); if (is.null(x$error)) x }

est <- read.csv("results_summary/d_m3_estimates.csv")   # R/58 summary (pre-specified rule)
stopifnot(identical(sort(unique(est$trial)), REPS), "est_failure" %in% names(est))
start_of <- function(rep) {   # selected start; estimation failure -> lower-OFV start
  x <- est[est$trial == rep, ]; if (any(x$selected)) x$start[x$selected] else x$start[which.min(x$objf)] }
base <- data.frame(trial = REPS, start = vapply(REPS, start_of, ""),
                   est_failure = vapply(REPS, function(r) any(est$est_failure[est$trial == r]), TRUE))

setup_code <- function() {
  s <- readLines("R/23_blq_diagnostic.R")
  invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]),
                                envir = globalenv())))
}
s58 <- readLines("R/58_fit_d_m3.R")
eval(parse(text = s58[grep("^make_m3 <-", s58):(grep("^run_job <-", s58) - 1)]))   # R/58 make_m3, unchanged

run_job <- function(job) {   # as R/42 run_job
  rep <- job$rep; kfix <- job$kss
  d <- make_m3(rep); sm <- base$start[base$trial == rep]
  s <- readRDS(file.path(fit_dir, sprintf("D_M3_rep%03d_%s.rds", rep, sm)))
  th <- log(s$est[setdiff(names(s$est), "lkss")])
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("lkss = fix(%.15g)", log(kfix)),
           sprintf("%s ~ %.15g", names(s$om), s$om), sprintf("%s = %.15g", names(s$sigma), s$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0, covMethod = "")))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "D_M3", type = "grid", kss_fixed = kfix, kss_start = kfix, time_s = tm,
            start_from = sm, est_failure = base$est_failure[base$trial == rep], n_obs = sum(d$EVID == 0),
            start_theta = exp(th), start_om = s$om, start_sigma = s$sigma, objf_selected = s$objf,
            kss_selected = s$est[["lkss"]],
            versions = c(nlmixr2 = as.character(packageVersion("nlmixr2")),
                         nlmixr2est = as.character(packageVersion("nlmixr2est")), rxode2 = as.character(packageVersion("rxode2"))))
  if (inherits(fit, "error")) r$error <- conditionMessage(fit) else {
    r$est <- exp(fit$theta[pn]); r$objf <- fit$objf; r$cov <- if (is.null(fit$covMethod)) "" else fit$covMethod
    r$om <- diag(fit$omega)[paste0("eta.", tolower(names(om_true)))]
    r$sigma <- fit$theta[c("add.sd", "prop.sd")]
    r$msg <- tryCatch(paste(fit$message, collapse = " "), error = function(e) NA)
  }
  saveRDS(r, job$file)
  msg <- sprintf("D_M3 rep %d Kss fixed %.2f: %s (%.0f s)%s", rep, kfix, if (is.null(r$error)) "done" else "FAILED", tm,
                 if (is.null(r$error)) sprintf(" OFV %.3f (start fit %s %.3f at Kss %.3f)", r$objf, sm, s$objf,
                                               s$est[["lkss"]]) else paste(":", r$error))
  cat(format(Sys.time(), "%d %b %H:%M"), msg, "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  msg
}

report <- function() {
  # 1. grid CSV (R/42 format)
  rows <- lapply(REPS, function(r) {
    b <- base[base$trial == r, ]; x <- est[est$trial == r & est$start == b$start, ]
    o <- vapply(GRID, function(k) { y <- rd_ok(fname(r, k)); if (is.null(y)) NA_real_ else y$objf }, 0)
    data.frame(arm = "D_M3", trial = r, selected_start = b$start, est_failure = b$est_failure, kss_selected = x$Kss,
               ofv_selected = x$objf, n_grid_ok = sum(!is.na(o)), t(setNames(o, sprintf("OFV_kss%.2f", GRID))), check.names = FALSE)
  })
  tab <- do.call(rbind, rows)
  write.csv(tab, "results_summary/kss_profile_d_m3_grid.csv", row.names = FALSE)
  nz <- function(v, d = NA) if (is.null(v)) d else v
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  idx <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(
    file = basename(f), trial = x$rep, kss_fixed = x$kss_fixed, objf = nz(x$objf), msg = nz(x$msg, ""),
    time_s = x$time_s, error = nz(x$error, ""), bytes = file.size(f), md5 = unname(tools::md5sum(f))) }))
  if (!is.null(idx)) write.csv(idx, "results_summary/kss_profile_d_m3_fit_index.csv", row.names = FALSE)
  cat(sprintf("D_M3: %d of %d grid fits OK\n", sum(tab$n_grid_ok), length(GRID) * length(REPS)))
  if (any(tab$n_grid_ok < length(GRID))) { cat("Missing/failed grid fits: interpolation not run\n"); return(invisible(tab)) }

  # 2. interpolation (R/43 parab, prof_ci; same per-trial logic as R/43)
  s43 <- readLines("R/43_kss_profile_interp_arms.R")
  eval(parse(text = s43[grep("^parab <-", s43):(grep("^rows <- lapply", s43) - 1)]))
  ocol <- sprintf("OFV_kss%.2f", GRID)
  out <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    o <- unname(unlist(tab[i, ocol])); g <- GRID
    j <- which.min(o); edge <- j == 1 || j == length(g)
    if (edge) { k <- g[j]; ref <- o[j]; curv <- NA } else {
      v <- parab(log(g[(j - 1):(j + 1)]), o[(j - 1):(j + 1)]); k <- exp(v[1]); ref <- v[2]; curv <- v[3] }
    ci <- prof_ci(c(g, if (!edge) k), c(o, if (!edge) ref) - ref); r <- k / TRUE_KSS - 1
    data.frame(arm = "D_M3", trial = tab$trial[i], est_failure = tab$est_failure[i], kss_selected = tab$kss_selected[i],
               kss_grid_min = g[j], edge = edge, kss_interp = if (edge) NA else k, kss_used = k, ofv_ref = ref,
               curvature = curv, bias_pct = 100 * r, vs_truth = if (abs(r) <= NEAR) "near" else if (r > 0) "above" else "below",
               ci95_lo = ci[["lo"]], ci95_hi = ci[["hi"]], open_lo = is.na(ci[["lo"]]), open_hi = is.na(ci[["hi"]]),
               contains_1.56 = (is.na(ci[["lo"]]) || ci[["lo"]] <= TRUE_KSS) && (is.na(ci[["hi"]]) || ci[["hi"]] >= TRUE_KSS))
  }))
  write.csv(out, "results_summary/kss_profile_d_m3_interp.csv", row.names = FALSE)

  # 3. R/51 smoothness diagnostic (R/51 smooth(), unchanged)
  s51 <- readLines("R/51_profile_diagnostic.R")
  eval(parse(text = s51[grep("^smooth <-", s51):(grep("^rows <- list", s51) - 1)]))
  dg <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    o <- unname(unlist(tab[i, ocol])); j <- which.min(o); sm <- smooth(o); edge <- j == 1 || j == length(o)
    curv <- if (edge) NA else parab(log(GRID[(j - 1):(j + 1)]), o[(j - 1):(j + 1)])[3]
    data.frame(arm = "D_M3", trial = tab$trial[i], ofv_sel = tab$ofv_selected[i], kss_sel = tab$kss_selected[i],
               ofv_grid_min = min(o), shortfall = tab$ofv_selected[i] - min(o), kss_grid_min = GRID[j],
               n_dips = sm[["n_dips"]], max_dip = sm[["max_dip"]], max_jump = sm[["max_jump"]], edge = edge,
               interp = if (edge) "edge" else if (curv > 0) "opens up" else "opens down")
  }))
  write.csv(dg, "results_summary/profile_diagnostic_d_m3.csv", row.names = FALSE)
  m1 <- read.csv("results_summary/profile_diagnostic_r53.csv"); m1 <- m1[m1$arm == "A_M1", ]   # A_M1 reference (R/51)
  L <- c(sprintf("Profile diagnostic (R/51 method) for D_M3 (R/59), %s.", format(Sys.time(), "%d %b %Y %H:%M")),
         capture.output(print(format(dg[, -1], digits = 6), row.names = FALSE)))
  for (a in list(list("D_M3", dg), list("A_M1 (R/51 reference)", m1))) { x <- a[[2]]
    L <- c(L, sprintf("  %s: shortfall > %.2f: %d of 20; any dip > %.2f: %d of 20; any dip: %d of 20; median largest jump %.2f; interp opens up %d, down %d, edge %d",
      a[[1]], CRIT, sum(x$shortfall > CRIT), CRIT, sum(x$max_dip > CRIT), sum(x$n_dips > 0), median(x$max_jump),
      sum(x$interp == "opens up"), sum(x$interp == "opens down"), sum(x$interp == "edge"))) }
  L <- c(L, sprintf("  D_M3 interpolated: median Kss %.4f (bias %+.1f%%), edge %d, open intervals %d, contain 1.56: %d of 20",
                    median(out$kss_used), 100 * (median(out$kss_used) / TRUE_KSS - 1), sum(out$edge),
                    sum(out$open_lo | out$open_hi), sum(out$contains_1.56)))
  op <- options(width = 200); writeLines(L); writeLines(L, "results_summary/profile_diagnostic_d_m3.txt")
  cat("Wrote kss_profile_d_m3_grid.csv, _interp.csv, _fit_index.csv, profile_diagnostic_d_m3.csv/.txt\n")
  invisible(tab)
}

if (MODE == "report") { report(); quit(save = "no") }

gj <- expand.grid(kss = GRID, rep = REPS); gj$file <- fname(gj$rep, gj$kss)
todo <- gj[!file.exists(gj$file), ]
cat(sprintf("D_M3 Kss profile: %d fits, %d done, %d to run on %d workers\nStarted: %s\n\n", nrow(gj),
            nrow(gj) - nrow(todo), nrow(todo), N_WORKERS, format(Sys.time())))
if (nrow(todo)) {
  cl <- makeCluster(N_WORKERS)
  clusterCall(cl, setwd, getwd())
  clusterExport(cl, c("setup_code", "make_m3", "out_dir", "fit_dir", "base"))
  invisible(clusterEvalQ(cl, setup_code()))
  msgs <- parLapplyLB(cl, split(todo, seq_len(nrow(todo))), run_job, chunk.size = 1)
  stopCluster(cl)
  cat(unlist(msgs), sep = "\n")
}
cat("\nFinished:", format(Sys.time()), "\n\n")
report()
