# ===========================================================================
# PAPER 2 - STEP 7h: SWEEP Kss profile for arm A_R (all 20 trials), from the
# R/52 selected fits. Read this block first.
#
#   Start point per trial: the LOWEST-OFV fit among {R/52 selected fit
#   (a_r_estimates_polished.csv, fit_file), the 12 R/48 grid fits of that
#   trial}. Printed per trial; written to kss_profile_a_r_sweep_start.csv.
#   Grid: Kss fixed at 0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3,
#   8.0, 10.0 nM (as R/42/R/48). Walk OUTWARD from the grid point nearest
#   the start fit's Kss (log scale): that point starts from the start fit;
#   going up, each grid fit starts from the previous (lower-Kss) grid fit's
#   estimates; going down, from the previous (higher-Kss) one. If a fit
#   errors, the next starts from the last successful one. Start = every
#   theta except lkss (fixed), every omega and sigma (incl. prop.rtot).
#   Fit as R/48: model/data/setup from R/47 (setup_code), FOCEi,
#   foceiControl(print = 0, covMethod = "").
#   Grid OFV used = min(sweep, R/48) at each point (both kept in _detail).
#   Output: results/step7h_sweep_a_r/A_R_rep<NNN>_kss<K>.rds (+ progress.log;
#     reruns resume); results_summary/kss_profile_a_r_sweep_grid.csv (columns
#     as R/42), _sweep_detail.csv, _sweep_fit_index.csv (MD5). Then R/43's
#     code unchanged except file names (kss_profile_arms_ ->
#     kss_profile_a_r_sweep_): _sweep_interp.csv, _sweep_summary.txt.
#   USAGE (project root): Rscript -e 'source("R/53_sweep_profile_a_r.R")' all 2
#                         Rscript -e 'source("R/53_sweep_profile_a_r.R")' report
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
MODE      <- if (length(args) >= 1) args[1] else "report"
N_WORKERS <- if (length(args) >= 2) as.integer(args[2]) else 2
stopifnot(MODE %in% c("all", "report"))
suppressMessages(library(parallel))
GRID <- c(0.5, 0.78, 1.17, 1.56, 2.0, 2.5, 3.1, 4.0, 5.0, 6.3, 8.0, 10.0); REPS <- 1:20
out_dir <- "results/step7h_sweep_a_r"; r48_dir <- "results/step7c_profile_a_r"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sel <- read.csv("results_summary/a_r_estimates_polished.csv"); sel <- sel[order(sel$trial), ]
stopifnot(identical(sel$trial, REPS))
fname <- function(rep, k, dir = out_dir) file.path(dir, sprintf("A_R_rep%03d_kss%.2f.rds", rep, k))
i_start <- function(kss) which.min(abs(log(GRID / kss)))

s47 <- readLines("R/47_fit_rankl_arm.R")   # setup_code (model + data) from R/47, unchanged
eval(parse(text = s47[grep("^setup_code <-", s47):(grep("^run_job <-", s47) - 1)]))

fit_grid <- function(rep, d, kfix, s, from) {   # one grid fit, Kss fixed, started from fit s
  th <- log(s$est[setdiff(names(s$est), "lkss")])
  txt <- c(sprintf("%s = %.15g", names(th), th), sprintf("lkss = fix(%.15g)", log(kfix)),
           sprintf("%s ~ %.15g", names(s$om), s$om), sprintf("%s = %.15g", names(s$sigma), s$sigma))
  m0 <- eval(parse(text = sprintf("ini(ui_r, %s)", paste(txt, collapse = ", "))))
  tm <- system.time(fit <- tryCatch(
    suppressMessages(suppressWarnings(nlmixr2(m0, d, est = "focei", control = foceiControl(print = 0, covMethod = "")))),
    error = function(e) e))[["elapsed"]]
  r <- list(rep = rep, job = "A_R", type = "sweep", kss_fixed = kfix, time_s = tm, start_from = from,
            start_theta = exp(th), start_om = s$om, start_sigma = s$sigma, start_objf = s$objf, n_obs = sum(d$EVID == 0),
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
  saveRDS(r, fname(rep, kfix))
  cat(format(Sys.time(), "%d %b %H:%M"), sprintf("A_R rep %d Kss fixed %.2f (from %s): %s (%.0f s)%s", rep, kfix, from,
      if (is.null(r$error)) "done" else "FAILED", tm, if (is.null(r$error)) sprintf(" OFV %.3f", r$objf) else paste(":", r$error)),
      "\n", file = file.path(out_dir, "progress.log"), append = TRUE)
  r
}

pick_start <- function(rep) {   # lowest OFV among selected fit and R/48 grid fits
  b <- sel[sel$trial == rep, ]; s0 <- readRDS(b$fit_file)
  stopifnot(is.null(s0$error), abs(s0$est[["lkss"]] / b$Kss - 1) < 1e-12)
  c48 <- lapply(GRID, function(k) { f <- fname(rep, k, r48_dir); stopifnot(file.exists(f)); readRDS(f) })
  o48 <- vapply(c48, function(x) if (is.null(x$error)) x$objf else Inf, 0)
  if (s0$objf <= min(o48)) list(s = s0, kss = b$Kss, from = "selected", objf = s0$objf)
  else { j <- which.min(o48); list(s = c48[[j]], kss = GRID[j], from = sprintf("r48_kss%.2f", GRID[j]), objf = o48[j]) }
}

run_trial <- function(rep) {   # sequential sweep for one trial
  d <- make_ar(rep)$d; d$DVID <- NULL
  st <- pick_start(rep); s0 <- st$s
  i0 <- i_start(st$kss)
  get <- function(i, s, from) { f <- fname(rep, GRID[i]); if (file.exists(f)) readRDS(f) else fit_grid(rep, d, GRID[i], s, from) }
  ok <- function(r) is.null(r$error)
  r0 <- get(i0, s0, st$from); n_ok <- ok(r0)
  prev <- if (ok(r0)) r0 else s0; lab <- if (ok(r0)) sprintf("kss%.2f", GRID[i0]) else st$from
  if (i0 < length(GRID)) for (i in (i0 + 1):length(GRID)) {
    r <- get(i, prev, lab); if (ok(r)) { prev <- r; lab <- sprintf("kss%.2f", GRID[i]); n_ok <- n_ok + 1 } }
  prev <- if (ok(r0)) r0 else s0; lab <- if (ok(r0)) sprintf("kss%.2f", GRID[i0]) else st$from
  if (i0 > 1) for (i in (i0 - 1):1) {
    r <- get(i, prev, lab); if (ok(r)) { prev <- r; lab <- sprintf("kss%.2f", GRID[i]); n_ok <- n_ok + 1 } }
  sprintf("A_R rep %d: sweep from Kss %.2f (start %s, Kss %.4f, OFV %.3f), %d/12 OK", rep, GRID[i0], st$from, st$kss, st$objf, n_ok)
}

report <- function() {
  of <- function(f) if (file.exists(f)) { x <- readRDS(f); if (is.null(x$error)) x$objf else NA_real_ } else NA_real_
  det <- do.call(rbind, lapply(REPS, function(r) data.frame(trial = r, kss = GRID,
    ofv_sweep = vapply(GRID, function(k) of(fname(r, k)), 0), ofv_r48 = vapply(GRID, function(k) of(fname(r, k, r48_dir)), 0))))
  det$ofv_used <- pmin(det$ofv_sweep, det$ofv_r48, na.rm = TRUE)
  det$source <- ifelse(is.na(det$ofv_sweep), "R48", ifelse(is.na(det$ofv_r48) | det$ofv_sweep <= det$ofv_r48, "sweep", "R48"))
  write.csv(det, "results_summary/kss_profile_a_r_sweep_detail.csv", row.names = FALSE)
  tab <- do.call(rbind, lapply(REPS, function(r) { b <- sel[sel$trial == r, ]; o <- det$ofv_used[det$trial == r]
    data.frame(arm = "A_R", trial = r, selected_start = b$selected_from, kss_selected = b$Kss, ofv_selected = b$objf,
               n_grid_ok = sum(!is.na(o)), t(setNames(o, sprintf("OFV_kss%.2f", GRID))), check.names = FALSE) }))
  write.csv(tab, "results_summary/kss_profile_a_r_sweep_grid.csv", row.names = FALSE)
  nz <- function(v, d = NA) if (is.null(v)) d else v
  fs <- sort(list.files(out_dir, pattern = "[.]rds$", full.names = TRUE))
  idx <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(file = basename(f), trial = x$rep,
    kss_fixed = x$kss_fixed, start_from = x$start_from, objf = nz(x$objf), time_s = x$time_s, error = nz(x$error, ""),
    bytes = file.size(f), md5 = unname(tools::md5sum(f))) }))
  if (!is.null(idx)) write.csv(idx, "results_summary/kss_profile_a_r_sweep_fit_index.csv", row.names = FALSE)
  cat(sprintf("A_R sweep: %d of %d sweep fits OK; grid points where sweep < R/48: %d, R/48 < sweep: %d\n",
              sum(!is.na(det$ofv_sweep)), nrow(det), sum(det$source == "sweep" & !is.na(det$ofv_r48) & det$ofv_sweep < det$ofv_r48),
              sum(det$source == "R48")))
  cat("Wrote results_summary/kss_profile_a_r_sweep_grid.csv, _sweep_detail.csv, _sweep_fit_index.csv\n\n")
  s43 <- gsub("kss_profile_arms_", "kss_profile_a_r_sweep_", readLines("R/43_kss_profile_interp_arms.R"), fixed = TRUE)
  s43 <- sub("(R/43 on R/42 grid)", "(R/53: R/43 method on A_R sweep grid)", s43, fixed = TRUE)
  eval(parse(text = s43), envir = new.env())   # R/43 interpolation, unchanged method
}

if (MODE == "report") { report(); quit(save = "no") }
cat(sprintf("A_R sweep profile: 20 trials x 12 grid points, on %d workers\nStarted: %s\n\n", N_WORKERS, format(Sys.time())))
stt <- do.call(rbind, lapply(REPS, function(r) { st <- pick_start(r)
  data.frame(trial = r, start = st$from, start_kss = st$kss, start_objf = st$objf, sweep_from_grid = GRID[i_start(st$kss)],
             selected_objf = sel$objf[sel$trial == r]) }))
print(stt, row.names = FALSE, digits = 7); cat("\n")
write.csv(stt, "results_summary/kss_profile_a_r_sweep_start.csv", row.names = FALSE)
cl <- makeCluster(N_WORKERS)
clusterCall(cl, setwd, getwd())
clusterExport(cl, c("setup_code", "out_dir", "r48_dir", "sel", "GRID", "fname", "i_start", "fit_grid", "pick_start"))
invisible(clusterEvalQ(cl, setup_code()))
msgs <- parLapplyLB(cl, as.list(REPS), run_trial, chunk.size = 1)
stopCluster(cl)
cat(unlist(msgs), sep = "\n")
cat("\nFinished:", format(Sys.time()), "\n\n")
report()
