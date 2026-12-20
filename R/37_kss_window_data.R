# ===========================================================================
# PAPER 2 - Kss window data: typical subject, 60 mg SC, all three intervals.
# Read this block first.
#
#   WHAT: total and free denosumab (QSS) for the typical subject (bpop = truth,
#   no IIV) on a 1-h grid over 18 months (doses at 0, 6, 12 months), as in
#   R/21 Part 1. For each dosing interval, the time after the dose at which
#   free drug falls below Kss (1.56 nM) and total drug below the LLOQ
#   (0.1361 nM), two ways:
#     grid   - first 1-h grid time below the threshold (R/21's convention;
#              these are the manuscript's 3404-3458 h and 4318-4372 h)
#     interp - linear interpolation between grid points (the actual crossing)
#   Also the design D BLQ percentage at each sampling time, pooled over the
#   three doses and per dosing interval, from the 20 replicates exported by
#   R/36 (pumas/data/D_repNNN.csv, git-ignored).
#   No figure (figures/fig_kss_window.py reads the CSVs).
#
#   MODEL: the deSolve QSS-TMDD block of R/20 (as R/21-R/23 load it).
#   CHECK: the five R/20 CHECK 0 references (all inside the 18 months).
#   EXPECTED (R/21 header):
#     free < Kss  from +3404, +3456.64, +3458.28 h (doses 1, 2, 3)
#     total < LLOQ from +4318, +4370.64, +4372.28 h
#     design D BLQ at 3000 / 3600 / 4200 h: pooled about 7 / 17 / 32 %
#   OUTPUT: results_summary/kss_window_typical_60mg.csv (profile)
#           results_summary/kss_window_crossings.csv   (crossing table)
#           results_summary/blq_by_time_designD.csv    (BLQ % by time)
#   RUN (project root, after R/36): Rscript R/37_kss_window_data.R
# ===========================================================================

suppressMessages(library(deSolve))

src <- readLines("R/20_poped_baseline.R")
eval(parse(text = src[grep("^MW <-", src):(grep("^chk <-", src) - 1)]))   # MW .. bpop
LLOQ <- 0.1361    # 20 ng/mL / 147 kDa (Choi 2025, Section 2.2), as R/22
KSS  <- bpop[["KSS"]]
tau  <- dose_times[2] - dose_times[1]
dir.create("results_summary", showWarnings = FALSE)

# --- typical profile, 0-18 months (same grid and solver call as R/21) ------
grid <- sort(unique(c(seq(0, 18 * month_h, by = 1), dose_times)))
p <- c(KA = bpop[["KA"]], VC = bpop[["VC"]], VP = bpop[["VP"]], CL = bpop[["CL"]], Q = bpop[["Q"]],
       KINT = bpop[["KINT"]], Kss = KSS, KSYN = bpop[["KSYN"]], KDEG = bpop[["KSYN"]] / bpop[["R0"]])
ev  <- data.frame(var = "depot", time = dose_times, value = dose_nmol, method = "add")
out <- ode(c(depot = 0, Ctot = 0, Cp = 0, Rtot = bpop[["R0"]]), grid, ode_qss, p,
           events = list(data = ev), method = "lsoda", rtol = 1e-8, atol = 1e-10)
tot  <- out[, "Ctot"]; rtot <- out[, "Rtot"]
b    <- tot - rtot - KSS
free <- 0.5 * (b + sqrt(b * b + 4 * KSS * tot))      # same QSS formula as ode_qss

ref_t <- c(300, 2160, 4683, 9066, 10926)
ref   <- c(38.3063, 8.5498, 40.1514, 40.2174, 9.0170)
cat("CHECK  Ctot at", ref_t, "h:", sprintf("%.4f", tot[match(ref_t, grid)]), "\n")
cat("       expected (R/20):     ", sprintf("%.4f", ref), "\n")
stopifnot(abs(tot[match(ref_t, grid)] - ref) < 1e-3)

dose <- findInterval(grid, dose_times)                 # a dose time belongs to its new interval
res <- data.frame(dose = dose, time_h = grid, time_after_dose_h = grid - dose_times[dose],
                  total_nM = tot, free_nM = free, free_over_kss = free / KSS,
                  total_below_lloq = tot < LLOQ)
write.csv(res, "results_summary/kss_window_typical_60mg.csv", row.names = FALSE)
cat(sprintf("Wrote results_summary/kss_window_typical_60mg.csv (%d rows, 0 to %.2f h)\n\n", nrow(res), max(grid)))

# --- crossings per interval -------------------------------------------------
cross_down <- function(y, level, w) {      # first downward crossing after +300 h in window w
  i <- which(w & y < level)[1]
  c(grid = grid[i], interp = grid[i - 1] + (level - y[i - 1]) * (grid[i] - grid[i - 1]) / (y[i] - y[i - 1]))
}
exp_free <- c(3404, 3456.64, 3458.28); exp_lloq <- c(4318, 4370.64, 4372.28)
cr <- do.call(rbind, lapply(seq_along(dose_times), function(d) {
  w <- grid > dose_times[d] + 300 & grid < (if (d < 3) dose_times[d + 1] else Inf)   # as R/21
  f <- cross_down(free, KSS, w) - dose_times[d]; l <- cross_down(tot, LLOQ, w) - dose_times[d]
  data.frame(dose = d, free_below_kss_grid_h = f[["grid"]], free_below_kss_interp_h = f[["interp"]],
             total_below_lloq_grid_h = l[["grid"]], total_below_lloq_interp_h = l[["interp"]],
             window_h = l[["interp"]] - f[["interp"]],
             manuscript_free_h = exp_free[d], manuscript_lloq_h = exp_lloq[d])
}))
write.csv(cr, "results_summary/kss_window_crossings.csv", row.names = FALSE)

cat("Time after each dose (h)     free < Kss              total < LLOQ          window\n")
cat("                          grid    interp  manus.   grid    interp  manus.   (h)\n")
for (d in 1:3) with(cr[d, ], cat(sprintf(
  "  dose %d               %8.2f %8.2f %7.2f  %8.2f %8.2f %7.2f  %6.1f\n", dose,
  free_below_kss_grid_h, free_below_kss_interp_h, manuscript_free_h,
  total_below_lloq_grid_h, total_below_lloq_interp_h, manuscript_lloq_h, window_h)))
ok <- max(abs(cr$free_below_kss_grid_h - exp_free)) < 0.005 &&
      max(abs(cr$total_below_lloq_grid_h - exp_lloq)) < 0.005
cat(if (ok) "MATCH: grid crossings equal the manuscript / R/21 values (to 0.01 h).\n"
    else "MISMATCH with the manuscript / R/21 values - see table.\n")
cat("Wrote results_summary/kss_window_crossings.csv\n\n")

# --- design D BLQ % by sampling time (R/36 export, 20 replicates) ----------
# pooled over the three doses (pct_blq) and per dosing interval (pct_blq_doseK,
# n per interval = 80 subjects x 20 replicates); rep_min/max = range of the
# dose-1 percentage over the 20 replicates (stability check).
fs <- sort(list.files("pumas/data", "^D_rep\\d{3}\\.csv$", full.names = TRUE))
stopifnot(length(fs) > 0)
d <- do.call(rbind, lapply(seq_along(fs), function(k) {
  x <- read.csv(fs[k], na.strings = "."); x <- x[x$evid == 0, ]; x$rep <- k; x }))
d$dose <- findInterval(d$time + 1e-6, dose_times)
d$off  <- round(d$time - dose_times[d$dose], 2)
blq <- do.call(rbind, lapply(split(d, d$off), function(x) {
  r1 <- tapply(x$blq[x$dose == 1], x$rep[x$dose == 1], mean) * 100
  data.frame(time_after_dose_h = x$off[1], n = nrow(x), n_blq = sum(x$blq), pct_blq = 100 * mean(x$blq),
             n_per_dose = sum(x$dose == 1),
             pct_blq_dose1 = 100 * mean(x$blq[x$dose == 1]), pct_blq_dose2 = 100 * mean(x$blq[x$dose == 2]),
             pct_blq_dose3 = 100 * mean(x$blq[x$dose == 3]),
             se_dose1 = 100 * sqrt(mean(x$blq[x$dose == 1]) * (1 - mean(x$blq[x$dose == 1])) / sum(x$dose == 1)),
             rep_min_dose1 = min(r1), rep_max_dose1 = max(r1))
}))
write.csv(blq, "results_summary/blq_by_time_designD.csv", row.names = FALSE)
cat(sprintf("Design D BLQ by time after dose (%d replicates, %d obs, %.1f%% BLQ overall):\n",
            length(fs), nrow(d), 100 * mean(d$blq)))
cat("  time      pooled (n)      dose 1   dose 2   dose 3   (n/dose)  dose-1 SE  dose-1 range over reps\n")
for (i in seq_len(nrow(blq))) with(blq[i, ], cat(sprintf(
  "  %6.0f h  %5.1f%% (%5d)  %6.1f%%  %6.1f%%  %6.1f%%   (%4d)    %4.2f      %4.1f - %4.1f%%\n",
  time_after_dose_h, pct_blq, n, pct_blq_dose1, pct_blq_dose2, pct_blq_dose3, n_per_dose,
  se_dose1, rep_min_dose1, rep_max_dose1)))
cat("Wrote results_summary/blq_by_time_designD.csv\n")
