# ===========================================================================
# PAPER 2 - STEP 7a: simulate arm A_R = design A PK (as A_M1) + total RANKL
# (Rtot) at the same times. Read this block first.
#
#   PK: identical to A_M1 (R/29): same simulator sim_obs() from R/23 (seeds
#   1000 + rep for subjects/etas, 500000 + rep for PK residuals), design A
#   offsets 12, 24, 72, 168, 336, 720, 1440, 2160 h after each of the 3
#   doses (0, 6, 12 months), BLQ (< LLOQ 0.1361 nM) dropped (M1). PK error
#   unchanged: Ctot * (1 + 0.07 e1) + 0.72 e2.
#   Rtot (free + drug-bound target, nM): same R/20 ODE (ode_qss, deSolve,
#   rtol 1e-8), same subject parameters (etas re-drawn with seed 1000 + rep
#   = the PK subjects), same 24 times per subject. Residual: proportional
#   15% CV, Rtot * (1 + 0.15 e3), e3 from a SEPARATE stream (seed
#   700000 + rep) so the PK draws are untouched. No LLOQ/BLQ on Rtot.
#   Data layout: CMT "ctot" (DVID 1) / "rtot" (DVID 2); dose rows CMT
#   "depot". Files: data/A_R_rep<NNN>.csv, reps 1-20.
#   CHECKS: (1) PK rows of A_R bit-identical (in memory) to A_M1 data as
#   built in R/29; row counts, n_obs/n_blq vs the saved R/29 fits; CSV
#   round-trip difference (R's number parser; fits use make_ar() in memory); (2) nlmixr2 model's
#   typical rtot (rxode2) = deSolve typical Rtot; (3) Rtot median and
#   5th/95th percentiles at each sampling time; typical profile (no error)
#   in figures/check_rtot_typical.png.
#   Truths (R/20 bpop): Kss 1.56 nM, R0 15.23 nM, kint 0.022 /h,
#   ksyn 0.01 nM/h, kdeg = ksyn/R0.
#   USAGE (project root): Rscript R/46_simulate_rankl_arm.R
# ===========================================================================

s <- readLines("R/23_blq_diagnostic.R")   # R/20 model + R/22 model, CHECK 0, sim_obs (as R/29)
invisible(capture.output(eval(parse(text = s[grep("^suppressMessages", s)[1]:(grep("^fit_one <-", s) - 1)]))))

REPS <- 1:20; RTOT_CV <- 0.15; out_dir <- "data"
dir.create(out_dir, showWarnings = FALSE)
cat(sprintf("Truths: Kss %.2f nM, R0 %.2f nM, kint %.3f /h, ksyn %.2f nM/h, kdeg %.4g /h\n\n",
            bpop[["KSS"]], bpop[["R0"]], bpop[["KINT"]], bpop[["KSYN"]], bpop[["KSYN"]] / bpop[["R0"]]))

# Rtot from the same ODE and solver settings as R/20 ff()
rtot_fun <- function(xt, p_i) {
  p <- with(as.list(p_i), c(KA = KA, VC = VC, VP = VP, CL = CL, Q = Q, KINT = KINT, Kss = KSS, KSYN = KSYN,
                            KDEG = KSYN / R0))
  times <- sort(unique(c(0, dose_times, xt)))
  ev <- data.frame(var = "depot", time = dose_times, value = dose_nmol, method = "add")
  out <- suppressWarnings(ode(c(depot = 0, Ctot = 0, Cp = 0, Rtot = p_i[["R0"]]), times, ode_qss, p,
                              events = list(data = ev), method = "lsoda", rtol = 1e-8, atol = 1e-10))
  out[match(xt, out[, "time"]), "Rtot"]
}
sim_rtot <- function(offsets, rep, n_id = 80) {
  set.seed(1000 + rep)                                     # same subjects as sim_obs
  eta <- sapply(om_true, function(w) rnorm(n_id, 0, sqrt(w)))
  set.seed(700000 + rep)                                   # Rtot residual stream (new)
  xt <- sort(as.vector(outer(dose_times, designs$A, "+")))
  do.call(rbind, lapply(seq_len(n_id), function(i) {
    p_i <- c(KA = bpop[["KA"]] * exp(eta[i, "KA"]), VC = bpop[["VC"]] * exp(eta[i, "VC"]),
             VP = bpop[["VP"]] * exp(eta[i, "VP"]), CL = bpop[["CL"]] * exp(eta[i, "CL"]),
             Q = bpop[["Q"]], KINT = bpop[["KINT"]] * exp(eta[i, "KINT"]),
             KSS = bpop[["KSS"]] * exp(eta[i, "KSS"]), KSYN = bpop[["KSYN"]] * exp(eta[i, "KSYN"]),
             R0 = bpop[["R0"]] * exp(eta[i, "R0"]))
    p_i <- setNames(as.numeric(p_i), c("KA", "VC", "VP", "CL", "Q", "KINT", "KSS", "KSYN", "R0"))   # as sim_obs
    ip <- rtot_fun(xt, p_i)
    data.frame(ID = i, TIME = xt, IPRED = ip, DV = ip * (1 + RTOT_CV * rnorm(length(xt))))
  }))
}
# A_M1 data exactly as R/29 builds it
am1_data <- function(rep) {
  obs <- sim_obs(designs[["A"]], rep); o <- obs[!obs$BLQ, ]
  dose <- expand.grid(ID = 1:80, TIME = dose_times)
  dr <- data.frame(ID = dose$ID, TIME = dose$TIME, EVID = 1, AMT = dose_nmol, CMT = "depot", DV = NA)
  orows <- data.frame(ID = o$ID, TIME = o$TIME, EVID = 0, AMT = 0, CMT = "ctot", DV = o$DV)
  d <- rbind(dr, orows); list(d = d[order(d$ID, d$TIME, -d$EVID), ], n_obs = nrow(obs), n_blq = sum(obs$BLQ))
}

cat("=== CHECK 1: PK rows of A_R vs A_M1 (R/29 build) ===\n")
all_r <- list()
# A_R data in memory (fit scripts rebuild it with this function: exact, no CSV rounding)
make_ar <- function(rep) {
  a <- am1_data(rep); r <- sim_rtot(designs$A, rep)
  pk <- transform(a$d, DVID = ifelse(a$d$EVID == 0, 1L, NA_integer_))
  rr <- data.frame(ID = r$ID, TIME = r$TIME, EVID = 0, AMT = 0, CMT = "rtot", DV = r$DV, DVID = 2L)
  d <- rbind(pk, rr); list(d = d[order(d$ID, d$TIME, -d$EVID, d$DVID), ], a = a, r = r)
}
for (rep in REPS) {
  x <- make_ar(rep); d <- x$d; a <- x$a
  p1 <- d[d$CMT %in% c("depot", "ctot"), c("ID", "TIME", "EVID", "AMT", "CMT", "DV")]; p0 <- a$d
  same <- identical(unname(as.list(p1)), unname(as.list(p0)))          # bit-identical, in memory
  dmax <- max(abs(p1$DV - p0$DV), na.rm = TRUE)
  w <- d; for (v in c("TIME", "AMT", "DV")) w[[v]] <- ifelse(is.na(w[[v]]), ".", sprintf("%.17g", w[[v]]))
  fn <- file.path(out_dir, sprintf("A_R_rep%03d.csv", rep))
  write.csv(w, fn, row.names = FALSE, quote = FALSE)
  back <- read.csv(fn, na.strings = ".")
  ftol <- max(abs(back$TIME - d$TIME), abs(back$DV - d$DV), na.rm = TRUE)   # CSV round trip (R's parser)
  f <- readRDS(sprintf("results/step6b_v2/A_M1_rep%03d.rds", rep))
  cat(sprintf("rep %2d: PK rows A_R %d / A_M1 %d (obs %d, BLQ dropped %d; R/29 fit n_obs %d n_blq %d) | Rtot rows %d | PK identical %s, max |dDV| %g | CSV round trip max |diff| %.2g\n",
              rep, nrow(p1), nrow(p0), sum(p0$EVID == 0), a$n_blq, f$n_obs, f$n_blq, sum(d$CMT == "rtot"),
              same, dmax, ftol))
  stopifnot(same, a$n_obs == f$n_obs, a$n_blq == f$n_blq, sum(d$CMT == "rtot") == 80 * 24, ftol < 1e-10)
  all_r[[rep]] <- x$r
}
cat("CHECK 1 passed: PK rows identical to A_M1 in all", length(REPS), "replicates\n\n")

cat("=== CHECK 2: nlmixr2 model typical rtot (rxode2) vs deSolve ===\n")
tt <- c(300, 2160, 4683, 9066, 10926)
ev0 <- et(amt = dose_nmol, time = dose_times, cmt = "depot") |> et(tt)
s0 <- rxSolve(ui, ev0, omega = NA, sigma = NA, returnType = "data.frame"); s0 <- s0[s0$time %in% tt, ]
ds <- rtot_fun(tt, bpop)
cat("rxode2 :", sprintf("%.4f", s0$rtot), "\ndeSolve:", sprintf("%.4f", ds), "\n")
stopifnot(max(abs(s0$rtot / ds - 1)) < 1e-4)
cat("CHECK 2 passed (max rel diff", signif(max(abs(s0$rtot / ds - 1)), 3), ")\n\n")

cat("=== CHECK 3: Rtot (nM) across", length(REPS), "reps x 80 subjects, with 15% error ===\n")
R <- do.call(rbind, all_r); typ <- rtot_fun(sort(unique(R$TIME)), bpop)
q <- t(sapply(split(R$DV, R$TIME), quantile, c(0.05, 0.5, 0.95)))
tab <- data.frame(time_h = as.numeric(rownames(q)), dose = findInterval(as.numeric(rownames(q)), dose_times),
                  h_after_dose = as.numeric(rownames(q)) - dose_times[findInterval(as.numeric(rownames(q)), dose_times)],
                  p05 = q[, 1], median = q[, 2], p95 = q[, 3], typical_no_error = typ)
print(format(tab, digits = 4), row.names = FALSE)
cat(sprintf("\nTypical Rtot: baseline R0 %.2f nM; peak after dose 1/2/3 (dense grid): %s nM\n", bpop[["R0"]],
            paste(sprintf("%.2f", sapply(1:3, function(k) { g <- seq(dose_times[k], dose_times[k] + 4380, 1)
              max(rtot_fun(g, bpop)) })), collapse = " / ")))

g <- seq(0, max(R$TIME) + 500, by = 6); tg <- rtot_fun(g, bpop)
png("figures/check_rtot_typical.png", width = 6, height = 3.6, units = "in", res = 200)
par(mar = c(4, 4.2, 1, 1), cex = 0.85)
plot(g / 24, tg, type = "l", lwd = 1.5, log = "y", xlab = "Time (days)", ylab = "Typical Rtot (nM, log)",
     ylim = range(c(tg, bpop[["R0"]])))
abline(h = bpop[["R0"]], lty = 3); abline(v = dose_times / 24, lty = 2, col = "grey60")
points(tab$time_h / 24, tab$typical_no_error, pch = 19, cex = 0.6)
legend("top", c("typical Rtot (no error)", "design A sampling times", "baseline R0 15.23 nM", "doses"),
       lty = c(1, NA, 3, 2), pch = c(NA, 19, NA, NA), col = c(1, 1, 1, "grey60"), bty = "n", cex = 0.8)
invisible(dev.off())
cat("Wrote data/A_R_rep001.csv ... A_R_rep020.csv and figures/check_rtot_typical.png\n")
