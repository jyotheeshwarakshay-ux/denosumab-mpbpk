# ===========================================================================
# PAPER 2 - STEP 6c: export the simulated trials for Pumas (M3 in Julia).
# Read this block first.
#
#   WHY: nlmixr2 7.0.x FOCEi cannot estimate Kss under M3 (R/27, R/28).
#   Pumas 2.8.1 provides censored_latent(), whose docstring states that the
#   log probability of the censored distribution enters the likelihood -
#   i.e. Beal's M3. The SAME simulated trials must be used, or the Pumas
#   results cannot be compared with R/33's.
#
#   WHAT THIS WRITES (no fitting, no model - data only):
#     pumas/data/<design>_rep<NNN>.csv   designs A and D, reps 1..N_REP
#       id, time, evid, amt, cmt, dv, blq
#       evid 1 = dose into cmt 1 (depot), amt = 408.1633 nmol (60 mg)
#       evid 0 = observation of total drug in cmt 2, dv in nM
#       dv is set to LLOQ (0.1361) for every BLQ record and blq = 1 there.
#       A censored distribution puts a point mass exactly at the limit, so
#       with a fixed lower = LLOQ in @derived this layout IS M3: records
#       above the limit get the density, records at it get P(Y <= LLOQ).
#     pumas/starts.csv  per replicate, both starting vectors used in R/29
#       and R/32 (start = "R29" random, "LOW" Kss 0.78), so the Pumas fits
#       can use the identical two starts and the same best-of-two rule.
#     pumas/truth.csv   the simulation truth, for the summary script.
#
#   CHECKS (printed; must match the nlmixr2 run):
#     rep 1 design D: 1920 observations, 113 BLQ.
#     rep 1 design A: 1920 observations, 0 BLQ.
#     Every file: 240 dose rows (80 subjects x 3 doses).
#
#   USAGE (project root):  Rscript R/36_export_pumas_data.R [N_REP]
# ===========================================================================

args <- commandArgs(trailingOnly = TRUE)
N_REP <- if (length(args) >= 1) as.integer(args[1]) else 20

suppressMessages(library(deSolve))
src <- readLines("R/20_poped_baseline.R")
eval(parse(text = src[grep("^MW <-", src):(grep("^for \\(nm in", src) - 1)]))
s22 <- readLines("R/22_sse_pilot.R")
eval(parse(text = s22[grep("^LLOQ <-", s22):(grep("^om_true", s22) + 1)]))
s23 <- readLines("R/23_blq_diagnostic.R")
eval(parse(text = s23[grep("^sim_obs <-", s23):(grep("^obs <- sim_obs", s23) - 1)]))

out_dir <- "pumas/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pnames <- c("KA", "VC", "VP", "CL", "KINT", "KSS", "KSYN", "R0")

# --- per-replicate starting values: identical draws to R/29 and R/32 -------
starts <- do.call(rbind, lapply(seq_len(N_REP), function(rep) {
  set.seed(900000 + rep)
  u <- runif(7, -0.4, 0.4); uk <- runif(1, -0.7, 0.7)
  r29 <- c(KA = bpop[["KA"]] * exp(u[1]), VC = bpop[["VC"]] * exp(u[2]), VP = bpop[["VP"]] * exp(u[3]),
           CL = bpop[["CL"]] * exp(u[4]), KINT = bpop[["KINT"]] * exp(u[5]),
           KSS = bpop[["KSS"]] * exp(uk), KSYN = bpop[["KSYN"]] * exp(u[6]), R0 = bpop[["R0"]] * exp(u[7]))
  low <- r29; low[["KSS"]] <- bpop[["KSS"]] * 0.5
  rbind(data.frame(rep = rep, start = "R29", t(r29), check.names = FALSE),
        data.frame(rep = rep, start = "LOW", t(low), check.names = FALSE))
}))
dir.create("pumas", showWarnings = FALSE)
write.csv(starts, "pumas/starts.csv", row.names = FALSE)

write.csv(data.frame(parameter = c(pnames, "Q", "add_sd", "prop_sd", "LLOQ"),
                     value = c(bpop[pnames], bpop[["Q"]], 0.72, 0.07, LLOQ),
                     row.names = NULL),
          "pumas/truth.csv", row.names = FALSE)

# --- one CSV per design and replicate -------------------------------------
dose_rows <- do.call(rbind, lapply(dose_times, function(tt)
  data.frame(id = 1:80, time = tt, evid = 1L, amt = dose_nmol, cmt = 1L, dv = NA_real_, blq = 0L)))

chk <- list()
for (dn in c("A", "D")) for (rep in seq_len(N_REP)) {
  obs <- sim_obs(designs[[dn]], rep)
  o <- data.frame(id = obs$ID, time = obs$TIME, evid = 0L, amt = 0, cmt = 2L,
                  dv = ifelse(obs$BLQ, LLOQ, obs$DV), blq = as.integer(obs$BLQ))
  d <- rbind(dose_rows, o)
  d <- d[order(d$id, d$time, -d$evid), ]
  f <- file.path(out_dir, sprintf("%s_rep%03d.csv", dn, rep))
  write.csv(d, f, row.names = FALSE, na = ".")
  chk[[length(chk) + 1]] <- data.frame(design = dn, rep = rep, n_obs = nrow(o),
                                       n_blq = sum(obs$BLQ), n_dose = nrow(dose_rows),
                                       min_dv = min(o$dv), file = basename(f))
}
chk <- do.call(rbind, chk)
cat(sprintf("Wrote %d files to %s/\n\n", nrow(chk), out_dir))
print(head(chk[chk$rep == 1, ], 2), row.names = FALSE)
cat("[expected rep 1: A 1920 obs / 0 BLQ, D 1920 obs / 113 BLQ, 240 dose rows each]\n\n")
cat(sprintf("BLQ %%: A %.1f%%, D %.1f%% (over %d replicates)\n",
            100 * mean(chk$n_blq[chk$design == "A"] / chk$n_obs[chk$design == "A"]),
            100 * mean(chk$n_blq[chk$design == "D"] / chk$n_obs[chk$design == "D"]), N_REP))
cat("[expected: A ~0.2%, D ~7.2%]\n")
cat(sprintf("\npumas/starts.csv: %d rows; pumas/truth.csv: Kss truth %.2f nM, LLOQ %.4f nM\n",
            nrow(starts), bpop[["KSS"]], LLOQ))
