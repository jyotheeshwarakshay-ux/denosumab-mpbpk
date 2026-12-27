# ===========================================================================
# PAPER 2 - review checks (a-f). No fits. Read this block first.
#
#   a. SD of log profile-maximum Kss (kss_used) per arm, A_M1 / D_OR / D_M1
#      (results_summary/kss_profile_arms_interp.csv, R/43), and SD of log
#      random-start (R29) Kss across trials (saved starts, results/step6b_v2).
#   b. Exact sign test, profile maximum vs 1.56, "near" (+/-10%) counted as
#      below: A_M1 and D_OR.
#   c. A_R trial 11: R/52 polish fit (Kss free) vs R/53 sweep fit at Kss
#      fixed 1.56 (started from the polish fit): OFV and estimates.
#   d. Typical subject (60 mg): time after each dose at which free < Kss and
#      total < LLOQ, grid (first 1-h point) and interpolated, 1 decimal
#      (results_summary/kss_window_crossings.csv, R/37).
#   e. Lumped 3-cmt model (R/18, plasma 3.126 L): which full-model
#      compartments bone tissue fluid exchanges with, and the lumped L
#      matrix / flows. Recomputed from R/18's code (linear algebra only).
#   f. D_OR observations with DV < 0, all 20 trials: data regenerated with
#      R/23's sim_obs (deterministic, seeded; the Pumas export sets BLQ DV to
#      the LLOQ, so it cannot be used).
#   g. Per trial, Spearman correlation of the random (R29) start Kss with
#      (i) selected-fit Kss (step6b_best_estimates.csv) and (ii) profile-
#      maximum Kss (kss_used), A_M1 and D_OR; 20-row table.
#   Output: results_summary/review_checks.txt
#   USAGE (project root): Rscript R/56_review_checks.R
# ===========================================================================

L <- character(); say <- function(...) { x <- sprintf(...); cat(x, "\n"); L <<- c(L, x) }
TRUE_KSS <- 1.56
ip <- read.csv("results_summary/kss_profile_arms_interp.csv")

# a
say("a. SD of log Kss across 20 trials")
for (a in c("A_M1", "D_OR", "D_M1")) { k <- ip$kss_used[ip$arm == a]; stopifnot(length(k) == 20)
  say("   %-4s profile maximum: SD(log Kss) %.4f (median %.4f nM)", a, sd(log(k)), median(k)) }
st <- sapply(c("A_M1", "D_M1", "D_OR"), function(a) vapply(1:20, function(r)
  readRDS(sprintf("results/step6b_v2/%s_rep%03d.rds", a, r))$start[["KSS"]], 0))
stopifnot(max(abs(st - st[, 1])) == 0)   # same R29 starts in every arm
say("   random (R29) start Kss: SD(log Kss) %.4f (range %.3f-%.3f nM; design: 1.56 x exp(U(-0.7, 0.7)), SD %.4f)",
    sd(log(st[, 1])), min(st[, 1]), max(st[, 1]), 1.4 / sqrt(12))

# b
say(""); say("b. Sign test, profile maximum vs 1.56, near (+/-10%%) counted as below")
for (a in c("A_M1", "D_OR")) { x <- ip[ip$arm == a, ]; hi <- sum(x$vs_truth == "above")
  nr <- sum(x$vs_truth == "near"); lo <- sum(x$vs_truth == "below") + nr
  say("   %-4s above %d vs below %d (incl. %d near): exact two-sided p = %.4f", a, hi, lo, nr, binom.test(hi, hi + lo, 0.5)$p.value) }

# c
say(""); say("c. A_R trial 11: R/52 polish (Kss free) vs R/53 sweep at Kss fixed 1.56")
p <- readRDS("results/step7g_polish_a_r/A_R_rep011_POLISH.rds"); s <- readRDS("results/step7h_sweep_a_r/A_R_rep011_kss1.56.rds")
dt <- read.csv("results_summary/kss_profile_a_r_sweep_detail.csv"); dt <- dt[dt$trial == 11 & dt$kss == 1.56, ]
say("   polish: OFV %.3f, Kss %.6f (start %.4f, from R/48 grid fit OFV %.3f)", p$objf, p$est[["lkss"]], p$start[["KSS"]], p$start_objf)
say("   sweep : OFV %.3f, Kss fixed 1.56, started from %s (polish estimates, start OFV %.3f)", s$objf, s$start_from, s$start_objf)
say("   R/48 grid fit at 1.56: OFV %.3f; profile value used (min) %.3f (%s)", dt$ofv_r48, dt$ofv_used, dt$source)
nm <- setdiff(names(p$est), "lkss")
say("   sweep - polish: OFV %+.3f; max |log ratio| thetas %.4f (%s), omegas %.4f (%s), sigmas %.4f",
    s$objf - p$objf, max(abs(log(s$est[nm] / p$est[nm]))), nm[which.max(abs(log(s$est[nm] / p$est[nm])))],
    max(abs(log(s$om / p$om[names(s$om)]))), names(s$om)[which.max(abs(log(s$om / p$om[names(s$om)])))],
    max(abs(log(s$sigma / p$sigma[names(s$sigma)]))))
say("   Same Kss (1.56), same start estimates: thetas and sigmas did not move; only omegas changed, yet the run ended")
say("   %.3f above the start fit's saved OFV. Consistent with R/54 (A_R OFV at fixed parameters depends on where the", s$objf - p$objf)
say("   inner EBE search starts; each FOCEi run starts it at eta = 0), not verified for trial 11 here.")
say("   The free-Kss polish did not move Kss (1.560000 = start), so it is not a better Kss estimate either.")

# d
say(""); say("d. Typical subject, 60 mg q6mo: time after each dose (h)")
cr <- read.csv("results_summary/kss_window_crossings.csv")
for (i in seq_len(nrow(cr))) say("   dose %d: free < Kss grid %.1f, interpolated %.1f | total < LLOQ grid %.1f, interpolated %.1f | window %.1f",
  cr$dose[i], cr$free_below_kss_grid_h[i], cr$free_below_kss_interp_h[i], cr$total_below_lloq_grid_h[i],
  cr$total_below_lloq_interp_h[i], cr$window_h[i])
say("   4318 = first whole hour below LLOQ on the 1-h grid (R/21 convention); 4317.0 = interpolated crossing.")

# e
say(""); say("e. Lumped 3-cmt model (R/18), central plasma 3.126 L")
s18 <- readLines("R/18_lumped_models.R")
e18 <- new.env()
invisible(capture.output(suppressMessages(eval(parse(text = s18[1:(grep("^mod_full <-", s18) - 1)]), envir = e18))))
with(e18, {
  A <- build_A(3.126); x <- equilibrium(A)
  nz <- function(r) { v <- A[r, ]; v <- v[v != 0 & names(v) != r]; names(v) }
  say("   full model: BoneIS receives from: %s", paste(nz("BoneIS"), collapse = ", "))
  say("   full model: BoneIS sends to: %s", paste(names(which(A[, "BoneIS"] != 0 & rownames(A) != "BoneIS")), collapse = ", "))
  central <- c("Central", "LymphNode", paste0(organs, "V"), paste0(fast_org, "IS"))
  lp <- lump(A, x, 3.126, list(C = central, I = paste0(mid_org, "IS"), B = "BoneIS")); Lm <- lp$L; V <- lp$V
  say("   V (L): %s", paste(sprintf("%s %.3f", names(V), V), collapse = ", "))
  say("   L matrix (1/h; d/dt A_row includes L[row, col] * A_col):")
  for (r in rownames(Lm)) say("     %s: %s", r, paste(sprintf("%s %+.6f", colnames(Lm), Lm[r, ]), collapse = "  "))
  for (pr in list(c("C", "I"), c("C", "B"), c("I", "B")))
    say("   flow %s<->%s: Q %s->%s %.3f mL/h, Q %s->%s %.3f mL/h", pr[1], pr[2], pr[1], pr[2], Lm[pr[2], pr[1]] * V[pr[1]] * 1000,
        pr[2], pr[1], Lm[pr[1], pr[2]] * V[pr[2]] * 1000)
})
say("   (Bone exchanges with the compartment(s) whose L entries with B are non-zero.)")

# f
say(""); say("f. D_OR observations with DV < 0 (design D, all simulated values kept)")
s23 <- readLines("R/23_blq_diagnostic.R")
invisible(capture.output(suppressMessages(eval(parse(text = s23[grep("^suppressMessages", s23)[1]:(grep("^fit_one <-", s23) - 1)])))))
neg <- t(sapply(1:20, function(r) { o <- sim_obs(designs[["D"]], r); c(n = nrow(o), neg = sum(o$DV < 0), blq = sum(o$BLQ)) }))
stopifnot(neg[1, "n"] == 1920, neg[1, "blq"] == 113)   # R/36 check values, rep 1
say("   DV < 0: %d of %d observations (%.2f%%); per trial median %d, range %d-%d; BLQ (DV < LLOQ) %d",
    sum(neg[, "neg"]), sum(neg[, "n"]), 100 * sum(neg[, "neg"]) / sum(neg[, "n"]), as.integer(median(neg[, "neg"])),
    min(neg[, "neg"]), max(neg[, "neg"]), sum(neg[, "blq"]))
say("   per trial DV < 0: %s", paste(neg[, "neg"], collapse = " "))

# g
say(""); say("g. Random (R29) start Kss vs fitted Kss, per trial (Spearman, exact p)")
be <- read.csv("results_summary/step6b_best_estimates.csv")
tg <- data.frame(trial = 1:20, start_R29 = st[, 1])
for (a in c("A_M1", "D_OR")) {
  b <- be[be$job == a, ]; b <- b[order(b$rep), ]; x <- ip[ip$arm == a, ]; x <- x[order(x$trial), ]
  stopifnot(identical(b$rep, 1:20), identical(x$trial, 1:20))
  tg[[paste0("sel_", a)]] <- b$KSS; tg[[paste0("max_", a)]] <- x$kss_used
  for (w in c("sel", "max")) { ct <- cor.test(tg$start_R29, tg[[paste0(w, "_", a)]], method = "spearman", exact = TRUE)
    say("   %-4s start vs %s: rho %+.3f, p = %.4f", a, c(sel = "selected-fit Kss  ", max = "profile-maximum Kss")[w],
        ct$estimate, ct$p.value) }
}
L <- c(L, capture.output(print(format(tg, digits = 4), row.names = FALSE))); print(format(tg, digits = 4), row.names = FALSE)
writeLines(L, "results_summary/review_checks.txt")
