# ===========================================================================
# PAPER 2 - Figure 2 data: lumping comparison profiles.  Read this block first.
#
#   WHAT CHANGED: nothing in the models. Exports the plasma profiles behind
#   R/18 (full PBPK-TMDD, 3-cmt and 2-cmt lumped) plus the Choi 2025
#   clinical model (R/16) at 6, 60, 210 mg SC, 0-300 days on a 1-h grid,
#   for the figure. Model code is loaded from R/18 (up to its run loop) and
#   R/16 (the Choi block), not copied.
#
#   QUANTITY: FREE plasma denosumab (QSS), ug/mL, as R/18 compares
#   (Sutjandra 2011 measured free drug). Choi free drug uses the same QSS
#   formula on its central compartment.
#   PLASMA SETTINGS: both, as R/18 - 3.126 L (Jones 2019 code, base) and
#   1.4121 L (Step 4a sensitivity). Choi does not depend on this.
#
#   DEVIATION (as R/18): lumped/full FREE ratio, from day 1 while full
#   > 0.01 ug/mL; max deviation = max |ratio - 1|. Also Choi/full.
#   EXPECTED (R/18 header): 3-cmt range 0.999-1.000 / 0.995-1.001 /
#   0.987-1.001 (3.126 L) and 0.998-1.004 / 0.987-1.002 / 0.977-1.002
#   (1.4121 L) at 6/60/210 mg; 2-cmt medians 0.999 / 1.023 / 1.008 and
#   0.994 / 1.022 / 0.999.
#   OUTPUT: results_summary/lumping_profiles.csv,
#           results_summary/lumping_deviation.csv
#   RUN (project root): Rscript R/38_lumping_profiles.R
# ===========================================================================

s18 <- readLines("R/18_lumped_models.R")
eval(parse(text = s18[grep("^source\\(", s18)[1]:(grep("^tt <- seq", s18) - 1)]))  # models, lump()
s16 <- readLines("R/16_compare_clinical_model.R")
eval(parse(text = s16[grep("^choi <- rxode2", s16):(grep("^p_choi <-", s16)[1] + 1)]))  # Choi 2025

tt <- seq(0, 24 * 300, by = 1)
doses <- c(6, 60, 210)
base_p <- c(CL_lin = CL_lin, F_sc = F_sc, ka = ka, Kss = Kss, kint = kint, kdeg = kdeg)
ev <- function(dm) et(amt = dm * 1e-3 / MW * 1e9, cmt = "Depot", time = 0) |> et(tt)

prof <- list(); devs <- list()
choi_free <- lapply(doses, function(dm) {
  r <- rxSolve(choi, p_choi, ev(dm), atol = 1e-14, rtol = 1e-10); qss_free(r$Ctot, r$Rtot)
})
for (V_pl in c(3.126, 3.126 - sum(V_V[organs]))) {
  setting <- sprintf("%.4f", V_pl)
  A <- build_A(V_pl); x <- equilibrium(A)
  central <- c("Central", "LymphNode", paste0(organs, "V"), paste0(fast_org, "IS"))
  grp <- list("2-cmt" = list(C = central, P = c(paste0(mid_org, "IS"), "BoneIS")),
              "3-cmt" = list(C = central, I = paste0(mid_org, "IS"), B = "BoneIS"))
  p_full <- c(organ_params, base_p, R0 = R0, ksyn = ksyn); p_full["V_central"] <- V_pl
  for (k in seq_along(doses)) {
    dm <- doses[k]
    r <- rxSolve(mod_full, p_full, ev(dm), atol = 1e-14, rtol = 1e-10)
    curves <- list(full = qss_free(r$Central / V_pl, r$Rtot))
    for (lab in names(grp)) {
      lp <- lump(A, x, V_pl, grp[[lab]]); L <- lp$L; Vc <- unname(lp$V["C"])
      pl <- c(base_p, Vc = Vc, R0_a = R0 * V_pl / Vc, ksyn_a = ksyn * V_pl / Vc)
      for (i in seq_len(nrow(L))) for (j in seq_len(ncol(L))) pl[sprintf("L%d%d", i, j)] <- L[i, j]
      rl <- rxSolve(if (lab == "2-cmt") mod_l2 else mod_l3, pl, ev(dm), atol = 1e-14, rtol = 1e-10)
      curves[[lab]] <- qss_free(rl$Ac / Vc, rl$Rtot)
    }
    curves[["Choi"]] <- choi_free[[k]]
    for (m in names(curves)) prof[[length(prof) + 1]] <- data.frame(
      plasma_L = setting, dose_mg = dm, model = m, time_h = tt, time_day = tt / 24,
      free_ug_mL = curves[[m]] * ug_per_mL)
    a <- curves$full; w <- tt >= 24 & a * ug_per_mL > 0.01            # R/18's window
    for (m in c("3-cmt", "2-cmt", "Choi")) {
      q <- curves[[m]][w] / a[w]
      devs[[length(devs) + 1]] <- data.frame(plasma_L = setting, dose_mg = dm, model = m,
        median_ratio = median(q), min_ratio = min(q), max_ratio = max(q),
        max_abs_dev_pct = 100 * max(abs(q - 1)), window_end_day = max(tt[w]) / 24)
    }
  }
}
prof <- do.call(rbind, prof); dev <- do.call(rbind, devs)
dir.create("results_summary", showWarnings = FALSE)
write.csv(prof, "results_summary/lumping_profiles.csv", row.names = FALSE)
write.csv(dev, "results_summary/lumping_deviation.csv", row.names = FALSE)

cat("\n=== R/38: free plasma conc, model / full PBPK (day 1 while full > 0.01 ug/mL) ===\n")
for (s in unique(dev$plasma_L)) {
  cat(sprintf("\nCentral plasma %s L\n", s))
  cat("  model  dose   median   range           max |dev|   window to day\n")
  d <- dev[dev$plasma_L == s, ]
  for (i in seq_len(nrow(d))) with(d[i, ], cat(sprintf("  %-5s %4d mg  %.3f   %.3f-%.3f   %6.1f%%     %5.1f\n",
    model, dose_mg, median_ratio, min_ratio, max_ratio, max_abs_dev_pct, window_end_day)))
}
m3 <- dev[dev$model == "3-cmt", ]
cat(sprintf("\n3-cmt max |dev| over all doses: %.1f%% (3.126 L), %.1f%% (1.4121 L)\n",
            max(m3$max_abs_dev_pct[m3$plasma_L == "3.1260"]), max(m3$max_abs_dev_pct[m3$plasma_L == "1.4121"])))
m2 <- dev[dev$model == "2-cmt", ]
cat(sprintf("2-cmt max |median - 1| over all doses: %.1f%% (3.126 L), %.1f%% (1.4121 L)\n",
            100 * max(abs(m2$median_ratio[m2$plasma_L == "3.1260"] - 1)),
            100 * max(abs(m2$median_ratio[m2$plasma_L == "1.4121"] - 1))))
cat("Compare with the EXPECTED block above (R/18's header).\n")
cat(sprintf("Wrote results_summary/lumping_profiles.csv (%d rows) and lumping_deviation.csv\n", nrow(prof)))
