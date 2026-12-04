# ===========================================================================
# PAPER 2 - STEP 6b EXPORT: best-of-two-starts estimates as a CSV for figures.
# Read this block first.
#
#   WHAT CHANGED: nothing in the analysis. Same inputs and the same selection
#   rule as R/33_sse_best_of_two.R; this script only writes the per-replicate
#   table that R/33 prints summaries of.
#
#   Inputs: results/step6b_v2 (R/29 random starts; R/34 for D_OR) and
#   results/step6b_v2_lowstart (Kss start 0.78; R/32, R/34 for D_OR).
#   Rule (as R/33): per job and replicate with both fits error-free,
#     a start is STUCK if its Kss ended within 1% of its starting Kss
#     (|log(est/start)| < 0.01); if exactly one start is stuck, use the
#     other; otherwise keep the lower objf (same data + model -> comparable).
#   Ridge flag (as R/33): the two starts' Kss > 20% apart (|log ratio| >
#     log 1.2) with objf < 4 apart.
#
#   Output: results_summary/step6b_best_estimates.csv, one row per job x rep:
#     job, rep, chosen_start, KA VC VP CL KINT KSS KSYN R0 (chosen fit),
#     kss_R29, objf_R29, kss_LOW, objf_LOW, stuck_R29, stuck_LOW, ridge,
#     kss_true.
#   EXPECTED: median KSS per job equals R/33: A_M1 2.22, D_M1 4.55,
#     D_M5 3.47, D_OR 2.19 (truth 1.56).
#   USAGE (project root): Rscript R/35_export_kss_table.R
# ===========================================================================

dirs <- c(R29 = "results/step6b_v2", LOW = "results/step6b_v2_lowstart")
rd <- function(d) { f <- list.files(d, pattern = "\\.rds$", full.names = TRUE); setNames(lapply(f, readRDS), basename(f)) }
A <- rd(dirs["R29"]); B <- rd(dirs["LOW"])
keys <- intersect(names(A), names(B))
cat(sprintf("Fits: R/29 %d, low-start %d, pairs with both %d\n", length(A), length(B), length(keys)))

stuck <- function(r) abs(log(r$est[["lkss"]] / r$start[["KSS"]])) < 0.01
rows <- lapply(keys, function(k) {
  a <- A[[k]]; b <- B[[k]]
  if (!is.null(a$error) || !is.null(b$error)) return(NULL)
  sa <- stuck(a); sb <- stuck(b)
  use_low <- if (sa && !sb) TRUE else if (sb && !sa) FALSE else b$objf < a$objf
  pick <- if (use_low) b else a
  est <- setNames(unname(pick$est), toupper(sub("^l", "", names(pick$est))))
  data.frame(job = a$job, rep = a$rep, chosen_start = if (use_low) "LOW" else "R29",
             as.list(est),
             kss_R29 = a$est[["lkss"]], objf_R29 = a$objf, kss_LOW = b$est[["lkss"]], objf_LOW = b$objf,
             stuck_R29 = sa, stuck_LOW = sb,
             ridge = abs(log(a$est[["lkss"]] / b$est[["lkss"]])) > log(1.2) && abs(a$objf - b$objf) < 4,
             kss_true = a$truth[["KSS"]])
})
n_err <- sum(vapply(rows, is.null, TRUE))
tab <- do.call(rbind, Filter(Negate(is.null), rows))
tab <- tab[order(tab$job, tab$rep), ]; rownames(tab) <- NULL
cat(sprintf("Rows written: %d (pairs skipped for errors: %d)\n\n", nrow(tab), n_err))

dir.create("results_summary", showWarnings = FALSE)
out <- "results_summary/step6b_best_estimates.csv"
write.csv(tab, out, row.names = FALSE)

cat("Check against R/33 (truth Kss", tab$kss_true[1], "):\n")
s <- do.call(rbind, lapply(split(tab, tab$job), function(x) data.frame(
  job = x$job[1], n = nrow(x), median_KSS = round(median(x$KSS), 2), from_LOW = sum(x$chosen_start == "LOW"),
  ridge = sum(x$ridge), any_stuck = sum(x$stuck_R29 | x$stuck_LOW), both_stuck = sum(x$stuck_R29 & x$stuck_LOW))))
print(s, row.names = FALSE)
cat("\nWrote", out, "\n")
