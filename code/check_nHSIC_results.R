# Checks of the stored simulation results for nHSIC (run from code/):
#   - largest value of nHSIC at lags 1-5 (the full-series normalization does not
#     guarantee nHSIC <= 1 in finite samples)
#   - share of replications in which the H96 and BP p-values of HSIC and nHSIC
#     coincide (for information only: the HSIC row squares HSIC again, so the two
#     statistics are not proportional)
# Usage: Rscript check_nHSIC_results.R [results_dir]
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "../results/original"
fs <- list.files(res_dir, "^Simu.*[.]txt$", full.names = TRUE)
fs <- fs[!grepl("SimuWeak", fs)]
out <- do.call(rbind, lapply(fs, function(f) {
  r <- read.table(f, header = TRUE)
  rt <- rep(1:14, length.out = nrow(r))   # blocks of 14 rows: lags 1-5, FP, H96, BP, ...
  lag <- rt <= 5
  data.frame(file = basename(f),
             max_nHSIC = max(r$nHSIC[lag], na.rm = TRUE),
             n_gt1 = sum(r$nHSIC[lag] > 1, na.rm = TRUE),
             H96_equal = mean(abs(r$HSIC[rt == 7] - r$nHSIC[rt == 7]) < 1e-12, na.rm = TRUE),
             BP_equal  = mean(abs(r$HSIC[rt == 8] - r$nHSIC[rt == 8]) < 1e-12, na.rm = TRUE))
}))
print(out, digits = 3, row.names = FALSE)
cat("\nOverall maximum of nHSIC:", max(out$max_nHSIC), "\n")
