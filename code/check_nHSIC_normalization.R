# Side simulation for the normalization of nHSIC at lag h (Section 4.2), run from code/.
#  1) The denominator HSIC(x, x), computed from the whole series with the median
#     heuristic, does not change when the series is permuted. Hence it is a constant
#     in the permutation tests and does not affect their p-values (n <= 1000, where
#     dHSIC does not subsample for the median heuristic).
#  2) Difference between the full-series normalization used in the paper,
#        sqrt(HSIC(X_t, X_{t+h}) / HSIC(X, X)),
#     and the pairwise normalization with both kernel variances from the n - h pairs,
#        sqrt(HSIC(X_t, X_{t+h}) / sqrt(HSIC(X_t, X_t) HSIC(X_{t+h}, X_{t+h}))).
if (file.exists("r_libs_path.txt")) .libPaths(c(readLines("r_libs_path.txt")[1], .libPaths()))
suppressMessages(library(dHSIC))
set.seed(1)

x <- rnorm(300)
d0 <- dhsic(x, x)$dHSIC
dp <- replicate(20, { xp <- sample(x); dhsic(xp, xp)$dHSIC })
cat("max |scale(permuted) - scale| =", max(abs(dp - d0)), "\n\n")

gen <- function(proc, n) {
  e <- rnorm(n + 1)
  switch(proc,
         H0   = e[-1],
         MA1  = e[-1] + 0.8 * e[-(n + 1)],
         NMA1 = e[-1] + 0.8 * e[-(n + 1)]^2)
}
res <- list()
for (proc in c("H0", "MA1", "NMA1")) for (n in c(100, 200, 800)) {
  R <- if (n == 800) 100 else 300
  dd <- replicate(R, {
    x <- gen(proc, n)
    s <- dhsic(x, x)$dHSIC
    sapply(1:5, function(h) {
      a <- x[1:(n - h)]; b <- x[(1 + h):n]
      num <- dhsic(a, b)$dHSIC
      c(full = sqrt(num / s),
        pair = sqrt(num / sqrt(dhsic(a, a)$dHSIC * dhsic(b, b)$dHSIC)))
    })
  })
  full <- dd[1, , ]; pair <- dd[2, , ]
  res[[paste(proc, n)]] <- data.frame(proc = proc, n = n,
    max_full = max(full), max_pair = max(pair),
    mean_abs_diff = mean(abs(full - pair)),
    max_abs_diff  = max(abs(full - pair)),
    max_rel_diff  = max(abs(full - pair) / pair))
}
print(do.call(rbind, res), digits = 3, row.names = FALSE)
