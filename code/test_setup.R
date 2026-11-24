################################################################################
## Quick serial check (no MPI) that all tests run with the installed packages:
## one short MA(1) series with n = 100 and b = 99 permutations.
## Takes a few minutes, mostly for MIC.
################################################################################

source("functions_tests.R")   # also sets the package library from r_libs_path.txt

set.seed(1)
x <- as.matrix(arima.sim(model = list(ma = 0.4), n = 100))
t0 <- Sys.time()
res <- big_function(x, b = 99)
print(round(as.matrix(res[1:7, ]), 3))
cat("\nmcleodli_test:\n"); print(mcleodli_test(as.numeric(x), b = 99))
cat("\nTime for one series with b = 99:", format(Sys.time() - t0), "\n")
cat("OK: all tests ran.\n")
