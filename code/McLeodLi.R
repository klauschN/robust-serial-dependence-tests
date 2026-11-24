################################################################################
## McLeod-Li benchmark (revision, Reviewer 2 point 4d: fair comparison)
##
## The McLeod-Li test applies a portmanteau test to the squared (centered)
## observations and is the standard test for ARCH/GARCH-type dependence.
##
## This script regenerates EXACTLY the data sets of the original simulations:
## set.seed(i) and the same random number calls, in the same order, as
## single_run() in new_Simu<setting>.R. The McLeod-Li p-values can therefore be
## merged replication by replication with the existing result files.
## Exception: GARCH11 with n = 1600 was run with separate scripts for clean and
## isolated data, so those data sets are new draws from the same model.
##
## For comparability with the other tests, the same number of lags
## p = floor(n^(2/5)) is used, and two statistics are computed:
##   LB : n(n+2) sum_{h=1}^{p} rho_y(h)^2 / (n-h)   (original McLeod-Li form)
##   H96: n sum_{h=1}^{p-1} (1-h/p)^2 rho_y(h)^2    (Bartlett weights as in H96)
## with y_t = (x_t - mean(x))^2. p-values are obtained by permutation
## (stored as #{T_b >= T_obs}/b, as in All_tests(); see correct_pvalue() in
## functions_tests.R) and, for LB, also from the asymptotic chi^2_p limit.
##
## Runs on a laptop: the permutation distribution is computed in one matrix
## operation, since mean(x) and sum((y - mean(y))^2) do not change under
## permutation.
##
## Usage: Rscript McLeodLi.R [settings] [samplesizes] [m] [b] [cores]
##   e.g. Rscript McLeodLi.R GARCH11,NMA1,H0 100,200,400,800 1000 2000
## Output: McLeodLi_<setting>_n<n>.txt with one row per replication and
## contamination type.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
settings    <- if (length(args) >= 1) strsplit(args[1], ",")[[1]] else c("GARCH11", "NMA1", "H0")
samplesizes <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else c(100, 200, 400, 800)
m           <- if (length(args) >= 3) as.integer(args[3]) else 1000
b           <- if (length(args) >= 4) as.integer(args[4]) else 2000
ncores      <- if (length(args) >= 5) as.integer(args[5]) else max(1, parallel::detectCores() - 1)

gamma_0 <- function(c_ar,c_ma,sd){sd^2*(1 + c_ma^2 + 2*c_ar*c_ma)/(1-c_ar^2)}
gamma_0_ARCH11 <- function(sd0,alfa,beta){sd0^2/(1-alfa-beta)}

## Data generation, copied line by line from single_run() in new_Simu<setting>.R
generate_data <- function(setting, n) {
  n_outl <- 0.1*n
  a <- 10
  if (setting == "MA1") {
    v <- gamma_0(0,0.4,1)
    x_clean <- as.matrix(arima.sim(model = list(ma = c(0.4)), n = n, rand.gen = function(n){rnorm(n)}))
  } else if (setting == "AR1") {
    v <- gamma_0(0.4,0,1)
    x_clean <- as.matrix(arima.sim(model = list(ar = c(0.4)), n = n, rand.gen = function(n){rnorm(n)}))
  } else if (setting == "ARMA11") {
    v <- gamma_0(0.8,-0.4,1)
    x_clean <- as.matrix(arima.sim(model = list(ar = c(0.8), ma = c(-0.4)), n = n, rand.gen = function(n){rnorm(n)}))
  } else if (setting == "GARCH11") {
    spec = fGarch::garchSpec(model = list(alpha = 0.1, beta = 0.85, omega = 0.05^2))
    v <- gamma_0_ARCH11(0.05,0.1,0.85)
    x_clean <- as.matrix(fGarch::garchSim(spec, n = n),ncol=1)
  } else if (setting == "NMA1") {
    v <- 1
    e = rnorm(n+1)
    x_clean <- matrix(e[1:n]*e[2:(n+1)],ncol=1)
  } else if (setting == "H0") {
    v <- 1
    x_clean <- as.matrix(rnorm(n))
  } else stop("unknown setting")
  x_iso <- x_clean
  x_pat <- x_clean
  start_pat <- sample(1:(n-n_outl+1),1)
  x_iso[sample(n,n_outl)] <- rnorm(n_outl,mean = 0,sd = sqrt(v*a^2))
  x_pat[start_pat:(start_pat+n_outl-1)] <-  x_pat[start_pat:(start_pat+n_outl-1)] + rnorm(1,mean = 0,sd = sqrt(v*a^2))
  list(clean = as.numeric(x_clean), isolated = as.numeric(x_iso), patchy = as.numeric(x_pat))
}

## mcleodli_stats() and mcleodli_test() are defined in functions_tests.R
source("functions_tests.R")

run_one <- function(i, setting, n, b) {
  set.seed(i)
  dat <- generate_data(setting, n)
  ## permutations use a separate stream so they do not depend on the data draws
  set.seed(100000 + i)
  do.call(rbind, lapply(names(dat), function(ct) {
    data.frame(rep = i, setting = setting, n = n, contamination = ct,
               t(mcleodli_test(dat[[ct]], b)))
  }))
}

## Linux: forked workers with mclapply, which need no socket connections
## (R allows at most 128) and inherit the package library. Windows: PSOCK cluster.
library(parallel)
ncores <- min(ncores, 120)
if (.Platform$OS.type == "unix") {
  par_apply <- function(X, FUN, ...) mclapply(X, FUN, ..., mc.cores = ncores)
} else {
  cl <- makeCluster(ncores)
  invisible(clusterCall(cl, function(p) .libPaths(p), .libPaths()))   # project library on the workers
  clusterExport(cl, c("generate_data", "mcleodli_stats", "mcleodli_test", "run_one",
                      "gamma_0", "gamma_0_ARCH11"))
  par_apply <- function(X, FUN, ...) parLapply(cl, X, FUN, ...)
}
cat("Using", ncores, "cores\n")
for (setting in settings) {
  for (n in samplesizes) {
    res <- do.call(rbind, par_apply(1:m, run_one, setting = setting, n = n, b = b))
    write.table(res, file = sprintf("McLeodLi_%s_n%d.txt", setting, n), row.names = FALSE)
    rr <- aggregate(cbind(p_perm_LB, p_perm_H96, p_asym_LB) ~ contamination, data = res,
                    FUN = function(p) mean(p < 0.05))
    cat(sprintf("\n%s, n = %d: rejection rates at 5%%\n", setting, n)); print(rr, row.names = FALSE)
  }
}
if (exists("cl")) stopCluster(cl)
