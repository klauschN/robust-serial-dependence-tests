################################################################################
## Weak-signal power curves (revision, Reviewer 2 point 4d)
##
## Same tests and settings as new_SimuMA1.R / new_SimuAR1.R, but
##  - the MA/AR coefficient and n are command-line arguments, so that each
##    setting can be submitted as a separate job (e.g. a Slurm array),
##  - only clean data and isolated outliers are simulated (no patchy outliers),
##    which saves one third of the computing time.
##
## Usage (inside an MPI job):
##   Rscript new_SimuWeak.R <process> <coef> <n> [m] [b]
##   process: "MA1" or "AR1";  coef: e.g. 0.1;  n: e.g. 200
##   m: number of replications (default 1000); b: permutations (default 2000)
## Output: SimuWeak_<process>_c<coef>_n<n>.txt, in the same format as the
## original result files, but with 28 rows per replication (14 clean, 14 iso).
##
## Seeds are set to the replication number as in the original scripts.
## coef = 0 is i.i.d. data and gives the empirical size.
################################################################################

source("functions_tests.R")

args <- commandArgs(trailingOnly = TRUE)
process <- if (length(args) >= 1) args[1] else "MA1"
coef    <- if (length(args) >= 2) as.numeric(args[2]) else 0.2
n       <- if (length(args) >= 3) as.integer(args[3]) else 200
m       <- if (length(args) >= 4) as.integer(args[4]) else 1000
b       <- if (length(args) >= 5) as.integer(args[5]) else 2000
stopifnot(process %in% c("MA1", "AR1"))

single_run_weak <- function(n, b, process, coef)
{
  n_outl <- 0.1*n
  a <- 10 # for sd of outliers
  if (process == "MA1") {
    var_x <- gamma_0(0, coef, 1)
    model <- list(ma = coef)
  } else {
    var_x <- gamma_0(coef, 0, 1)
    model <- list(ar = coef)
  }
  if (coef == 0) model <- list()   # arima.sim does not accept a zero AR coefficient list
  x_clean <- as.matrix(arima.sim(model = model, n = n, rand.gen = function(n){rnorm(n)}))
  x_iso <- x_clean
  x_iso[sample(n,n_outl)] <- rnorm(n_outl,mean = 0,sd = sqrt(var_x*a^2))
  clean <- big_function(x=x_clean,b=b)
  iso <- big_function(x=x_iso,b=b)
  clean$contamination <- "clean"
  iso$contamination <- "isolated"
  out <- rbind(clean,iso)
  out$process <- process
  out$coef <- coef
  out
}

library(doMPI)

Simu <- function(m, n, b, process, coef) {
  cl <- startMPIcluster()
  registerDoMPI(cl)
  results <- foreach(i = icount(m), .combine = "rbind",
                     .packages = c("cellWise","energy","dCovTS","robts","Rfast","Rfast2",
                                   "robustbase","XICOR","dHSIC","minerva"),
                     .export = c("single_run_weak", "bowl", "biloop", "trimcor",
                                 "mediancor", "Hubercor", "Spearmancor", "filtercor",
                                 "ADCF_rob_dCor", "ADCF_specified_corrfunction",
                                 "rho_1_n", "gamma_1_n", "All_tests", "big_function",
                                 "gamma_0")) %dopar% {
                                   set.seed(i)
                                   single_run_weak(n = n, b = b, process = process, coef = coef)
                                 }
  closeCluster(cl)
  results
}

res <- Simu(m = m, n = n, b = b, process = process, coef = coef)
write.table(res, file = sprintf("SimuWeak_%s_c%.2f_n%d.txt", process, coef, n), row.names = FALSE)

mpi.quit()
