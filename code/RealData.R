################################################################################
## Real data example (revision, Reviewer 2 point 4e)
##
## Daily log-returns (in %) of the S&P 500 index from 2019-01-01 to 2021-12-31,
## a period that contains the COVID-19 crash of March 2020. Such returns show
## little linear autocorrelation, clear volatility clustering and isolated
## extreme observations.
##
## All tests of the simulation study are applied to the raw returns (not to
## model residuals, so that the permutation tests remain exact under the
## i.i.d. null), together with the McLeod-Li test. The same is repeated on the
## pre-COVID period 2019-01-01 to 2020-01-31 as a comparison.
##
## n is about 756 < 1000 for the full period, so dHSIC's median heuristic uses
## all observations (for n > 1000, dHSIC computes the median on a random
## subsample of 1000 points; the bandwidth should then be computed directly and
## passed with kernel = "gaussian.fixed").
##
## Data: Yahoo Finance via quantmod (needs internet access). The data are
## saved as SP500.csv (columns Date, Close) and read from there in later runs.
## On computing clusters without internet access on the compute nodes, the
## data can be downloaded first with
##   Rscript RealData.R download
##
## Usage: Rscript RealData.R [download | b]   (default b = 2000)
## Output: RealData_pvalues.txt, RealData_dependogram.txt, RealData_returns.pdf
## Runtime with b = 2000: about 2-3 hours on one core (from the weak-signal runs:
## about 8 min per series at n = 200, and the cost grows roughly
## quadratically in n); use b = 499 for a first look.
################################################################################

source("functions_tests.R")
args <- commandArgs(trailingOnly = TRUE)
b <- if (length(args) >= 1 && args[1] != "download") as.integer(args[1]) else 2000

## ---- data --------------------------------------------------------------------
if (!file.exists("SP500.csv")) {
  sp <- quantmod::getSymbols("^GSPC", src = "yahoo", from = "2019-01-01",
                             to = "2021-12-31", auto.assign = FALSE)
  write.csv(data.frame(Date = zoo::index(sp), Close = as.numeric(quantmod::Cl(sp))),
            "SP500.csv", row.names = FALSE)
  cat("Saved SP500.csv with", nrow(sp), "trading days\n")
}
if (length(args) >= 1 && args[1] == "download") quit(save = "no")
sp <- read.csv("SP500.csv")
price <- sp$Close; dates <- as.Date(sp$Date)
ret   <- 100 * diff(log(price))
dates <- dates[-1]
periods <- list(full     = dates >= as.Date("2019-01-01"),
                preCOVID = dates <= as.Date("2020-01-31"))

pdf("RealData_returns.pdf", width = 8, height = 3)
par(mar = c(4, 4, 1, 1))
plot(dates, ret, type = "l", xlab = "", ylab = "log-return (%)")
abline(v = as.Date("2020-01-31"), lty = 2, col = "grey50")
dev.off()

## ---- tests -------------------------------------------------------------------
names_methods <- c("corr","dCor","dCor + bowl","dCor + biloop","GK: Qn","median corr",
                   "trimmed corr","multi: MCD","Huber","Spearman rank","filter",
                   "xi-corr","HSIC","nHSIC","MIC")
pv_out <- list(); dep_out <- list()
for (pr in names(periods)) {
  x <- as.matrix(ret[periods[[pr]]])      # the functions expect a one-column matrix, as in the simulations
  n <- length(x)
  if (n > 1000) warning("n > 1000: dHSIC median heuristic uses a random subsample")
  set.seed(1)
  res <- big_function(x, b = b)            # rows: lag 1-5, FP, H96, BP, ..., n
  ## FP test for the dCor variants, H96 for all others (as in the paper)
  p_main <- ifelse(is.na(unlist(res["FP_stat", ])), unlist(res["H96_stat", ]),
                   unlist(res["FP_stat", ]))
  pv <- data.frame(period = pr, n = n, method = names_methods,
                   p_value = correct_pvalue(p_main, b),
                   p_value_BP = correct_pvalue(unlist(res["BP_stat", ]), b))
  ml <- mcleodli_test(as.numeric(x), b)
  pv <- rbind(pv, data.frame(period = pr, n = n, method = "McLeod-Li",
                             p_value = correct_pvalue(ml["p_perm_LB"], b),
                             p_value_BP = NA))
  pv_out[[pr]] <- pv
  dep <- data.frame(period = pr, lag = 1:5, as.matrix(res[1:5, ]))
  colnames(dep)[-(1:2)] <- names_methods
  dep_out[[pr]] <- dep
  cat("\n", pr, " (n = ", n, ")\n", sep = ""); print(pv[, c("method", "p_value")], row.names = FALSE)
}
write.table(do.call(rbind, pv_out), "RealData_pvalues.txt", row.names = FALSE)
write.table(do.call(rbind, dep_out), "RealData_dependogram.txt", row.names = FALSE)
