################################################################################
## Limits of the influence functions in Figures 3-4 (and Figure 2, fixed
## bandwidth) as the contamination point moves to infinity.
##
## F = bivariate normal, standard normal margins, correlation rho = 0.6.
## Contamination at (s, s) and (s, -s).
##
## Generic form (Leyder et al.; Proposition 1): for a "distance" d (|.| for dCov,
## the Gaussian kernel for HSIC; the sign convention does not matter),
##   T      = E d(X,X')d(Y,Y') + E d(X,X') E d(Y,Y') - 2 E d(X,X')d(Y,Y'')
##   IF_T   = -2 T + 2 cov( d(X,a) - d(X,X'), d(Y,b) - d(Y,Y'') ),
## with a, b the (transformed) contamination point. Normalized versions:
##   IF(R^2) = IF_T / sqrt(VX VY) - R^2/2 (IF_VX / VX + IF_VY / VY),
##   IF(R)   = IF(R^2) / (2 R).
## Expectations are computed by Monte Carlo with common random numbers.
##
## Bowl and biloop: the population standardization is location 0, scale 1
## (consistent M and MCD estimators at the normal). Both transformations map
## +-infinity to the same point as 0, so their limits equal the IF at s = 0.
## For the Gaussian kernel, k(x, s) -> 0 as |s| -> infinity, so the limit is
## obtained with d(X, a) = 0.
##
## Run from code/: Rscript check_IF_limits.R
################################################################################
set.seed(as.numeric(Sys.getenv("IFSEED", "2026")))
rho <- 0.6
N <- as.numeric(Sys.getenv("IFN", "2e6"))

## population versions of the transformations (no estimation of loc/scale)
bowl_pop <- function(x, alpha = 0.9975) {
  q <- sqrt(qchisq(alpha, df = 1)); u <- tanh(abs(x) / q)
  cbind(10 * u^2 * (1 - u)^2 * x, 10 * u^6 * (1 - u)^2)
}
biloop_pop <- function(x, c1 = 4, c2 = 4) {
  z <- tanh(x / c1); neg <- z < 0
  xa <- ifelse(neg, -cos(2 * pi * (z - 0.5)) - 1, cos(2 * pi * (z + 0.5)) + 1)
  cbind(c2 * xa, sin(2 * pi * z))
}
id_pop <- function(x) cbind(x)

nrm <- function(M) sqrt(rowSums(M^2))

## draws: (X, Y), X', Y' (copy of the pair), Y'' (independent)
Z  <- MASS::mvrnorm(N, c(0, 0), matrix(c(1, rho, rho, 1), 2))
Z1 <- MASS::mvrnorm(N, c(0, 0), matrix(c(1, rho, rho, 1), 2))
X <- Z[, 1]; Y <- Z[, 2]; X1 <- Z1[, 1]; Y1 <- Z1[, 2]
X2 <- rnorm(N); Y2 <- rnorm(N)

make_method <- function(type) {
  if (type == "HSIC") {
    dfun <- function(A, B) exp(-rowSums((A - B)^2) / 2)   # Gaussian kernel, ell = 1
    tr <- id_pop
  } else {
    dfun <- function(A, B) nrm(A - B)
    tr <- switch(type, dCov = id_pop, bowl = bowl_pop, biloop = biloop_pop)
  }
  tX <- tr(X); tY <- tr(Y); tX1 <- tr(X1); tY1 <- tr(Y1); tX2 <- tr(X2); tY2 <- tr(Y2)
  dXX1 <- dfun(tX, tX1); dYY1 <- dfun(tY, tY1); dYY2 <- dfun(tY, tY2); dXX2 <- dfun(tX, tX2)
  Tval <- function(d1, d2, d3) mean(d1 * d2) + mean(d1) * mean(d2) - 2 * mean(d1 * d3)
  T  <- Tval(dXX1, dYY1, dYY2)
  VX <- Tval(dXX1, dXX1, dXX2)                        # dVar^2 / HSIC(X, X)
  VY <- Tval(dYY1, dYY1, dYY2)
  IFfun <- function(a, b) {   # a, b: transformed points (1-row matrices) or NULL = infinity
    dXa <- if (is.null(a)) 0 else dfun(tX, a[rep(1, N), , drop = FALSE])
    dYb <- if (is.null(b)) 0 else dfun(tY, b[rep(1, N), , drop = FALSE])
    U <- dXa - dXX1; V <- dYb - dYY2; UX <- dXa - dXX2; VY2 <- dYb - dYY1
    IFT  <- -2 * T  + 2 * cov(U, V)
    IFVX <- -2 * VX + 2 * cov(U, UX)
    IFVY <- -2 * VY + 2 * cov(V, VY2)
    R2 <- T / sqrt(VX * VY)
    IFR2 <- IFT / sqrt(VX * VY) - R2 / 2 * (IFVX / VX + IFVY / VY)
    c(cov = IFT, cor = IFR2 / (2 * sqrt(R2)))
  }
  list(tr = tr, IF = IFfun, inf_is_null = type == "HSIC")
}

grid <- seq(-10, 10, by = 0.25)
out <- list()
for (type in c("dCov", "bowl", "biloop", "HSIC")) {
  m <- make_method(type)
  for (dir in c(1, -1)) {
    vals <- t(sapply(grid, function(s) m$IF(m$tr(s), m$tr(dir * s))))
    lim <- if (type == "dCov") c(cov = NA, cor = NA) else if (m$inf_is_null) m$IF(NULL, NULL) else m$IF(m$tr(0), m$tr(0))
    for (what in c("cov", "cor")) {
      out[[length(out) + 1]] <- data.frame(
        method = type, measure = what, direction = if (dir == 1) "(s,s)" else "(s,-s)",
        gross_error_sens = max(abs(vals[, what])),
        IF_at_s10 = vals[grid == 10, what],
        limit = unname(lim[what]),
        limit_rel = unname(lim[what]) / max(abs(vals[, what])))
    }
  }
}
res <- do.call(rbind, out)
res$method <- ifelse(res$method == "HSIC",
                     ifelse(res$measure == "cov", "HSIC (ell=1)", "nHSIC (ell=1)"),
                     paste0(ifelse(res$measure == "cov", "dCov^2", "dCor"),
                            ifelse(res$method == "dCov", "", paste0(" + ", res$method))))
print(res[, -2], digits = 3, row.names = FALSE)

## ---- closed-form limits for the Gaussian kernel with ell = 1 -------------------
## As |s|,|t| -> infinity, k(X,s), k(Y,t) -> 0 and (notation of the proof of
## Proposition 1 in Appendix A)
##   IF(HSIC)   -> -2A + 6D - 4BC,
##   IF(nHSIC^2)-> 2(D - BC)/H_XX - 2 nHSIC^2 Var(g(X))/H_XX   (equal margins).
gauss_int <- function(S, q, mu = c(0, 0)) {
  Q <- diag(q, nrow = length(q))
  det(diag(length(q)) + S %*% Q)^(-1/2) *
    exp(-0.5 * drop(t(mu) %*% solve(S + diag(1 / q, nrow = length(q))) %*% mu))
}
S <- matrix(c(1, rho, rho, 1), 2); l <- 1; a <- l / sqrt(l^2 + 1)
A <- gauss_int(2 * S, c(1 / l^2, 1 / l^2)); B <- C <- l / sqrt(l^2 + 2)
D <- a^2 * gauss_int(S, c(1 / (l^2 + 1), 1 / (l^2 + 1)))
H <- A - 2 * D + B * C
Hxx <- 1 / sqrt(1 + 4 / l^2) - 2 * a^2 / sqrt(1 + 2 / (l^2 + 1)) + B^2
Varg <- a^2 / sqrt(1 + 2 / (l^2 + 1)) - B^2
n2 <- H / Hxx
cat("\nClosed form (ell = 1): limit IF(HSIC) =", round(-2 * A + 6 * D - 4 * B * C, 4),
    "; limit IF(nHSIC) =", round((2 * (D - B * C) / Hxx - 2 * n2 * Varg / Hxx) / (2 * sqrt(n2)), 4), "\n")
