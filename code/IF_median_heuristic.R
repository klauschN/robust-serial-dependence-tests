################################################################################
## Influence functions of HSIC and normalized HSIC (nHSIC) with Gaussian kernels:
## fixed bandwidth versus median heuristic bandwidth.
##
## Implements Propositions 1-3 of
##   Leyder & Nordhausen, "Robust Tests for Serial Dependence Based on Modern
##   Dependence Measures" (revised version).
##
## F is the bivariate normal distribution with standard normal margins and
## correlation rho. All population quantities are computed in closed form, using
## the Gaussian integral
##   E[exp(-1/2 (z - mu)' Q (z - mu))] = |I + S Q|^(-1/2) exp(-1/2 mu' (S + Q^-1)^-1 mu)
## for z ~ N(0, S), which also holds for singular S (needed for HSIC(X, X)).
##
## Median heuristic as in the dHSIC package (version 2.2):
##   bandwidth = sqrt(median(|X_i - X_j|^2) / 2) = median(|X_i - X_j|) / sqrt(2),
##   kernel    = exp(-|x - x'|^2 / (2 bandwidth^2)),
## i.e. ell = c * m_X with c = 1/sqrt(2) and m_X the median of |X - X'|.
##
## Output: ../figures/Figure_IF_median.pdf (influence functions); run from code/.
## Set CHECK <- TRUE to compare the formulas with finite-sample difference
## quotients computed with dHSIC (requires the dHSIC package).
################################################################################

rho   <- 0.6           # correlation of the bivariate normal model
cmed  <- 1 / sqrt(2)   # median heuristic constant (dHSIC convention)
CHECK <- TRUE

Sigma  <- matrix(c(1, rho, rho, 1), 2, 2)   # covariance of (X, Y)
SigmaX <- matrix(1, 2, 2)                   # covariance of (X, X), singular

## ---------------------------------------------------------------------------
## Gaussian integral E[exp(-1/2 (z - mu)' Q (z - mu))], z ~ N(0, S), Q diagonal
## ---------------------------------------------------------------------------
gauss_int <- function(S, q, mu = c(0, 0)) {
  Q <- diag(q, nrow = length(q))
  det_term <- det(diag(length(q)) + S %*% Q)^(-1/2)
  M <- solve(S + diag(1 / q, nrow = length(q)))
  det_term * exp(-0.5 * drop(t(mu) %*% M %*% mu))
}

## g(u) = E[k(u, X)] for X ~ N(0, 1) and Gaussian kernel with bandwidth ell
g_fun <- function(u, ell) ell / sqrt(ell^2 + 1) * exp(-u^2 / (2 * (ell^2 + 1)))

## ---------------------------------------------------------------------------
## Population HSIC = A - 2D + BC for a pair with covariance S and
## bandwidths (lx, ly). Margins are standard normal.
## ---------------------------------------------------------------------------
hsic_parts <- function(S, lx, ly) {
  ax <- lx / sqrt(lx^2 + 1); ay <- ly / sqrt(ly^2 + 1)
  A <- gauss_int(2 * S, c(1 / lx^2, 1 / ly^2))                    # E k(X,X') k(Y,Y')
  B <- lx / sqrt(lx^2 + 2)                                        # E k(X,X')
  C <- ly / sqrt(ly^2 + 2)                                        # E k(Y,Y')
  D <- ax * ay * gauss_int(S, c(1 / (lx^2 + 1), 1 / (ly^2 + 1)))  # E g(X) g(Y)
  list(A = A, B = B, C = C, D = D, HSIC = A - 2 * D + B * C)
}
hsic_pop <- function(S, lx, ly) hsic_parts(S, lx, ly)$HSIC

## ---------------------------------------------------------------------------
## Influence function of HSIC with fixed bandwidths (Proposition 1), written as
##   2E[k(X,s)k(Y,t)] - 2E[k(X,s)g(Y)] - 2E[g(X)k(Y,t)] - 2g(s)g(t)
##   + 2C g(s) + 2B g(t) - 2A + 6D - 4BC
## (see the proof of Proposition 1 in the appendix).
## ---------------------------------------------------------------------------
if_hsic_fixed <- function(s, t, S, lx, ly) {
  p  <- hsic_parts(S, lx, ly)
  ax <- lx / sqrt(lx^2 + 1); ay <- ly / sqrt(ly^2 + 1)
  Ekk  <- gauss_int(S, c(1 / lx^2, 1 / ly^2), c(s, t))
  Ekg  <- ay * gauss_int(S, c(1 / lx^2, 1 / (ly^2 + 1)), c(s, 0))
  Egk  <- ax * gauss_int(S, c(1 / (lx^2 + 1), 1 / ly^2), c(0, t))
  gs <- g_fun(s, lx); gt <- g_fun(t, ly)
  2 * Ekk - 2 * Ekg - 2 * Egk - 2 * gs * gt + 2 * p$C * gs + 2 * p$B * gt -
    2 * p$A + 6 * p$D - 4 * p$B * p$C
}

## ---------------------------------------------------------------------------
## Median of D = |X - X'| (X - X' ~ N(0, 2)), its density, and the
## influence function psi(s) of the median (Proposition 3)
## ---------------------------------------------------------------------------
m_med <- sqrt(2) * qnorm(0.75)
f_D   <- 2 * dnorm(m_med, sd = sqrt(2))
psi   <- function(s) (1 - 2 * (pnorm(s + m_med) - pnorm(s - m_med))) / f_D
ell   <- cmed * m_med   # population median heuristic bandwidth (= qnorm(0.75))

## Derivatives of HSIC with respect to the bandwidths (central differences of
## the closed form; these equal HSIC with the derivative kernel, see Step 2 of
## the proof of Proposition 3)
dl <- 1e-5
dH_dlx <- (hsic_pop(Sigma, ell + dl, ell) - hsic_pop(Sigma, ell - dl, ell)) / (2 * dl)
dH_dly <- (hsic_pop(Sigma, ell, ell + dl) - hsic_pop(Sigma, ell, ell - dl)) / (2 * dl)
dHX_dl <- (hsic_pop(SigmaX, ell + dl, ell + dl) - hsic_pop(SigmaX, ell - dl, ell - dl)) / (2 * dl)

H  <- hsic_pop(Sigma,  ell, ell)
HX <- hsic_pop(SigmaX, ell, ell)   # = HSIC(Y, Y) since the margins are equal
HY <- HX
R  <- H / sqrt(HX * HY)            # nHSIC^2

## ---------------------------------------------------------------------------
## Influence functions (Propositions 1-3); median = TRUE adds the bandwidth terms
## ---------------------------------------------------------------------------
if_hsic <- function(s, t, median = FALSE) {
  val <- if_hsic_fixed(s, t, Sigma, ell, ell)
  if (median) val <- val + cmed * dH_dlx * psi(s) + cmed * dH_dly * psi(t)
  val
}
if_hsic_xx <- function(s, median = FALSE) {   # influence function of HSIC(X, X)
  val <- if_hsic_fixed(s, s, SigmaX, ell, ell)
  if (median) val <- val + cmed * dHX_dl * psi(s)
  val
}
if_nhsic2 <- function(s, t, median = FALSE) {
  if_hsic(s, t, median) / sqrt(HX * HY) -
    R / 2 * (if_hsic_xx(s, median) / HX + if_hsic_xx(t, median) / HY)
}
if_nhsic <- function(s, t, median = FALSE) if_nhsic2(s, t, median) / (2 * sqrt(R))

## ---------------------------------------------------------------------------
## Optional check against finite samples: append m copies of (s, t) to a large
## sample from F and compare the difference quotient of the empirical
## (V-statistic) HSIC with the formula. The empirical HSIC is computed here
## directly, with the median taken over all pairs. dHSIC is not used for this
## check because, for n > 1000, it computes the median heuristic on a random
## subsample of 1000 observations, which makes the bandwidth random.
## ---------------------------------------------------------------------------
if (CHECK) {
  set.seed(2024)
  n <- 3000; m <- 2; eps <- m / (n + m)
  Z <- matrix(rnorm(2 * n), n, 2) %*% chol(Sigma)
  cgram <- function(x, bw) {            # centered Gaussian Gram matrix
    K <- exp(-as.matrix(dist(x))^2 / (2 * bw^2))
    K <- sweep(K, 1, rowMeans(K)); sweep(K, 2, colMeans(K))
  }
  med_bw <- function(x) cmed * median(dist(x))
  nhsic_emp <- function(x, y, median) {
    bx <- if (median) med_bw(x) else ell
    by <- if (median) med_bw(y) else ell
    Kx <- cgram(x, bx); Ky <- cgram(y, by); nn <- length(x)
    h <- sum(Kx * Ky) / nn^2; hx <- sum(Kx^2) / nn^2; hy <- sum(Ky^2) / nn^2
    c(HSIC = h, nHSIC = sqrt(h / sqrt(hx * hy)))
  }
  base <- list(fixed = nhsic_emp(Z[, 1], Z[, 2], FALSE),
               med   = nhsic_emp(Z[, 1], Z[, 2], TRUE))
  cat(sprintf("Population HSIC = %.5f (sample: %.5f), nHSIC = %.5f (sample: %.5f)\n",
              H, base$med["HSIC"], sqrt(R), base$med["nHSIC"]))
  cat("\n   s     t  bandwidth   measure   formula   sample\n")
  for (pt in list(c(0, 0), c(1.5, 1.5), c(3, -3), c(6, 6))) {
    Zc <- rbind(Z, matrix(pt, m, 2, byrow = TRUE))
    for (med in c(FALSE, TRUE)) {
      cont <- nhsic_emp(Zc[, 1], Zc[, 2], med)
      dq <- (cont - base[[if (med) "med" else "fixed"]]) / eps
      fo <- c(if_hsic(pt[1], pt[2], med), if_nhsic(pt[1], pt[2], med))
      for (j in 1:2)
        cat(sprintf("%5.1f %5.1f  %-9s  %-7s  %8.4f %8.4f\n", pt[1], pt[2],
                    if (med) "median" else "fixed", names(dq)[j], fo[j], dq[j]))
    }
  }
}

## ---------------------------------------------------------------------------
## Figure: rows HSIC / nHSIC, columns contamination at (s, s) and (s, -s)
## ---------------------------------------------------------------------------
sgrid <- seq(-6, 6, length.out = 301)
curves <- function(fun, sign) {
  cbind(fixed  = sapply(sgrid, function(s) fun(s, sign * s, FALSE)),
        median = sapply(sgrid, function(s) fun(s, sign * s, TRUE)))
}
panels <- list(
  list(fun = if_hsic,  sign =  1, main = "HSIC, (s,t) = (s,s)",   leg = "topright"),
  list(fun = if_hsic,  sign = -1, main = "HSIC, (s,t) = (s,-s)",  leg = "bottomright"),
  list(fun = if_nhsic, sign =  1, main = "nHSIC, (s,t) = (s,s)",  leg = "topright"),
  list(fun = if_nhsic, sign = -1, main = "nHSIC, (s,t) = (s,-s)", leg = "bottomright"))

pdf("../figures/Figure_IF_median.pdf", width = 9, height = 7.5)
par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.2, 1))
for (p in panels) {
  y <- curves(p$fun, p$sign)
  matplot(sgrid, y, type = "l", lty = c(1, 2), lwd = 2,
          col = c("orange", "black"), xlab = "s", ylab = "IF", main = p$main)
  abline(h = 0, col = "grey70", lty = 3)
  legend(p$leg, c("fixed bandwidth", "median heuristic"), lty = c(1, 2),
         lwd = 2, col = c("orange", "black"), bty = "n", cex = 0.8)
}
dev.off()

## Limits for distant outliers (s -> +infinity along (s, s))
cat(sprintf("\nLimit of IF for HSIC  along (s,s): fixed %.4f, median %.4f\n",
            if_hsic(50, 50, FALSE), if_hsic(50, 50, TRUE)))
cat(sprintf("Limit of IF for nHSIC along (s,s): fixed %.4f, median %.4f\n",
            if_nhsic(50, 50, FALSE), if_nhsic(50, 50, TRUE)))
cat(sprintf("Population bandwidth ell(F) = %.4f, HSIC = %.5f, nHSIC = %.5f\n",
            ell, H, sqrt(R)))
