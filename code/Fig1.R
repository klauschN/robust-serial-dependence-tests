################################################################################
## Figure 1: the biloop and bowl transformations of univariate data.
## Run from code/; the figures are written to ../figures/.
## Requires the package viridisLite.
################################################################################

bowl5 <- function(x, alpha = 0.9975) {
  x <- as.matrix(x)
  xnorm = sqrt(rowSums(x^2))
  q = sqrt(qchisq(alpha,df=ncol(x)))
  u = tanh(xnorm / q)
  xx = 10*u^2*(1-u)^2*x
  y = 10*u^6*(1-u)^2
  cbind(xx,y)
}

bilooptransf = function(X){
  twocircles = function(x){
    ipos = which(x < 0)
    xax = x
    xax[ipos]  = -cos(2*pi*(x[ipos]-0.5)) - 1
    xax[-ipos] = cos(2*pi*(x[-ipos]+0.5)) + 1
    yax = sin(2*pi*x)
    cbind(xax,yax)
  }
  transfunif = function(x, c1, c2){
    xx = tanh(scale(x, 0, c1))
    xx = twocircles(xx)
    xx[,1] = c2*xx[,1]
    xx
  }
  n = NROW(X)
  p = NCOL(X)
  XX = matrix(0,nrow = n, ncol = 2*p)
  if (p == 1){
    XX = transfunif(X, 4, 4)
  } else {
    for(i in 1:p){
      XX[,c((2*i-1),2*i)] = transfunif(X[,i], 4, 4)
    }
  }
  XX
}

n <- 1000
alpha <- 3  # larger values = more points near borders
u <- seq(0, 1, length.out = n)
x_vals <- qnorm((u^alpha) / (u^alpha + (1 - u)^alpha))[5:996]
bowl5.out <- bowl5(as.matrix(x_vals, ncol = 1))
biloop.out <- bilooptransf(as.matrix(x_vals, ncol = 1))
colors <- viridisLite::turbo(length(x_vals))

## Figure 1a: original values
pdf("../figures/Figure_1a.pdf", width = 10, height = 3)
plot(x_vals,rep(1,length(x_vals)),col=colors,lwd = 3,pch=16,yaxt="n", ylab = "",xlab = "")
par(mar=c(4,1,1,1))
mtext(expression(x), side = 1, line = 2, cex = 1.1)
dev.off()

## Figure 1b: biloop transformation
pdf("../figures/Figure_1b.pdf", width = 5, height = 3)
par(mar = c(2.5, 2.5, 1, 1), mgp = c(1.2, 0.3, 0))
plot(biloop.out, type = "n", yaxt = "n", xaxt = "n", xlab = expression(u(x)), ylab = expression(v(x)), lwd = 3,pch = 16)
for (i in 1:(length(x_vals) - 1)) {
  segments(biloop.out[i,1], biloop.out[i,2], biloop.out[(i + 1),1], biloop.out[(i + 1),2], col = colors[i], lwd = 6,pch = 16)
}
dev.off()

## Figure 1c: bowl transformation
pdf("../figures/Figure_1c.pdf", width = 5, height = 3)
par(mar = c(2.5, 2.5, 1, 1), mgp = c(1.2, 0.3, 0))
plot(bowl5.out, type = "n", yaxt = "n", xaxt = "n", xlab = expression(v[1](x)), ylab = expression(v[2](x)), lwd = 3,pch = 16)
for (i in 1:(length(x_vals) - 1)) {
  segments(bowl5.out[i,1], bowl5.out[i,2], bowl5.out[(i + 1),1], bowl5.out[(i + 1),2], col = colors[i], lwd = 6,pch = 16)
}
dev.off()
