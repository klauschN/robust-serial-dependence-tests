################################################################################
## Figures 3 and 4: influence functions of dCov^2 (with and without bowl and
## biloop transformation) and HSIC (Figure 3), and of dCor and nHSIC (Figure 4),
## for the bivariate normal distribution with correlation 0.6 and contamination
## at (s, s) (left) and (s, -s) (right).
##
## The values were computed in Mathematica (see ../mathematica/) and are read
## from ../results/influence_functions/. Run from code/; the figures are
## written to ../figures/.
################################################################################

in_dir <- "../results/influence_functions"

extract_second <- function(col) {
  as.numeric(sub(".*?,\\s*", "", gsub("[{}]", "", col)))
}
extract_first <- function(col) {
  as.numeric(sub(",.*", "", gsub("[{}]", "", col)))
}

## Figure 3: dCov^2 and HSIC (files Figure_2a.pdf and Figure_2b.pdf, as in the LaTeX source)
plot_dcov2 <- function(file, out, ylim) {
  df <- read.csv(file.path(in_dir, file), stringsAsFactors = FALSE)
  df$x <- extract_first(df$dCov2)
  df$dCov2        <- extract_second(df$dCov2)
  df$HSIC         <- extract_second(df$HSIC)
  df$dCov2.bowl <- extract_second(df$dCov2.bowl)
  df$dCov.2.biloop <- extract_second(df$dCov.2.biloop)
  pdf(out, width = 5, height = 5)
  plot(df$x, df$dCov2, type="l", lwd=2, col = "blue2",xlab="s",ylab = "IF", ylim = ylim)
  lines(df$x, df$dCov2.bowl, type="l", lwd=2, col = "green2")
  lines(df$x, df$dCov.2.biloop, type="l", lwd=2, col = "red2")
  lines(df$x, df$HSIC, type="l", lwd=2, col = "orange")
  legend("top", legend=c(expression(dCov^2), expression(dCov^2+bowl), expression(dCov^2+biloop), "HSIC"), col=c("blue2","green2","red2","orange"),lwd=2,bty="n",cex = 0.8)
  dev.off()
}
plot_dcov2("IF_dCov2_cons_ss.csv", "../figures/Figure_2a.pdf", c(-0.5, 2))
plot_dcov2("IF_dCov2_cons_smins.csv", "../figures/Figure_2b.pdf", c(-1.6, 0.6))

## Figure 4: dCor and nHSIC (files Figure_3a.pdf and Figure_3b.pdf, as in the LaTeX source)
plot_dcor <- function(file, out, ylim) {
  df <- read.csv(file.path(in_dir, file), stringsAsFactors = FALSE)
  df$xvals <- extract_first(df[,1])
  colnames(df) = c("dCor","nHSIC","dCor.bowl","dCor.biloop","x") # wrong format in csv
  df$dCor        <- extract_second(df$dCor)
  df$nHSIC         <- extract_second(df$nHSIC)
  df$dCor.bowl <- extract_second(df$dCor.bowl)
  df$dCor.biloop <- extract_second(df$dCor.biloop)
  pdf(out, width = 5, height = 5)
  plot(df$x, df$dCor, type="l", lwd=2, col = "blue2",xlab="s",ylab = "IF",  ylim = ylim)
  lines(df$x, df$dCor.bowl, type="l", lwd=2, col = "green2")
  lines(df$x, df$dCor.biloop, type="l", lwd=2, col = "red2")
  lines(df$x, df$nHSIC, type="l", lwd=2, col = "orange")
  legend("top", legend=c(expression(dCor), expression(dCor+bowl), expression(dCor+biloop), "nHSIC"), col=c("blue2","green2","red2","orange"),lwd=2,bty="n",cex = 0.8)
  dev.off()
}
plot_dcor("IF_dCor_cons_ss.csv", "../figures/Figure_3a.pdf", c(-0.1, 2.4))
plot_dcor("IF_dCor_cons_smins.csv", "../figures/Figure_3b.pdf", c(-5.1, 1.5))
