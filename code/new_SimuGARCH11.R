if (file.exists("r_libs_path.txt")) .libPaths(c(readLines("r_libs_path.txt")[1], .libPaths()))  # optional package library, see functions_tests.R

bowl <- function(x, alpha = 0.9975) {
  x <- as.matrix(x)
  x <- scale(x, cellWise::estLocScale(x,type = "1stepM")$loc, cellWise::estLocScale(x,type = "1stepM")$scale)
  xnorm = sqrt(rowSums(x^2))
  q = sqrt(qchisq(alpha,df=ncol(x)))
  u = tanh(xnorm / q)
  xx = 10*u^2*(1-u)^2*x 
  y = 10*u^6*(1-u)^2
  cbind(xx,y)
}
biloop = function(X){
  # Biloop transformation of univariate data X.
  
  twocircles = function(x){ 
    # Map to 2 tangential circles with radius 1.
    ipos = which(x < 0)
    xax = x
    xax[ipos]  = -cos(2*pi*(x[ipos]-0.5)) - 1
    xax[-ipos] = cos(2*pi*(x[-ipos]+0.5)) + 1 
    yax = sin(2*pi*x)
    cbind(xax,yax)
  }
  
  transfunif = function(x, c1, c2){ 
    # Transforms univariate data on 2 ellipses.
    locScale = cellWise::estLocScale(x, type="mcd")
    xx = tanh(scale(x, locScale$loc, c1*locScale$scale))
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
trimcor <- function(x, y, trim = 0.1) {
  qx <- quantile(x, c(trim, 1-trim))
  qy <- quantile(y, c(trim, 1-trim))
  keep <- x >= qx[1] & x <= qx[2] & y >= qy[1] & y <= qy[2]
  cor(x[keep], y[keep], use = "complete.obs")
}
mediancor <- function(x, y) {
  median((x - median(x)) * (y - median(y)))/median((x - median(x))^2)
}
Hubercor <- function(x,y){
  # based on robts::acfrob.RA using huber (their default)
  x_transformed <- robts::M_psi((x - median(x))/mad(x), type = "huber")
  y_transformed <- robts::M_psi((y - median(y))/mad(y), type = "huber")
  cor(x_transformed,y_transformed)
}
Spearmancor <- function(x,y){
  # based on robts::acfrob.rank using spearman (their default is gaussian, but in the paper they state 
  # that spearman is more robust)
  n = length(x)
  meanrank <- (n + 1)/2
  x_transformed <- rank(x) - meanrank
  y_transformed <- rank(y) - meanrank
  cn <- sum((1:n)^2) - n * meanrank^2
  n* cov(x_transformed,y_transformed)/cn
}
filtercor <- function(x,y,maxlag){
  # based on robts::acfrob.filter
  estimate_x <- suppressWarnings(try(robts::ARfilter(as.numeric(x), order.max = maxlag, 
                                                     aicpenalty = function(p) {2 * p}, psi.l = 2, psi.0 = 3), silent = TRUE))
  order_selected_x <- which.min(estimate_x$aic) - 1
  robfiltered_x <- estimate_x$filtered[, order_selected_x + 1]
  
  estimate_y <- suppressWarnings(try(robts::ARfilter(as.numeric(y), order.max = maxlag, 
                                                     aicpenalty = function(p) {2 * p}, psi.l = 2, psi.0 = 3), silent = TRUE))
  order_selected_y <- which.min(estimate_y$aic) - 1
  robfiltered_y <- estimate_y$filtered[, order_selected_y + 1]
  
  cor(robfiltered_x,robfiltered_y)
}

ADCF_rob_dCor <- function(X, transformation = c("bowl","biloop","none"), lags = 15){
  # X: a matrix
  if (!transformation %in% c("bowl","biloop","none")) {
    stop("transformation must be 'bowl','biloop' or 'none'")
  }
  if( transformation == "bowl"){
    X = bowl(X)
  } else if (transformation == "biloop"){
    X = biloop(X)
  }
  n = nrow(X)
  out <- rep(0, lags+1)
  for (i in 0:lags){
    out[i+1] = energy::dcor(X[(1:(n-i)),],X[((1+i):n),])
  }
  return(out)
}
ADCF_specified_corrfunction <- function(X, corrEstimator, lags = 15){
  # X: a matrix
  n = nrow(X)
  out <- rep(0, lags+1)
  for (i in 0:lags){
    out[i+1] = corrEstimator(X[(1:(n-i)),],X[((1+i):n),])
  }
  return(out)
}

# Romano & Tirlea 2022
rho_1_n <- function(X){
  n = length(X)
  X_bar = mean(X)
  sigma2 = (1/n) * sum((X - X_bar)^2)
  (1/(n - 1)) * sum((X[1:(n-1)] - X_bar) * (X[2:n] - X_bar)) / sigma2
}
gamma_1_n <- function(X){
  n = length(X)
  b_n = floor(n^(1/3))+1
  X_bar = mean(X)
  Y = (X[1:(n-1)] - X_bar) * (X[2:n] - X_bar)
  Z = (X - X_bar)^2
  Y_bar = mean(Y)
  Z_bar = mean(Z)
  sigma2 = (1/n) * sum((X - X_bar)^2)
  
  tempK = sum(sapply(1:b_n, function(j) {
    sum((Z[1:(n-j)] - Z_bar) * (Z[(1+j):n] - Z_bar))
  }))
  K_n_2 = (1/n)*sum((Z - Z_bar)^2) + (2/n)*tempK
  
  tempT = sum(sapply(1:b_n, function(j) {
    sum((Y[1:(n-j-1)] - Y_bar) * (Y[(1+j):(n-1)] - Y_bar))
  }))
  T_n_2 = (1/n)*sum((Y[1:(n-1)] - Y_bar)^2) + (2/n)*tempT
  
  tempv1 = sum(sapply(1:b_n, function(j) {
    sum((Z[1:(n-j-1)] - Z_bar) * (Y[(1+j):(n-1)] - Y_bar))
  }))
  tempv2 = sum(sapply(1:b_n, function(j) {
    sum((Y[1:(n-j)] - Y_bar) * (Z[(1+j):n] - Z_bar))
  }))
  v_n = (1/n)*sum((Y[1:(n-1)] - Y_bar)*(Z[1:(n-1)] - Z_bar)) + 
    (1/n)*tempv1 + (1/n)*tempv2
  
  rho_n = rho_1_n(X)
  
  gamma_n_2 = (1/sigma2^2)*(T_n_2 - rho_n*v_n + rho_n^2*K_n_2)
  if (gamma_n_2 < 1e-6){
    #print("gamma^2 too small or negative")
    gamma_n_2 = 1e-6
  }
  return(sqrt(gamma_n_2))
}

gamma_0 <- function(c_ar,c_ma,sd){sd^2*(1 + c_ma^2 + 2*c_ar*c_ma)/(1-c_ar^2)} # variance of ARMA(1,1)
gamma_0_ARCH11 <- function(sd0,alfa,beta){sd0^2/(1-alfa-beta)} # variance of GARCH(1,1)


All_tests <- function(x, b = 499){
  
  specificAcf <- function(k, x, n, corrEstimator) {
    xA <- x[1:(n - k)]
    xB <- x[(1 + k):n]
    adcf <- corrEstimator(xA, xB)
    return(adcf)
  }
  calculate_statistics <- function(x, type, MaxLag, p, n){
    # calculate the statistics required for the permutation tests
    statistics = matrix(NA, nrow = 8,ncol = n_methods)
    rownames(statistics) = c("FP_stat","H96_stat","BP_stat","dCovTS_stat" ,"stat_RT_1","stat_RT_2","stat_RT_3","stat_RT_4")
    
    ta = matrix(NA,nrow = 15, ncol = max(MaxLag,p))
    ta_H96 <- matrix(NA,nrow = 15, ncol = MaxLag)
    ta_BP  <- matrix(NA,nrow = 15, ncol = p)
    HSIC_scale = dHSIC::dhsic(x, x)$dHSIC
    kern_values <- sapply(1:MaxLag, function(k) {dCovTS::kernelFun(type, k/p)})
    for (k in 1:max(sum(kern_values > 1e-16) + 1,p)) { # decreasing kernel
      kern <- dCovTS::kernelFun(type, k/p)
      ta[1,k] = specificAcf(k, x, n, function(s, t) cor(s, t))
      ta[5,k] = specificAcf(k, x, n, function(s, t) robts::corGK(s, t, scalefn = robustbase::Qn))
      ta[6,k] = specificAcf(k, x, n, mediancor)
      ta[7,k] = specificAcf(k, x, n, trimcor)
      ta[9,k] = specificAcf(k, x, n, Hubercor)
      ta[10,k] = specificAcf(k, x, n, Spearmancor)
      ta[11,k] = specificAcf(k, x, n, function(s,t){filtercor(s,t,5)})
      ta[12,k] = specificAcf(k, x, n, function(s, t) XICOR::xicor(s, t))
      ta[13,k] = specificAcf(k, x, n, function(s, t) dHSIC::dhsic(s, t)$dHSIC)
      ta[14,k] = specificAcf(k, x, n, function(s, t) {sqrt(dHSIC::dhsic(s, t)$dHSIC/HSIC_scale)})
      ta[15,k] = specificAcf(k, x, n, function(s, t) minerva::mine(s, t)$MIC)
      if (abs(kern) > 1e-16) {
        ta_H96[c(1,5,6,7,9,10,11,12,13,14,15),k] <- n * kern^2 * ta[c(1,5,6,7,9,10,11,12,13,14,15),k]^2
      }
      if (k <= p){
        ta_BP[c(1,5,6,7,9,10,11,12,13,14,15),k] <- n * ta[c(1,5,6,7,9,10,11,12,13,14,15),k]^2
      }
    }
    statistics["H96_stat",] <- rowSums(ta_H96, na.rm = TRUE)
    statistics["H96_stat",rowSums(!is.na(ta_H96)) == 0] <- NA
    statistics["BP_stat",] <- rowSums(ta_BP, na.rm = TRUE)
    statistics["BP_stat",rowSums(!is.na(ta_BP)) == 0] <- NA
    
    kern <- sapply(1:MaxLag, function(k) {dCovTS::kernelFun(type, k/p)})
    MaxLag_multi = sum(kern > 1e-16) + 1
    temp_acf = robts::acfrob.multi(x,lag.max = MaxLag_multi, multi.method = "weightedMCD")$acfvalues
    statistics["H96_stat",8] <- sum(n * kern[1:MaxLag_multi]^2 * temp_acf^2)
    statistics["BP_stat",8] <- sum(n * temp_acf^2)
    
    x_biloop = biloop(x)
    x_bowl = bowl(x)
    adcv <- function(k, x, n) {
      return(energy::dcov(x[(1:(n-k)),],x[((1+k):n),]))
    }
    ta_FP <- matrix(NA,nrow = 15, ncol = MaxLag)
    for (k in 1:MaxLag) {
      kern <- dCovTS::kernelFun(type, k/p)
      if (abs(kern) > 1e-16){
        ta_FP[2,k] <- (n - k) * kern^2 * adcv(k, matrix(x,ncol=1), n)^2
        ta_FP[3,k] <- (n - k) * kern^2 * adcv(k, x_bowl, n)^2
        ta_FP[4,k] <- (n - k) * kern^2 * adcv(k, x_biloop, n)^2
      }
    }
    statistics["FP_stat",] = rowSums(ta_FP,na.rm=TRUE)
    statistics["FP_stat",rowSums(!is.na(ta_FP)) == 0] <- NA
    
    statistics["stat_RT_1",1] = rho_1_n(x)
    statistics["stat_RT_2",1] = sqrt(n)*rho_1_n(x)/gamma_1_n(x)
    
    return(statistics) 
  }
  calculate_pvalues <- function(x, type, p, b, MaxLag, n, original_statistics){
    x_star <- replicate(b, sample(x, n, replace = FALSE))
    permuted_statistics = list()
    length(permuted_statistics) = b
    for (i in 1:b) {
      permuted_statistics[[i]] = calculate_statistics(x_star[,i], type, MaxLag, p, n)
    }
    pvalues <- Reduce(`+`, lapply(permuted_statistics, function(m) m >= original_statistics))/b
  }
  
  n_methods = 15
  names_methods = c("ACF","dCor","dCorBowl","dCorBiloop","GK_Qn","MedCor","TrimCor","MCD","huber","rank","filter","XICOR","HSIC","nHSIC","MIC")
  
  if (is.matrix(x)) {
    if (dim(x)[2] > 1) {
      stop("Univariate time series only.")
    }
    else x <- x[, 1]
  }
  n <- length(x)
  MaxLag <- n - 1
  p = floor(n^(2/5))
  type = "bartlett"
  
  original_statistics = calculate_statistics(x, type, MaxLag, p, n)
  
  pvalues = calculate_pvalues(x, type, p, b, MaxLag, n, original_statistics)
  
  pvalues["dCovTS_stat",2] = dCovTS::UnivTest(x,p=p,b=b, parallel = FALSE)$p.value
  pvalues["stat_RT_3",1] = 1 - pchisq((n*(n+2)/(n-1)) * rho_1_n(x)^2,1)
  pvalues["stat_RT_4",1] = 1 - pchisq(n * rho_1_n(x)^2,1)
  colnames(pvalues) = names_methods
  
  return(pvalues)
}


big_function <- function(x, b = 499){
  # b: number of permutations
  n <- length(x)
  maxlag = 5
  
  n_methods = 15
  names_methods = c("ACF","dCor","dCorBowl","dCorBiloop","GK_Qn","MedCor","TrimCor","MCD","huber","rank","filter","XICOR","HSIC","nHSIC","MIC")
  results = matrix(NA,nrow = 5+8+1, ncol = n_methods, dimnames = list(c(paste0("lag ",1:5),"FP_stat","H96_stat","BP_stat","dCovTS_stat" ,"stat_RT_1","stat_RT_2","stat_RT_3","stat_RT_4","n"),names_methods))
  results[14,1] = n
  
  # ACF
  results[1:5,1] = acf(x,lag.max = maxlag, type ="correlation", plot = FALSE)$acf[,,1][2:6]
  # dCor:
  results[1:5,2] = dCovTS::ADCF(x, MaxLag = maxlag)[2:6]
  # dCor + bowl:
  results[1:5,3] = ADCF_rob_dCor(x, transformation = "bowl", lags = 5)[2:6]
  # dCor + biloop
  results[1:5,4] = ADCF_rob_dCor(x, transformation = "biloop", lags = 5)[2:6]
  # GK_Qn
  results[1:5,5] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "GK", plot = FALSE)$acf[,,1][2:6]
  # median correlation
  results[1:5,6] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "median", plot = FALSE)$acf[,,1][2:6]
  # trimmed correlation
  results[1:5,7] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "trim", plot = FALSE)$acf[,,1][2:6]
  # MCD
  results[1:5,8] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "multi", plot = "FALSE")$acf[,,1][2:6]
  # huber
  results[1:5,9] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "RA", plot = "FALSE")$acf[,,1][2:6]
  # rank
  results[1:5,10] = robts::acfrob(x, lag.max=maxlag, type = "correlation", approach = "rank", cor.method = "spearman", plot = "FALSE")$acf[,,1][2:6]
  # filter
  results[1:5,11] = robts::acfrob(as.numeric(x), lag.max = maxlag, type = "correlation", approach = "filter", robfil.method = "filtered", plot = "FALSE")$acf[,,1][2:6]
  # Chatterjee
  results[1:5,12] = ADCF_specified_corrfunction(x,corrEstimator = function(s, t) XICOR::xicor(s, t), lags = maxlag)[2:6]
  # HSIC
  results[1:5,13] = ADCF_specified_corrfunction(x,corrEstimator = function(s, t) dHSIC::dhsic(s, t)$dHSIC, lags = maxlag)[2:6]
  # normalized HSIC / CKA with squareroot
  c_scale = dHSIC::dhsic(x, x)$dHSIC
  results[1:5,14] = ADCF_specified_corrfunction(x,corrEstimator = function(s, t) {sqrt(dHSIC::dhsic(s, t)$dHSIC/c_scale)}, lags = maxlag)[2:6]
  # MIC
  results[1:5,15] = ADCF_specified_corrfunction(x,corrEstimator = function(s, t) minerva::mine(s, t)$MIC, lags = maxlag)[2:6]
  
  results[6:13,] = All_tests(x,b=b)
  
  return(data.frame(results))
}


### Small test -----------------------------------------------------------------

single_run <- function(n,b)
{
  n_outl <- 0.1*n
  a <- 10 # for sd of outliers
  spec = fGarch::garchSpec(model = list(alpha = 0.1, beta = 0.85, omega = 0.05^2))
  var_ARCH11 = gamma_0_ARCH11(0.05,0.1,0.85)
  x_clean <- as.matrix(fGarch::garchSim(spec, n = n),ncol=1)
  x_iso <- x_clean
  x_pat <- x_clean
  start_pat <- sample(1:(n-n_outl+1),1)
  x_iso[sample(n,n_outl)] <- rnorm(n_outl,mean = 0,sd = sqrt(var_ARCH11*a^2))
  x_pat[start_pat:(start_pat+n_outl-1)] <-  x_pat[start_pat:(start_pat+n_outl-1)] + rnorm(1,mean = 0,sd = sqrt(var_ARCH11*a^2))
  clean <- big_function(x=x_clean,b=b)
  iso <- big_function(x=x_iso,b=b)
  pat <- big_function(x=x_pat,b=b)
  clean$contamination <- "clean"
  iso$contamination <- "isolated"
  pat$contamination <- "patchy"
  rbind(clean,iso,pat)
}

library(doMPI)

# Simulation function
Simu <- function(m, n, b=2000) {
  # Start the MPI cluster
  cl <- startMPIcluster()
  registerDoMPI(cl)
  
  # Use foreach with export and packages arguments
  results <- foreach(i = icount(m), .combine = "rbind", 
                     .packages = c("cellWise","energy","dCovTS","robts","Rfast","Rfast2",
                                   "robustbase","XICOR","dHSIC","minerva","fGarch"),
                     .export = c("single_run",  
                                 "bowl",
                                 "biloop",
                                 "trimcor",
                                 "mediancor",
                                 "Hubercor",
                                 "Spearmancor",
                                 "filtercor",
                                 "ADCF_rob_dCor",
                                 "ADCF_specified_corrfunction",
                                 "rho_1_n",
                                 "gamma_1_n",
                                 "All_tests",
                                 "big_function",
                                 "gamma_0_ARCH11",
                                 "gamma_0")) %dopar% {
                                   
                                   # Set seed for reproducibility
                                   seed <- i
                                   set.seed(seed)
                                   
                                   # Run the simulation for the given number of permutations
                                   single_run(n = n, b = b)
                                 }
  
  # Close the MPI cluster
  closeCluster(cl)
  
  results
}
# Parameters
n <- 100
res <- Simu(m = 1000, n = n, b = 2000)
write.table(res, file = paste0("SimuGARCH11_n", n, ".txt"), row.names = FALSE)


mpi.quit()

