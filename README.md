# Robust tests for serial dependence based on modern dependence measures

This repository contains the R code and the simulation results for the paper

> S. Leyder and K. Nordhausen. Robust Tests for Serial Dependence Based on Modern Dependence Measures.

Portmanteau tests based on sample autocorrelations only detect linear dependence and are sensitive to outliers. In the paper, we investigate permutation tests in which the autocorrelations are replaced by distance correlation, robust versions of it, the normalized Hilbert-Schmidt independence criterion (nHSIC), the maximal information coefficient and Chatterjee's rank correlation, and we compare them with tests based on classical and robust autocorrelation estimators and with the McLeod-Li test.

If the aim is only to apply the tests based on distance correlation and HSIC to data, the functions `dcor_serial_test()` and `hsic_serial_test()` of the R package [dcorBSS](https://cran.r-project.org/package=dcorBSS) should be used. Note that the two implementations differ in some details. By default, the package standardizes the data for the bowl and biloop transformations by the median and the MAD, whereas the paper uses one-step M-estimators (bowl) and univariate MCD estimators (biloop). Moreover, the package computes both kernel variances of nHSIC from the lagged pairs, whereas the paper computes the denominator once from the whole series. The p-values can therefore differ from those reported in the paper.

## Structure of the repository

| Folder | Content |
|---|---|
| `code/` | All R scripts |
| `results/original/` | Results of the original simulations, `Simu<setting>_n<n>.txt` |
| `results/new/` | Results of the weak-signal design and the McLeod-Li benchmark, p-values of the real data example, and the tables computed from all results |
| `results/influence_functions/` | Values of the influence functions shown in Figures 3 and 4 |
| `mathematica/` | Mathematica notebooks used to compute the influence functions and the constants needed for them |
| `robts/` | Source of the R package `robts`, version 0.3.0 |
| `figures/` | Figures produced by the scripts |

All scripts should be run from the folder `code/`.

## Reproducing the figures and tables

The figures and tables of the simulation study are computed from the stored results by

```
Rscript make_results.R
```

which takes about one minute and requires only the R packages `ggplot2` and `RColorBrewer`. The data of the real data example, the daily closing values of the S&P 500 index from Yahoo Finance, are not included in the repository. They can be obtained by `Rscript RealData.R download` (package `quantmod`), and `make_results.R` then also produces the figure of the series.

The remaining figures are produced by the following scripts.

| Script | Figures |
|---|---|
| `Fig1.R` | Figure 1, the biloop and bowl transformations (package `viridisLite`) |
| `Fig34.R` | Figures 3 and 4, the influence functions for a fixed bandwidth. The values were computed with the Mathematica notebooks in `mathematica/` and are read from `results/influence_functions/`. |
| `IF_median_heuristic.R` | Figure 2, the influence functions for the median heuristic bandwidth |

The following scripts contain additional checks reported in the paper.

| Script | Purpose |
|---|---|
| `check_IF_limits.R` | Limits of the influence functions when the contamination point moves to infinity (the results of two runs are in `results/new/IF_limits_seed*.txt`) |
| `check_nHSIC_normalization.R` | Comparison of the two normalizations of nHSIC at lag h, and permutation invariance of the denominator |
| `check_nHSIC_results.R` | Largest values of nHSIC in the stored results |

## Rerunning the simulations

The simulations are computationally demanding (each replication of each setting uses 2000 permutations for all tests) and were run on the Puhti and Roihu supercomputers of CSC, Finland.

| Script | Purpose |
|---|---|
| `new_Simu<setting>.R` | Original simulations for i.i.d. data and the MA(1), AR(1), ARMA(1,1), NMA(1) and GARCH(1,1) processes. The sample size is set at the end of the script. |
| `new_SimuWeak.R` | Power against weak linear dependence for MA(1) and AR(1) data |
| `McLeodLi.R` | McLeod-Li benchmark, using the data sets of the original simulations. For the GARCH(1,1) process with n = 1600, the data sets are new draws from the same model. |
| `RealData.R` | Real data example |
| `functions_tests.R` | Estimators and tests, shared by `new_SimuWeak.R`, `McLeodLi.R` and `RealData.R` |

The results for the GARCH(1,1) process with n = 1600 were obtained with versions of `new_SimuGARCH11.R` that treat clean data and data with isolated outliers separately, and are stored in two files.

The scripts `new_Simu<setting>.R` and `new_SimuWeak.R` are parallelized with the R package `doMPI` and have to be started in an MPI environment. The arguments of `new_SimuWeak.R`, `McLeodLi.R` and `RealData.R` are described at the beginning of each script, and `test_setup.R` runs all tests once on a short series, which can be used to check the installation. The packages can be installed by

```
Rscript install_packages.R <library folder> ../robts/robts_0.3.0.tar.gz
```

The robust autocorrelation estimators are computed with the R package `robts` (version 0.3.0, Dürre, Fried, Liboschik and Rathjens), which was distributed through R-Forge and is not available on CRAN. The source of this version is included in the folder `robts/` with the permission of the package maintainer, Alexander Dürre. The package is licensed under GPL-2 or GPL-3. It is needed to rerun the simulations, but not to reproduce the figures and tables from the stored results.

## Format of the result files

Each replication and contamination type is stored as a block of 14 rows (lags 1 to 5, then the p-values of the FP, H96, BP, dCovTS and four Romano-Tirlea tests, then n), with one column for each of the 15 dependence measures and one column for the contamination type. The files in `results/original/` contain three blocks per replication (clean data, isolated outliers, patchy outliers) and the files `SimuWeak_*` contain two blocks. The stored p-values are the proportions of permuted statistics that are at least as large as the observed statistic. The paper uses p = (1 + #)/(B + 1), which is applied in `make_results.R`.

## Licence

The code in this repository is licensed under the GNU General Public License version 3 (see `LICENSE`). The R package `robts` in the folder `robts/` keeps its own licence (GPL-2 or GPL-3).

## Acknowledgements

We thank Alexander Dürre, the maintainer of the R package `robts`, for his permission to include the package in this repository.
