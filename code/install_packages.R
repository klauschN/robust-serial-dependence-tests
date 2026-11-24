################################################################################
## Installs all R packages needed for the simulations into a package library:
##   Rscript install_packages.R <library dir> <robts source (.tar.gz or dir)>
##
## robts is not on CRAN and is installed from the local source. Its CRAN
## dependencies (sscor, ltsa, robcp, SpatialNP, ICSNP) are installed first; if
## one of them has been archived on CRAN, the last archived version is used.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
lib        <- if (length(args) >= 1) args[1] else Sys.getenv("R_LIBS_PROJ")
robts_src  <- if (length(args) >= 2) args[2] else ""
stopifnot(nzchar(lib))
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)

## packages used in the simulation scripts (doMPI needs Rmpi, which should be
## available on the system; it is only installed if missing)
cran_pkgs <- c("cellWise", "energy", "dCovTS", "Rfast", "Rfast2", "robustbase",
               "XICOR", "dHSIC", "minerva", "fGarch", "quantmod", "zoo",
               "ggplot2", "RColorBrewer", "doMPI", "foreach", "iterators")
robts_deps <- c("sscor", "ltsa", "robcp", "SpatialNP", "ICSNP")

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0) return(invisible())
  cat("Installing from CRAN:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, lib = lib)
  ## fall back to the CRAN archive for packages that are no longer on CRAN
  still <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
  for (p in still) {
    cat("Not on CRAN, trying the CRAN archive:", p, "\n")
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
    remotes::install_version(p, lib = lib, upgrade = "never")
  }
}

install_if_missing(cran_pkgs)
install_if_missing(robts_deps)

if (nzchar(robts_src)) {
  stopifnot(file.exists(robts_src))
  cat("Installing robts from", robts_src, "\n")
  install.packages(robts_src, lib = lib, repos = NULL, type = "source")
} else if (!requireNamespace("robts", quietly = TRUE)) {
  stop("robts is not installed: give the path to its source as second argument")
}

## check that everything loads
all_pkgs <- c(cran_pkgs, robts_deps, "robts", "Rmpi")
ok <- vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)
print(data.frame(package = all_pkgs, loads = ok,
                 version = vapply(all_pkgs, function(p)
                   if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA,
                   character(1))), row.names = FALSE)
if (!all(ok)) stop("Some packages could not be loaded: ", paste(all_pkgs[!ok], collapse = ", "))
cat("\nAll packages installed in", lib, "\n")
