################################################################################
## All figures and tables of the simulation study and the real data example
## (revised version of the paper).
##
## Input (relative to this folder, change below if needed):
##   ../results/original/Simu<setting>_n<n>.txt        original simulations
##   ../results/new/SimuWeak_<process>_c<coef>_n200.txt  weak-signal design
##   ../results/new/McLeodLi_<setting>_n<n>.txt        McLeod-Li benchmark
##   ../results/new/RealData_pvalues.txt, SP500.csv    real data example (SP500.csv is
##                                                     optional, see below)
## Output:
##   ../figures/Figure_*.pdf                            figures used in the paper
##   ../results/new/tables_revision.tex                 LaTeX rows of the tables
##   ../results/new/rejection_rates_all.txt             all rejection rates
##
## Tests (as in the paper): Fokianos-Pitsillou (FP) for the dCor variants,
## Hong (H96) for all other measures, Box-Pierce (BP) in the Supplementary Material.
## The result files store p = #{T_b >= T}/b. The paper uses
## (1 + #)/(b + 1) (correct_pvalue()); for b = 2000 both give exactly the same
## decisions at the 5% level, so all rejection rates are unchanged.
##
## Usage: Rscript make_results.R    (runtime about 1-2 minutes)
################################################################################

library(ggplot2)

sim_dir <- "../results/original"
res_dir <- "../results/new"
fig_dir <- "../figures"
b <- 2000
correct_pvalue <- function(p, b = 2000) (p * b + 1) / (b + 1)

## ---- methods, labels, colours (as in the original plot scripts) -----------------
cols_file <- c("ACF","dCor","dCorBowl","dCorBiloop","GK_Qn","MedCor","TrimCor","MCD",
               "huber","rank","filter","XICOR","HSIC","nHSIC","MIC")
labels_file <- c("corr","dCor","dCor + bowl","dCor + biloop","GK: Qn","median corr",
                 "trimmed corr","multi: MCD","Huber","Spearman rank","filter","ξ-corr",
                 "HSIC","nHSIC","MIC")
new_order <- c(1:4, 14, 5:11, 12, 15)               # HSIC (13) is not reported
methods <- cols_file[new_order]
labels  <- labels_file[new_order]
cols <- setNames(c("lightgoldenrod4", "#F0E442",
                   RColorBrewer::brewer.pal(12, "Paired")[c(1:10, 12)], "brown4"), labels)
dcor_methods <- c("dCor", "dCorBowl", "dCorBiloop")  # tested with FP, all others with H96
family <- setNames(ifelse(methods %in% c(dcor_methods, "nHSIC"), "dCor and nHSIC",
                   ifelse(methods %in% c("XICOR", "MIC"), "ξ-corr and MIC", "Autocorrelation")),
                   labels)

settings <- c(MA1 = "MA(1)", AR1 = "AR(1)", ARMA11 = "ARMA(1,1)", NMA1 = "NMA(1)",
              GARCH11 = "GARCH(1,1)", H0 = "i.i.d.")
cont_labels <- c(clean = "clean data", isolated = "isolated outliers", patchy = "patchy outliers")

## ---- reading -------------------------------------------------------------------
## Each replication and contamination type is a block of 14 rows:
## lags 1-5, FP, H96, BP, dCovTS, RT1-4, n
rowtypes <- c(paste0("lag", 1:5), "FP", "H96", "BP", "dCovTS", "RT1", "RT2", "RT3", "RT4", "n")
read_res <- function(file) {
  r <- read.table(file, header = TRUE)
  r$rowtype <- rep(rowtypes, length.out = nrow(r))
  r$rep <- ave(r$rowtype == "lag1", r$contamination, FUN = cumsum)
  r
}
sim_files <- function(setting, n) {
  if (setting == "GARCH11" && n == 1600)
    file.path(sim_dir, c("SimuGARCH11_n1600.txt", "SimuGARCH11_iso_n1600.txt"))
  else file.path(sim_dir, sprintf("Simu%s_n%d.txt", setting, n))
}
read_sim <- function(setting, n) do.call(rbind, lapply(sim_files(setting, n), read_res))

## rejection rates at 5% for one result data frame
rej_rates <- function(r, tests = c("main", "BP", "H96", "FP")) {
  out <- list()
  for (ct in unique(r$contamination)) {
    d <- r[r$contamination == ct, ]
    get <- function(rt) as.matrix(d[d$rowtype == rt, methods])
    p_list <- list(FP = get("FP"), H96 = get("H96"), BP = get("BP"))
    main <- p_list$H96; main[, dcor_methods] <- p_list$FP[, dcor_methods]
    p_list$main <- main
    for (tt in tests) {
      p <- correct_pvalue(p_list[[tt]], b)
      out[[length(out) + 1]] <- data.frame(contamination = ct, test = tt, method = methods,
                                           label = labels, rate = colMeans(p < 0.05),
                                           nrep = nrow(p))
    }
  }
  out <- do.call(rbind, out)
  out$rate[is.nan(out$rate)] <- NA
  out
}

samplesizes <- c(100, 200, 400, 800)
rates <- list(); lags <- list()
for (s in names(settings)) {
  for (n in c(samplesizes, if (s == "GARCH11") 1600)) {
    cat("reading", s, n, "\n")
    r <- read_sim(s, n)
    rates[[paste(s, n)]] <- cbind(setting = s, n = n, rej_rates(r))
    if (n %in% c(200, 800, 1600)) {
      l <- r[r$rowtype %in% paste0("lag", 1:5), c(methods, "contamination", "rep", "rowtype")]
      l <- l[l$contamination != "patchy", ]
      lags[[paste(s, n)]] <- data.frame(setting = s, n = n, contamination = l$contamination,
                                        lag = sub("lag", "lag ", l$rowtype),
                                        method = rep(labels, each = nrow(l)),
                                        value = unlist(l[, methods], use.names = FALSE))
    }
  }
}
rates <- do.call(rbind, rates); rownames(rates) <- NULL
lags  <- do.call(rbind, lags)

## McLeod-Li (Ljung-Box form on the squared centered series, permutation p-values)
ml <- do.call(rbind, lapply(list.files(res_dir, "^McLeodLi_.*\\.txt$", full.names = TRUE), read.table, header = TRUE))
ml_rates <- aggregate(cbind(LB = correct_pvalue(p_perm_LB, b) < 0.05,
                            H96 = correct_pvalue(p_perm_H96, b) < 0.05,
                            asym = p_asym_LB < 0.05) ~ setting + n + contamination,
                      data = ml, FUN = mean)
write.table(rates, file.path(res_dir, "rejection_rates_all.txt"), row.names = FALSE)
write.table(ml_rates, file.path(res_dir, "rejection_rates_McLeodLi.txt"), row.names = FALSE)

theme_paper <- theme_bw(base_size = 10) +
  theme(strip.text = element_text(face = "bold"), legend.position = "bottom",
        panel.grid.minor = element_blank())

## ---- Figure: power against n (replaces the five power figures) ---------------
pw <- rates[rates$test == "main" & rates$setting != "H0" & rates$contamination != "patchy", ]
pw$label <- factor(pw$label, levels = labels)
pw$setting <- factor(settings[pw$setting], levels = settings)
pw$contamination <- factor(cont_labels[pw$contamination], levels = cont_labels)
mlp <- ml_rates[ml_rates$setting != "H0" & ml_rates$contamination != "patchy", ]
mlp$setting <- factor(settings[mlp$setting], levels = settings)
mlp$contamination <- factor(cont_labels[mlp$contamination], levels = cont_labels)
nbreaks <- c(100, 200, 400, 800, 1600)

## McLeod-Li as an additional, dashed black line
pw <- rbind(pw[, c("setting", "n", "contamination", "label", "rate")],
            data.frame(setting = mlp$setting, n = mlp$n, contamination = mlp$contamination,
                       label = "McLeod–Li", rate = mlp$LB))
pw$label <- factor(pw$label, levels = c(labels, "McLeod–Li"))
cols_ml <- c(cols, "McLeod–Li" = "black")
lty_ml  <- setNames(c(rep("solid", length(labels)), "22"), names(cols_ml))
p <- ggplot(pw, aes(n, rate, colour = label, linetype = label)) +
  geom_hline(yintercept = 0.05, colour = "grey60", linetype = 3) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
  facet_grid(setting ~ contamination) +
  scale_x_log10(breaks = nbreaks) + scale_colour_manual(values = cols_ml) +
  scale_linetype_manual(values = lty_ml) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "sample size n (log scale)", y = "rejection rate", colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3)) + theme_paper
ggsave(file.path(fig_dir, "Figure_power_n.pdf"), p, width = 6.5, height = 9, device = cairo_pdf)

## ---- Figure: power of all tests (BP, H96, FP), appendix --------------------------
pa <- rates[rates$test %in% c("BP", "H96", "FP") & rates$setting != "H0" &
            rates$contamination != "patchy" & !is.na(rates$rate), ]
pa$label <- factor(pa$label, levels = labels)
pa$test <- factor(pa$test, levels = c("BP", "H96", "FP"), labels = c("BP test", "H96 test", "FP test"))
pa$setting <- factor(settings[pa$setting], levels = settings)
for (ct in c("clean", "isolated")) {
  p <- ggplot(pa[pa$contamination == ct, ], aes(n, rate, colour = label)) +
    geom_hline(yintercept = 0.05, colour = "grey60", linetype = 3) +
    geom_line(linewidth = 0.6) + geom_point(size = 0.8) +
    facet_grid(setting ~ test) +
    scale_x_log10(breaks = nbreaks) + scale_colour_manual(values = cols) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "sample size n (log scale)", y = "rejection rate", colour = NULL) +
    guides(colour = guide_legend(nrow = 3)) + theme_paper
  ggsave(file.path(fig_dir, sprintf("Figure_power_alltests_%s.pdf", ct)), p,
         width = 6.5, height = 9, device = cairo_pdf)
}

## ---- Figures: dependograms, clean and isolated outliers in one panel ------------
dep_plot <- function(s, n, free = FALSE) {
  d <- lags[lags$setting == s & lags$n == n & lags$method != "HSIC", ]
  d$method <- factor(d$method, levels = labels)
  d$contamination <- factor(cont_labels[d$contamination], levels = cont_labels[1:2])
  p <- ggplot(d, aes(lag, value, fill = contamination)) +
    (if (!free) geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)) +
    geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.7,
                 position = position_dodge(width = 0.8)) +
    facet_wrap(~ method, ncol = 3, scales = if (free) "free_y" else "fixed") +
    scale_fill_manual(values = c("grey85", "#E69F00")) +
    labs(x = NULL, y = "estimated dependence", fill = NULL) + theme_paper +
    theme(axis.text.x = element_text(size = 7))
  ggsave(file.path(fig_dir, sprintf("Figure_dep_%s_n%d.pdf", s, n)), p,
         width = 6.5, height = 8, device = cairo_pdf)
}
for (s in c("MA1", "AR1", "ARMA11", "NMA1")) for (n in c(200, 800)) dep_plot(s, n)
dep_plot("GARCH11", 200, free = TRUE); dep_plot("GARCH11", 1600, free = TRUE)

## ---- Figure: bias-corrected dependogram (MA(1), n = 800) --------------------------
## For the measures that are nonnegative by construction, the mean under H0
## (i.i.d. data, same n and contamination type, pooled over lags 1-5) is subtracted.
debias_plot <- function(s = "MA1", n = 800) {
  dm <- c("dCor", "dCor + bowl", "dCor + biloop", "nHSIC", "ξ-corr", "MIC")
  h0 <- lags[lags$setting == "H0" & lags$n == n & lags$method %in% dm, ]
  bias <- aggregate(value ~ method + contamination, data = h0, FUN = mean)
  names(bias)[3] <- "bias"
  d <- merge(lags[lags$setting == s & lags$n == n & lags$method %in% dm, ], bias)
  d$value <- d$value - d$bias
  d$method <- factor(d$method, levels = dm)
  d$contamination <- factor(cont_labels[d$contamination], levels = cont_labels[1:2])
  p <- ggplot(d, aes(lag, value, fill = contamination)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.7,
                 position = position_dodge(width = 0.8)) +
    facet_wrap(~ method, ncol = 3) +
    scale_fill_manual(values = c("grey85", "#E69F00")) +
    labs(x = NULL, y = "bias-corrected estimated dependence", fill = NULL) + theme_paper +
    theme(axis.text.x = element_text(size = 7))
  ggsave(file.path(fig_dir, sprintf("Figure_dep_debiased_%s_n%d.pdf", s, n)), p,
         width = 6.5, height = 4.4, device = cairo_pdf)
  bias
}
print(debias_plot("MA1", 800))

## ---- Figures: weak signal (power against the coefficient, n = 200) ---------------
wk <- do.call(rbind, lapply(list.files(res_dir, "^SimuWeak_.*_n200\\.txt$", full.names = TRUE), function(f) {
  r <- read_res(f)
  cbind(process = r$process[1], coef = r$coef[1], rej_rates(r, "main"))
}))
wk$label  <- factor(wk$label, levels = labels)
wk$family <- factor(family[as.character(wk$label)],
                    levels = c("Autocorrelation", "dCor and nHSIC", "ξ-corr and MIC"))
wk$contamination <- factor(cont_labels[wk$contamination], levels = cont_labels[1:2])
write.table(wk[, c("process", "coef", "contamination", "method", "rate")],
            file.path(res_dir, "rejection_rates_weak.txt"), row.names = FALSE)
for (pr in c("MA1", "AR1")) {
  d <- wk[wk$process == pr, ]
  ref <- d[d$method == "ACF", ]
  ref <- do.call(rbind, lapply(levels(d$family), function(fm) transform(ref, family = fm)))
  ref$family <- factor(ref$family, levels = levels(d$family))
  p <- ggplot(d, aes(coef, rate, colour = label)) +
    geom_hline(yintercept = 0.05, colour = "grey60", linetype = 3) +
    geom_line(data = ref, colour = "black", linetype = 2, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
    facet_grid(family ~ contamination) +
    scale_colour_manual(values = cols) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = if (pr == "MA1") expression(theta[1]) else expression(phi[1]),
         y = "rejection rate", colour = NULL) +
    guides(colour = guide_legend(nrow = 3)) + theme_paper
  ## Greek letters from a Unicode font instead of the Symbol font, so that the
  ## PDF text is extractable (with the Symbol font, theta is extracted as "q")
  ggsave(file.path(fig_dir, sprintf("Figure_weak_%s.pdf", pr)), p, width = 6.5, height = 7,
         device = function(...) cairo_pdf(..., symbolfamily = cairoSymbolFont("Arial", usePUA = FALSE)))
}

## ---- Figure: real data -------------------------------------------------------------
## SP500.csv is not part of the repository: run "Rscript RealData.R download" first
if (file.exists("SP500.csv")) {
  sp <- read.csv("SP500.csv")
  rd <- data.frame(date = as.Date(sp$Date[-1]), ret = 100 * diff(log(sp$Close)))
  p <- ggplot(rd, aes(date, ret)) +
    annotate("rect", xmin = min(rd$date), xmax = as.Date("2020-01-31"), ymin = -Inf, ymax = Inf,
             fill = "grey90") +
    geom_line(linewidth = 0.3) +
    labs(x = NULL, y = "log-return (%)") + theme_paper
  ggsave(file.path(fig_dir, "Figure_realdata.pdf"), p, width = 6.5, height = 2.4, device = cairo_pdf)
} else message("SP500.csv not found: Figure_realdata.pdf is not produced")

## ---- LaTeX table rows ----------------------------------------------------------------
fmt <- function(x, bold = TRUE) {
  s <- ifelse(is.na(x), "", sprintf("%.3f", x))
  if (bold) s <- ifelse(!is.na(x) & x >= 0.036 & x <= 0.064, paste0("\\textbf{", s, "}"), s)
  s
}
tex <- c("% generated by code/make_results.R", "")
h0 <- rates[rates$setting == "H0" & rates$test == "main", ]
mlh0 <- ml_rates[ml_rates$setting == "H0", ]
for (ct in list(c("clean", "isolated"), "patchy")) {
  tex <- c(tex, sprintf("%% size, H96/FP, %s", paste(ct, collapse = " + ")))
  for (m in labels) {
    v <- unlist(lapply(ct, function(cc) sapply(samplesizes, function(n)
      h0$rate[h0$label == m & h0$contamination == cc & h0$n == n])))
    tex <- c(tex, sprintf("%-15s & %s \\\\", m, paste(fmt(v, bold = TRUE), collapse = " & ")))
  }
  v <- unlist(lapply(ct, function(cc) sapply(samplesizes, function(n)
    mlh0$LB[mlh0$contamination == cc & mlh0$n == n])))
  tex <- c(tex, sprintf("%-15s & %s \\\\", "McLeod--Li", paste(fmt(v), collapse = " & ")), "")
}
## McLeod-Li power (Table in the text)
tex <- c(tex, "% McLeod-Li power (LB form, permutation): setting & clean n=100..800 & isolated n=100..800")
for (s in c("MA1", "AR1", "ARMA11", "NMA1", "GARCH11")) {
  m <- ml_rates[ml_rates$setting == s, ]
  v <- unlist(lapply(c("clean", "isolated"), function(cc) sapply(samplesizes, function(n)
    m$LB[m$contamination == cc & m$n == n])))
  tex <- c(tex, sprintf("%-10s & %s \\\\", settings[s], paste(sprintf("%.3f", v), collapse = " & ")))
}
## real data table
rp <- read.table(file.path(res_dir, "RealData_pvalues.txt"), header = TRUE)
rp <- rp[rp$method != "HSIC", ]
fp <- function(p) ifelse(p < 0.001, "$<0.001$", sprintf("%.3f", p))
tex <- c(tex, "", "% real data: method & p full & p preCOVID")
for (m in unique(rp$method)) {
  tex <- c(tex, sprintf("%-15s & %s & %s \\\\", sub("xi-corr", "$\\\\xi$-corr", m),
                        fp(rp$p_value[rp$method == m & rp$period == "full"]),
                        fp(rp$p_value[rp$method == m & rp$period == "preCOVID"])))
}
writeLines(tex, file.path(res_dir, "tables_revision.tex"))
cat("done\n")
