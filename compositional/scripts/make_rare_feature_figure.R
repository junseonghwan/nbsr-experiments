#!/usr/bin/env Rscript
# Figure: the abundance-dependent dispersion regularises the fitted means of sparse features, shown on real fits.
#
# One miRNA benchmark replicate (HIGH, n = 10 per condition, replicate 1) and three null miRNAs spanning the
# abundance range, labelled by their true proportion in the fitted panel. Two fits of the same data:
#   oracle : model/nbsr_oracle.stan in nbsr-benchmarks, log phi_ij supplied as data at its exact
#            Dirichlet-multinomial value logit(pi_ij) + log(1 + kappa(g)) (results root "-ablation",
#            method nbsr_oracle-hmc), so the dispersion is right in both conditions and fixed
#   NBSR   : model/nbsr.stan, log phi_ij = b_0 + b_j + b_pi logit(pi_ij) (results root, method nbsr-hmc)
#
# Top row    control-group log-likelihood of each feature as a function of the assumed log proportion relative to
#            the truth, holding every other feature fixed. The oracle curve uses the true precision; the NBSR
#            curve uses that fit's posterior means of b_0, b_pi and b_j, so its precision moves with the proportion.
# Bottom row posterior of the control log proportion from the two actual fits (16,000 draws each), same x axis.
#
# Inputs : $NBSR_DATA_ROOT/HIGH/sample_10/rep1/fc.csv
#          $NBSR_RESULTS_ROOT/nbsr-hmc/HIGH/sample_10/rep1/{stan_data,beta_draws,b_0_draws,b_pi_draws,b_j_draws}.rds
#          $NBSR_RESULTS_ROOT-ablation/nbsr_oracle-hmc/HIGH/sample_10/rep1/{stan_data,beta_draws}.rds
# Output : images/fig_rare_feature.pdf (+ PNG preview); the numbers quoted in the text are printed at the end.
# Reads two beta_draws.rds (about 200 MB): run it on a compute node, from the paper directory:
#   NBSR_DATA_ROOT=... NBSR_RESULTS_ROOT=... Rscript scripts/make_rare_feature_figure.R [--write-data <dir>]
# --write-data writes the plotted data (<dir>/fig_rare_feature__loglik.csv.gz, the profile log-likelihood curves,
# and __posterior.csv.gz, the 16,000 posterior draws of each feature under each fit); with --from-data <dir> the
# figure is drawn from those two files alone, which is how the paper repository's data/summary rebuilds it.
# The poster's version (poster/scripts/make_rare_feature_figure.R) is the same figure labelled by the Dirichlet
# parameter alpha_j and with in-figure titles.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(matrixStats); library(grid) })
args <- commandArgs(trailingOnly = TRUE)
flag <- function(name) { i <- match(name, args); if (is.na(i)) NULL else args[i + 1] }
write_dir <- flag("--write-data"); from_dir <- flag("--from-data")
if (!is.null(write_dir)) dir.create(write_dir, recursive = TRUE, showWarnings = FALSE)
read_gz <- function(f) read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)

data_root <- Sys.getenv("NBSR_DATA_ROOT", "/mnt/home/DDN_Copy/rochester/sjun1/nbsr/data/total_imbalanced")
res_root  <- Sys.getenv("NBSR_RESULTS_ROOT", "/mnt/home/DDN_Copy/rochester/sjun1/nbsr/results/nbsr-results")
abl_root  <- paste0(res_root, "-ablation")
unit      <- file.path("HIGH", "sample_10", "rep1")
features  <- c("hsa-miR-1-5p", "hsa-miR-95-3p", "hsa-miR-28-3p")
out_dir   <- "images"
dir.create(out_dir, showWarnings = FALSE)

blue <- "#2a78d6"; orange <- "#eb6834"
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e6e5e0"; grey_m <- "#8a8985"
theme_paper <- function(base_size = 10) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          axis.title = element_text(colour = ink2, size = rel(0.9)),
          axis.text = element_text(colour = ink, size = rel(0.85)),
          strip.text = element_text(colour = ink, size = rel(0.95), hjust = 0),
          legend.position = "top", legend.justification = "left",
          legend.title = element_blank(), legend.text = element_text(colour = ink, size = rel(0.9)),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -6, 0),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(4, 8, 2, 4))
}

if (is.null(from_dir)) {
## ---- load the unit ----------------------------------------------------------
base_dir   <- file.path(res_root, "nbsr-hmc", unit)
oracle_dir <- file.path(abl_root, "nbsr_oracle-hmc", unit)
sd  <- readRDS(file.path(base_dir, "stan_data.rds"))
sdo <- readRDS(file.path(oracle_dir, "stan_data.rds"))
fc  <- read.csv(file.path(data_root, unit, "fc.csv"))
mirna <- colnames(sd$Y); J <- length(mirna)
stopifnot(all(features %in% mirna), identical(colnames(sdo$Y), mirna))
fc <- fc[match(mirna, fc$miRNA), ]
pi_true <- fc$alpha_null / sum(fc$alpha_null)        # true control proportion within the fitted panel
ctrl <- sd$X[, "trt"] == 0
Yc <- sd$Y[ctrl, , drop = FALSE]; sc <- sd$s[ctrl]

b_base   <- readRDS(file.path(base_dir, "beta_draws.rds"))     # draws x 2 x (J-1)
b_oracle <- readRDS(file.path(oracle_dir, "beta_draws.rds"))
b0  <- mean(readRDS(file.path(base_dir, "b_0_draws.rds")))
bpi <- mean(readRDS(file.path(base_dir, "b_pi_draws.rds")))
bj  <- readRDS(file.path(base_dir, "b_j_draws.rds"))
bj  <- if (is.matrix(bj)) colMeans(bj) else as.numeric(bj)
stopifnot(length(bj) == J, dim(b_base)[3] == J - 1, dim(b_oracle)[3] == J - 1)

log_pi0 <- function(b) { eta <- cbind(b[, 1, ], 0); eta - rowLogSumExps(eta) }
lpi_base   <- log_pi0(b_base)
lpi_oracle <- log_pi0(b_oracle)

# Facet label: the miRNA and its true proportion, as "pi == 2.3 %*% 10^-5" for label_parsed.
sci <- function(x) { e <- floor(log10(x)); m <- x / 10^e; sprintf("%.1f %%*%% 10^%d", m, e) }
lab <- function(j) sprintf('"%s"~~pi[j] == %s', sub("^hsa-", "", mirna[j]), sci(pi_true[j]))

## ---- top row: profile log-likelihood of one feature's control proportion ----
xs <- seq(-4, 6, by = 0.02)
model_levels <- c("oracle: true dispersion, fixed", "NBSR: dispersion follows the proportion")
loglik <- bind_rows(lapply(features, function(f) {
  j <- match(f, mirna)
  y <- Yc[, j]
  phi_or <- exp(sdo$log_phi_fixed[ctrl, j][1])            # constant within the control group
  ll <- function(x, phi) sum(dnbinom(y, size = phi, mu = sc * pi_true[j] * exp(x), log = TRUE))
  ll_or <- vapply(xs, ll, numeric(1), phi = phi_or)
  ll_bs <- vapply(xs, function(x) {
    p <- pi_true[j] * exp(x)
    if (p >= 1) NA_real_ else ll(x, exp(b0 + bj[j] + bpi * qlogis(p)))
  }, numeric(1))
  tibble(feature = lab(j), x = rep(xs, 2), model = rep(model_levels, each = length(xs)),
         ll = c(ll_or, ll_bs), true_size = phi_or, pi_true = pi_true[j], alpha = fc$alpha_null[j],
         zeros = sum(y == 0), mean_count = mean(y))
}))
loglik_full <- loglik   # untruncated, for the numbers printed at the end
loglik <- loglik %>% group_by(feature) %>% mutate(ll = ifelse(ll < max(ll, na.rm = TRUE) - 15, NA_real_, ll)) %>% ungroup()
loglik$feature <- factor(loglik$feature, levels = unique(loglik$feature))
loglik$model <- factor(loglik$model, levels = model_levels)
} else {
  loglik_full <- read_gz(file.path(from_dir, "fig_rare_feature__loglik.csv.gz"))
  model_levels <- unique(loglik_full$model); xs <- sort(unique(loglik_full$x))
  loglik <- loglik_full %>% group_by(feature) %>% mutate(ll = ifelse(ll < max(ll, na.rm = TRUE) - 15, NA_real_, ll)) %>% ungroup()
  loglik$feature <- factor(loglik$feature, levels = unique(loglik$feature)); loglik$model <- factor(loglik$model, levels = model_levels)
  loglik_full$feature <- factor(loglik_full$feature, levels = levels(loglik$feature)); loglik_full$model <- factor(loglik_full$model, levels = model_levels)
}

p_top <- ggplot(loglik, aes(x, ll, colour = model)) +
  geom_vline(xintercept = 0, colour = grey_m, linetype = "22", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c(blue, orange)) +
  facet_wrap(~feature, nrow = 1, scales = "free_y", labeller = label_parsed) +
  labs(x = "log( assumed proportion / true proportion )", y = "control-group log-likelihood") +
  theme_paper()

## ---- bottom row: posterior of the control log proportion, both fits ---------
fit_levels <- c("oracle fit", "NBSR fit")
if (is.null(from_dir)) {
post <- bind_rows(lapply(features, function(f) {
  j <- match(f, mirna)
  bind_rows(tibble(fit = fit_levels[1], v = lpi_oracle[, j] - log(pi_true[j])),
            tibble(fit = fit_levels[2], v = lpi_base[, j]   - log(pi_true[j]))) %>%
    mutate(feature = lab(j))
}))
if (!is.null(write_dir)) {
  write.csv(as.data.frame(loglik_full), gzfile(file.path(write_dir, "fig_rare_feature__loglik.csv.gz")), row.names = FALSE)
  write.csv(as.data.frame(post), gzfile(file.path(write_dir, "fig_rare_feature__posterior.csv.gz")), row.names = FALSE)
  cat("wrote the figure data to", write_dir, "\n")
}
} else post <- read_gz(file.path(from_dir, "fig_rare_feature__posterior.csv.gz"))
post$feature <- factor(post$feature, levels = levels(loglik$feature))
post$fit <- factor(post$fit, levels = fit_levels)
means <- post %>% group_by(feature, fit) %>% summarise(m = mean(v), .groups = "drop")

p_bot <- ggplot(post, aes(v, colour = fit, fill = fit)) +
  geom_vline(xintercept = 0, colour = grey_m, linetype = "22", linewidth = 0.4) +
  geom_density(alpha = 0.18, linewidth = 0.8, adjust = 1.5) +
  geom_vline(data = means, aes(xintercept = m, colour = fit), linetype = "13", linewidth = 0.7) +
  scale_colour_manual(values = c(blue, orange)) +
  scale_fill_manual(values = c(blue, orange)) +
  coord_cartesian(xlim = range(xs)) +
  facet_wrap(~feature, nrow = 1, scales = "free_y", labeller = label_parsed) +
  labs(x = "log( estimated proportion / true proportion )", y = "posterior density") +
  theme_paper() + theme(axis.text.y = element_blank())

draw_col <- function(plots, heights) {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(length(plots), 1, heights = unit(heights, "null"))))
  for (k in seq_along(plots)) print(plots[[k]], vp = viewport(layout.pos.row = k, layout.pos.col = 1))
}
W <- 7.2; H <- 4.6
cairo_pdf(file.path(out_dir, "fig_rare_feature.pdf"), width = W, height = H)
draw_col(list(p_top, p_bot), c(1, 1)); dev.off()
ragg::agg_png(file.path(out_dir, "fig_rare_feature.png"), width = W, height = H, units = "in", res = 200, background = "white")
draw_col(list(p_top, p_bot), c(1, 1)); dev.off()

## ---- numbers for the caption -------------------------------------------------
if (is.null(from_dir)) {
cat("\nunit:", unit, " control samples:", sum(ctrl), " features modelled:", J, "\n")
cat("NBSR posterior means: b_0 =", round(b0, 3), " b_pi =", round(bpi, 3), "\n")
}
info <- loglik %>% distinct(feature, pi_true, alpha, true_size, zeros, mean_count)
print(as.data.frame(info))
cost <- loglik_full %>% group_by(feature, model) %>%
  summarise(`2` = ll[abs(x) < 1e-9] - ll[abs(x - 2) < 1e-9], `4` = ll[abs(x) < 1e-9] - ll[abs(x - 4) < 1e-9],
            `6` = ll[abs(x) < 1e-9] - ll[abs(x - 6) < 1e-9], .groups = "drop")
cat("\nlog-likelihood cost (nats) of overshooting the truth by 2, 4, 6 log units:\n")
print(as.data.frame(cost))
cat("\nposterior mean and sd of log(est/true), control proportion:\n")
print(post %>% group_by(feature, fit) %>% summarise(mean = round(mean(v), 2), sd = round(sd(v), 2), .groups = "drop") %>% as.data.frame())
