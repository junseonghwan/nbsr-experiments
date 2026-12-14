#!/usr/bin/env Rscript
# Figure 2: the abundance-dependent dispersion regularises the fitted means of sparse features, shown on real fits.
#
# One miRNA benchmark replicate (HIGH, n = 10 per condition, replicate 1) and three null miRNAs spanning the
# abundance range, labelled by their true proportion in the fitted panel. Two fits of the same data:
#   oracle : model/nbsr_oracle.stan, log phi_ij supplied as data at its exact Dirichlet-multinomial value
#            logit(pi_ij) + log(1 + kappa(g)), so the dispersion is right in both conditions and fixed
#   NBSR   : model/nbsr.stan, log phi_ij = b_0 + b_j + b_pi logit(pi_ij)
#
# Top row    control-group log-likelihood of each feature as a function of the assumed log proportion relative to
#            the truth, holding every other feature fixed. The oracle curve uses the true precision; the NBSR
#            curve uses that fit's posterior means of b_0, b_pi and b_j, so its precision moves with the proportion.
# Bottom row posterior of the control log proportion from the two actual fits (16,000 draws each), same x axis.
#
#   Rscript compositional/scripts/make_rare_feature_figure.R [<data_dir>] [<out_dir>]
#   defaults: compositional/outputs/paper_data (the unpacked deposit) and compositional/figures
#
# Inputs, in <data_dir> (part of the deposit):
#   fig_rare_feature__loglik.csv.gz      the profile log-likelihood curves: feature, x, model, ll, and per feature
#                                        true_size, pi_true, alpha, zeros, mean_count
#   fig_rare_feature__posterior.csv.gz   the 16,000 posterior draws of log(estimated / true control proportion)
#                                        per feature under each fit: fit, v, feature
# Both were computed from the two fits' posterior draws (about 230 MB, not deposited) by the pipeline version of
# this script. Output: <out_dir>/fig_rare_feature.pdf and .png; the numbers quoted in the text are printed at the end.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(grid) })
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "compositional/outputs/paper_data"
out_dir <- if (length(args) >= 2) args[2] else "compositional/figures"; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
read_gz <- function(f) read.csv(gzfile(file.path(data_dir, f)), check.names = FALSE, stringsAsFactors = FALSE)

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

## ---- top row: profile log-likelihood of one feature's control proportion ----
loglik_full <- read_gz("fig_rare_feature__loglik.csv.gz")
model_levels <- unique(loglik_full$model); xs <- sort(unique(loglik_full$x))
loglik <- loglik_full %>% group_by(feature) %>% mutate(ll = ifelse(ll < max(ll, na.rm = TRUE) - 15, NA_real_, ll)) %>% ungroup()
loglik$feature <- factor(loglik$feature, levels = unique(loglik$feature)); loglik$model <- factor(loglik$model, levels = model_levels)
loglik_full$feature <- factor(loglik_full$feature, levels = levels(loglik$feature)); loglik_full$model <- factor(loglik_full$model, levels = model_levels)

p_top <- ggplot(loglik, aes(x, ll, colour = model)) +
  geom_vline(xintercept = 0, colour = grey_m, linetype = "22", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c(blue, orange)) +
  facet_wrap(~feature, nrow = 1, scales = "free_y", labeller = label_parsed) +
  labs(x = "log( assumed proportion / true proportion )", y = "control-group log-likelihood") +
  theme_paper()

## ---- bottom row: posterior of the control log proportion, both fits ---------
fit_levels <- c("oracle fit", "NBSR fit")
post <- read_gz("fig_rare_feature__posterior.csv.gz")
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
pdf(file.path(out_dir, "fig_rare_feature.pdf"), width = W, height = H)
draw_col(list(p_top, p_bot), c(1, 1)); dev.off()
ragg::agg_png(file.path(out_dir, "fig_rare_feature.png"), width = W, height = H, units = "in", res = 200, background = "white")
draw_col(list(p_top, p_bot), c(1, 1)); dev.off()

## ---- numbers for the caption -------------------------------------------------
info <- loglik %>% distinct(feature, pi_true, alpha, true_size, zeros, mean_count)
print(as.data.frame(info))
cost <- loglik_full %>% group_by(feature, model) %>%
  summarise(`2` = ll[abs(x) < 1e-9] - ll[abs(x - 2) < 1e-9], `4` = ll[abs(x) < 1e-9] - ll[abs(x - 4) < 1e-9],
            `6` = ll[abs(x) < 1e-9] - ll[abs(x - 6) < 1e-9], .groups = "drop")
cat("\nlog-likelihood cost (nats) of overshooting the truth by 2, 4, 6 log units:\n")
print(as.data.frame(cost))
cat("\nposterior mean and sd of log(est/true), control proportion:\n")
print(post %>% group_by(feature, fit) %>% summarise(mean = round(mean(v), 2), sd = round(sd(v), 2), .groups = "drop") %>% as.data.frame())
