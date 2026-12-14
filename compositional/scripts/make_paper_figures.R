#!/usr/bin/env Rscript
# Rebuild the paper's benchmark figures, either from the released per-feature outputs or from
# the per-figure summary data that this script itself writes.
# The data file is paper_data.tar.gz deposited to Zenodo 10.5281/zenodo.25140570.
#
#   Rscript compositional/scripts/make_paper_figures.R [<data_dir>] [<out_dir>] [--write-data <dir>] [--from-data <dir>]
#   defaults: compositional/outputs/paper_data (the unpacked deposit) and compositional/figures
#
# Full mode (default): reads the per-feature files below, draws every figure and, with --write-data, also writes
# each figure's plotted data as <dir>/<figure>__<part>.csv.gz (a few MB in all).
# Summary mode (--from-data <dir>): reads those files instead of the deposit and draws the same figures with the
# same code, so the figures can be rebuilt from an earlier --write-data run without the full outputs.
#
# Inputs, full mode (one row per method x case x n x replicate x feature, unfiltered; see the deposit's README):
#   mirna_{nbsr,compositional,countbased}_features.csv.gz   miRNA benchmark: NBSR (HMC, Laplace); LinDA, ALDEx2, ANCOM-BC(2); DESeq2, edgeR
#   microbiome_features.csv.gz   microbiome benchmark (LNDM), NBSR (Laplace, diffuse intercept prior) and the competitors
#   conc_<A>_features.csv.gz     the concentration sweep (plain Dirichlet-multinomial at A = 38 ... 4000, and 10x depth)
# Outputs (out_dir):
#   fig_ranking_<bench>_pr.pdf, fig_ranking_<bench>_ap.pdf   precision-recall and mean average precision
#   fig_qvalue_<bench>.png, fig_lfsr_<bench>.png              adjusted p / lfsr against the true fold change
#   fig_concentration.pdf                                       samples needed vs concentration, and the sweep
#   fig_foldchange_<case>.png                                   estimated against true log fold change, microbiome
# Not built here: Figure 2 (fig_rare_feature: compositional/scripts/make_rare_feature_figure.R, from the two
# fig_rare_feature__*.csv.gz files in the deposit), the posterior of the compositional shift
# (scripts/shift_posterior_figure.R in nbsr-benchmarks, needs the draws), the compositional-shift toy figure
# (drawn, not computed), and the calibration diagnostics fig2a/fig2b/fig3, which the paper no longer shows.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
flag <- function(name) { i <- match(name, args); if (is.na(i)) NULL else args[i + 1] }
write_dir <- flag("--write-data"); from_dir <- flag("--from-data")
pos <- args[!args %in% c("--write-data", "--from-data", write_dir, from_dir)]
data_dir <- if (length(pos) >= 1) pos[1] else "compositional/outputs/paper_data/"
out <- if (length(pos) >= 2) pos[2] else "compositional/figures"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
if (!is.null(write_dir)) dir.create(write_dir, showWarnings = FALSE, recursive = TRUE)

# Each figure's plotted data lives in <dir>/<figure>__<part>.csv.gz. Factors are written as their labels and
# restored by the draw functions, which set the levels they need.
save_data <- function(figure, parts) {
  if (is.null(write_dir)) return(invisible())
  for (nm in names(parts)) fwrite(parts[[nm]], file.path(write_dir, sprintf("%s__%s.csv.gz", figure, nm)))
}
load_data <- function(figure, parts) {   # base read.csv: handles the quoted multi-line panel labels and needs no R.utils
  setNames(lapply(parts, function(nm) as.data.table(read.csv(gzfile(file.path(from_dir, sprintf("%s__%s.csv.gz", figure, nm))),
                                                             check.names = FALSE, stringsAsFactors = FALSE))), parts)
}

blue <- "#2a78d6"; orange <- "#eb6834"; grey_m <- "#8a8985"; grey_l <- "#c3c2bb"; ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e6e5e0"
labels <- c("nbsr-hmc" = "NBSR (HMC)", "nbsr-laplace" = "NBSR (Laplace)", "nbsr-laplace-wideint" = "NBSR (Laplace)",
            "linda" = "LinDA", "aldex2" = "ALDEx2", "ancombc" = "ANCOM-BC", "ancombc2" = "ANCOM-BC2",
            "deseq2" = "DESeq2", "edger-qlf" = "edgeR QLF", "edger-lrt" = "edgeR LRT")
cols <- c("NBSR (HMC)" = blue, "NBSR (Laplace)" = orange, "DESeq2" = grey_m, "edgeR QLF" = grey_m, "edgeR LRT" = grey_m,
          "LinDA" = grey_l, "ANCOM-BC" = grey_l, "ANCOM-BC2" = grey_l, "ALDEx2" = grey_l)
theme_paper <- function(base_size = 8) theme_minimal(base_size = base_size) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
        axis.title = element_text(colour = ink2), axis.text = element_text(colour = ink), strip.text = element_text(colour = ink, face = "bold"),
        legend.position = "none", plot.title = element_text(face = "bold", size = rel(1), colour = ink), plot.title.position = "plot",
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(4, 6, 4, 4))
pct <- function(x) paste0(round(100 * x), "%")
KEY <- c("simul_case", "sample_size", "replicate_id", "feature"); REP <- c("method", "simul_case", "sample_size", "replicate_id")
cfgs <- list(
  mirna = list(lfsr_method = "nbsr-hmc", common = FALSE, cases = c("LOW", "MED", "HIGH"),
               methods = c("nbsr-hmc", "nbsr-laplace", "linda", "aldex2", "ancombc", "ancombc2", "deseq2", "edger-qlf", "edger-lrt")),
  microbiome = list(lfsr_method = "nbsr-laplace-wideint", common = TRUE, cases = c("ALL25", "ALL50", "BAL50"),
               methods = c("nbsr-laplace-wideint", "linda", "aldex2", "ancombc2")))
outcome_cols <- c(TP = "#5aa469", FN = "#eb9a5c", FP = "#c0392b", TN = "#5b8fd1")
outcome_levels <- c("TP", "FN", "FP", "TN")

read_gz <- function(f) fread(cmd = paste("gzip -dc", shQuote(f)))   # no R.utils dependency
read_features <- function(bench) {   # the miRNA benchmark is released in three files (GitHub's file-size limit)
  fs <- Sys.glob(file.path(data_dir, paste0(bench, c("", "_nbsr", "_compositional", "_countbased"), "_features.csv.gz")))
  rbindlist(lapply(fs, read_gz), fill = TRUE) }
load_bench <- function(bench) {
  cfg <- cfgs[[bench]]
  D <- read_features(bench)[method %in% cfg$methods & simul_case %in% cfg$cases]
  for (col in c("tested", "called", "passed_sens")) if (!col %in% names(D)) D[, (col) := NA]
  for (col in c("q_value", "estimate", "se", "p_value", "true_effect_abs")) if (!col %in% names(D)) D[, (col) := NA_real_]
  nb <- startsWith(D$method, "nbsr")
  D[nb, `:=`(tested = TRUE, estimate = post_mean, se = post_sd, p_value = 2 * pnorm(-abs(post_mean / post_sd)), lfsr = pmin(p_pos, 1 - p_pos))]
  D[!nb, lfsr := NA_real_]
  D[is.na(tested), tested := FALSE]; D[is.na(true_effect_abs), true_effect_abs := true_effect]
  D[nb & tested == TRUE, q_value := p.adjust(p_value, "BH"), by = REP]          # NBSR's adjusted p: posterior-z Wald + BH
  D[, call := fcase(startsWith(method, "nbsr"), tested & !is.na(q_value) & q_value <= 0.05,
                    method == "ancombc2", tested & called %in% TRUE & passed_sens %in% TRUE, default = tested & called %in% TRUE)]
  D[is.na(call), call := FALSE]
  if (cfg$common) { ok <- D[, .(ok = all(tested) && .N == length(cfg$methods)), by = KEY][ok == TRUE, ..KEY]; D <- merge(D, ok, by = KEY) }
  D[, stat := fifelse(tested & is.finite(estimate / se), abs(estimate / se), -Inf)]
  D[, method_lab := factor(labels[method], labels[cfg$methods])]
  cat(bench, ":", nrow(D), "rows,", paste(cfg$methods, collapse = " "), "\n"); D
}
method_levels <- function(bench) unname(labels[cfgs[[bench]]$methods])

## ---- ranking, adjusted p and lfsr figures ---------------------------------------------------------------------------
# prep_*: the plotted data from the per-feature table; draw_*: the figure from that data. Summary mode skips prep.
prep_ranking <- function(bench, D) {
  pr_curve <- function(stat, de) { o <- order(-stat); de <- de[o]; tp <- cumsum(de); k <- seq_along(de)
    i <- unique(c(seq(1, length(de), length.out = min(length(de), 600)), length(de))); data.table(recall = tp[i] / sum(de), precision = tp[i] / k[i]) }
  PR <- D[, pr_curve(stat, is_de), by = .(method_lab, sample_size)]
  ap_one <- function(stat, de) { o <- order(-stat); de <- de[o]; tp <- cumsum(de); sum((tp / seq_along(de))[de]) / sum(de) }
  AP <- D[, .(ap = ap_one(stat, is_de)), by = c("method_lab", REP)][, .(ap = mean(ap)), by = .(method_lab, sample_size)]
  list(pr = PR, ap = AP)
}
# The precision-recall panel is the paper's Figure 3: count-based methods in purple, compositional in teal, NBSR in
# blue (HMC) and dot-dashed orange (Laplace), a dashed line at 95% precision; ANCOM-BC is not drawn there.
rank_cols <- c(cols[c("NBSR (HMC)", "NBSR (Laplace)")], "DESeq2" = "#756bb1", "edgeR QLF" = "#756bb1", "edgeR LRT" = "#756bb1",
               "LinDA" = "#2a9d8f", "ANCOM-BC2" = "#2a9d8f", "ALDEx2" = "#2a9d8f")
rank_lty <- setNames(ifelse(names(rank_cols) == "NBSR (Laplace)", "dotdash", "solid"), names(rank_cols))
theme_ranking <- function() theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.35),
        legend.position = "none", plot.title = element_text(face = "bold", size = 10), strip.text = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(4, 4, 4, 4))
draw_ranking <- function(bench, d) {
  lv <- intersect(method_levels(bench), names(rank_cols))
  PR <- copy(d$pr)[method_lab %in% lv]; AP <- copy(d$ap)[method_lab %in% lv]
  PR[, method_lab := factor(method_lab, lv)]; AP[, method_lab := factor(method_lab, lv)]
  ns <- sort(unique(PR$sample_size))
  is_nbsr <- function(m) grepl("^NBSR", m)
  PR <- rbind(PR[!is_nbsr(method_lab)], PR[method_lab == "NBSR (HMC)"], PR[method_lab == "NBSR (Laplace)"])
  p_a <- ggplot(PR, aes(recall, precision, colour = method_lab, group = method_lab)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey45", linewidth = 0.35) +
    geom_path(aes(linewidth = is_nbsr(method_lab), linetype = method_lab)) +
    facet_wrap(~sample_size, nrow = 1, labeller = labeller(sample_size = function(x) paste0("n = ", x))) +
    scale_linewidth_manual(values = c(`FALSE` = 0.55, `TRUE` = 1.15)) + scale_colour_manual(values = rank_cols) + scale_linetype_manual(values = rank_lty) +
    scale_x_continuous(labels = pct, limits = c(0, 1)) + scale_y_continuous(labels = pct, limits = c(0, 1)) +
    labs(title = "Precision against recall, pooled over replicates", x = "recall (perturbed features found)", y = "precision") + theme_ranking()
  lab <- AP[sample_size == max(ns)][order(ap)]; lab[, y := ap]; gap <- 0.045
  for (i in seq_len(nrow(lab))[-1]) if (lab$y[i] - lab$y[i - 1] < gap) lab$y[i] <- lab$y[i - 1] + gap
  lab[, y := y - max(0, max(y) - 1)]; lab[, colour := ifelse(is_nbsr(method_lab), rank_cols[as.character(method_lab)], ink2)]
  xr <- range(ns); xpad <- diff(xr) * 0.55
  p_b <- ggplot(AP, aes(sample_size, ap, colour = method_lab, group = method_lab)) + geom_line(aes(linewidth = is_nbsr(method_lab), linetype = method_lab)) + geom_point(aes(size = is_nbsr(method_lab))) +
    geom_segment(data = lab, aes(x = max(ns) * 1.01, xend = max(ns) * 1.06, y = ap, yend = y), colour = grid_col, linewidth = 0.3) +
    geom_text(data = lab, aes(x = max(ns) * 1.07, y = y, label = method_lab), colour = lab$colour, hjust = 0, size = 2.3) +
    scale_linewidth_manual(values = c(`FALSE` = 0.55, `TRUE` = 1.15)) + scale_size_manual(values = c(`FALSE` = 0.9, `TRUE` = 1.6)) +
    scale_colour_manual(values = rank_cols) + scale_linetype_manual(values = rank_lty) +
    scale_x_continuous(breaks = ns, limits = c(xr[1] * 0.9, xr[2] + xpad)) + scale_y_continuous(labels = pct, limits = c(0, 1)) + coord_cartesian(clip = "off") +
    labs(title = "Mean average precision", x = "samples per condition", y = "average precision") + theme_ranking()
  ggsave(file.path(out, paste0("fig_ranking_", bench, "_pr.pdf")), p_a, width = 7.2, height = 2.7, device = "pdf")
  ggsave(file.path(out, paste0("fig_ranking_", bench, "_ap.pdf")), p_b, width = 3.0, height = 2.4, device = "pdf")
  cat("mean AP:\n"); print(dcast(AP[, .(method_lab, sample_size, v = sprintf("%.3f", ap))], method_lab ~ sample_size, value.var = "v"))
}

prep_qvalue <- function(bench, D) {
  Q <- D[tested == TRUE & !is.na(q_value)]
  Q[, outcome := fcase(call & is_de, "TP", call & !is_de, "FP", !call & is_de, "FN", default = "TN")]
  st <- Q[, .(label = sprintf("FDR %.2f\nTPR %.2f", sum(call & !is_de) / max(sum(call), 1), sum(call & is_de) / sum(is_de))), by = .(method_lab, sample_size)]
  list(points = Q[, .(method_lab, sample_size, x = true_effect_abs / log(2), q_plot = pmax(q_value, 1e-4), outcome)], labels = st)
}
draw_qvalue <- function(bench, d) {
  Q <- copy(d$points); st <- copy(d$labels); lv <- method_levels(bench)
  Q[, `:=`(method_lab = factor(method_lab, lv), outcome = factor(outcome, outcome_levels))]; st[, method_lab := factor(method_lab, lv)]
  ns <- sort(unique(Q$sample_size))
  Q <- Q[order(match(outcome, c("TN", "FN", "TP", "FP")))]
  p_q <- ggplot(Q, aes(x, q_plot, colour = outcome)) + geom_hline(yintercept = 0.05, colour = "#c0392b", linetype = "22", linewidth = 0.35) +
    geom_point(size = 0.35, alpha = 0.6, position = position_jitter(width = 0.03, height = 0, seed = 1)) +
    geom_text(data = st, aes(x = Inf, y = 1, label = label), inherit.aes = FALSE, hjust = 1.05, vjust = 1.1, size = 2.1, colour = ink, lineheight = 0.9) +
    scale_colour_manual(values = outcome_cols, labels = c(TP = "true positive", FN = "false negative", FP = "false positive", TN = "true negative")) +
    scale_y_log10(breaks = c(1e-4, 1e-3, 1e-2, 0.05, 1), labels = c(expression("" <= 10^-4), expression(10^-3), expression(10^-2), "0.05", "1")) +
    facet_grid(method_lab ~ sample_size, labeller = labeller(sample_size = function(x) paste0("n = ", x))) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = expression("true " * log[2] * " fold change (absolute scale)"), y = "adjusted p-value") +
    theme_paper() + theme(legend.position = "top", legend.justification = "left", legend.title = element_blank(), legend.key.size = unit(8, "pt"), strip.text.y = element_text(angle = 0))
  ggsave(file.path(out, paste0("fig_qvalue_", bench, ".png")), p_q, width = 1.6 * length(ns) + 1.3, height = 0.95 * length(lv) + 0.9, dpi = 300, device = ragg::agg_png, bg = "white")
}

prep_lfsr <- function(bench, D) {
  cfg <- cfgs[[bench]]; L <- D[method == cfg$lfsr_method]; floor_lfsr <- 1 / 16000; thr <- 1e-3
  L[, call_l := pmax(p_pos, 1 - p_pos) >= 1 - thr]
  L[, outcome := fcase(call_l & is_de, "TP", call_l & !is_de, "FP", !call_l & is_de, "FN", default = "TN")]
  stl <- L[, .(label = sprintf("FDR %.1f%%\nFNR %.1f%%", 100 * sum(call_l & !is_de) / max(sum(call_l), 1), 100 * sum(!call_l & is_de) / sum(is_de))), by = .(setting = simul_case, sample_size)]
  list(points = L[, .(setting = simul_case, sample_size, x = true_effect_abs / log(2), lfsr_plot = pmax(lfsr, floor_lfsr), outcome)], labels = stl)
}
draw_lfsr <- function(bench, d) {
  cfg <- cfgs[[bench]]; L <- copy(d$points); stl <- copy(d$labels); floor_lfsr <- 1 / 16000; thr <- 1e-3
  L[, `:=`(setting = factor(setting, cfg$cases), outcome = factor(outcome, outcome_levels))]; stl[, setting := factor(setting, cfg$cases)]
  ns <- sort(unique(L$sample_size))
  L <- L[order(match(outcome, c("TN", "FN", "TP", "FP")))]
  p_l <- ggplot(L, aes(x, lfsr_plot, colour = outcome)) + geom_hline(yintercept = thr, colour = "#c0392b", linetype = "22", linewidth = 0.35) +
    geom_point(size = 0.4, alpha = 0.6, position = position_jitter(width = 0.03, height = 0, seed = 1)) +
    geom_text(data = stl, aes(x = Inf, y = 0.45, label = label), inherit.aes = FALSE, hjust = 1.05, vjust = 1, size = 2.1, colour = ink, lineheight = 0.9) +
    scale_colour_manual(values = outcome_cols, labels = c(TP = "true positive", FN = "false negative", FP = "false positive", TN = "true negative")) +
    scale_y_log10(breaks = c(floor_lfsr, 1e-3, 1e-2, 1e-1, 0.5), labels = c("0", expression(10^-3), expression(10^-2), "0.1", "0.5")) +
    facet_grid(sample_size ~ setting, scales = "free_x", labeller = labeller(sample_size = function(x) paste0("n = ", x))) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = expression("true " * log[2] * " fold change (absolute scale)"), y = "local false sign rate") +
    theme_paper() + theme(legend.position = "top", legend.justification = "left", legend.title = element_blank(), legend.key.size = unit(8, "pt"), strip.text.y = element_text(angle = 0))
  ggsave(file.path(out, paste0("fig_lfsr_", bench, ".png")), p_l, width = 6.5, height = 1.5 * length(ns) + 0.8, dpi = 300, device = ragg::agg_png, bg = "white")
}

ranking_figures <- function(bench) {
  if (is.null(from_dir)) {
    D <- load_bench(bench)
    rk <- prep_ranking(bench, D); 
    qv <- prep_qvalue(bench, D); 
    lf <- prep_lfsr(bench, D)
    save_data(paste0("fig_ranking_", bench), rk); save_data(paste0("fig_qvalue_", bench), qv); save_data(paste0("fig_lfsr_", bench), lf)
  } else {
    rk <- load_data(paste0("fig_ranking_", bench), c("pr", "ap")); 
    qv <- load_data(paste0("fig_qvalue_", bench), c("points", "labels"))
    lf <- load_data(paste0("fig_lfsr_", bench), c("points", "labels"))
  }
  draw_ranking(bench, rk); draw_qvalue(bench, qv); draw_lfsr(bench, lf)
}
ranking_figures("mirna"); ranking_figures("microbiome")

## ---- concentration figure: concentration_figure.R --------------------------------------------------------------------
# Panel (a) is a formula (no data); panel (b) is NBSR's power on the concentration sweep, the one part that is read.
z <- qnorm(0.975) + qnorm(0.8)
n_req <- function(pi, s, A) { I <- pi * s * A / (s + A); 2 * z^2 / (I * log(2)^2) }
grid <- 10^seq(-5, -0.7, length.out = 200)
curves <- rbindlist(list(
  data.table(pi = grid, n = n_req(grid, 9000, 38),   setting = "microbiome template: A = 38, 9,000 reads"),
  data.table(pi = grid, n = n_req(grid, 9000, 100),  setting = "benchmark: A = 100, 9,000 reads"),
  data.table(pi = grid, n = n_req(grid, 90000, 100), setting = "benchmark at 10x depth: A = 100, 90,000 reads"),
  data.table(pi = grid, n = n_req(grid, 1e7, 4350),  setting = "miRNA benchmark: A = 4,350, 10^7 reads")))
curves[, setting := factor(setting, unique(setting))]
pa <- ggplot(curves, aes(pi, n, colour = setting, linetype = setting)) +
  annotate("rect", xmin = 1e-5, xmax = 1e-3, ymin = 1, ymax = 3e5, alpha = 0.06) +
  annotate("text", x = c(10^-4, 10^-2.5, 10^-1.35), y = 1.6e5, label = c("LOW", "MED", "HIGH"), size = 3, colour = "grey30") +
  geom_vline(xintercept = c(1e-3, 1e-2), colour = "grey80", linewidth = 0.4) + geom_line(linewidth = 0.9) +
  scale_x_log10(breaks = 10^(-5:-1), labels = c("0.001%", "0.01%", "0.1%", "1%", "10%")) +
  scale_y_log10(breaks = 10^(0:5), labels = c("1", "10", "100", "1,000", "10,000", "100,000")) + coord_cartesian(ylim = c(1, 3e5)) +
  scale_colour_manual(values = c("#c4502a", "#2f6f7e", "#8fc3cb", "#5b5b5b")) + scale_linetype_manual(values = c("solid", "solid", "22", "solid")) +
  labs(x = "mean abundance of the feature", y = "samples per group for a two-fold change", title = "(a) Samples needed for a two-fold change") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", legend.title = element_blank(), legend.direction = "vertical",
                                        panel.grid.minor = element_blank(), plot.title = element_text(size = 10, face = "bold"))
gens <- c("conc_A38" = "A = 38", "conc_A100" = "A = 100", "conc_A400" = "A = 400", "conc_A1600" = "A = 1,600", "conc_A4000" = "A = 4,000", "conc_A100_d10" = "A = 100, 10x depth")
if (is.null(from_dir)) {
  pw <- rbindlist(lapply(names(gens), function(g) {
    f <- file.path(data_dir, paste0(g, "_features.csv.gz")); if (!file.exists(f)) return(NULL)
    s <- read_gz(f)[method == "nbsr-laplace-wideint" & simul_case == "ALL25" & is_de == TRUE]
    s[, .(TPR = mean(pmax(p_pos, 1 - p_pos) >= 0.999)), by = .(sample_size, stratum)][, setting := gens[[g]]] }))
  save_data("fig_concentration", list(power = pw))
} else pw <- load_data("fig_concentration", "power")$power
pw[, `:=`(setting = factor(setting, gens), stratum = factor(stratum, c("HIGH", "MED", "LOW")))]
pb <- ggplot(pw, aes(sample_size, TPR, colour = setting, linetype = setting)) + geom_line(linewidth = 0.8) + geom_point(size = 1.4) +
  facet_wrap(~stratum, nrow = 1) + scale_x_log10(breaks = c(40, 80, 160, 320)) + scale_y_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = c("#c4502a", "#2f6f7e", "#6a8f6f", "#8a6fa8", "#5b5b5b", "#8fc3cb")) + scale_linetype_manual(values = c(rep("solid", 5), "22")) +
  labs(x = "samples per group", y = "power (NBSR, lfsr <= 0.001)", title = "(b) Power rises with the concentration far more than with depth") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", legend.title = element_blank(), panel.grid.minor = element_blank(),
                                        plot.title = element_text(size = 10, face = "bold")) + guides(colour = guide_legend(nrow = 1))
pdf(file.path(out, "fig_concentration.pdf"), width = 10, height = 4.8)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = c(0.42, 0.58))))
print(pa, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)); print(pb, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(dev.off())
cat("wrote the figures to", out, "\n")

## ---- estimated against true log fold change, microbiome benchmark --------------------------------------------------
# Methods in rows and the four sample sizes in columns, every genus of the 20 replicates of one case (no filtered
# variants: the question here is the estimate, not the call): the reported log fold change
# (natural log; NBSR's posterior mean) against the true absolute-scale effect. Perturbed genera coloured by direction,
# unperturbed grey; genera a method did not test are absent and counted in the panel label; the identity line dashed.
lab2 <- c("nbsr-laplace-wsample_wideint" = "NBSR", "linda" = "LinDA", "ancombc2" = "ANCOM-BC2", "aldex2" = "ALDEx2")
prep_fc <- function(case) {
  D <- read_features("microbiome")[simul_case == case]
  D <- D[method %in% names(lab2)]
  D[is.na(tested), tested := FALSE]; D[startsWith(method, "nbsr"), `:=`(tested = TRUE, estimate = post_mean)]
  D[is.na(true_effect_abs), true_effect_abs := true_effect]
  D[, method_lab := lab2[method]]
  D[, kind := fcase(!is_de, "unperturbed", true_effect_abs > 0, "increased", default = "decreased")]
  st <- D[, .(label = sprintf("RMSE %.2f%s", sqrt(mean(((estimate - true_effect_abs)^2)[tested & is_de], na.rm = TRUE)),
                              if (sum(!tested & is_de) > 0) sprintf("\n%d perturbed untested", round(sum(!tested & is_de) / uniqueN(replicate_id))) else "")),
          by = .(method_lab, sample_size)]
  list(points = D[tested == TRUE & is.finite(estimate), .(method_lab, sample_size, true_effect_abs, estimate, kind)], labels = st)
}
draw_fc <- function(case, d, file) {
  P <- copy(d$points); st <- copy(d$labels)
  P[, method_lab := factor(method_lab, unname(lab2))]; st[, method_lab := factor(method_lab, unname(lab2))]
  xr <- range(P$true_effect_abs); xr <- xr + c(-0.15, 0.15) * diff(xr); yl <- c(min(xr[1], -1.5), max(xr[2], 1.5)) + c(-0.4, 0.4)
  P[, est_plot := pmax(pmin(estimate, yl[2]), yl[1])]   # estimates beyond the axis range are drawn at its edge
  clipped <- P[estimate != est_plot, .(outside = .N, of = nrow(P[method_lab == .BY$method_lab])), by = method_lab]
  cat(case, "estimates beyond the axis range (", paste(round(yl, 2), collapse = ", "), "):\n"); print(clipped)
  p <- ggplot(P[order(kind != "unperturbed")], aes(true_effect_abs, est_plot, colour = kind)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = grey_m, linewidth = 0.4) +
    geom_hline(yintercept = 0, colour = grid_col, linewidth = 0.3) +
    geom_point(size = 0.3, alpha = 0.45) +
    geom_text(data = st, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, hjust = -0.06, vjust = 1.15, size = 2.2, colour = ink, lineheight = 0.9) +
    scale_colour_manual(values = c(unperturbed = grey_l, increased = orange, decreased = blue), breaks = c("increased", "decreased", "unperturbed")) +
    facet_grid(method_lab ~ sample_size, labeller = labeller(sample_size = function(x) paste0("n = ", x))) +
    coord_equal(xlim = xr, ylim = yl, expand = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = "true log fold change (absolute abundance)", y = "estimated log fold change") +
    theme_paper() + theme(legend.position = "top", legend.justification = "left", legend.title = element_blank(), legend.key.size = unit(8, "pt"), strip.text.y = element_text(angle = 0))
  ggsave(file.path(out, file), p, width = 6.8, height = 1.5 * 4 * diff(yl) / diff(xr) + 0.9, dpi = 300, device = ragg::agg_png, bg = "white")
}
fc_figure <- function(case, file) {
  d <- if (is.null(from_dir)) { d <- prep_fc(case); save_data(paste0("fig_foldchange_", case), d); d } else load_data(paste0("fig_foldchange_", case), c("points", "labels"))
  draw_fc(case, d, file)
}
fc_figure("BAL50", "fig_foldchange_BAL50.png")
fc_figure("ALL50", "fig_foldchange_ALL50.png")
cat("wrote the fold-change figures\n")
if (!is.null(write_dir)) cat("wrote the figure data to", write_dir, "\n")
