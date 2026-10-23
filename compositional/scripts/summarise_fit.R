#!/usr/bin/env Rscript
# Rebuild one fit's per-feature summary (summary.rds) from its raw outputs: the step the pipeline's postprocess.R
# performs, without the pipeline.
#
#   Rscript compositional/scripts/summarise_fit.R <unit_dir> <fc.csv> [--fraction <f>] [--out <file>]
#
# <unit_dir> is a fit directory from the deposit's raw outputs: it must hold beta_draws.rds (draws x covariates x
# J-1 coefficients in ALR space, the reference feature last; HMC draws or the Laplace Gaussian draws), stan_data.rds
# (the counts the model saw, feature names in colnames(Y)) and fit_complete.json (method, case, sample size,
# replicate, chains). <fc.csv> is the replicate's truth file from the inputs deposit. The estimand is the one of
# model/estimand.R: the CLR treatment effect of every draw re-centred on the mode of that draw's effects over the
# reference set, by default the whole panel (--fraction 1; a smaller fraction keeps the most abundant features, with
# a floor of 30). Writes summary.rds (default: beside the inputs, as <unit_dir>/summary.rds) with the posterior
# mean, sd, P(effect > 0), eleven quantiles and the truth columns, and prints the split-chain diagnostics of the
# estimand. Then scripts/export_paper_data.R combines the summaries of a results tree into the released tables.
suppressPackageStartupMessages({ library(data.table); library(matrixStats); library(posterior); library(jsonlite) })
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "..", "model", "estimand.R"))
args <- commandArgs(trailingOnly = TRUE)
take <- function(flag, default) { i <- match(flag, args); if (is.na(i)) return(default); v <- args[i + 1]; args <<- args[-c(i, i + 1)]; v }
fraction <- as.numeric(take("--fraction", "1")); out <- take("--out", NA)
if (length(args) != 2) stop("Usage: summarise_fit.R <unit_dir> <fc.csv> [--fraction <f>] [--out <file>]", call. = FALSE)
unit <- args[1]; fc_file <- args[2]
marker <- read_json(file.path(unit, "fit_complete.json"), simplifyVector = TRUE)
stan_data <- readRDS(file.path(unit, "stan_data.rds")); beta_draws <- readRDS(file.path(unit, "beta_draws.rds"))
true_fc <- fread(fc_file)
abundance <- colSums(stan_data$Y) / sum(stan_data$Y)
res <- delta_from_beta(beta_draws, abundance = abundance, fraction = fraction)
cat("Summarising", res$n_draws, "draws of", marker$method_id, marker$simul_case, marker$sample_size, marker$replicate_id,
    "(reference set:", res$centring_set_size, "of", ncol(stan_data$Y), "features)\n")
diag <- delta_adj_diagnostics(res$Delta_adj, num_chains = marker$chains)
cat(sprintf("rhat max %.3f, ESS bulk min %.0f\n", max(diag$rhat), min(diag$ess_bulk)))
summary_dt <- summarize_delta(res$Delta_adj, colnames(stan_data$Y), marker$method_id, marker$simul_case,
                              marker$sample_size, marker$replicate_id, true_fc, centring_fraction = res$centring_fraction)
if (is.na(out)) out <- file.path(unit, "summary.rds")
saveRDS(summary_dt, out); cat("wrote", out, "\n")
