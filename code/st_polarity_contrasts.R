#!/usr/bin/env Rscript
# Divergent vs convergent contrast from the cached polarity-only fits.
#
# No model is refitted. For each group, reads brms_model_cache_polarity.rds
# (fitted by brms_polarity.R) from:
#   <group>/brms_polarity/                 main data
#   <group>/brms_refits/gene_gene_only/    gene-gene pairs only
# and writes brms_polarity_contrast_row.tsv next to it. Estimates are
# posterior medians with 95% CrIs, as in brms_contrast.R.
#
# Usage (from anywhere): Rscript code/st_polarity_contrasts.R [group ...]
# Default: all groups.

options(warn = 1)
if (!requireNamespace("brms", quietly = TRUE)) {
  stop("Missing required R package: brms")
}

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))

groups <- commandArgs(trailingOnly = TRUE)
if (length(groups) == 0) {
  groups <- c(
    "fungi_mit", "metazoans_mit", "plants_mit", "protists_mit",
    "green_algae_mit", "plants_plt", "protists_plt", "green_algae_plt"
  )
}
runs <- c("brms_polarity", file.path("brms_refits", "gene_gene_only"))
conv_name <- "b_polarity_3binconv"
div_name <- "b_polarity_3bindiv"

contrast_row <- function(dir) {
  fit <- readRDS(file.path(dir, "brms_model_cache_polarity.rds"))
  dr <- posterior::as_draws_df(fit, variable = c(conv_name, div_name))
  conv <- dr[[conv_name]]
  div <- dr[[div_name]]

  # The cache must be the fit behind the published folds
  ref <- read.delim(file.path(dir, "brms_polarity_row.tsv"))
  same_fit <- nrow(fit$data) == ref$N_regions &&
    abs(mean(conv) - ref$beta_log10_convergent_vs_same) < 1e-6 &&
    abs(mean(div) - ref$beta_log10_divergent_vs_same) < 1e-6
  if (!same_fit) {
    stop("cached fit does not match brms_polarity_row.tsv")
  }

  x <- div - conv
  q <- unname(quantile(x, c(0.5, 0.025, 0.975)))
  data.frame(
    model = "polarity",
    delta = q[1],
    delta_lo = q[2],
    delta_hi = q[3],
    ratio_div_over_conv = 10^q[1],
    ratio_lo = 10^q[2],
    ratio_hi = 10^q[3],
    P_div_gt_conv = mean(x > 0),
    P_conv_gt_div = mean(x < 0),
    N_regions = ref$N_regions
  )
}

failures <- character(0)
for (g in groups) {
  for (run in runs) {
    dir <- file.path(base, g, run)
    label <- file.path(g, run)
    row <- tryCatch(contrast_row(dir), error = function(e) {
      message("FAILED ", label, ": ", conditionMessage(e))
      NULL
    })
    invisible(gc())
    if (is.null(row)) {
      failures <- c(failures, label)
      next
    }
    write.table(
      row,
      file.path(dir, "brms_polarity_contrast_row.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    cat(sprintf(
      "%-45s div/conv %.2f (%.2f, %.2f)  P(div > conv) = %.4f\n",
      label, row$ratio_div_over_conv, row$ratio_lo, row$ratio_hi,
      row$P_div_gt_conv
    ))
  }
}

if (length(failures) > 0) {
  stop(length(failures), " run(s) failed: ", paste(failures, collapse = ", "))
}
