#!/usr/bin/env Rscript
# Posterior predictive draws for the Type_Length "both" model and the
# Sigma_ICC distributional model (MBE review, Reviewer 2 minor point 5).
#
# No model is refitted: both fits are read from the caches that
# brms_type_length.R and brms_sigma_icc.R wrote next to <models.rds>.
#
# Only raw data are written; statistics and plots are made in code/.
#   ppc_rows.tsv          one row per sampled IGR: its row in brms_input.tsv
#                         and the model variables, incl. observed log10 length
#   ppc_draws.tsv         posterior draw ids used (same for both models)
#   ppc_yrep_both.tsv.gz  simulated log10 lengths, both model
#   ppc_yrep_sigma.tsv.gz simulated log10 lengths, sigma model
# The yrep files have one row per line of ppc_rows.tsv (same order) and one
# column per draw (d1..dN, in ppc_draws.tsv order).
#
# Rows are sampled per polarity class (at most N_PER_CLASS each, all rows of
# a smaller class), so the convergent class is not swamped by same-polarity
# rows. Draws are simulated with the taxon effects included (re_formula =
# NULL), i.e. the fitted taxa, as in a standard pp_check.
#
# Settings (environment variables):
#   PPC_NDRAWS       posterior draws to simulate (default 200)
#   PPC_N_PER_CLASS  maximum IGRs sampled per polarity class (default 10000)

options(warn = 1)
required_packages <- c("brms")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

for (pkg in required_packages) {
  suppressPackageStartupMessages(
    library(pkg, character.only = TRUE)
  )
}

log_time <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
}

log_duration <- function(label, expr) {
  t0 <- Sys.time()
  result <- force(expr)
  message(sprintf(
    "  -> %s finished in %.1f min",
    label,
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ))
  result
}

script_start <- Sys.time()
log_time("Script started (posterior predictive draws: both + sigma models)")

seed <- 42
set.seed(seed)
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop(
    "Exactly 3 arguments required\n",
    "Usage: Rscript brms_ppc.R <brms_input.tsv> <models.rds> <out_dir>"
  )
}

igs_path <- args[1]
out_name <- args[2]
out_dir <- args[3]

positive_int_env <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, as.character(default))))
  if (is.na(v) || v <= 0) stop(name, " must be a positive integer")
  v
}
n_draws <- positive_int_env("PPC_NDRAWS", 200)
n_per_class <- positive_int_env("PPC_N_PER_CLASS", 10000)

factor_levels <- c("same", "conv", "div")

cache_both <- sub("\\.rds$", "_cache_both.rds", out_name)
cache_sigma <- sub("\\.rds$", "_cache_sigma.rds", out_name)

for (cf in c(cache_both, cache_sigma)) {
  if (!file.exists(cf)) {
    stop(
      "Expected cache not found: ",
      cf,
      "\n",
      "Run brms_type_length.R and brms_sigma_icc.R for this group first."
    )
  }
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

log_time(paste("Input rows from:", igs_path))
log_time(paste("Both model:     ", cache_both))
log_time(paste("Sigma model:    ", cache_sigma))
log_time(paste("Output folder:  ", out_dir))
message("Draws to simulate: ", n_draws)
message("Max IGRs per polarity class: ", n_per_class)

# Only the row count is needed: the model variables come from the fits.
n_input <- length(readLines(igs_path)) - 1L

m_both <- log_duration("Loading both model", readRDS(cache_both))
d_both <- m_both$data

# Rows must line up with brms_input.tsv so that the notebook can join back
# (AN, ID, ...) by row number.
if (nrow(d_both) != n_input) {
  stop(sprintf(
    "both model has %d rows, brms_input.tsv has %d: rows were dropped at fit time",
    nrow(d_both), n_input
  ))
}

model_vars <- c(
  "log10_igr_len", "polarity_3bin", "flank", "flanking_types", "ncbi_taxid"
)
missing_vars <- setdiff(model_vars, names(d_both))
if (length(missing_vars) > 0) {
  stop("both model data lacks: ", paste(missing_vars, collapse = ", "))
}

# Stratified row sample, sorted so the output follows the input order.
pol <- as.character(d_both$polarity_3bin)
rows <- sort(unlist(lapply(factor_levels, function(cl) {
  idx <- which(pol == cl)
  if (length(idx) > n_per_class) idx <- idx[sample.int(length(idx), n_per_class)]
  idx
}), use.names = FALSE))

message("\nSampled IGRs per polarity class (of all rows):")
print(rbind(
  sampled = table(factor(pol[rows], levels = factor_levels)),
  all = table(factor(pol, levels = factor_levels))
))

nd <- d_both[rows, model_vars, drop = FALSE]

n_total_draws <- brms::ndraws(m_both)
if (n_draws > n_total_draws) {
  stop(sprintf("PPC_NDRAWS = %d exceeds the %d posterior draws", n_draws, n_total_draws))
}
draw_ids <- sort(sample.int(n_total_draws, n_draws))

simulate <- function(fit, label) {
  set.seed(seed)
  yrep <- log_duration(
    sprintf("posterior_predict (%s)", label),
    brms::posterior_predict(
      fit,
      newdata = nd,
      re_formula = NULL,
      draw_ids = draw_ids
    )
  )
  # draws x rows -> rows x draws, to align with ppc_rows.tsv
  out <- t(round(yrep, 4))
  colnames(out) <- paste0("d", seq_len(ncol(out)))
  out
}

write_gz <- function(x, path) {
  con <- gzfile(path, "w")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

yrep_both <- simulate(m_both, "both")
rm(m_both)
invisible(gc())

m_sigma <- log_duration("Loading sigma model", readRDS(cache_sigma))
d_sigma <- m_sigma$data

# The two models must have been fitted on the same rows, or the sampled
# rows would not be the same IGRs in both.
same_rows <- nrow(d_sigma) == nrow(d_both) &&
  isTRUE(all.equal(d_sigma$log10_igr_len, d_both$log10_igr_len)) &&
  identical(as.character(d_sigma$ncbi_taxid), as.character(d_both$ncbi_taxid))
if (!same_rows) {
  stop("sigma and both models were not fitted on the same rows")
}
if (brms::ndraws(m_sigma) < max(draw_ids)) {
  stop("sigma model has fewer posterior draws than the both model")
}

yrep_sigma <- simulate(m_sigma, "sigma")
rm(m_sigma)
invisible(gc())

log_time("Writing outputs")
rows_out <- data.frame(row = rows, nd, check.names = FALSE)
write.table(
  rows_out,
  file.path(out_dir, "ppc_rows.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  data.frame(column = paste0("d", seq_along(draw_ids)), draw_id = draw_ids),
  file.path(out_dir, "ppc_draws.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
invisible(log_duration(
  "writing ppc_yrep_both.tsv.gz",
  write_gz(yrep_both, file.path(out_dir, "ppc_yrep_both.tsv.gz"))
))
invisible(log_duration(
  "writing ppc_yrep_sigma.tsv.gz",
  write_gz(yrep_sigma, file.path(out_dir, "ppc_yrep_sigma.tsv.gz"))
))

message(sprintf(
  "Total runtime: %.1f min",
  as.numeric(difftime(Sys.time(), script_start, units = "mins"))
))
message("Done!")
