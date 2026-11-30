#!/usr/bin/env Rscript

options(warn = 1)
required_packages <- c(
  "brms", "ape", "posterior", "loo", "callr", "matrixStats"
)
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
log_time("Script started (brms type, length and both models; parallel k-fold)")

seed <- 42
set.seed(seed)
args <- commandArgs(trailingOnly = TRUE)

usage <- paste0(
  "Usage: Rscript brms_type_length_parallel.R <tree.nwk> <igs_summary.tsv> ",
  "<summary.txt> <models.rds> <results.tsv> <mode> [model fold]\n",
  "  mode stop                      fit (or load) the three models, then exit\n",
  "  mode fold <flank|type|both> <k> run one k-fold fold and save it, then exit\n",
  "  mode assemble                  load the saved folds (running any missing ones),\n",
  "                                 then R^2, the summary and the results table"
)
if (length(args) < 6) {
  stop(usage)
}

tree_path <- args[1]
igs_path <- args[2]
results_txt <- args[3]
out_name <- args[4]
results_tsv <- args[5]
# 6th argument: the mode (see usage). "true" and "1" are accepted as "stop"
# so calls written for brms_type_length.R keep working.
mode <- tolower(args[6])
if (mode %in% c("true", "1")) {
  mode <- "stop"
}
if (!mode %in% c("stop", "fold", "assemble")) {
  stop("Unknown mode '", args[6], "'\n", usage)
}
if (mode == "fold") {
  if (length(args) != 8) {
    stop("mode fold needs a model and a fold number\n", usage)
  }
  fold_model <- tolower(args[7])
  fold_k <- suppressWarnings(as.integer(args[8]))
  if (!fold_model %in% c("flank", "type", "both")) {
    stop("fold model must be flank, type or both, not '", args[7], "'")
  }
} else if (length(args) != 6) {
  stop(usage)
}
stop_at_brms <- mode == "stop"
log_time(paste(
  "Mode:", mode,
  if (mode == "fold") sprintf("(model %s, fold %s)", fold_model, args[8]) else ""
))

kf_vsize_mb <- as.numeric(Sys.getenv("KF_VSIZE_GB", "24")) * 1024
if (is.na(kf_vsize_mb) || kf_vsize_mb <= 0) stop("KF_VSIZE_GB must be a positive number")
log_time(sprintf("K-fold memory cap: %.0f GB", kf_vsize_mb / 1024))

factor_levels <- c("same", "conv", "div")
flank_col <- "log10_max_flanking_gene_len"

log_time(paste("Loading tree from:       ", tree_path))
log_time(paste("Loading IGR from :", igs_path))

tree <- read.tree(tree_path)
tree <- multi2di(tree)

igr <- read.csv(igs_path, sep = "\t", stringsAsFactors = FALSE)
igr$ncbi_taxid <- factor(igr$ncbi_taxid)
igr$polarity_3bin <- factor(igr$polarity_3bin, levels = factor_levels)

ft_observed <- sort(unique(igr$flanking_types))
ft_levels <- c("gene-gene", setdiff(ft_observed, "gene-gene"))
igr$flanking_types <- factor(igr$flanking_types, levels = ft_levels)

message("\nflanking_types distribution (pre-downsampling):")
print(table(igr$flanking_types))

# Guard the k-fold row alignment: every model must keep all 150k rows,
# otherwise the three elpd values are not computed on the same data.
model_vars <- c(
  "log10_igr_len", "polarity_3bin", "ncbi_taxid",
  flank_col, "flanking_types"
)
n_incomplete <- sum(!complete.cases(igr[, model_vars]))
if (n_incomplete > 0) {
  stop(sprintf(
    paste0(
      "%d rows have NAs in a model variable. brms would drop these from ",
      "some models but not others, making the k-fold comparison invalid. ",
      "Filter them upstream."
    ),
    n_incomplete
  ))
}

# Center the chosen length summary on its post-downsampling mean
mu_flank <- mean(igr[[flank_col]])
igr$flank <- igr[[flank_col]] - mu_flank

message(sprintf("\nFlank column: %s", flank_col))
message(sprintf("  mu_flank = %.4f", mu_flank))

# Phylogenetic covariance matrix
tree <- keep.tip(tree, levels(igr$ncbi_taxid))
tree <- multi2di(tree)
A <- log_duration(
  "Building phylogenetic covariance matrix",
  vcv(tree, corr = TRUE)
) # nolint

message("N tips in pruned tree: ", length(tree$tip.label))
message(
  "Size of A (covariance matrix): ",
  format(object.size(A), units = "auto")
)

total_cores <- parallel::detectCores(logical = FALSE) # 32
n_chains <- 4
iter_n <- 6000
warmup_n <- 2000
options(mc.cores = n_chains)
message("Cores available: ", total_cores)
message("Chains requested: ", n_chains)
message("Iterations per chain: ", iter_n)
message("Warmup iterations per chain: ", warmup_n)

k_folds <- 3

cache_flank <- sub("\\.rds$", "_cache_flank.rds", out_name)
cache_type <- sub("\\.rds$", "_cache_type.rds", out_name)
cache_both <- sub("\\.rds$", "_cache_both.rds", out_name)

if (mode == "fold" && (is.na(fold_k) || fold_k < 1 || fold_k > k_folds)) {
  stop(sprintf("fold must be a number from 1 to %d, not '%s'", k_folds, args[8]))
}

if (mode == "stop") {
##### Model 1: continuous gene-length predictor
form_len <- bf(
  log10_igr_len ~ polarity_3bin + flank + (1 | gr(ncbi_taxid, cov = A))
)

log_time(paste("Fitting model 1/3:", flank_col))
m_len <- log_duration(
  "model 1/3 (flank)",
  brm(
    form_len,
    data = igr,
    data2 = list(A = A),
    family = gaussian(),
    chains = n_chains,
    cores = n_chains,
    iter = iter_n,
    warmup = warmup_n,
    file = cache_flank,
    file_refit = "on_change",
    seed = seed,
    control = list(adapt_delta = 0.95, max_treedepth = 12)
  )
)

##### Model 2: categorical gene-type predictor
form_type <- bf(
  log10_igr_len ~ polarity_3bin +
    flanking_types +
    (1 | gr(ncbi_taxid, cov = A))
)

log_time("Fitting model 2/3: flanking_types")
m_type <- log_duration(
  "model 2/3 (flanking_types)",
  brm(
    form_type,
    data = igr,
    data2 = list(A = A),
    family = gaussian(),
    chains = n_chains,
    cores = n_chains,
    iter = iter_n,
    warmup = warmup_n,
    file = cache_type,
    file_refit = "on_change",
    seed = seed,
    control = list(adapt_delta = 0.95, max_treedepth = 12)
  )
)

##### Model 3: both predictors together
form_both <- bf(
  log10_igr_len ~ polarity_3bin +
    flank +
    flanking_types +
    (1 | gr(ncbi_taxid, cov = A))
)

log_time("Fitting model 3/3: both predictors")
m_both <- log_duration(
  "model 3/3 (both)",
  brm(
    form_both,
    data = igr,
    data2 = list(A = A),
    family = gaussian(),
    chains = n_chains,
    cores = n_chains,
    iter = iter_n,
    warmup = warmup_n,
    file = cache_both,
    file_refit = "on_change",
    seed = seed,
    control = list(adapt_delta = 0.95, max_treedepth = 12)
  )
)

} else {
  # fold and assemble work from the caches written by mode stop
  needed <- if (mode == "fold") {
    c(flank = cache_flank, type = cache_type, both = cache_both)[fold_model]
  } else {
    c(cache_flank, cache_type, cache_both)
  }
  missing_caches <- needed[!file.exists(needed)]
  if (length(missing_caches) > 0) {
    stop(
      "Model cache(s) not found (run mode stop first): ",
      paste(missing_caches, collapse = ", ")
    )
  }
}

if (stop_at_brms) {
  log_time(sprintf(
    "Stopping after brm fits (stop_at_brms = %s); caches: %s, %s, %s",
    args[6], basename(cache_flank), basename(cache_type), basename(cache_both)
  ))
  log_time("Next: mode fold for each model and fold, then mode assemble")
  message(sprintf(
    "Total runtime: %.1f min",
    as.numeric(difftime(Sys.time(), script_start, units = "mins"))
  ))
  quit(save = "no", status = 0)
}

kf_iter <- iter_n
kf_warmup <- warmup_n
kf_chunk <- 2000L

make_folds <- function(taxon, K, seed) {
  set.seed(seed)
  folds <- integer(length(taxon))
  for (idx in split(seq_along(taxon), taxon)) {
    folds[idx] <- (sample.int(length(idx)) %% K) + 1L
  }
  folds
}

folds_all <- make_folds(igr$ncbi_taxid, k_folds, seed)
message(
  "Fold sizes: ",
  paste(as.integer(table(folds_all)), collapse = " / ")
)

n_singleton <- sum(table(igr$ncbi_taxid) < k_folds)
if (n_singleton > 0) {
  message(sprintf(
    "  %d taxa have < %d regions and will be absent from some training sets",
    n_singleton,
    k_folds
  ))
}

# Runs in a fresh R process; references only its own arguments.
fold_worker <- function(
  cache_file,
  folds,
  fold_id,
  seed,
  iter,
  warmup,
  chunk,
  vsize_mb
) {
  suppressPackageStartupMessages(library(brms))
  options(future.globals.maxSize = 32 * 1024^3)
  if (exists("mem.maxVSize")) {
    try(mem.maxVSize(vsize = vsize_mb), silent = TRUE)
  }

  fit <- readRDS(cache_file)
  d <- fit$data

  if (nrow(d) != length(folds)) {
    stop(sprintf(
      paste0(
        "Row mismatch for %s: fit$data has %d rows, fold vector has %d. ",
        "Rows were dropped when this model was fitted, so its elpd is not ",
        "comparable with the other models."
      ),
      basename(cache_file),
      nrow(d),
      length(folds)
    ))
  }

  test_i <- which(folds == fold_id)

  fit_k <- update(
    fit,
    newdata = d[-test_i, , drop = FALSE],
    chains = 1,
    cores = 1,
    iter = iter,
    warmup = warmup,
    seed = seed + fold_id,
    refresh = 0
  )
  rm(fit)
  gc()

  n_draws <- brms::ndraws(fit_k)
  test <- d[test_i, , drop = FALSE]
  elpd_i <- numeric(nrow(test))

  for (s in seq(1L, nrow(test), by = chunk)) {
    e <- min(s + chunk - 1L, nrow(test))
    ll <- brms::log_lik(
      fit_k,
      newdata = test[s:e, , drop = FALSE],
      allow_new_levels = TRUE,
      sample_new_levels = "gaussian"
    )
    elpd_i[s:e] <- matrixStats::colLogSumExps(ll) - log(n_draws)
    rm(ll)
    gc(FALSE)
  }

  list(index = test_i, elpd = elpd_i)
}

# One file per fold, e.g. brms_model_kfold_flank_fold1.rds. The name has no
# "cache" in it, so brms_divergence.R (pattern "cache.*\\.rds$") skips it.
fold_file_for <- function(cache_file, k) {
  sub("\\.rds$", sprintf("_fold%d.rds", k), sub("_cache_", "_kfold_", cache_file))
}

# Runs one fold exactly as brms_type_length.R does (same worker, same seed),
# then saves it. Written to a temporary name first, so a job killed while
# saving can't leave a broken file behind.
run_one_fold <- function(cache_file, folds, k, seed) {
  part <- log_duration(
    sprintf("fold %d/%d of %s", k, k_folds, basename(cache_file)),
    callr::r(
      fold_worker,
      args = list(
        cache_file = cache_file,
        folds = folds,
        fold_id = k,
        seed = seed,
        iter = kf_iter,
        warmup = kf_warmup,
        chunk = kf_chunk,
        vsize_mb = kf_vsize_mb
      ),
      show = TRUE
    )
  )
  fold_file <- fold_file_for(cache_file, k)
  tmp <- paste0(fold_file, ".tmp")
  saveRDS(part, tmp)
  if (!file.rename(tmp, fold_file)) {
    stop("Could not save ", fold_file)
  }
  log_time(paste("Saved", basename(fold_file)))
  part
}

# Loads a saved fold if its test rows match the current folds; stops if they
# don't (the data or fold assignment changed). Runs the fold if no file exists.
load_or_run_fold <- function(cache_file, folds, k, seed) {
  fold_file <- fold_file_for(cache_file, k)
  if (file.exists(fold_file)) {
    part <- readRDS(fold_file)
    if (!identical(part$index, which(folds == k))) {
      stop(sprintf(
        "%s does not match the current folds. Delete it and run fold %d again.",
        basename(fold_file), k
      ))
    }
    log_time(sprintf(
      "fold %d/%d of %s: loaded from %s",
      k, k_folds, basename(cache_file), basename(fold_file)
    ))
    return(part)
  }
  log_time(sprintf("%s not found; running fold %d here", basename(fold_file), k))
  run_one_fold(cache_file, folds, k, seed)
}

run_kfold_isolated <- function(cache_file, folds, K = k_folds, seed = 42) {
  if (!file.exists(cache_file)) {
    stop("Cache not found: ", cache_file)
  }

  elpd_i <- numeric(length(folds))
  for (k in seq_len(K)) {
    part <- load_or_run_fold(cache_file, folds, k, seed)
    elpd_i[part$index] <- part$elpd
  }

  n <- length(elpd_i)
  se <- sqrt(n * stats::var(elpd_i))
  est <- rbind(
    elpd_kfold = c(Estimate = sum(elpd_i), SE = se),
    kfoldic = c(Estimate = -2 * sum(elpd_i), SE = 2 * se)
  )

  structure(
    list(estimates = est, pointwise = cbind(elpd_kfold = elpd_i)),
    class = c("kfold", "loo")
  )
}

if (mode == "fold") {
  cache_file <- c(flank = cache_flank, type = cache_type, both = cache_both)[[fold_model]]
  fold_file <- fold_file_for(cache_file, fold_k)
  if (file.exists(fold_file) &&
      identical(readRDS(fold_file)$index, which(folds_all == fold_k))) {
    log_time(paste(basename(fold_file), "already exists and matches; nothing to do"))
  } else {
    run_one_fold(cache_file, folds_all, fold_k, seed)
  }
  message(sprintf(
    "Total runtime: %.1f min",
    as.numeric(difftime(Sys.time(), script_start, units = "mins"))
  ))
  quit(save = "no", status = 0)
}

# Free the models from the main process before spawning workers
rm(list = intersect(c("m_len", "m_type", "m_both"), ls()))
gc()

log_time(paste0(
  "Computing K-fold (K=",
  k_folds,
  "): loading saved folds (any missing fold runs here)"
))
kf_len <- log_duration(
  "kfold (flank)",
  run_kfold_isolated(cache_flank, folds_all, K = k_folds, seed = seed)
)
kf_type <- log_duration(
  "kfold (flanking_types)",
  run_kfold_isolated(cache_type, folds_all, K = k_folds, seed = seed)
)
kf_both <- log_duration(
  "kfold (both)",
  run_kfold_isolated(cache_both, folds_all, K = k_folds, seed = seed)
)
saveRDS(list(flank = kf_len, type = kf_type, both = kf_both),
        sub("\\.rds$", "_kfold_results.rds", out_name))

# Reload the models for the results table + summary, attaching the CV criteria.
m_len <- readRDS(cache_flank)
m_len$criteria$kfold <- kf_len

m_type <- readRDS(cache_type)
m_type$criteria$kfold <- kf_type

m_both <- readRDS(cache_both)
m_both$criteria$kfold <- kf_both

# Same arithmetic as loo::loo_compare, written out so it does not depend
# on the internal layout of a kfold object we constructed ourselves.
compare_kfold <- function(fits) {
  pw <- lapply(fits, function(f) f$criteria$kfold$pointwise[, "elpd_kfold"])
  n <- length(pw[[1]])
  if (any(vapply(pw, length, integer(1)) != n)) {
    stop("Models were evaluated on different numbers of observations.")
  }

  elpd <- vapply(pw, sum, numeric(1))
  se <- vapply(pw, function(x) sqrt(n * stats::var(x)), numeric(1))
  ord <- order(elpd, decreasing = TRUE)
  best <- pw[[ord[1]]]

  out <- cbind(
    elpd_diff = vapply(pw, function(x) sum(x - best), numeric(1)),
    se_diff = vapply(
      pw,
      function(x) sqrt(n * stats::var(x - best)),
      numeric(1)
    ),
    elpd_kfold = elpd,
    se_kfold = se
  )
  round(out[ord, , drop = FALSE], 1)
}

loo_tab <- compare_kfold(list(
  m_len = m_len,
  m_type = m_type,
  m_both = m_both
))

# Centralised kfold accessor — avoids repeating the string in every build_row
get_elpd <- function(fit) {
  est <- fit$criteria$kfold$estimates
  list(
    elpd = as.numeric(est["elpd_kfold", "Estimate"]),
    se = as.numeric(est["elpd_kfold", "SE"])
  )
}

fc_print <- function(m, label) {
  e <- brms::fixef(m)[
    c("polarity_3binconv", "polarity_3bindiv"),
    c("Estimate", "Q2.5", "Q97.5")
  ]
  cat(sprintf("\n  [%s]\n", label))
  print(round(10^e, 3))
}

flank_print <- function(m, label) {
  e <- brms::fixef(m)["flank", c("Estimate", "Q2.5", "Q97.5")]
  cat(sprintf(
    " [%-7s] beta = %.3f (%.3f, %.3f) fold per 10x flank = %.3f (%.3f, %.3f)\n",
    label,
    e[1],
    e[2],
    e[3],
    10^e[1],
    10^e[2],
    10^e[3]
  ))
}

type_contrasts_print <- function(m) {
  fx <- brms::fixef(m)
  rns <- grep("^flanking_types", rownames(fx), value = TRUE)
  if (length(rns) == 0) {
    cat("  (no flanking_types terms found)\n")
    return(invisible(NULL))
  }
  e <- fx[rns, c("Estimate", "Q2.5", "Q97.5"), drop = FALSE]
  rownames(e) <- sub("^flanking_types", "", rownames(e))
  cat("  Fold-change vs gene-gene (reference level):\n")
  print(round(10^e, 3))
}

n_r2_draws <- 2000L

r2_worker <- function(cache_file, ndraws, seed, vsize_mb) {
  suppressPackageStartupMessages(library(brms))
  if (exists("mem.maxVSize")) {
    try(mem.maxVSize(vsize = vsize_mb), silent = TRUE)
  }

  fit <- readRDS(cache_file)

  set.seed(seed)
  d_marg <- as.numeric(brms::bayes_R2(
    fit,
    re_formula = NA,
    ndraws = ndraws,
    summary = FALSE
  )[, 1])
  gc()

  set.seed(seed)
  d_cond <- as.numeric(brms::bayes_R2(
    fit,
    re_formula = NULL,
    ndraws = ndraws,
    summary = FALSE
  )[, 1])

  list(marg = d_marg, cond = d_cond)
}

calculate_r2 <- function(cache_file) {
  draws <- log_duration(
    sprintf("Bayesian R^2 (%s)", basename(cache_file)),
    callr::r(
      r2_worker,
      args = list(
        cache_file = cache_file,
        ndraws = n_r2_draws,
        seed = seed,
        vsize_mb = kf_vsize_mb
      ),
      show = TRUE
    )
  )

  d_marg <- draws$marg
  d_cond <- draws$cond
  d_diff <- d_cond - d_marg

  q <- function(x, p) unname(stats::quantile(x, p))

  list(
    r2_marginal = mean(d_marg),
    r2_marginal_lo = q(d_marg, 0.025),
    r2_marginal_hi = q(d_marg, 0.975),
    r2_conditional = mean(d_cond),
    r2_conditional_lo = q(d_cond, 0.025),
    r2_conditional_hi = q(d_cond, 0.975),
    r2_phylo_contrib = mean(d_diff),
    r2_phylo_contrib_lo = q(d_diff, 0.025),
    r2_phylo_contrib_hi = q(d_diff, 0.975)
  )
}

r2_print <- function(r2) {
  cat(sprintf(
    "  Marginal R^2    = %.4f (%.4f, %.4f)\n",
    r2$r2_marginal,
    r2$r2_marginal_lo,
    r2$r2_marginal_hi
  ))
  cat(sprintf(
    "  Conditional R^2 = %.4f (%.4f, %.4f)\n",
    r2$r2_conditional,
    r2$r2_conditional_lo,
    r2$r2_conditional_hi
  ))
  cat(sprintf(
    "  Phylo contribution (conditional - marginal) = %.4f (%.4f, %.4f)\n",
    r2$r2_phylo_contrib,
    r2$r2_phylo_contrib_lo,
    r2$r2_phylo_contrib_hi
  ))
}

log_time("Computing Bayesian R^2 for all three models")
r2_len <- calculate_r2(cache_flank)
r2_type <- calculate_r2(cache_type)
r2_both <- calculate_r2(cache_both)

log_time(paste("Saving summary to:", results_txt))
write_summary <- function(path) {
  con <- file(path, "w")
  sink(con)
  on.exit(
    {
      sink()
      close(con)
    },
    add = TRUE
  )

  cat("polarity_3bin levels (first = baseline):\n")
  print(levels(igr$polarity_3bin))

  cat("\nFlank column: ", flank_col, "\n")
  cat(sprintf("  mu_flank = %.4f\n", mu_flank))

  cat("\nflanking_types distribution (post-downsampling):\n")
  print(table(igr$flanking_types))
  cat("  Reference level: gene-gene\n")

  cat(sprintf(
    "\n--- K-fold (K=%d) comparison (top = best by elpd) ---\n",
    k_folds
  ))
  cat(sprintf(
    "  CV refits: %d chain, %d iter (%d warmup); folds stratified by taxon\n",
    1,
    kf_iter,
    kf_warmup
  ))
  print(loo_tab)
  cat("\n--- Polarity contrasts (all three models) ---\n")
  fc_print(m_len, flank_col)
  fc_print(m_type, "flanking_types")
  fc_print(m_both, "both")

  cat("\n--- Flank coefficient (gene-length and both models) ---\n")
  flank_print(m_len, "len")
  flank_print(m_both, "both")

  cat("\n--- Gene-type contrasts vs gene-gene ---\n")
  cat("\n  [flanking_types model]\n")
  type_contrasts_print(m_type)
  cat("\n  [both model — length-adjusted contrasts]\n")
  type_contrasts_print(m_both)

  cat("\n--- brms summary (gene-length model) ---\n")
  print(summary(m_len))
  cat("\n### Bayesian R^2 (gene-length model) ###\n")
  r2_print(r2_len)

  cat("\n--- brms summary (flanking_types model) ---\n")
  print(summary(m_type))
  cat("\n### Bayesian R^2 (flanking_types model) ###\n")
  r2_print(r2_type)

  cat("\n--- brms summary (both predictors model) ---\n")
  print(summary(m_both))
  cat("\n### Bayesian R^2 (both predictors model) ###\n")
  r2_print(r2_both)
}
write_summary(results_txt)

# Results TSV
build_row_len <- function(fit, flank_summary_name, mu_flank_val) {
  nd <- data.frame(
    polarity_3bin = factor(factor_levels, levels = factor_levels),
    flank = 0 # predict at centering point
  )
  mu <- fitted(fit, newdata = nd, re_formula = NA, summary = TRUE)[,
    c("Estimate", "Q2.5", "Q97.5")
  ]

  get_mu <- function(pol) {
    i <- which(nd$polarity_3bin == pol)
    list(
      mean = 10^mu[i, "Estimate"],
      lo = 10^mu[i, "Q2.5"],
      hi = 10^mu[i, "Q97.5"]
    )
  }

  fx <- brms::fixef(fit)
  beta_conv <- fx["polarity_3binconv", ]
  beta_div <- fx["polarity_3bindiv", ]
  beta_flank <- fx["flank", ]

  # Pull only the three columns we need: the full draws_df would carry
  # all 3937 r_1_1 columns (~126 MB per model).
  dr <- posterior::as_draws_df(
    fit,
    variable = c("b_polarity_3binconv", "b_polarity_3bindiv", "b_flank")
  )
  p_conv_gt0 <- mean(dr$b_polarity_3binconv > 0)
  p_div_gt0 <- mean(dr$b_polarity_3bindiv > 0)
  p_flank_gt0 <- mean(dr$b_flank > 0)

  sd_phylo <- as.numeric(brms::VarCorr(fit)$ncbi_taxid$sd[1])
  sigma_res <- as.numeric(brms::VarCorr(fit)$residual__$sd[1])
  ev <- get_elpd(fit)

  data.frame(
    predictor_type = "gene_length",
    flank_summary = flank_summary_name,
    mu_flank = mu_flank_val,
    N_regions = nrow(igr),
    N_taxa = nlevels(igr$ncbi_taxid),

    mean_same_bp = get_mu("same")$mean,
    lo_same_bp = get_mu("same")$lo,
    hi_same_bp = get_mu("same")$hi,
    mean_convergent_bp = get_mu("conv")$mean,
    lo_convergent_bp = get_mu("conv")$lo,
    hi_convergent_bp = get_mu("conv")$hi,
    mean_divergent_bp = get_mu("div")$mean,
    lo_divergent_bp = get_mu("div")$lo,
    hi_divergent_bp = get_mu("div")$hi,

    beta_log10_convergent_vs_same = beta_conv["Estimate"],
    beta_convergent_lo = beta_conv["Q2.5"],
    beta_convergent_hi = beta_conv["Q97.5"],
    fold_convergent_over_same = 10^beta_conv["Estimate"],
    fold_convergent_lo = 10^beta_conv["Q2.5"],
    fold_convergent_hi = 10^beta_conv["Q97.5"],
    P_beta_convergent_gt_0 = p_conv_gt0,

    beta_log10_divergent_vs_same = beta_div["Estimate"],
    beta_divergent_lo = beta_div["Q2.5"],
    beta_divergent_hi = beta_div["Q97.5"],
    fold_divergent_over_same = 10^beta_div["Estimate"],
    fold_divergent_lo = 10^beta_div["Q2.5"],
    fold_divergent_hi = 10^beta_div["Q97.5"],
    P_beta_divergent_gt_0 = p_div_gt0,

    beta_log10_flank = beta_flank["Estimate"],
    beta_flank_lo = beta_flank["Q2.5"],
    beta_flank_hi = beta_flank["Q97.5"],
    fold_per_10x_flank = 10^beta_flank["Estimate"],
    fold_per_10x_flank_lo = 10^beta_flank["Q2.5"],
    fold_per_10x_flank_hi = 10^beta_flank["Q97.5"],
    P_beta_flank_gt_0 = p_flank_gt0,

    kfold_elpd = ev$elpd,
    kfold_se = ev$se,
    sd_phylo_log10 = sd_phylo,
    sigma_log10 = sigma_res
  )
}

build_row_type <- function(fit) {
  nd <- data.frame(
    polarity_3bin = factor(factor_levels, levels = factor_levels),
    flanking_types = factor(
      "gene-gene",
      levels = levels(igr$flanking_types)
    )
  )
  mu <- fitted(fit, newdata = nd, re_formula = NA, summary = TRUE)[,
    c("Estimate", "Q2.5", "Q97.5")
  ]

  get_mu <- function(pol) {
    i <- which(nd$polarity_3bin == pol)
    list(
      mean = 10^mu[i, "Estimate"],
      lo = 10^mu[i, "Q2.5"],
      hi = 10^mu[i, "Q97.5"]
    )
  }

  fx <- brms::fixef(fit)
  beta_conv <- fx["polarity_3binconv", ]
  beta_div <- fx["polarity_3bindiv", ]

  dr <- posterior::as_draws_df(
    fit,
    variable = c("b_polarity_3binconv", "b_polarity_3bindiv")
  )
  p_conv_gt0 <- mean(dr$b_polarity_3binconv > 0)
  p_div_gt0 <- mean(dr$b_polarity_3bindiv > 0)

  sd_phylo <- as.numeric(brms::VarCorr(fit)$ncbi_taxid$sd[1])
  sigma_res <- as.numeric(brms::VarCorr(fit)$residual__$sd[1])
  ev <- get_elpd(fit)

  data.frame(
    predictor_type = "gene_type",
    flank_summary = "flanking_types",
    mu_flank = NA,
    N_regions = nrow(igr),
    N_taxa = nlevels(igr$ncbi_taxid),

    mean_same_bp = get_mu("same")$mean,
    lo_same_bp = get_mu("same")$lo,
    hi_same_bp = get_mu("same")$hi,
    mean_convergent_bp = get_mu("conv")$mean,
    lo_convergent_bp = get_mu("conv")$lo,
    hi_convergent_bp = get_mu("conv")$hi,
    mean_divergent_bp = get_mu("div")$mean,
    lo_divergent_bp = get_mu("div")$lo,
    hi_divergent_bp = get_mu("div")$hi,

    beta_log10_convergent_vs_same = beta_conv["Estimate"],
    beta_convergent_lo = beta_conv["Q2.5"],
    beta_convergent_hi = beta_conv["Q97.5"],
    fold_convergent_over_same = 10^beta_conv["Estimate"],
    fold_convergent_lo = 10^beta_conv["Q2.5"],
    fold_convergent_hi = 10^beta_conv["Q97.5"],
    P_beta_convergent_gt_0 = p_conv_gt0,

    beta_log10_divergent_vs_same = beta_div["Estimate"],
    beta_divergent_lo = beta_div["Q2.5"],
    beta_divergent_hi = beta_div["Q97.5"],
    fold_divergent_over_same = 10^beta_div["Estimate"],
    fold_divergent_lo = 10^beta_div["Q2.5"],
    fold_divergent_hi = 10^beta_div["Q97.5"],
    P_beta_divergent_gt_0 = p_div_gt0,

    # Not applicable for the categorical-only model
    beta_log10_flank = NA,
    beta_flank_lo = NA,
    beta_flank_hi = NA,
    fold_per_10x_flank = NA,
    fold_per_10x_flank_lo = NA,
    fold_per_10x_flank_hi = NA,
    P_beta_flank_gt_0 = NA,

    kfold_elpd = ev$elpd,
    kfold_se = ev$se,
    sd_phylo_log10 = sd_phylo,
    sigma_log10 = sigma_res
  )
}

# Predicted at gene-gene reference AND flank = 0 (centering point).
# Full flanking_types contrasts (all levels) are in the summary text file.
build_row_both <- function(fit, flank_summary_name, mu_flank_val) {
  nd <- data.frame(
    polarity_3bin = factor(factor_levels, levels = factor_levels),
    flank = 0,
    flanking_types = factor(
      "gene-gene",
      levels = levels(igr$flanking_types)
    )
  )
  mu <- fitted(fit, newdata = nd, re_formula = NA, summary = TRUE)[,
    c("Estimate", "Q2.5", "Q97.5")
  ]

  get_mu <- function(pol) {
    i <- which(nd$polarity_3bin == pol)
    list(
      mean = 10^mu[i, "Estimate"],
      lo = 10^mu[i, "Q2.5"],
      hi = 10^mu[i, "Q97.5"]
    )
  }

  fx <- brms::fixef(fit)
  beta_conv <- fx["polarity_3binconv", ]
  beta_div <- fx["polarity_3bindiv", ]
  beta_flank <- fx["flank", ]

  dr <- posterior::as_draws_df(
    fit,
    variable = c("b_polarity_3binconv", "b_polarity_3bindiv", "b_flank")
  )
  p_conv_gt0 <- mean(dr$b_polarity_3binconv > 0)
  p_div_gt0 <- mean(dr$b_polarity_3bindiv > 0)
  p_flank_gt0 <- mean(dr$b_flank > 0)

  sd_phylo <- as.numeric(brms::VarCorr(fit)$ncbi_taxid$sd[1])
  sigma_res <- as.numeric(brms::VarCorr(fit)$residual__$sd[1])
  ev <- get_elpd(fit)

  data.frame(
    predictor_type = "both",
    flank_summary = flank_summary_name,
    mu_flank = mu_flank_val,
    N_regions = nrow(igr),
    N_taxa = nlevels(igr$ncbi_taxid),

    mean_same_bp = get_mu("same")$mean,
    lo_same_bp = get_mu("same")$lo,
    hi_same_bp = get_mu("same")$hi,
    mean_convergent_bp = get_mu("conv")$mean,
    lo_convergent_bp = get_mu("conv")$lo,
    hi_convergent_bp = get_mu("conv")$hi,
    mean_divergent_bp = get_mu("div")$mean,
    lo_divergent_bp = get_mu("div")$lo,
    hi_divergent_bp = get_mu("div")$hi,

    beta_log10_convergent_vs_same = beta_conv["Estimate"],
    beta_convergent_lo = beta_conv["Q2.5"],
    beta_convergent_hi = beta_conv["Q97.5"],
    fold_convergent_over_same = 10^beta_conv["Estimate"],
    fold_convergent_lo = 10^beta_conv["Q2.5"],
    fold_convergent_hi = 10^beta_conv["Q97.5"],
    P_beta_convergent_gt_0 = p_conv_gt0,

    beta_log10_divergent_vs_same = beta_div["Estimate"],
    beta_divergent_lo = beta_div["Q2.5"],
    beta_divergent_hi = beta_div["Q97.5"],
    fold_divergent_over_same = 10^beta_div["Estimate"],
    fold_divergent_lo = 10^beta_div["Q2.5"],
    fold_divergent_hi = 10^beta_div["Q97.5"],
    P_beta_divergent_gt_0 = p_div_gt0,

    # Length-adjusted flank coefficient (controlling for type)
    beta_log10_flank = beta_flank["Estimate"],
    beta_flank_lo = beta_flank["Q2.5"],
    beta_flank_hi = beta_flank["Q97.5"],
    fold_per_10x_flank = 10^beta_flank["Estimate"],
    fold_per_10x_flank_lo = 10^beta_flank["Q2.5"],
    fold_per_10x_flank_hi = 10^beta_flank["Q97.5"],
    P_beta_flank_gt_0 = p_flank_gt0,

    kfold_elpd = ev$elpd,
    kfold_se = ev$se,
    sd_phylo_log10 = sd_phylo,
    sigma_log10 = sigma_res
  )
}

igr$length_bp <- 10^igr$log10_igr_len
med_same <- median(igr$length_bp[igr$polarity_3bin == "same"], na.rm = TRUE)
med_conv <- median(igr$length_bp[igr$polarity_3bin == "conv"], na.rm = TRUE)
med_div <- median(igr$length_bp[igr$polarity_3bin == "div"], na.rm = TRUE)

res <- rbind(
  build_row_len(m_len, flank_col, mu_flank),
  build_row_type(m_type),
  build_row_both(m_both, flank_col, mu_flank)
)
res$median_same_bp <- med_same
res$median_convergent_bp <- med_conv
res$median_divergent_bp <- med_div

res <- cbind(
  res,
  rbind(
    as.data.frame(r2_len),
    as.data.frame(r2_type),
    as.data.frame(r2_both)
  )
)
rownames(res) <- NULL

log_time(paste("Saving results to:", results_tsv))
write.table(
  res,
  file = results_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message(sprintf(
  "Total runtime: %.1f min",
  as.numeric(difftime(Sys.time(), script_start, units = "mins"))
))
message("Done!")
