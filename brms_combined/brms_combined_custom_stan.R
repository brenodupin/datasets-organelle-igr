#!/usr/bin/env Rscript
# Combined mito + plastid model (MBE review point 8, Design B).
#
# One brms fit on the three lineages that carry both organelles (plants,
# protists, green algae): seed 1 mito inputs + ir_dedup plastid inputs, built
# by prepare_combined.ipynb (which also does every input check, so none are
# repeated here).
#
#   log10_igr_len ~ polarity_3bin * organelle * lineage + flank + flanking_types
#                   + (1 + organelle | gr(ncbi_taxid, cov = A))
#   sigma         ~ organelle * lineage
#
# The 3-way term gives each of the six groups its own polarity effects, so the
# mito-vs-plastid comparison is made WITHIN each lineage. The reversal is
#
#   R = (div - conv)_plastid - (div - conv)_mito      (log10 scale)
#
# reported per lineage and averaged over lineages (equal weights, and weighted
# by the number of taxa per lineage). div - conv follows brms_contrast.R:
# positive = divergent IGRs longer than convergent. The reversal claim is
# (div - conv) < 0 in mito and > 0 in plastid, so R > 0, and the joint
# probability of both signs is reported alongside it.
#
# flank and flanking_types are additive, so every polarity contrast is the
# same at any flank value or flanking type. Predicted lengths in bp are shown
# at the reference (gene-gene, flank = 0, i.e. the pooled mean flank).
#
# Usage:
#   Rscript brms_combined.R <tree.nwk> <brms_input.tsv> <summary.txt> \
#                           <models.rds> <results.tsv>
# Writes <summary.txt>, the fitted model to <models.rds> (also the brms cache),
# <results.tsv> (one row per group) and <results>_reversal.tsv (one row per
# lineage plus the two averages).

options(warn = 1)
required_packages <- c("brms", "ape", "posterior", "rstan")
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
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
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
log_time("Script started (combined mito + plastid, polarity x organelle x lineage)")

seed <- 42
set.seed(seed)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop(
    "Exactly 5 arguments required\n",
    "Usage: Rscript brms_combined.R <tree.nwk> <brms_input.tsv> ",
    "<summary.txt> <models.rds> <results.tsv>"
  )
}
tree_path <- args[1]
igs_path <- args[2]
results_txt <- args[3]
out_name <- args[4]
results_tsv <- args[5]
reversal_tsv <- if (grepl("_row\\.tsv$", results_tsv)) {
  sub("_row\\.tsv$", "_reversal.tsv", results_tsv)
} else {
  sub("\\.tsv$", "_reversal.tsv", results_tsv)
}

# ── Config ───────────────────────────────────────────────────────────────────
polarity_levels <- c("same", "conv", "div")
organelle_levels <- c("mito", "plastid")
lineage_levels <- c("plants", "protists", "green_algae")
flank_col <- "log10_max_flanking_gene_len"

n_chains <- 4
iter_n <- as.integer(Sys.getenv("BRMS_ITER", "3000"))
warmup_n <- as.integer(Sys.getenv("BRMS_WARMUP", "1000"))
adapt_delta <- 0.95
max_treedepth <- 12
options(mc.cores = n_chains)

# Fast phylogenetic effects: fit brms's own Stan code through rstan, with the
# scalar-loop scale_r_cor_cov() swapped for the identical matrix product (see
# "Model" below). FALSE = plain brm(), for comparison.
fast_re <- TRUE

# Quick timing test: BRMS_QUICK_TEST=1 sbatch --time=03:00:00 run_combined.sh
# Runs a few iterations, logs the gradient time, saves nothing and stops.
quick_test <- Sys.getenv("BRMS_QUICK_TEST") == "1"
if (quick_test) {
  iter_n <- 60
  warmup_n <- 50
}

# ── Data ─────────────────────────────────────────────────────────────────────
log_time(paste("Loading tree from:", tree_path))
log_time(paste("Loading IGR from :", igs_path))
tree <- read.tree(tree_path)
igr <- read.csv(igs_path, sep = "\t", stringsAsFactors = FALSE)

igr$ncbi_taxid <- factor(igr$ncbi_taxid)
igr$polarity_3bin <- factor(igr$polarity_3bin, levels = polarity_levels)
igr$organelle <- factor(igr$organelle, levels = organelle_levels)
igr$lineage <- factor(igr$lineage, levels = lineage_levels)
ft_levels <- c(
  "gene-gene",
  setdiff(sort(unique(igr$flanking_types)), "gene-gene")
)
igr$flanking_types <- factor(igr$flanking_types, levels = ft_levels)

# Centre flank on the pooled mean (one shared slope across all six groups)
mu_flank <- mean(igr[[flank_col]])
igr$flank <- igr[[flank_col]] - mu_flank

group_levels <- as.vector(outer(
  lineage_levels,
  c(mito = "mit", plastid = "plt"),
  paste,
  sep = "_"
))
group_tab <- table(factor(igr$group, levels = group_levels))
taxa_per_lineage <- tapply(
  as.character(igr$ncbi_taxid),
  igr$lineage,
  function(x) length(unique(x))
)
taxa_both <- sum(tapply(
  as.character(igr$organelle),
  as.character(igr$ncbi_taxid),
  function(x) length(unique(x))
) == 2)

message(sprintf(
  "Loaded %d IGRs, %d taxa (%d with both organelles)",
  nrow(igr), nlevels(igr$ncbi_taxid), taxa_both
))
print(group_tab)
message(sprintf("Flank column: %s, pooled mean = %.4f", flank_col, mu_flank))

# ── Phylogenetic covariance ──────────────────────────────────────────────────
tree <- keep.tip(tree, levels(igr$ncbi_taxid))
tree <- multi2di(tree)
A <- log_duration(
  "Building phylogenetic covariance matrix",
  vcv(tree, corr = TRUE)
)
A <- A[levels(igr$ncbi_taxid), levels(igr$ncbi_taxid)]
message("N tips in pruned tree: ", length(tree$tip.label))
message("Size of A: ", format(object.size(A), units = "auto"))

# ── Model ────────────────────────────────────────────────────────────────────
form <- bf(
  log10_igr_len ~ polarity_3bin * organelle * lineage +
    flank +
    flanking_types +
    (1 + organelle | gr(ncbi_taxid, cov = A)),
  sigma ~ organelle * lineage
)

message(sprintf(
  "Chains: %d | iter: %d | warmup: %d | adapt_delta: %.2f | max_treedepth: %d",
  n_chains, iter_n, warmup_n, adapt_delta, max_treedepth
))

# brms builds the correlated phylogenetic effects with scale_r_cor_cov(), which
# computes kronecker(Lcov, diag(sd) * L) %*% z in four nested scalar loops:
# ~37M autodiff operations per gradient with 4971 taxa x 2 effects. The same
# r_1 (N_taxa x 2) is Lcov * z' * (diag(sd) * L)', one matrix product that
# Stan differentiates as a single operation. Nothing else in the model changes.
fit_fast <- function() {
  scode <- make_stancode(form, data = igr, data2 = list(A = A), family = gaussian())
  old <- "scale_r_cor_cov(z_1, sd_1, L_1, Lcov_1)"
  new <- "(Lcov_1 * z_1') * diag_pre_multiply(sd_1, L_1)'"
  if (!grepl(old, scode, fixed = TRUE)) {
    stop("scale_r_cor_cov(...) call not found in the brms Stan code; check make_stancode() output")
  }
  scode <- sub(old, new, scode, fixed = TRUE)
  sdata <- make_standata(form, data = igr, data2 = list(A = A), family = gaussian())

  sfit <- rstan::stan(
    model_code = scode,
    data = unclass(sdata),
    chains = n_chains,
    cores = n_chains,
    iter = iter_n,
    warmup = warmup_n,
    seed = seed,
    pars = "z_1", # standardized effects; brms drops them too
    include = FALSE,
    control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)
  )

  # Wrap the draws in an (empty) brmsfit so posterior_epred(), nuts_params()
  # and the rest of the script work as with brm()
  fit <- brm(form, data = igr, data2 = list(A = A), family = gaussian(), empty = TRUE)
  fit$fit <- sfit
  brms::rename_pars(fit)
}

log_time(sprintf("Fitting combined model (%s)", if (fast_re) "rstan + fast RE" else "brm"))
if (fast_re && !quick_test && file.exists(out_name)) {
  # Simple cache: no brms "on_change" check here, so delete the .rds to refit
  log_time(paste("Reading cached fit from", out_name))
  fit <- readRDS(out_name)
} else if (fast_re) {
  fit <- log_duration("combined model", fit_fast())
  if (!quick_test) saveRDS(fit, out_name)
} else {
  fit <- log_duration(
    "combined model",
    brm(
      form,
      data = igr,
      data2 = list(A = A),
      family = gaussian(),
      chains = n_chains,
      cores = n_chains,
      iter = iter_n,
      warmup = warmup_n,
      file = if (quick_test) NULL else out_name,
      file_refit = "on_change",
      seed = seed,
      control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)
    )
  )
}

if (quick_test) {
  log_time("Quick test done: compare 'Gradient evaluation took' above with the full run (2.8 s)")
  quit(status = 0)
}

# ── Posterior quantities ─────────────────────────────────────────────────────
summ <- function(x) {
  c(
    mean = mean(x),
    med = stats::median(x),
    lo = unname(stats::quantile(x, 0.025)),
    hi = unname(stats::quantile(x, 0.975))
  )
}

# One row per (polarity, organelle, lineage) cell at the reference
# flanking type and flank = 0; population level only.
cells <- expand.grid(
  polarity_3bin = factor(polarity_levels, levels = polarity_levels),
  organelle = factor(organelle_levels, levels = organelle_levels),
  lineage = factor(lineage_levels, levels = lineage_levels)
)
cells$flank <- 0
cells$flanking_types <- factor("gene-gene", levels = ft_levels)

log_time("Computing cell means")
mu <- posterior_epred(fit, newdata = cells, re_formula = NA) # draws x cells
cell_draws <- function(pol, org, lin) {
  mu[, which(
    cells$polarity_3bin == pol &
      cells$organelle == org &
      cells$lineage == lin
  )]
}

# Residual SD per group (sigma submodel)
# (brms needs every predictor column; sigma does not depend on polarity)
sig_nd <- cells[cells$polarity_3bin == "same", ]
sigma_draws <- posterior_linpred(
  fit,
  newdata = sig_nd,
  dpar = "sigma",
  re_formula = NA,
  transform = TRUE
)

# Phylogenetic SD per organelle: mito = intercept, plastid = intercept + slope
dr_re <- posterior::as_draws_df(
  fit,
  variable = c("^sd_ncbi_taxid", "^cor_ncbi_taxid"),
  regex = TRUE
)
s0 <- dr_re$sd_ncbi_taxid__Intercept
s1 <- dr_re$sd_ncbi_taxid__organelleplastid
rho <- dr_re$cor_ncbi_taxid__Intercept__organelleplastid
var_phylo <- list(mito = s0^2, plastid = s0^2 + s1^2 + 2 * rho * s0 * s1)
# Species-level correlation between mito and plastid deviations: cor(u0, u0 + u1)
phylo_cor_mp <- (s0^2 + rho * s0 * s1) / sqrt(s0^2 * var_phylo$plastid)

# Per-group contrasts
groups <- list()
for (lin in lineage_levels) {
  for (org in organelle_levels) {
    g <- paste(lin, if (org == "mito") "mit" else "plt", sep = "_")
    m_same <- cell_draws("same", org, lin)
    m_conv <- cell_draws("conv", org, lin)
    m_div <- cell_draws("div", org, lin)
    sig <- sigma_draws[, which(sig_nd$organelle == org & sig_nd$lineage == lin)]
    groups[[g]] <- list(
      lineage = lin,
      organelle = org,
      same = m_same,
      conv = m_conv,
      div = m_div,
      b_conv = m_conv - m_same,
      b_div = m_div - m_same,
      delta = m_div - m_conv,
      sigma = sig,
      h2 = var_phylo[[org]] / (var_phylo[[org]] + sig^2)
    )
  }
}

# Reversal per lineage and averaged
rev_draws <- list()
for (lin in lineage_levels) {
  d_mito <- groups[[paste0(lin, "_mit")]]$delta
  d_plas <- groups[[paste0(lin, "_plt")]]$delta
  rev_draws[[lin]] <- list(d_mito = d_mito, d_plas = d_plas)
}
avg_rev <- function(w) {
  w <- w[lineage_levels] / sum(w[lineage_levels])
  per_lin <- rev_draws[lineage_levels]
  list(
    d_mito = Reduce(`+`, Map(function(x, wi) wi * x$d_mito, per_lin, w)),
    d_plas = Reduce(`+`, Map(function(x, wi) wi * x$d_plas, per_lin, w))
  )
}
w_equal <- setNames(rep(1, length(lineage_levels)), lineage_levels)
w_taxa <- taxa_per_lineage[lineage_levels]
rev_draws[["average_equal"]] <- avg_rev(w_equal)
rev_draws[["average_taxa_weighted"]] <- avg_rev(w_taxa)
rev_weights <- list(
  average_equal = w_equal / sum(w_equal),
  average_taxa_weighted = w_taxa / sum(w_taxa)
)

# ── Diagnostics ──────────────────────────────────────────────────────────────
np <- nuts_params(fit)
n_div <- sum(np$Value[np$Parameter == "divergent__"])
n_td <- sum(np$Value[np$Parameter == "treedepth__"] >= max_treedepth)
diag_tab <- posterior::summarise_draws(
  posterior::as_draws_df(
    fit,
    variable = c("^b_", "^sd_", "^cor_"),
    regex = TRUE
  ),
  "rhat",
  "ess_bulk",
  "ess_tail"
)
max_rhat <- max(diag_tab$rhat, na.rm = TRUE)
min_ess_bulk <- min(diag_tab$ess_bulk, na.rm = TRUE)
min_ess_tail <- min(diag_tab$ess_tail, na.rm = TRUE)
message(sprintf(
  "Diagnostics: %d divergent, %d at max treedepth, max Rhat %.4f, min ESS bulk/tail %.0f/%.0f",
  n_div, n_td, max_rhat, min_ess_bulk, min_ess_tail
))

# ── Summary ──────────────────────────────────────────────────────────────────
fmt_ci <- function(s, f = identity, digits = 3) {
  sprintf(
    paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
    f(s["med"]), f(s["lo"]), f(s["hi"])
  )
}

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

  cat("=== Combined mito + plastid model (Design B) ===\n")
  cat("tree:  ", tree_path, "\ninput: ", igs_path, "\n", sep = "")
  cat("\nFormula:\n")
  print(form)
  cat(sprintf(
    "\nChains: %d | iter: %d | warmup: %d | adapt_delta: %.2f | max_treedepth: %d\n",
    n_chains, iter_n, warmup_n, adapt_delta, max_treedepth
  ))
  cat("Reference levels: polarity = same, organelle = mito, lineage = plants,",
      "flanking_types = gene-gene\n")
  cat(sprintf("Flank column: %s, pooled mean = %.4f\n", flank_col, mu_flank))

  cat("\nIGRs per group:\n")
  print(group_tab)
  cat("\nTaxa per lineage:\n")
  print(taxa_per_lineage)
  cat(sprintf("Taxa with both organelles: %d\n", taxa_both))

  cat("\n=== Diagnostics ===\n")
  cat(sprintf("  Divergent transitions: %d\n", n_div))
  cat(sprintf("  Iterations at max treedepth (%d): %d\n", max_treedepth, n_td))
  cat(sprintf("  Max Rhat (b_, sd_, cor_): %.4f\n", max_rhat))
  cat(sprintf("  Min ESS bulk / tail: %.0f / %.0f\n", min_ess_bulk, min_ess_tail))

  cat("\n=== Polarity fold-change vs same, per group (median, 95% CrI) ===\n")
  for (g in names(groups)) {
    x <- groups[[g]]
    cat(sprintf(
      "  %-16s conv = %s   div = %s\n",
      g,
      fmt_ci(summ(x$b_conv), function(z) 10^z),
      fmt_ci(summ(x$b_div), function(z) 10^z)
    ))
  }

  cat("\n=== div - conv per group (as in brms_contrast.R) ===\n")
  cat("  ratio = 10^(div - conv): > 1 means divergent IGRs are longer\n")
  for (g in names(groups)) {
    d <- groups[[g]]$delta
    cat(sprintf(
      "  %-16s delta = %s   ratio div/conv = %s   P(div > conv) = %.4f\n",
      g,
      fmt_ci(summ(d), digits = 4),
      fmt_ci(summ(d), function(z) 10^z),
      mean(d > 0)
    ))
  }

  cat("\n=== Reversal: (div - conv)_plastid - (div - conv)_mito ===\n")
  cat("  ratio of ratios = 10^R; P(flip) = P(div < conv in mito AND div > conv in plastid)\n")
  for (nm in names(rev_draws)) {
    x <- rev_draws[[nm]]
    r <- x$d_plas - x$d_mito
    cat(sprintf(
      "  %-22s R = %s   ratio = %s   P(R > 0) = %.4f   P(flip) = %.4f\n",
      nm,
      fmt_ci(summ(r), digits = 4),
      fmt_ci(summ(r), function(z) 10^z),
      mean(r > 0),
      mean(x$d_mito < 0 & x$d_plas > 0)
    ))
  }
  cat("  Taxa weights: ",
      paste(sprintf("%s = %.3f", names(rev_weights$average_taxa_weighted),
                    rev_weights$average_taxa_weighted), collapse = ", "),
      "\n", sep = "")

  cat("\n=== Residual SD and phylogenetic H^2 per group ===\n")
  for (g in names(groups)) {
    cat(sprintf(
      "  %-16s sigma = %s   H^2 = %s\n",
      g, fmt_ci(summ(groups[[g]]$sigma)), fmt_ci(summ(groups[[g]]$h2))
    ))
  }
  cat(sprintf(
    "\n  Phylo SD mito = %s   plastid = %s\n",
    fmt_ci(summ(sqrt(var_phylo$mito))), fmt_ci(summ(sqrt(var_phylo$plastid)))
  ))
  cat(sprintf(
    "  Species-level mito-plastid correlation = %s\n",
    fmt_ci(summ(phylo_cor_mp))
  ))

  fx <- fixef(fit)
  cat("\n=== Flank coefficient ===\n")
  e <- fx["flank", c("Estimate", "Q2.5", "Q97.5")]
  cat(sprintf(
    "  beta = %.4f (%.4f, %.4f)   fold per 10x flank = %.3f (%.3f, %.3f)\n",
    e[1], e[2], e[3], 10^e[1], 10^e[2], 10^e[3]
  ))
  cat("\n=== flanking_types fold-change vs gene-gene ===\n")
  rns <- grep("^flanking_types", rownames(fx), value = TRUE)
  if (length(rns) > 0) {
    ft <- fx[rns, c("Estimate", "Q2.5", "Q97.5"), drop = FALSE]
    rownames(ft) <- sub("^flanking_types", "", rownames(ft))
    print(round(10^ft, 3))
  }

  cat("\n--- brms summary ---\n")
  print(summary(fit))
}
write_summary(results_txt)

# ── Results TSVs ─────────────────────────────────────────────────────────────
# Group rows follow brms_type_length.R (posterior means for point estimates);
# contrast and reversal columns follow brms_contrast.R (medians).
build_group_row <- function(g) {
  x <- groups[[g]]
  sub_d <- igr[igr$group == g, ]
  mu_bp <- function(d) 10^summ(d)
  s_conv <- summ(x$b_conv)
  s_div <- summ(x$b_div)
  s_delta <- summ(x$delta)
  s_sig <- summ(x$sigma)
  s_h2 <- summ(x$h2)
  data.frame(
    group = g,
    lineage = x$lineage,
    organelle = x$organelle,
    N_regions = nrow(sub_d),
    N_taxa = length(unique(sub_d$ncbi_taxid)),
    mu_flank = mu_flank,

    mean_same_bp = mu_bp(x$same)["mean"],
    lo_same_bp = mu_bp(x$same)["lo"],
    hi_same_bp = mu_bp(x$same)["hi"],
    mean_convergent_bp = mu_bp(x$conv)["mean"],
    lo_convergent_bp = mu_bp(x$conv)["lo"],
    hi_convergent_bp = mu_bp(x$conv)["hi"],
    mean_divergent_bp = mu_bp(x$div)["mean"],
    lo_divergent_bp = mu_bp(x$div)["lo"],
    hi_divergent_bp = mu_bp(x$div)["hi"],

    beta_log10_convergent_vs_same = s_conv["mean"],
    beta_convergent_lo = s_conv["lo"],
    beta_convergent_hi = s_conv["hi"],
    fold_convergent_over_same = 10^s_conv["mean"],
    fold_convergent_lo = 10^s_conv["lo"],
    fold_convergent_hi = 10^s_conv["hi"],
    P_beta_convergent_gt_0 = mean(x$b_conv > 0),

    beta_log10_divergent_vs_same = s_div["mean"],
    beta_divergent_lo = s_div["lo"],
    beta_divergent_hi = s_div["hi"],
    fold_divergent_over_same = 10^s_div["mean"],
    fold_divergent_lo = 10^s_div["lo"],
    fold_divergent_hi = 10^s_div["hi"],
    P_beta_divergent_gt_0 = mean(x$b_div > 0),

    delta = s_delta["med"],
    delta_lo = s_delta["lo"],
    delta_hi = s_delta["hi"],
    ratio_div_over_conv = 10^s_delta["med"],
    ratio_lo = 10^s_delta["lo"],
    ratio_hi = 10^s_delta["hi"],
    p_div_gt_conv = mean(x$delta > 0),
    p_conv_gt_div = mean(x$delta < 0),

    sigma_log10 = s_sig["mean"],
    sigma_lo = s_sig["lo"],
    sigma_hi = s_sig["hi"],
    H2_phylo = s_h2["mean"],
    H2_phylo_lo = s_h2["lo"],
    H2_phylo_hi = s_h2["hi"],

    median_same_bp = median(sub_d$igr_len[sub_d$polarity_3bin == "same"]),
    median_convergent_bp = median(sub_d$igr_len[sub_d$polarity_3bin == "conv"]),
    median_divergent_bp = median(sub_d$igr_len[sub_d$polarity_3bin == "div"]),

    n_divergent = n_div,
    max_rhat = max_rhat,
    min_ess_bulk = min_ess_bulk,
    row.names = NULL
  )
}

build_reversal_row <- function(nm) {
  x <- rev_draws[[nm]]
  r <- x$d_plas - x$d_mito
  s_m <- summ(x$d_mito)
  s_p <- summ(x$d_plas)
  s_r <- summ(r)
  w <- if (nm %in% names(rev_weights)) rev_weights[[nm]] else NULL
  data.frame(
    contrast = nm,
    weights = if (is.null(w)) NA else paste(sprintf("%s=%.3f", names(w), w), collapse = ";"),
    delta_mito = s_m["med"],
    delta_mito_lo = s_m["lo"],
    delta_mito_hi = s_m["hi"],
    ratio_div_over_conv_mito = 10^s_m["med"],
    delta_plastid = s_p["med"],
    delta_plastid_lo = s_p["lo"],
    delta_plastid_hi = s_p["hi"],
    ratio_div_over_conv_plastid = 10^s_p["med"],
    reversal = s_r["med"],
    reversal_lo = s_r["lo"],
    reversal_hi = s_r["hi"],
    reversal_ratio = 10^s_r["med"],
    reversal_ratio_lo = 10^s_r["lo"],
    reversal_ratio_hi = 10^s_r["hi"],
    P_reversal_gt_0 = mean(r > 0),
    P_flip = mean(x$d_mito < 0 & x$d_plas > 0),
    n_draws = length(r),
    row.names = NULL
  )
}

res <- do.call(rbind, lapply(names(groups), build_group_row))
rev_res <- do.call(rbind, lapply(names(rev_draws), build_reversal_row))

log_time(paste("Saving results to:", results_tsv))
write.table(res, results_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
log_time(paste("Saving reversal contrasts to:", reversal_tsv))
write.table(rev_res, reversal_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf(
  "Total runtime: %.1f min",
  as.numeric(difftime(Sys.time(), script_start, units = "mins"))
))
message("Done!")
