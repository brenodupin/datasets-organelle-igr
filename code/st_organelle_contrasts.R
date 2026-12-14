#!/usr/bin/env Rscript
# R2.8 (quick version, called by st_organelle_contrasts.ipynb): posterior contrasts of the divergent/convergent ratio between
# plastid and mitochondrial datasets.
#
# Separate fits are independent, so the posterior of a difference is obtained by
# subtracting draws taken from each fit (randomly paired, same number of draws).
#
# Usage:
#   Rscript st_organelle_contrasts.R <manifest.tsv> <out_prefix>
#
# manifest.tsv (tab-separated, written by st_organelle_contrasts.ipynb):
#   model  group  lineage  organelle  rds
#   model is a variant label (e.g. seed1, ir_dedup); contrasts are built within
#   each variant. organelle is "mit" or "plt"; rds is a brms fit saved by
#   brm(file = ...). A file listed under several variants is read only once.
#
# Writes:
#   <out_prefix>_per_dataset.tsv  div/conv per dataset (sanity check vs the results rows)
#   <out_prefix>_contrasts.tsv    plastid vs mitochondrial contrasts
#
# Contrast scale: delta = log10(div/conv)_plastid - log10(div/conv)_mito.
# ratio = 10^delta = (div/conv in plastids) / (div/conv in mitochondria).

options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript st_organelle_contrasts.R <manifest.tsv> <out_prefix>")
}
manifest <- read.delim(args[1], stringsAsFactors = FALSE)
out_prefix <- args[2]
need <- c("model", "group", "lineage", "organelle", "rds")
if (!all(need %in% names(manifest))) {
  stop("manifest needs columns: ", paste(need, collapse = ", "))
}

seed <- 42
vars <- c("b_polarity_3bindiv", "b_polarity_3binconv")

log_time <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
}

# log10(div/conv) draws from one fit
get_dc <- function(path) {
  fit <- readRDS(path)
  if (inherits(fit, "brmsfit")) {
    if (!requireNamespace("brms", quietly = TRUE)) {
      stop("brms is needed to read ", path)
    }
    d <- as.data.frame(brms::as_draws_df(fit, variable = vars))
  } else {
    d <- as.data.frame(fit) # a plain table of draws (used for testing)
  }
  rm(fit)
  invisible(gc())
  miss <- setdiff(vars, names(d))
  if (length(miss) > 0) {
    stop(path, " has no ", paste(miss, collapse = ", "))
  }
  d$b_polarity_3bindiv - d$b_polarity_3binconv
}

q3 <- function(x) {
  unname(c(median(x), quantile(x, 0.025), quantile(x, 0.975)))
}

# each .rds is read once, however many variants list it
dc_cache <- new.env()
get_dc_cached <- function(path, label) {
  if (is.null(dc_cache[[path]])) {
    log_time(sprintf("reading %s", label))
    dc_cache[[path]] <- get_dc(path)
  }
  dc_cache[[path]]
}

per_dataset <- list()
contrasts <- list()

for (m in unique(manifest$model)) {
  mm <- manifest[manifest$model == m, ]
  draws <- list()
  for (i in seq_len(nrow(mm))) {
    draws[[mm$group[i]]] <- get_dc_cached(
      mm$rds[i], sprintf("%s (%s)", mm$group[i], m)
    )
  }

  # random pairing of independent draws, all trimmed to the same length
  n <- min(lengths(draws))
  set.seed(seed)
  draws <- lapply(draws, function(x) sample(x, n))

  for (g in names(draws)) {
    s <- q3(draws[[g]])
    per_dataset[[length(per_dataset) + 1]] <- data.frame(
      model = m, group = g,
      organelle = mm$organelle[mm$group == g],
      n_draws = n,
      fold_div_over_conv = 10^s[1], fold_lo = 10^s[2], fold_hi = 10^s[3],
      P_div_gt_conv = mean(draws[[g]] > 0)
    )
  }

  add_contrast <- function(name, plt_sets, mit_sets, complete) {
    if (length(plt_sets) == 0 || length(mit_sets) == 0) {
      return(invisible())
    }
    p <- Reduce(`+`, draws[plt_sets]) / length(plt_sets)
    q <- Reduce(`+`, draws[mit_sets]) / length(mit_sets)
    d <- p - q
    s <- q3(d)
    contrasts[[length(contrasts) + 1]] <<- data.frame(
      model = m, contrast = name,
      plastid_sets = paste(plt_sets, collapse = ","),
      mito_sets = paste(mit_sets, collapse = ","),
      complete = complete,
      n_draws = n,
      delta_log10 = s[1], delta_lo = s[2], delta_hi = s[3],
      ratio = 10^s[1], ratio_lo = 10^s[2], ratio_hi = 10^s[3],
      P_plastid_gt_mito = mean(d > 0)
    )
  }

  # paired lineages: same lineage, both organelles
  for (lin in unique(mm$lineage)) {
    plt <- mm$group[mm$lineage == lin & mm$organelle == "plt"]
    mit <- mm$group[mm$lineage == lin & mm$organelle == "mit"]
    if (length(plt) == 1 && length(mit) == 1) {
      add_contrast(paste0(lin, " (paired)"), plt, mit, TRUE)
    }
  }

  # pooled: average log10(div/conv) of each organelle's datasets
  all_plt <- mm$group[mm$organelle == "plt"]
  all_mit <- mm$group[mm$organelle == "mit"]
  paired_lin <- intersect(
    mm$lineage[mm$organelle == "plt"], mm$lineage[mm$organelle == "mit"]
  )
  add_contrast(
    "pooled: all plastid vs all mito", all_plt, all_mit,
    length(all_plt) == 3 && length(all_mit) == 5
  )
  add_contrast(
    "pooled: paired lineages only",
    mm$group[mm$organelle == "plt" & mm$lineage %in% paired_lin],
    mm$group[mm$organelle == "mit" & mm$lineage %in% paired_lin],
    length(paired_lin) == 3
  )
}

write.table(do.call(rbind, per_dataset), paste0(out_prefix, "_per_dataset.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, contrasts), paste0(out_prefix, "_contrasts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
log_time("Done!")