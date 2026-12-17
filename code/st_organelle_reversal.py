# %% [markdown]
# # Plastid vs mitochondrial divergent/convergent reversal (R2.8)
#
# **Main test: the combined interaction model in `brms_combined/`** (mitochondrial and plastid IGRs of plants,
# protists and green algae in one fit, `log10_igr_len ~ polarity × organelle × lineage + flank + flanking_types`,
# one phylogenetic effect per organelle correlated across them; plastids = `ir_dedup` data). Its R script writes
# `brms_combined_row.tsv` (one row per group) and `brms_combined_reversal.tsv` (one row per lineage, plus two averages).
#
# Per lineage, div/conv = 10^(div − conv) on the log10 scale, and the reversal R = (div − conv)_plastid − (div − conv)_mito,
# shown as the ratio of ratios 10^R = (div/conv in plastids) / (div/conv in mitochondria).
# P(flip) = P(div < conv in mitochondria **and** div > conv in plastids). Averages: lineages weighted equally, or by
# their number of taxa (weights in the table).
#
# **Bridge columns:** the same ratio of ratios from the separate per-dataset fits of the Figure 2 ("both") model
# (`st_organelle_contrasts.R`: draws of independent fits, randomly paired). `seed1`: plastids from
# `brms_type_length/`; `ir_dedup`: plastids from `brms_refits/ir_dedup/` (the data of the combined model). The
# equal-weight average matches the separate fits' "pooled: paired lineages only" contrast; the taxa-weighted one has
# no separate-fit counterpart. That script reads every fit (slow), so by default the notebook reads its raw outputs
# from a previous run in `code/tables/` (`RUN_R = True` to rerun).
#
# Posterior probabilities of 0 or 1 are shown as bounds set by the number of draws (e.g. >0.9998 for 4000 draws).
#
# Outputs: `st_organelle_reversal` (per lineage) and `st_organelle_reversal_groups` (the six groups of the combined
# model: folds vs same, div/conv, predicted bp at the reference flanking type, residual SD, phylogenetic H²).

# %%
import re
import subprocess

import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUN_R = False  # True: rerun st_organelle_contrasts.R on every separate fit (slow)
MAX_RHAT = 1.01
MIN_ESS_BULK = 400
##################
COMBINED = st.BASE / "brms_combined"
R_SCRIPT = st.CODE_DIR / "st_organelle_contrasts.R"
RAW = st.CODE_DIR / "tables"
PREFIX = RAW / "st_organelle_contrasts"
PLASTIDS = [g for g in st.GROUPS if g.endswith("_plt")]
VARIANTS = {
    "seed1": lambda g: st.BASE / g / "brms_type_length",
    "ir_dedup": lambda g: st.BASE
    / g
    / ("brms_refits/ir_dedup" if g in PLASTIDS else "brms_type_length"),
}
LINEAGES = {
    "plants": "Plants",
    "protists": "Protists",
    "green_algae": "Green algae",
    "average_equal": "Average (equal weights)",
    "average_taxa_weighted": "Average (taxa-weighted)",
}
# separate-fit contrast matching each row of the combined model (None: no counterpart)
BRIDGE = {
    "plants": "plants (paired)",
    "protists": "protists (paired)",
    "green_algae": "green_algae (paired)",
    "average_equal": "pooled: paired lineages only",
    "average_taxa_weighted": None,
}


def fmt_p_draws(p, n):
    """Posterior probability; 0 and 1 shown as the bound set by n draws."""
    if p is None:
        return None
    if p >= 1:
        return f">{1 - 1 / n:.4f}"
    if p <= 0:
        return f"<{1 / n:.4f}"
    return f"{p:.4f}"


def ci10(est, lo, hi):
    """Fold-scale CI from log10-scale estimates."""
    return st.fmt_ci(10**est, 10**lo, 10**hi)


# %% [markdown]
# ## Combined model: diagnostics and per-lineage reversal

# %%
groups = pl.read_csv(
    COMBINED / "brms_combined_row.tsv", separator="\t", null_values=["NA", "NaN"]
)
rev = pl.read_csv(
    COMBINED / "brms_combined_reversal.tsv", separator="\t", null_values=["NA", "NaN"]
)

diag = groups.row(0, named=True)
print(
    f"divergent transitions: {diag['n_divergent']} | max Rhat: {diag['max_rhat']:.4f} | "
    f"min bulk ESS: {diag['min_ess_bulk']:.0f}"
)
if (
    diag["n_divergent"] > 0
    or diag["max_rhat"] > MAX_RHAT
    or diag["min_ess_bulk"] < MIN_ESS_BULK
):
    raise ValueError("brms_combined fails the convergence checks; see above")

# taxa with both organelles and the species-level mito-plastid correlation (summary text only)
txt = (COMBINED / "brms_combined.txt").read_text()
for pattern in (
    r"Taxa with both organelles: .*",
    r"Species-level mito-plastid correlation = .*",
):
    m = re.search(pattern, txt)
    print(m.group(0).strip() if m else f"not found in brms_combined.txt: {pattern}")

# %% [markdown]
# ## Separate fits (bridge)

# %%
if RUN_R:
    RAW.mkdir(exist_ok=True)
    man = []
    for variant, folder in VARIANTS.items():
        for g in st.GROUPS:
            lineage, organelle = g.rsplit("_", 1)
            rds = folder(g) / "brms_model_cache_both.rds"
            if rds.exists():
                man.append(
                    {
                        "model": variant,
                        "group": g,
                        "lineage": lineage,
                        "organelle": organelle,
                        "rds": str(rds),
                    }
                )
            else:
                print(f"missing {variant} fit for {g}: {rds}")
    manifest = pl.DataFrame(man)
    manifest_path = RAW / "st_organelle_contrasts_manifest.tsv"
    manifest.write_csv(manifest_path, separator="\t")
    print(
        f"{manifest.height} fits listed ({manifest['rds'].n_unique()} distinct files)"
    )
    res = subprocess.run(
        ["Rscript", str(R_SCRIPT), str(manifest_path), str(PREFIX)],
        capture_output=True,
        text=True,
        check=False,
    )
    print(res.stderr[-3000:])
    if res.returncode != 0:
        raise RuntimeError("st_organelle_contrasts.R failed; see the log above")

for suffix in ("per_dataset", "contrasts"):
    if not RAW.joinpath(f"st_organelle_contrasts_{suffix}.tsv").exists():
        raise FileNotFoundError(
            f"{PREFIX}_{suffix}.tsv not found: set RUN_R = True to compute it"
        )
per_ds = pl.read_csv(f"{PREFIX}_per_dataset.tsv", separator="\t")
contr = pl.read_csv(f"{PREFIX}_contrasts.tsv", separator="\t")

# Check: per-dataset div/conv from the draws vs each fit's brms_contrast_row.tsv (should match to ~1%)
chk = []
for r in per_ds.iter_rows(named=True):
    ref = st.read_row(
        VARIANTS[r["model"]](r["group"]) / "brms_contrast_row.tsv", model="both"
    )
    if ref is not None:
        chk.append(
            {
                "variant": r["model"],
                "group": r["group"],
                "from_draws": r["fold_div_over_conv"],
                "contrast_row": ref["ratio_div_over_conv"],
                "pct_diff": 100
                * (r["fold_div_over_conv"] / ref["ratio_div_over_conv"] - 1),
            }
        )
chk = pl.DataFrame(chk)
st.show(chk)
if chk.height and (chk["pct_diff"].abs() > 1).any():
    print(
        "WARNING: some per-dataset div/conv medians differ from brms_contrast_row.tsv by > 1%"
    )


def bridge(variant, contrast):
    if contrast is None:
        return None
    r = contr.filter((pl.col("model") == variant) & (pl.col("contrast") == contrast))
    if r.height != 1:
        print(f"no {variant} separate-fit contrast '{contrast}'")
        return None
    r = r.row(0, named=True)
    return st.fmt_ci(r["ratio"], r["ratio_lo"], r["ratio_hi"])


# %% [markdown]
# ## Table: per lineage

# %%
p_div = {r["group"]: r["p_div_gt_conv"] for r in groups.iter_rows(named=True)}
rows = []
for r in rev.iter_rows(named=True):
    key = r["contrast"]
    n = r["n_draws"]
    row = {
        "Lineage": LINEAGES.get(key, key),
        "Mitochondria: div/conv (95% CrI)": ci10(
            r["delta_mito"], r["delta_mito_lo"], r["delta_mito_hi"]
        ),
        "Mitochondria: P(div > conv)": None,
        "Plastids: div/conv (95% CrI)": ci10(
            r["delta_plastid"], r["delta_plastid_lo"], r["delta_plastid_hi"]
        ),
        "Plastids: P(div > conv)": None,
        "Plastid/mitochondrial ratio of div/conv (95% CrI)": st.fmt_ci(
            r["reversal_ratio"], r["reversal_ratio_lo"], r["reversal_ratio_hi"]
        ),
        "P(ratio > 1)": fmt_p_draws(r["P_reversal_gt_0"], n),
        "P(flip)": fmt_p_draws(r["P_flip"], n),
        "Separate fits, seed 1 (95% CrI)": bridge("seed1", BRIDGE.get(key)),
        "Separate fits, ir_dedup (95% CrI)": bridge("ir_dedup", BRIDGE.get(key)),
        "Lineage weights": r["weights"],
    }
    for org, col in (("mit", "Mitochondria"), ("plt", "Plastids")):
        if f"{key}_{org}" in p_div:
            row[f"{col}: P(div > conv)"] = fmt_p_draws(p_div[f"{key}_{org}"], n)
    rows.append(row)

order = {label: i for i, label in enumerate(LINEAGES.values())}
reversal = (
    pl.DataFrame(rows, infer_schema_length=None)
    .with_columns(pl.col("Lineage").replace_strict(order, default=99).alias("_o"))
    .sort("_o")
    .drop("_o")
)
st.save_table(reversal, "st_organelle_reversal")
st.show(reversal)

# %% [markdown]
# ## Table: the six groups of the combined model

# %%
n_draws = rev["n_draws"][0]
group_rows = []
for r in groups.iter_rows(named=True):
    group_rows.append(
        {
            "Dataset": st.long_label(r["group"]),
            "IGRs": r["N_regions"],
            "Taxa": r["N_taxa"],
            "Convergent/same fold (95% CrI)": st.fmt_ci(
                r["fold_convergent_over_same"],
                r["fold_convergent_lo"],
                r["fold_convergent_hi"],
            ),
            "Divergent/same fold (95% CrI)": st.fmt_ci(
                r["fold_divergent_over_same"],
                r["fold_divergent_lo"],
                r["fold_divergent_hi"],
            ),
            "Divergent/convergent ratio (95% CrI)": st.fmt_ci(
                r["ratio_div_over_conv"], r["ratio_lo"], r["ratio_hi"]
            ),
            "P(div > conv)": fmt_p_draws(r["p_div_gt_conv"], n_draws),
            "Same-polarity, bp (95% CrI)": st.fmt_ci(
                r["mean_same_bp"], r["lo_same_bp"], r["hi_same_bp"], 0
            ),
            "Convergent, bp (95% CrI)": st.fmt_ci(
                r["mean_convergent_bp"], r["lo_convergent_bp"], r["hi_convergent_bp"], 0
            ),
            "Divergent, bp (95% CrI)": st.fmt_ci(
                r["mean_divergent_bp"], r["lo_divergent_bp"], r["hi_divergent_bp"], 0
            ),
            "Residual SD, log10 (95% CrI)": st.fmt_ci(
                r["sigma_log10"], r["sigma_lo"], r["sigma_hi"], 3
            ),
            "Phylogenetic H² (95% CrI)": st.fmt_ci(
                r["H2_phylo"], r["H2_phylo_lo"], r["H2_phylo_hi"], 3
            ),
        }
    )
reversal_groups = pl.DataFrame(group_rows, infer_schema_length=None)
st.save_table(reversal_groups, "st_organelle_reversal_groups")
st.show(reversal_groups)
