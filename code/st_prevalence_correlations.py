# %% [markdown]
# # Opposite-polarity prevalence vs genome size and intergenic fraction
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
#
# **Outputs** (`code/`)
# - `st_prevalence_correlations.tsv`: correlations
# - `st_prevalence_correlations_shares.tsv`: length share − count share
#
# **Scope:** `SCOPE=unfiltered python code/st_prevalence_correlations.py` reads
# `<g>/brms_polarity_sensitivity_unfiltered/brms_input.tsv` and adds `_unfiltered` to both output names.

# %%
import numpy as np
import polars as pl
from scipy.stats import kendalltau, spearmanr

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus | "unfiltered": all genomes
SCOPE = st.get_scope("seed1")
##################
SUFFIX = "" if SCOPE == "seed1" else f"_{SCOPE}"
PREVALENCE = {"prev_count": "count-based", "prev_length": "length-based"}
TARGETS = {
    "genome_size_bp": "genome size",
    "intergenic_fraction": "intergenic fraction",
}
print(
    f"Scope: {SCOPE}; genomes with >= {st.MIN_PAIRS} IGRs; {st.N_BOOT} bootstrap replicates; seed {st.SEED}"
)

# %%
cor_rows, share_rows = [], []
for g in st.GROUPS:
    pg = st.per_genome_prevalence(st.load_input(g, SCOPE))
    d = pg["prev_length"] - pg["prev_count"]
    share_rows.append(
        {
            "Dataset": st.long_label(g),
            "Genomes": pg.height,
            "Median count-based prevalence": st.fmt_num(pg["prev_count"].median(), 3),
            "Median length-based prevalence": st.fmt_num(pg["prev_length"].median(), 3),
            "Median (length − count)": st.fmt_num(d.median(), 3),
            "Genomes with length share > count share (%)": round(
                100 * (d > 0).mean(), 1
            ),
        }
    )
    for metric, mlabel in PREVALENCE.items():
        row = {"Dataset": st.long_label(g), "Prevalence": mlabel, "Genomes": pg.height}
        for col, tlabel in TARGETS.items():
            rng = np.random.default_rng(st.SEED)  # same stream as Figure 3
            rho = st.boot_ci(pg[metric], pg[col], spearmanr, rng)
            tau = st.boot_ci(pg[metric], pg[col], kendalltau, rng)
            row[f"Spearman ρ, {tlabel} (95% CI)"] = st.fmt_ci(*rho[:3], 3)
            row[f"Kendall τ-b, {tlabel} (95% CI)"] = st.fmt_ci(*tau[:3], 3)
        cor_rows.append(row)
    print(f"{g} done")

correlations = pl.DataFrame(cor_rows)
shares = pl.DataFrame(share_rows)
st.save_table(correlations, f"st_prevalence_correlations{SUFFIX}")
st.save_table(shares, f"st_prevalence_correlations_shares{SUFFIX}")
st.show(correlations)
st.show(shares)
