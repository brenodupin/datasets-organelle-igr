# %% [markdown]
# # Opposite-polarity prevalence vs genome size and intergenic fraction (R1.4)
#
# Per genome with ≥ `st.MIN_PAIRS` fitted IGRs: opposite-polarity prevalence, count-based (convergent + divergent IGRs /
# all IGRs; the Figure 3 metric) and length-based (their share of intergenic bp), correlated with genome size and with
# intergenic fraction (fitted IGR bp / genome length). Spearman ρ and Kendall τ-b with percentile 95% bootstrap CIs
# (genomes resampled; same function, seed and replicates as Figure 3, so the count-based ρ match it exactly).
#
# Caveat: length-based prevalence shares its denominator (total intergenic bp) with the intergenic fraction, so part of that
# correlation is built in (part-whole). The count-based metric is the one in Figure 3.
#
# Writes `st_prevalence_correlations.tsv` (correlations) and `st_prevalence_correlations_shares.tsv`
# (per dataset: median count and length prevalence, and % of genomes where the length share exceeds the count share).

# %%
import numpy as np
import polars as pl
from scipy.stats import kendalltau, spearmanr

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus | "unfiltered": all genomes
SCOPE = st.get_scope("seed 1")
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
