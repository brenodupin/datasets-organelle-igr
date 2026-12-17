# %% [markdown]
# # Figure 3: opposite-polarity prevalence vs genome size and intergenic fraction
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
#
# **Outputs** (`code/`)
# - `figure3.png`
#
# **Scope:** `SCOPE=unfiltered python code/figure3.py` reads
# `<g>/brms_polarity_sensitivity_unfiltered/brms_input.tsv` and writes `figure3_unfiltered.png`.

# %%
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import polars as pl
from scipy.stats import kendalltau, spearmanr

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus (main figure) | "unfiltered": all genomes (SI)
SCOPE = st.get_scope("seed1")
NEGLIGIBLE_BAND = 0.2
##################

print(f"Scope: {SCOPE} ({st.SCOPES[SCOPE]}/brms_input.tsv)")
print(f"Folder where groups (data) folder should be: {st.BASE}")
print(
    f"Genomes with >= {st.MIN_PAIRS} fitted IGRs, {st.N_BOOT} bootstrap replicates, seed {st.SEED}"
)

# %%
# Opposite-polarity prevalence (count-based: convergent + divergent IGRs / all IGRs) per genome,
# correlated with genome size and intergenic fraction. Same function, seed and bootstrap as st_prevalence_correlations.
TARGETS = {
    "genome_size_bp": "genome size",
    "intergenic_fraction": "intergenic fraction",
}

rows = []
legend_data = {}

for g in st.GROUPS:
    per_genome = st.per_genome_prevalence(st.load_input(g, SCOPE))
    legend_data[g] = {"an": per_genome.height}
    print(f"{g} (N genomes = {per_genome.height:,})")

    for col, target in TARGETS.items():
        rng = np.random.default_rng(st.SEED)
        rho, lo, hi, n = st.boot_ci(
            per_genome["prev_count"], per_genome[col], spearmanr, rng
        )
        tau, tlo, thi, _ = st.boot_ci(
            per_genome["prev_count"], per_genome[col], kendalltau, rng
        )
        rows.append(
            {
                "group": g,
                "target": target,
                "rho": rho,
                "ci_low": lo,
                "ci_high": hi,
                "tau": tau,
                "tau_low": tlo,
                "tau_high": thi,
                "n": n,
            }
        )
        print(f"  rho (prevalence, {target:19s}) = {rho:.3f} ({lo:.3f}  {hi:.3f})")
        print(f"  tau (prevalence, {target:19s}) = {tau:.3f} ({tlo:.3f}  {thi:.3f})")
    print()

data = pl.DataFrame(rows)

# %%
# ==========
# Panel: Spearman's rho with opposite-polarity gene-pair prevalence
# ==========
fig, ax = plt.subplots(figsize=(15, 7.5), dpi=300)

x_pos = dict(zip(st.GROUPS, st.POSITIONS))
small_marker = {"metazoans_mit", "plants_plt", "protists_plt"}

MARKER_SIZE = "D"  # genome size
MARKER_IGF = "o"  # intergenic fraction

ax.axhspan(-NEGLIGIBLE_BAND, NEGLIGIBLE_BAND, color="gray", alpha=0.12, zorder=1)
ax.axhline(0.0, linewidth=1, color="black")

for row in data.iter_rows(named=True):
    xi = x_pos[row["group"]]
    is_size = row["target"] == "genome size"
    x = xi - 0.15 if is_size else xi + 0.15
    ax.errorbar(
        x,
        row["rho"],
        yerr=[[row["rho"] - row["ci_low"]], [row["ci_high"] - row["rho"]]],
        fmt=MARKER_SIZE if is_size else MARKER_IGF,
        color=st.COLOR_SIZE if is_size else st.COLOR_IGF,
        markersize=7 if row["group"] not in small_marker else 4.5,
        capsize=4,
        capthick=1.5,
        elinewidth=1.5,
        zorder=3,
    )

st.organelle_divider(ax)
ax.set_xticks(st.POSITIONS)
ax.set_xticklabels(
    [f"{st.LABELS[g]}\n(AN={legend_data[g]['an']:,})" for g in st.GROUPS],
    rotation=0,
    fontsize=13,
)
ax.set_xlim(st.XLIM)
ax.set_ylim(-1, 1)
ax.set_ylabel(
    "Spearman's " r"$\rho$" " with opposite-polarity gene-pair prevalence",
    fontsize=13,
)
ax.grid(axis="y", alpha=0.2)
ax.legend(
    handles=[
        plt.Line2D(
            [0],
            [0],
            marker=MARKER_SIZE,
            linestyle="none",
            color=st.COLOR_SIZE,
            markersize=8,
            label="Genome size",
        ),
        plt.Line2D(
            [0],
            [0],
            marker=MARKER_IGF,
            linestyle="none",
            color=st.COLOR_IGF,
            markersize=8,
            label="Intergenic fraction",
        ),
        mpatches.Patch(
            color="gray", alpha=0.12, label=f"Very weak (|ρ| < {NEGLIGIBLE_BAND})"
        ),
    ],
    frameon=False,
    fontsize=11.5,
    loc="upper left",
)
st.organelle_labels(ax, -0.13, fontsize=12)

# %%
st.save_figure(fig, "figure3", SCOPE)
