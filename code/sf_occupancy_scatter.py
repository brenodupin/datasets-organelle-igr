# %% [markdown]
# # Occupancy scatter: opposite-polarity share of IGRs vs share of intergenic bp (R1.4)
#
# One point per genome: x = opposite-polarity IGRs as % of the genome's IGRs (count),
# y = % of the genome's intergenic nucleotides in opposite-polarity IGRs (length).
# Points above the diagonal: opposite-polarity IGRs hold more intergenic bp than their count share.
# Built from the fitted IGRs (`_style.load_input`), the same data as Figures 1-3.

# %%
import matplotlib.pyplot as plt
import polars as pl

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus | "unfiltered": all genomes
SCOPE = st.get_scope("seed 1")
##################

print(f"Scope: {SCOPE} ({st.SCOPES[SCOPE]}/brms_input.tsv)")
print(f"Folder where groups (data) folder should be: {st.BASE}")

# %%
per_genome = {}
for g in st.GROUPS:
    pg = st.per_genome_prevalence(st.load_input(g, SCOPE), min_pairs=1).with_columns(
        (100 * pl.col("prev_count")).alias("count_opp_pct"),
        (100 * pl.col("prev_length")).alias("length_opp_pct"),
    )
    per_genome[g] = pg
    above = (pg["length_opp_pct"] > pg["count_opp_pct"]).mean()
    print(f"{g:16s} genomes={pg.height:>6,}  above diagonal: {100 * above:.1f}%")

# %%
fig = plt.figure(figsize=(13, 17), dpi=300)
axs = fig.subplots(4, 2, gridspec_kw={"hspace": 0.4, "wspace": 0.3}).flatten()

for ax, g in zip(axs, st.GROUPS):
    pg = per_genome[g]
    above = pg["length_opp_pct"] > pg["count_opp_pct"]

    ax.scatter(
        pg.filter(~above)["count_opp_pct"],
        pg.filter(~above)["length_opp_pct"],
        color=st.VIOLIN_COLOR,
        label="Below diagonal",
    )
    ax.scatter(
        pg.filter(above)["count_opp_pct"],
        pg.filter(above)["length_opp_pct"],
        color=st.VIOLIN_COLOR,
        edgecolors=st.COLOR_HIGHLIGHT,
        linewidths=0.8,
        zorder=3,
        label="Above diagonal",
    )
    ax.plot([0, 100], [0, 100], color="black", linestyle="--")
    ax.text(
        0.03,
        0.97,
        f"{100 * above.mean():.1f}% above\n(AN={pg.height:,})",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=11,
    )

    ax.set_xlabel("Opposite-polarity IGRs (% of IGRs)", fontsize=13)
    ax.set_ylabel("Intergenic nucleotides in\nopposite-polarity IGRs (%)", fontsize=13)
    ax.set_title(st.long_label(g), fontsize=14)
    ax.tick_params(axis="both", labelsize=13)

# %%
st.save_figure(fig, "sf_occupancy_scatter", SCOPE)
