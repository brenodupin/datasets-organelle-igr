# %% [markdown]
# # Figure 1: within-genome length difference and intergenic occupancy
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
#
# **Outputs** (`code/`)
# - `figure1.png`
#
# **Scope:** `SCOPE=unfiltered python code/figure1.py` reads
# `<g>/brms_polarity_sensitivity_unfiltered/brms_input.tsv` and writes `figure1_unfiltered.png`.

# %%
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import polars as pl

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus (main figure) | "unfiltered": all genomes (SI)
SCOPE = st.get_scope("seed1")
##################

print(f"Scope: {SCOPE} ({st.SCOPES[SCOPE]}/brms_input.tsv)")
print(f"Folder where groups (data) folder should be: {st.BASE}")

# %%
# Fitted IGRs of each dataset (zero-length, terminal and unknown-strand IGRs are not in the models)
data = {g: st.load_input(g, SCOPE) for g in st.GROUPS}

# %%
# Panel A: within-genome delta of the median log10 IGR length (opposite - same)
group_data = {}
for g in st.GROUPS:
    df = data[g].with_columns(
        pl.col("polarity_3bin").replace_strict(st.POLARITY_2BIN).alias("polarity_2bin")
    )
    med = df.group_by(["AN", "polarity_2bin"]).agg(
        pl.col("igr_len").log10().median().alias("median_log10_length"),
    )
    wide = med.pivot(index="AN", on="polarity_2bin", values="median_log10_length")
    wide = wide.drop_nulls(["same", "opposite"])  # genomes need both classes
    delta = (wide["opposite"] - wide["same"]).to_numpy()

    group_data[g] = {
        "delta_med_log10": delta,
        "an": df["AN"].n_unique(),
        "igr": df.height,
    }
    print(
        f"{g:16s} genomes={len(delta):>6,}  median delta={float(pl.Series(delta).median()):.3f}  "
        f"delta > 0 in {100 * (delta > 0).mean():.1f}%"
    )

delta_violin_data = [group_data[g]["delta_med_log10"] for g in st.GROUPS]
an_by_group = [group_data[g]["an"] for g in st.GROUPS]
igr_by_group = [group_data[g]["igr"] for g in st.GROUPS]

# %%
# Panel B: intergenic nucleotide occupancy ratio E = (share of intergenic bp) / (share of IGRs), per class
rows_3bin = []
for g in st.GROUPS:
    df = data[g]
    total_bp = df["igr_len"].sum()
    total_n = df.height
    by_class = df.group_by("polarity_3bin").agg(
        pl.len().alias("count"), pl.col("igr_len").sum().alias("total_bp")
    )
    row = {"group": g}
    print(g)
    for r in by_class.sort("polarity_3bin").iter_rows(named=True):
        c = r["polarity_3bin"]
        p_obs = r["total_bp"] / total_bp
        p_exp = r["count"] / total_n
        row[f"E_{c}"] = p_obs / p_exp
        print(
            f"  {c:5s} observed (by length) {p_obs:.4f} | expected (by count) {p_exp:.4f} | E {p_obs / p_exp:.4f}"
        )
    rows_3bin.append(row)

data_3bin = pl.DataFrame(rows_3bin)

# %%
# Composite figure layout
width = 15
violin_height = width / 2
bar_height = violin_height
dpi = 300

fig = plt.figure(figsize=(width, violin_height + bar_height), dpi=dpi)
gs = GridSpec(
    nrows=2,
    ncols=1,
    height_ratios=[violin_height, bar_height],
    hspace=0.20,
    figure=fig,
)

# %%
# ==========
# Panel A: delta violin plot
# ==========
axA = fig.add_subplot(gs[0, 0])

vp = axA.violinplot(
    delta_violin_data,
    positions=st.POSITIONS,
    widths=0.85,
    showmeans=False,
    showmedians=False,
    showextrema=False,
)
for body in vp["bodies"]:
    body.set_facecolor(st.VIOLIN_COLOR)
    body.set_alpha(0.5)

axA.boxplot(
    delta_violin_data,
    positions=st.POSITIONS,
    widths=0.25,
    showfliers=False,
    medianprops=dict(linewidth=2, color="black"),
)
axA.axhline(0, linewidth=1, color="black", alpha=0.5, zorder=1)

axA.set_xticks(st.POSITIONS)
axA.set_xticklabels(
    [
        st.tick_label(g, an, igr)
        for g, an, igr in zip(st.GROUPS, an_by_group, igr_by_group)
    ],
    rotation=0,
    fontsize=11,
)
axA.tick_params(axis="both", labelsize=13)
axA.set_ylabel(
    r"Within-genome $\Delta$ median $\log_{10}$ IGR length" "\n" r"(opposite $-$ same)",
    fontsize=13,
)
axA.set_xlim(st.XLIM)
axA.grid(axis="y", alpha=0.2)

st.organelle_divider(axA)
fig.text(0.125, 0.898, "(a)", fontsize=16, fontweight="bold", va="top")

# %%
# ==========
# Panel B: intergenic nucleotide occupancy ratios for convergent, divergent and same-polarity IGRs
# ==========
axB = fig.add_subplot(gs[1, 0])

bar_width = 0.25
for offset, col, color, label in (
    (-bar_width, "E_conv", st.COLOR_CONV, "Convergent"),
    (0, "E_div", st.COLOR_DIV, "Divergent"),
    (bar_width, "E_same", st.COLOR_SAME, "Same"),
):
    axB.bar(
        [p + offset for p in st.POSITIONS],
        data_3bin[col],
        bar_width,
        label=label,
        color=color,
        zorder=3,
    )

axB.axhline(1, linewidth=1, color="black", alpha=0.5, zorder=1)

axB.set_xticks(st.POSITIONS)
axB.set_xticklabels([st.tick_label(g) for g in data_3bin["group"]], fontsize=10)
axB.tick_params(axis="both", labelsize=13)
axB.set_ylabel("Intergenic nucleotide occupancy ratio (E)", fontsize=13)
axB.set_ylim(
    0,
    max([*data_3bin["E_conv"], *data_3bin["E_div"], *data_3bin["E_same"]]) * 1.10,
)
axB.set_axisbelow(True)
axB.set_xlim(st.XLIM)
axB.grid(axis="y", alpha=0.2)

st.organelle_divider(axB)

legend_elements = [
    mpatches.Patch(color=st.COLOR_SAME, label="Same-polarity"),
    mpatches.Patch(color=st.COLOR_CONV, label="Convergent"),
    mpatches.Patch(color=st.COLOR_DIV, label="Divergent"),
    plt.Line2D([0], [0], color="black", alpha=0.5, linewidth=1, label="E = 1"),
]
axB.legend(handles=legend_elements, fontsize=11.5)
st.organelle_labels(axB, -0.10)
fig.text(0.125, 0.478, "(b)", fontsize=16, fontweight="bold", va="top")

# %%
st.save_figure(fig, "figure1", SCOPE)
