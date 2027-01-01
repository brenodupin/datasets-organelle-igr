# %% [markdown]
# # Divergent/convergent ratio of taxonomic orders in mitochondria and plastids
#
# Each point is one order: above 1, divergent IGRs are longer; below 1, convergent IGRs are longer.
# No values are calculated here.
#
# **Inputs** (`code/`)
# - `st_divconv_lineages_orders.tsv`: main version, orders with at least 3 genera
#   (`code/st_divconv_lineages.py`)
#
# **Outputs** (`code/`)
# - `sf_divconv_lineages.png`
#
# (a) Mitochondria. (b) Plastids. Numbers give the orders with a ratio above 1. An order with a ratio
# of exactly 1 is grey.

# %%
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
RATIO = "Divergent/convergent ratio, main"
PANELS = {
    "(a) Mitochondria": [
        ("fungi_mit", "Fungi"),
        ("metazoans_mit", "Arthropods"),
        ("metazoans_mit", "Vertebrates"),
        ("metazoans_mit", "Other metazoans"),
        ("plants_mit", "Angiosperms"),
        ("plants_mit", "Other plants"),
        ("protists_mit", "Red algae"),
        ("protists_mit", "Brown algae"),
        ("protists_mit", "Other protists"),
        ("green_algae_mit", "Green algae"),
    ],
    "(b) Plastids": [
        ("plants_plt", "Angiosperms"),
        ("plants_plt", "Other plants"),
        ("protists_plt", "Red algae"),
        ("protists_plt", "Brown algae"),
        ("protists_plt", "Other protists"),
        ("green_algae_plt", "Green algae"),
    ],
}
TICKS = [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100]
JITTER = 0.28
##################

# %%
table = pl.read_csv(
    st.CODE_DIR / "st_divconv_lineages_orders.tsv", separator="\t", null_values="-"
).drop_nulls(RATIO)
shown = {(st.long_label(g), lin) for cols in PANELS.values() for g, lin in cols}
extra = set(table.select("Dataset", "Lineage").iter_rows()) - shown
if extra:
    raise ValueError(f"lineages not in PANELS: {sorted(extra)}")
if (table[RATIO] <= 0).any():
    raise ValueError("ratios rounded to 0 cannot be drawn on a log axis")

# %%
fig, axes = plt.subplots(
    1,
    2,
    figsize=(20, 7.5),
    dpi=300,
    sharey=True,
    gridspec_kw={"wspace": 0.04, "width_ratios": [len(c) for c in PANELS.values()]},
)
rng = np.random.default_rng(st.SEED)
low, high = table[RATIO].min(), table[RATIO].max()

for ax, (title, columns) in zip(axes, PANELS.items()):
    print(title)
    ax.axhline(1.0, linewidth=1, color="black", alpha=0.6, zorder=1)
    labels = []
    for i, (g, lineage) in enumerate(columns, start=1):
        y = table.filter(
            (pl.col("Dataset") == st.long_label(g)) & (pl.col("Lineage") == lineage)
        )[RATIO].to_numpy()
        above = int((y > 1).sum())
        # spread the points evenly, in random order, so that they do not overlap by chance
        x = i + (rng.permutation(len(y)) - (len(y) - 1) / 2) * min(
            0.12, 2 * JITTER / max(len(y) - 1, 1)
        )
        ax.scatter(
            x,
            y,
            s=30,
            c=np.select([y > 1, y < 1], [st.COLOR_DIV, st.COLOR_CONV], st.COLOR_GREY),
            edgecolors="white",
            linewidths=0.4,
            zorder=3,
        )
        if len(y):
            ax.plot(
                [i - 0.36, i + 0.36],
                [10 ** np.median(np.log10(y))] * 2,
                color=st.COLOR_SAME,
                lw=2.5,
                zorder=4,
            )
        labels.append(f"{lineage.replace(' ', chr(10))}")
        ax.text(
            i,
            1.01,
            f"{above}/{len(y)}",
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=12,
        )
        if i > 1 and columns[i - 2][0] != g:
            ax.axvline(i - 0.5, color="gray", ls="--", alpha=0.3, lw=1.5)
        print(f"  {lineage}: {above} of {len(y)} orders above 1")
    ax.set_xlim(0.5, len(columns) + 0.5)
    ax.set_xticks(range(1, len(columns) + 1))
    ax.set_xticklabels(labels, fontsize=11)
    ax.set_title(title, loc="left", fontsize=16, fontweight="bold", pad=26)
    ax.grid(axis="y", alpha=0.2)

ax = axes[0]
ax.set_yscale("log")
ax.set_ylim(low / 1.4, high * 1.4)
ax.yaxis.set_major_locator(
    mticker.FixedLocator([t for t in TICKS if low / 1.4 <= t <= high * 1.4])
)
ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.yaxis.set_minor_locator(mticker.NullLocator())
ax.tick_params(axis="y", labelsize=13)
ax.set_ylabel("Divergent/convergent ratio of IGR length", fontsize=13)
fig.legend(
    handles=[
        plt.Line2D([], [], color=c, marker="o", ms=8, ls="none", label=lab)
        for c, lab in (
            (st.COLOR_DIV, "Order with longer divergent IGRs"),
            (st.COLOR_CONV, "Order with longer convergent IGRs"),
        )
    ]
    + [plt.Line2D([], [], color=st.COLOR_SAME, lw=2.5, label="Median of the orders")],
    frameon=False,
    fontsize=12.5,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.0),
    ncol=3,
)

# %%
st.save_figure(fig, "sf_divconv_lineages", "seed1")
