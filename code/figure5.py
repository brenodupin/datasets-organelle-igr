# %% [markdown]
# # Figure 5: divergent/convergent ratio in mitochondria and plastids of the same groups
#
# **Inputs**
# - `code/st_organelle_divconv.tsv`: combined mitochondrial + plastid model (`code/st_organelle_divconv.py`)
#
# **Outputs** (`code/`)
# - `figure5.png`
#
# (a) Divergent/convergent ratio of each organelle. (b) Plastid ratio divided by mitochondrial ratio.

# %%
import re

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import polars as pl

import _style as st

# %%
#### SETTINGS ####
GROUPS = ["Plants", "Protists", "Green algae"]
AVERAGE = "Average (equal weights)"
COLOR_MITO = "#6b6a66"  # dark grey
COLOR_PLASTID = st.VIOLIN_COLOR  # teal green
MITO = "Mitochondria: div/conv (95% CrI)"
PLASTID = "Plastids: div/conv (95% CrI)"
RATIO = "Plastid/mitochondrial ratio of div/conv (95% CrI)"
YLIM = (0.6, 5.2)
TICKS = [0.6, 0.8, 1, 1.5, 2, 3, 4, 5]
##################


def parse(cell):
    """'est (lo, hi)' -> three floats."""
    m = re.fullmatch(r"([\d.]+) \(([\d.]+), ([\d.]+)\)", cell.strip())
    if m is None:
        raise ValueError(f"cannot read estimate {cell!r}")
    est, lo, hi = map(float, m.groups())
    if not lo <= est <= hi:
        raise ValueError(f"estimate outside its interval: {cell!r}")
    return est, lo, hi


def draw(ax, x, cell, color):
    """Estimate and 95% CrI; open marker if the interval includes 1."""
    est, lo, hi = parse(cell)
    ax.errorbar(
        x,
        est,
        yerr=[[est - lo], [hi - est]],
        fmt="o",
        color=color,
        markersize=8,
        markerfacecolor="white" if lo <= 1 <= hi else color,
        markeredgewidth=1.5,
        capsize=4,
        capthick=1.5,
        elinewidth=1.5,
        zorder=3,
    )
    print(f"  {est:.2f} ({lo:.2f}, {hi:.2f})")


# %%
table = pl.read_csv(st.CODE_DIR / "st_organelle_divconv.tsv", separator="\t")
data = {r["Lineage"]: r for r in table.iter_rows(named=True)}
missing = [g for g in GROUPS + [AVERAGE] if g not in data]
if missing:
    raise ValueError(f"st_organelle_divconv.tsv has no row for {missing}")

# %%
fig, axes = plt.subplots(
    1, 2, figsize=(15, 7), dpi=300, sharey=True, gridspec_kw={"wspace": 0.2}
)
labels = GROUPS + ["Average"]

for i, g in enumerate(GROUPS + [AVERAGE], start=1):
    print(f"{g}: mitochondria, plastids, plastid/mitochondrial")
    draw(axes[0], i - 0.15, data[g][MITO], COLOR_MITO)
    draw(axes[0], i + 0.15, data[g][PLASTID], COLOR_PLASTID)
    draw(axes[1], i, data[g][RATIO], "black")

for ax, letter, ylabel in (
    (axes[0], "(a)", "Divergent/convergent ratio of IGR length"),
    (axes[1], "(b)", "Plastid ratio / mitochondrial ratio"),
):
    ax.set_yscale("log")
    ax.set_ylim(*YLIM)
    ax.yaxis.set_major_locator(mticker.FixedLocator(TICKS))
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(mticker.NullLocator())
    ax.tick_params(axis="y", labelsize=13, labelleft=True)
    ax.axhline(1.0, linewidth=1, color="black", alpha=0.5, zorder=1)
    ax.axvline(
        len(GROUPS) + 0.5, color="gray", linestyle="--", alpha=0.3, linewidth=1.5
    )
    ax.set_xlim(0.5, len(labels) + 0.5)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, fontsize=13)
    ax.annotate(
        "(equal weights)",
        xy=(len(labels), 0),
        xycoords=ax.get_xaxis_transform(),
        xytext=(0, -23),
        textcoords="offset points",
        ha="center",
        va="top",
        fontsize=10,
    )
    ax.set_ylabel(ylabel, fontsize=13)
    ax.grid(axis="y", alpha=0.2)
    ax.text(
        -0.08,
        1.03,
        letter,
        transform=ax.transAxes,
        fontsize=16,
        fontweight="bold",
    )

handles = [
    plt.Line2D([], [], color=c, marker="o", ms=8, lw=1.5, label=lab)
    for c, lab in ((COLOR_MITO, "Mitochondria"), (COLOR_PLASTID, "Plastids"))
]
open_marker = plt.Line2D(
    [], [], color="black", marker="o", ms=8, mfc="white", mew=1.5, ls="none"
)
axes[0].legend(
    handles=handles + [open_marker],
    labels=["Mitochondria", "Plastids", "95% CrI includes 1"],
    frameon=False,
    fontsize=11.5,
    loc="upper left",
)

# %%
st.save_figure(fig, "figure5", "seed1")
