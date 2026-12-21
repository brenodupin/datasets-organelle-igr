# %% [markdown]
# # Seed robustness: one genome per genus vs all genomes, and seeds 1-5
#
# **Inputs**
# - `brms_draws/compiled_polarity/metrics_long.tsv` (`brms_draws/04_compile_polarity_sensitivity`)
#
# **Outputs** (`code/`)
# - `sf_seed_robustness.png`
#
# **Run first:** `brms_draws/04_compile_polarity_sensitivity` (after the seed draws in `brms_draws/`).
#
# Per dataset, top to bottom: main model (seeds 1-5), polarity-only model (seeds 1-5), polarity-only model on
# all genomes. Grey bands: 95% CrI of seed 1 for each model. Missing runs are left blank.

# %%
import math

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import polars as pl

import _style as st

# %%
#### SETTINGS ####
COMPILED = (
    st.BASE / "brms_draws" / "compiled_polarity"
)  # output folder of the 04 notebook
SEEDS = [1, 2, 3, 4, 5]
METRICS = {
    "conv/same": "Convergent / same",
    "div/same": "Divergent / same",
    "div/conv": "Divergent / convergent",
}
C_FULL, C_POL, C_UNF = "black", "#0072B2", "#E69F00"
##################

# %%
# Data check: the 04 outputs this figure needs
f = COMPILED / "metrics_long.tsv"
if not f.exists():
    raise FileNotFoundError(
        f"{f} not found: run brms_draws/04_compile_polarity_sensitivity.ipynb first"
    )
metrics = pl.read_csv(f, separator="\t", infer_schema_length=None).filter(
    pl.col("metric").is_in(list(METRICS))
)
need = {("unfiltered", "polarity"), ("seed_1_main", "polarity")} | {
    (f"seed_{s}", m) for s in SEEDS for m in ("polarity", "full")
}
have = metrics.select("group", "run", "model").unique()
missing = [
    (g, run, model)
    for g in st.GROUPS
    for run, model in sorted(need)
    if have.filter(
        (pl.col("group") == g) & (pl.col("run") == run) & (pl.col("model") == model)
    ).height
    == 0
]
print(f"{f}: {metrics.height:,} rows")
print(f"missing runs ({len(missing)}): {missing if missing else 'none'}")
flagged = metrics.filter(pl.col("flagged_run")).select("group", "run", "model").unique()
if flagged.height:
    print("runs with sampler flags (see 04 notebook, section 2):")
    st.show(flagged)

LOOK = {
    (r["group"], r["run"], r["model"], r["metric"]): (r["est"], r["lo"], r["hi"])
    for r in metrics.iter_rows(named=True)
}


# seed_1_main (main run) and seed_1 (seed-draw run) use the same genomes
for g in st.GROUPS:
    for m in METRICS:
        a, b = (LOOK.get((g, r, "polarity", m)) for r in ("seed_1_main", "seed_1"))
        if a and b and None not in (a[0], b[0]) and abs(10 ** (a[0] - b[0]) - 1) > 0.02:
            print(f"WARNING {g} {m}: seed_1_main and seed_1 differ by more than 2%")

# %%
STEP = 0.072  # vertical distance between rows of a dataset
GAP = 0.05  # extra space between the two models
PAD = 1.12  # x margin (fold) on each side of the data
TICKS = (0.5, 0.7, 1, 1.5, 2, 3, 4, 6, 8, 12)

# (run, model, colour, marker, y offset), top to bottom
ROWS = [(f"seed_{s}", "full", C_FULL, "o", k * STEP) for k, s in enumerate(SEEDS)] + [
    (f"seed_{s}", "polarity", C_POL, "o", (len(SEEDS) + k) * STEP + GAP)
    for k, s in enumerate(SEEDS)
]
ROWS.append(("unfiltered", "polarity", C_UNF, "s", 2 * len(SEEDS) * STEP + GAP))
mid = ROWS[-1][-1] / 2
ROWS = [(*r[:-1], r[-1] - mid) for r in ROWS]


def fold(g, run, model, m):
    """(estimate, lo, hi) on the fold scale, or None."""
    v = LOOK.get((g, run, model, m))
    return None if v is None or None in v else tuple(10**x for x in v)


# Limits from the data, and panel widths proportional to their log range, so
# that the same fold difference has the same length in every panel.
xlims = {}
for m in METRICS:
    vals = [v for g in st.GROUPS for r in ROWS if (v := fold(g, r[0], r[1], m))]
    xlims[m] = (
        min(1, *(v[1] for v in vals)) / PAD,
        max(1, *(v[2] for v in vals)) * PAD,
    )

fig, axes = plt.subplots(
    1,
    len(METRICS),
    figsize=(15, 13),
    dpi=300,
    sharey=True,
    gridspec_kw={"width_ratios": [math.log(hi / lo) for lo, hi in xlims.values()]},
)

for ax, (m, title) in zip(axes, METRICS.items()):
    ax.set_xscale("log")
    ax.set_xlim(*xlims[m])
    for i, g in enumerate(st.GROUPS):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="black", alpha=0.04, lw=0, zorder=0)
        for model in ("full", "polarity"):
            ref = fold(g, "seed_1", model, m)
            if ref is None:
                continue
            ys = [i + r[-1] for r in ROWS if r[1] == model]
            y0, y1 = min(ys) - STEP / 2, max(ys) + STEP / 2
            ax.fill_betweenx(
                [y0, y1], ref[1], ref[2], color="black", alpha=0.13, lw=0, zorder=1
            )
            ax.vlines(ref[0], y0, y1, color="black", lw=0.7, ls=":", zorder=1)
        for run, model, color, marker, dy in ROWS:
            v = fold(g, run, model, m)
            if v is None:
                continue
            est, lo, hi = v
            ax.hlines(i + dy, lo, hi, color=color, lw=1.2, zorder=3)
            ax.plot(
                est,
                i + dy,
                marker=marker,
                ms=4.5,
                mfc="white" if lo <= 1 <= hi else color,
                mec=color,
                mew=1.1,
                ls="none",
                zorder=4,
            )

    ax.axvline(1, color="black", lw=1, alpha=0.5, zorder=1)
    ax.axhline(st.N_MITO - 0.5, color="gray", lw=1.5, ls="--", alpha=0.6, zorder=1)
    ax.set_title(title, fontsize=14)
    ax.xaxis.set_major_locator(
        mticker.FixedLocator([t for t in TICKS if xlims[m][0] <= t <= xlims[m][1]])
    )
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.grid(axis="x", alpha=0.2)
    ax.tick_params(axis="x", labelsize=13)
    ax.tick_params(axis="y", length=0)

axes[0].set_yticks(range(len(st.GROUPS)))
axes[0].set_yticklabels([st.LABELS[g] for g in st.GROUPS], fontsize=13)
axes[0].set_ylim(len(st.GROUPS) - 0.5, -0.5)

handles = [
    plt.Line2D([], [], color=c, marker=mk, ms=5, lw=1.4, label=lab)
    for c, mk, lab in (
        (C_FULL, "o", "Main model, seeds 1\u20135"),
        (C_POL, "o", "Polarity-only model, seeds 1\u20135"),
        (C_UNF, "s", "Polarity-only model, all genomes"),
    )
]
handles.append(
    mpatches.Patch(
        color="black", alpha=0.13, lw=0, label="Seed 1: 95% CrI (dotted: estimate)"
    )
)
handles.append(
    plt.Line2D(
        [], [], color="black", marker="o", ms=5, mfc="white", mew=1.1, ls="none",
        label="95% CrI includes 1",
    )
)  # fmt: skip

fig.tight_layout(rect=(0.035, 0.085, 1, 1), w_pad=1.5)
for y, label in (
    ((st.N_MITO - 1) / 2, "Mitochondria"),
    ((st.N_MITO + len(st.GROUPS) - 1) / 2, "Plastids"),
):
    axes[0].annotate(
        label,
        xy=(0, y),
        xycoords=axes[0].get_yaxis_transform(),
        xytext=(-105, 0),
        textcoords="offset points",
        rotation=90,
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold",
    )
fig.text(
    0.54,
    0.076,
    "Fold change in IGR length (95% CrI)",
    ha="center",
    va="center",
    fontsize=13,
)
fig.legend(
    handles=handles,
    loc="upper center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.52, 0.063),
    fontsize=11.5,
)

# %%
st.save_figure(fig, "sf_seed_robustness", "seed1")
