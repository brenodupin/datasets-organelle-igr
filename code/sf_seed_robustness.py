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
# Panels: (a) seed 1 vs unfiltered (polarity model), seeds 2-5 as grey rings; (b) seeds 1-5, polarity model and
# full model. Fold scale with 95% CrIs; missing runs are left blank.

# %%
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
METRICS = ["conv/same", "div/same", "div/conv"]
C_SEED1, C_UNF, C_FULL = "#03045E", "#E69F00", "#009E73"
##################

# %%
# Data check: the 04 outputs this figure needs
f = COMPILED / "metrics_long.tsv"
if not f.exists():
    raise FileNotFoundError(
        f"{f} not found: run brms_draws/04_compile_polarity_sensitivity.ipynb first"
    )
metrics = pl.read_csv(f, separator="\t", infer_schema_length=None).filter(
    pl.col("metric").is_in(METRICS)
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


# %%
def draw(ax, y, v, color, marker, filled=True, ms=6, lw=1.6):
    if v is None or v[0] is None:
        return
    ax.hlines(y, 10 ** v[1], 10 ** v[2], color=color, lw=lw, zorder=2)
    ax.plot(
        10 ** v[0],
        y,
        marker=marker,
        ms=ms,
        color=color,
        mfc=color if filled else "white",
        mec=color,
        mew=1.2,
        ls="none",
        zorder=3,
    )


def setup(ax, title):
    ax.set_xscale("log")
    ax.axvline(1, color=st.COLOR_GREY, lw=0.8, zorder=0)
    ax.axhline(st.N_MITO - 0.5, color=st.COLOR_GREY, lw=0.8, ls="--", zorder=0)
    ax.set_title(title, fontsize=12)
    ax.grid(axis="x", which="both", alpha=0.2)


def finish(ax):
    lo, hi = ax.get_xlim()
    ticks = [t for t in (0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7, 10) if lo <= t <= hi]
    ax.xaxis.set_major_locator(mticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())


fig, axes = plt.subplots(2, 3, figsize=(15, 11), dpi=300, sharey=True)
offsets = [(k - (len(SEEDS) - 1) / 2) * 0.05 for k in range(len(SEEDS))]

for j, m in enumerate(METRICS):
    # (a) Stage 1
    ax = axes[0, j]
    setup(ax, m)
    for i, g in enumerate(st.GROUPS):
        for s in SEEDS[1:]:
            v = LOOK.get((g, f"seed_{s}", "polarity", m))
            if v is not None and v[0] is not None:
                ax.plot(
                    10 ** v[0],
                    i - 0.15,
                    "o",
                    ms=4,
                    mfc="white",
                    mec=st.COLOR_GREY,
                    mew=1,
                    zorder=2,
                )
        draw(ax, i - 0.15, LOOK.get((g, "seed_1_main", "polarity", m)), C_SEED1, "o")
        draw(ax, i + 0.15, LOOK.get((g, "unfiltered", "polarity", m)), C_UNF, "s")
    # (b) Stage 2
    ax = axes[1, j]
    setup(ax, m)
    ax.set_xlabel("Fold (95% CrI)", fontsize=12)
    for i, g in enumerate(st.GROUPS):
        for model, base, color, marker in (
            ("polarity", -0.2, C_SEED1, "o"),
            ("full", 0.2, C_FULL, "s"),
        ):
            for k, s in enumerate(SEEDS):
                draw(
                    ax,
                    i + base + offsets[k],
                    LOOK.get((g, f"seed_{s}", model, m)),
                    color,
                    marker,
                    filled=(s == 1),
                    ms=4,
                    lw=1,
                )

for ax in axes.flat:
    finish(ax)
for row in axes:
    row[0].set_yticks(range(len(st.GROUPS)))
    row[0].set_yticklabels([st.long_label(g) for g in st.GROUPS], fontsize=11)
    row[0].set_ylim(len(st.GROUPS) - 0.5, -0.5)

fig.subplots_adjust(
    left=0.17, right=0.98, top=0.91, bottom=0.06, hspace=0.42, wspace=0.08
)
fig.legend(
    handles=[
        plt.Line2D(
            [],
            [],
            color=C_SEED1,
            marker="o",
            lw=1.6,
            label="Seed 1 (one genome per genus)",
        ),
        plt.Line2D(
            [], [], color=C_UNF, marker="s", lw=1.6, label="Unfiltered (all genomes)"
        ),
        plt.Line2D(
            [],
            [],
            color=st.COLOR_GREY,
            marker="o",
            mfc="white",
            ls="none",
            label="Seeds 2-5 (estimate)",
        ),
    ],
    loc="lower center",
    bbox_to_anchor=(0.575, 0.945),
    ncol=3,
    frameon=False,
    fontsize=11,
)
fig.legend(
    handles=[
        plt.Line2D([], [], color=C_SEED1, marker="o", lw=1, label="Polarity model"),
        plt.Line2D([], [], color=C_FULL, marker="s", lw=1, label="Full model"),
        plt.Line2D(
            [], [], color="black", marker="o", ls="none", label="Seed 1 (filled)"
        ),
        plt.Line2D(
            [],
            [],
            color="black",
            marker="o",
            mfc="white",
            ls="none",
            label="Seeds 2-5 (hollow)",
        ),
    ],
    loc="lower center",
    bbox_to_anchor=(0.575, 0.475),
    ncol=4,
    frameon=False,
    fontsize=11,
)
fig.text(0.01, 0.955, "(a)", fontsize=16, fontweight="bold", va="bottom")
fig.text(0.01, 0.485, "(b)", fontsize=16, fontweight="bold", va="bottom")

# %%
st.save_figure(fig, "sf_seed_robustness", "seed1")
