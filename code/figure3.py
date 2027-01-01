# %% [markdown]
# # Figure 3: polarity ratios in the main analysis and the refits
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/`: main run (`scripts/02_prepare_brms`, `scripts/03_run_brms.sh`)
# - `<g>/brms_refits/<run>/`: refits (`scripts/02a_refits`, `scripts/03a_refits.sh`)
# - from each run folder: `brms_type_length_row.tsv` and `brms_contrast_row.tsv` (`both` rows),
#   `brms_polarity_row.tsv` and `brms_polarity_contrast_row.tsv` (`gene_gene_only`)
# - `<g>/brms_polarity/`: the same two files for the polarity-only model on the main data (reference tick)
# - `brms_polarity_contrast_row.tsv` comes from `code/st_polarity_contrasts.R`
#
# **Outputs** (`code/`)
# - `figure3.png`

# %%
import math

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUNS = {  # run -> (label, colour, marker)
    "main": ("Main analysis", "black", "o"),
    "drop_longest": ("Longest IGR per genome removed", "#0072B2", "o"),
    "drop_top1pct": ("Longest 1% of IGRs removed", "#0072B2", "^"),
    "gene_gene_only": (
        "Gene\u2013gene pairs only (polarity-only model)",
        "#009E73",
        "s",
    ),
    "floor_1bp": ("Abutting genes included (set to 1 bp)", "#E69F00", "o"),
    "ir_dedup": ("Inverted repeat counted once (plastids)", "#CC79A7", "o"),
}
POLARITY_ONLY = {"gene_gene_only"}  # runs fitted with the polarity model only
##################

METRICS = {
    "conv/same": "Convergent / same",
    "div/same": "Divergent / same",
    "div/conv": "Divergent / convergent",
}


def run_folder(g, run):
    return st.BASE / g / ("brms_type_length" if run == "main" else f"brms_refits/{run}")


# %%
def read_first(path, **filters):
    if not path.exists():
        return None
    df = pl.read_csv(
        path, separator="\t", infer_schema_length=None, null_values=["NA", "NaN"]
    )
    for col, prefix in filters.items():
        df = df.filter(pl.col(col).cast(pl.Utf8).str.starts_with(prefix))
    return df.row(0, named=True) if df.height else None


records = []
for g in st.GROUPS:
    for run in RUNS:
        d = run_folder(g, run)
        if run in POLARITY_ONLY:
            r = read_first(d / "brms_polarity_row.tsv")
            c = read_first(d / "brms_polarity_contrast_row.tsv")
        else:
            r = read_first(d / "brms_type_length_row.tsv", predictor_type="both")
            c = read_first(d / "brms_contrast_row.tsv", model="both")
        if r is None:
            continue
        if c is None:
            print(f"WARNING {g} {run}: no divergent/convergent contrast found")
        elif c["N_regions"] != r["N_regions"]:
            raise ValueError(
                f"{g} {run}: contrast row has {c['N_regions']:,} IGRs, "
                f"results row has {r['N_regions']:,}"
            )
        rec = dict(group=g, run=run, N_regions=r["N_regions"])
        for m, key in (("conv/same", "convergent"), ("div/same", "divergent")):
            rec |= {
                f"{m}": r[f"fold_{key}_over_same"],
                f"{m}_lo": r[f"fold_{key}_lo"],
                f"{m}_hi": r[f"fold_{key}_hi"],
            }
        if c is not None:
            rec |= {
                "div/conv": c["ratio_div_over_conv"],
                "div/conv_lo": c["ratio_lo"],
                "div/conv_hi": c["ratio_hi"],
            }
        records.append(rec)

forest = pl.DataFrame(records, infer_schema_length=None)
status = forest.pivot(
    index="group", on="run", values="N_regions", aggregate_function="first"
).select(["group"] + [r for r in RUNS if r in forest["run"].unique()])
print("IGRs fitted per run (blank = not found):")
st.show(status)

# %%
# Main data, polarity-only model: the like-for-like reference for gene_gene_only
main_pol = {}
for g in st.GROUPS:
    r = read_first(st.BASE / g / "brms_polarity" / "brms_polarity_row.tsv")
    if r is None:
        print(f"{g}: brms_polarity/brms_polarity_row.tsv not found, no reference tick")
        continue
    n_main = forest.filter((pl.col("group") == g) & (pl.col("run") == "main"))[
        "N_regions"
    ].to_list()
    if n_main != [r["N_regions"]]:
        raise ValueError(
            f"{g}: polarity-only fit has {r['N_regions']} IGRs, main run has {n_main}"
        )
    main_pol[g] = {
        "conv/same": r["fold_convergent_over_same"],
        "div/same": r["fold_divergent_over_same"],
    }
    c = read_first(st.BASE / g / "brms_polarity" / "brms_polarity_contrast_row.tsv")
    if c is not None:
        main_pol[g]["div/conv"] = c["ratio_div_over_conv"]

# %%
STEP = 0.14  # vertical distance between runs of a dataset
PAD = 1.12  # x margin (fold) on each side of the data
TICKS = (0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 6, 8, 12)

# Limits from the data, and panel widths proportional to their log range, so
# that the same fold difference has the same length in every panel.
xlims = {}
for m in METRICS:
    refs = [v[m] for v in main_pol.values() if m in v]
    xlims[m] = (
        min(forest[f"{m}_lo"].min(), 1, *refs) / PAD,
        max(forest[f"{m}_hi"].max(), 1, *refs) * PAD,
    )

fig, axes = plt.subplots(
    1,
    len(METRICS),
    figsize=(15, 11),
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
        d = {r["run"]: r for r in forest.filter(pl.col("group") == g).to_dicts()}
        runs = [run for run in RUNS if run in d]

        if "main" in d and d["main"][m] is not None:
            r = d["main"]
            ax.fill_betweenx(
                [i - 0.46, i + 0.46],
                r[f"{m}_lo"],
                r[f"{m}_hi"],
                color="black",
                alpha=0.13,
                lw=0,
                zorder=1,
            )
            ax.vlines(r[m], i - 0.46, i + 0.46, color="black", lw=0.7, ls=":", zorder=1)

        for k, run in enumerate(runs):
            r = d[run]
            if r[m] is None:
                continue
            y = i + (k - (len(runs) - 1) / 2) * STEP
            _, color, marker = RUNS[run]
            lo, hi = r[f"{m}_lo"], r[f"{m}_hi"]
            if run in POLARITY_ONLY and m in main_pol.get(g, {}):
                ax.plot(
                    main_pol[g][m], y, marker="|", ms=11, mew=2, color="0.45", zorder=2
                )
            ax.hlines(y, lo, hi, color=color, lw=1.6, zorder=3)
            ax.plot(
                r[m],
                y,
                marker=marker,
                ms=6,
                mfc="white" if lo <= 1 <= hi else color,
                mec=color,
                mew=1.3,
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
    plt.Line2D([], [], color=c, marker=mk, ms=6, lw=1.6, label=lab)
    for lab, c, mk in RUNS.values()
]
handles += [
    plt.Line2D(
        [], [], color="0.45", marker="|", ms=11, mew=2, ls="none",
        label="Main analysis, polarity-only model",
    ),
    mpatches.Patch(color="black", alpha=0.13, lw=0, label="Main analysis: 95% CrI (dotted: estimate)"),
    plt.Line2D(
        [], [], color="black", marker="o", ms=6, mfc="white", mew=1.3, ls="none",
        label="95% CrI includes 1",
    ),
]  # fmt: skip

fig.tight_layout(rect=(0.035, 0.12, 1, 1), w_pad=1.5)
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
    0.108,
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
    bbox_to_anchor=(0.52, 0.093),
    fontsize=11.5,
)

# %%
st.save_figure(fig, "figure3", "seed1")
