# %% [markdown]
# # Refits forest plot (R2.1a, R2.1b, R2.2, R2.7)
#
# Per dataset, the main estimate (seed 1, Figure 2 "both" model) beside each robustness refit
# (`<g>/brms_refits/<run>/`), on the fold scale with 95% CrIs:
# - conv/same and div/same: `brms_type_length_row.tsv`, "both" row
# - div/conv: `brms_contrast_row.tsv`, "both" row
#
# `gene_gene_only` was fitted with the polarity model only, so it is drawn from `brms_polarity_row.tsv`
# (hollow marker). That row has no div/conv, so it is missing from the div/conv panel.
# A run that is not done (or not applicable, e.g. `ir_dedup` for mitochondria) is left blank.

# %%
import math

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUNS = {  # run -> (label, colour)
    "main": ("Main (seed 1)", "black"),
    "drop_longest": ("Longest IGR removed", "#0072B2"),
    "drop_top1pct": ("Top 1% removed", "#56B4E9"),
    "gene_gene_only": ("Gene-gene pairs only*", "#009E73"),
    "floor_1bp": ("Zero-length floored at 1 bp", "#E69F00"),
    "ir_dedup": ("IR counted once (plastids)", "#CC79A7"),
}
POLARITY_ONLY = {"gene_gene_only"}  # runs fitted with the polarity model only
##################

METRICS = ["conv/same", "div/same", "div/conv"]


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
            c = None
        else:
            r = read_first(d / "brms_type_length_row.tsv", predictor_type="both")
            c = read_first(d / "brms_contrast_row.tsv", model="both")
        if r is None:
            continue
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
n_runs = len(RUNS)
offsets = {run: (k - (n_runs - 1) / 2) * 0.12 for k, run in enumerate(RUNS)}

fig, axes = plt.subplots(1, 3, figsize=(15, 8), dpi=300, sharey=True)
for ax, m in zip(axes, METRICS):
    ax.set_xscale("log")
    ax.axvline(1, color=st.COLOR_GREY, lw=0.8, zorder=0)
    ax.axhline(st.N_MITO - 0.5, color=st.COLOR_GREY, lw=0.8, ls="--", zorder=0)
    ax.set_title(m, fontsize=13)
    ax.set_xlabel("Fold (95% CrI)", fontsize=12)
    ax.grid(axis="x", which="both", alpha=0.2)
    if m not in forest.columns:
        continue
    for r in forest.filter(pl.col(m).is_not_null()).iter_rows(named=True):
        y = st.GROUPS.index(r["group"]) + offsets[r["run"]]
        color = RUNS[r["run"]][1]
        ax.hlines(y, r[f"{m}_lo"], r[f"{m}_hi"], color=color, lw=1.4, zorder=2)
        ax.plot(
            r[m],
            y,
            marker="o",
            ms=5,
            color=color,
            mfc="white" if r["run"] in POLARITY_ONLY else color,
            mec=color,
            mew=1.2,
            ls="none",
            zorder=3,
        )
    lo, hi = ax.get_xlim()
    ticks = [t for t in (0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7, 10) if lo <= t <= hi]
    ax.xaxis.set_major_locator(mticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())

axes[0].set_yticks(range(len(st.GROUPS)))
axes[0].set_yticklabels([st.long_label(g) for g in st.GROUPS], fontsize=11)
axes[0].set_ylim(len(st.GROUPS) - 0.5, -0.5)
handles = [
    plt.Line2D([], [], color=c, marker="o", lw=1.4, label=lab)
    for lab, c in RUNS.values()
]
fig.legend(
    handles=handles,
    loc="lower center",
    ncol=math.ceil(n_runs / 2),
    frameon=False,
    bbox_to_anchor=(0.5, -0.06),
    fontsize=11,
)
fig.text(
    0.5,
    -0.09,
    "*Polarity-only model (hollow marker); no divergent/convergent contrast was computed for this run.",
    ha="center",
    fontsize=10,
)
fig.tight_layout()

# %%
st.save_figure(fig, "sf_refits_forest", "seed1")
