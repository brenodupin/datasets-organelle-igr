# %% [markdown]
# # Figure 2: polarity fold changes vs same-polarity IGRs
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
# - `<g>/brms_type_length/brms_type_length_row.tsv`, `both` row: model results (`scripts/03_run_brms.sh`)
#
# **Outputs** (`code/`)
# - `figure2.png`
#
# **Scope:** `SCOPE=unfiltered python code/figure2.py` reads `brms_input.tsv` and the polarity-only
# `brms_polarity_row.tsv` from `<g>/brms_polarity_sensitivity_unfiltered/` and writes `figure2_unfiltered.png`.

# %%
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import polars as pl

import _style as st

# %%
#### SETTINGS ####
# SCOPE env variable (default seed1): "seed1": one genome per genus (main figure) | "unfiltered": all genomes (SI)
SCOPE = st.get_scope("seed1")
##################

# seed1: the full ("both") model, polarity + flank length + flanking-gene type (Table S2, "both" row).
# unfiltered: only the polarity-only model was fitted on all genomes (polarity sensitivity run).
RESULTS = {
    "seed1": ("brms_type_length_row.tsv", "both"),
    "unfiltered": ("brms_polarity_row.tsv", None),
}
results_file, predictor_type = RESULTS[SCOPE]

print(f"Scope: {SCOPE} ({st.SCOPES[SCOPE]}/{results_file})")
print(f"Folder where groups (data) folder should be: {st.BASE}")

# %%
small_marker = {
    "metazoans_mit",
    "plants_plt",
    "protists_plt",
}  # narrow CIs: smaller markers

# %%
rows = []
legend_data = {}

for g in st.GROUPS:
    igr = st.load_input(g, SCOPE)
    res = pl.read_csv(st.run_dir(g, SCOPE) / results_file, separator="\t")
    if predictor_type is not None:
        res = res.filter(pl.col("predictor_type") == predictor_type)
    r = res.row(0, named=True)

    if r["N_regions"] != igr.height:
        raise ValueError(
            f"{g}: results row has {r['N_regions']:,} IGRs, brms_input.tsv has {igr.height:,}"
        )
    legend_data[g] = {"an": igr["AN"].n_unique(), "igr": igr.height}

    for polarity, key in (("convergent", "convergent"), ("divergent", "divergent")):
        rows.append(
            {
                "group": g,
                "polarity": polarity,
                "fold": r[f"fold_{key}_over_same"],
                "ci_low": r[f"fold_{key}_lo"],
                "ci_high": r[f"fold_{key}_hi"],
            }
        )

    print(f"{g}")
    for p in rows[-2:]:
        print(
            f"  {p['polarity'][:4].title()} fold={p['fold']:.3f} ({p['ci_low']:.3f}, {p['ci_high']:.3f})"
        )

data = pl.DataFrame(rows)
an_by_group = [legend_data[g]["an"] for g in st.GROUPS]
igr_by_group = [legend_data[g]["igr"] for g in st.GROUPS]

# %%
# ==========
# Panel: fold-change plot
# ==========
fig = plt.figure(figsize=(15, 7.5), dpi=300)
ax = fig.subplots()

x_pos = dict(zip(st.GROUPS, st.POSITIONS))

ax.axhline(1.0, linewidth=1, color="black", alpha=0.5, zorder=1)

for row in data.iter_rows(named=True):
    xi = x_pos[row["group"]]
    is_conv = row["polarity"] == "convergent"
    x = xi - 0.15 if is_conv else xi + 0.15
    col = st.COLOR_CONV if is_conv else st.COLOR_DIV
    ax.errorbar(
        x,
        row["fold"],
        yerr=[[row["fold"] - row["ci_low"]], [row["ci_high"] - row["fold"]]],
        fmt="o",
        color=col,
        markersize=7 if row["group"] not in small_marker else 3,
        capsize=4,
        capthick=1.5,
        elinewidth=1.5,
        zorder=3,
    )

st.organelle_divider(ax)
ax.set_xticks(st.POSITIONS)
ax.set_xticklabels(
    [
        st.tick_label(g, an, igr)
        for g, an, igr in zip(st.GROUPS, an_by_group, igr_by_group)
    ],
    rotation=0,
    fontsize=13,
)
ax.set_xlim(st.XLIM)
ylabel = "Adjusted fold change in IGR length\n(relative to same-polarity IGRs)"
if SCOPE == "unfiltered":
    ylabel = "Fold change in IGR length, polarity-only model\n(relative to same-polarity IGRs)"
ax.set_ylabel(ylabel, fontsize=13)
ax.grid(axis="y", alpha=0.2)
ax.legend(
    handles=[
        mpatches.Patch(color=st.COLOR_CONV, label="Convergent"),
        mpatches.Patch(color=st.COLOR_DIV, label="Divergent"),
    ],
    frameon=False,
    fontsize=11.5,
    loc="upper right",
)
st.organelle_labels(ax, -0.17)

# %%
st.save_figure(fig, "figure2", SCOPE)
