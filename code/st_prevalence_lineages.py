# %% [markdown]
# # Do the prevalence correlations hold within lineages?
#
# `st_prevalence_correlations.py` correlates opposite-polarity prevalence (count-based) with genome
# size and intergenic fraction across all genomes of a dataset. Such a correlation can arise only
# because lineages differ in both. This check separates the two levels.
#
# - All genomes: the same Spearman ρ, with a 95% CI from resampling whole orders.
# - Within orders: partial Spearman ρ that removes differences among orders (ranks are centered on
#   their order mean). Only orders with at least 2 genomes contribute.
# - Among orders: Spearman ρ of order medians, for orders with at least `MIN_MEDIAN` genomes.
# - Single orders: Spearman ρ in each order with at least `MIN_ORDER` genomes.
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
# - `<g>/<g>.tsv`: NCBI taxids
# - `taxonomy/nodes.dmp`, `taxonomy/merged.dmp`, `taxonomy/names.dmp`, from
#   https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
#
# **Outputs** (`code/`)
# - `st_prevalence_lineages.tsv`: one row per dataset and target
# - `st_prevalence_lineages_orders.tsv`: one row per order, dataset and target

# %%
import numpy as np
import polars as pl
from scipy.stats import rankdata, spearmanr

import _style as st

# %%
#### SETTINGS ####
TAXDUMP = st.BASE / "taxonomy"
TARGETS = {
    "genome_size_bp": "genome size",
    "intergenic_fraction": "intergenic fraction",
}
MIN_MEDIAN = 3
MIN_ORDER = 10
##################


def read_dmp(name, n):
    with open(TAXDUMP / name, encoding="utf-8") as fh:
        for line in fh:
            yield [x.strip() for x in line.split("|")[:n]]


parent, rank = {}, {}
for tid, par, rnk in read_dmp("nodes.dmp", 3):
    parent[tid], rank[tid] = par, rnk
merged = dict(read_dmp("merged.dmp", 2))
names = {r[0]: r[1] for r in read_dmp("names.dmp", 4) if r[3] == "scientific name"}


def order_of(taxid):
    """Taxid of the order, or None."""
    t = merged.get(taxid, taxid)
    if t not in parent:
        raise KeyError(f"taxid {taxid} not in nodes.dmp")
    while parent[t] != t:
        if rank[t] == "order":
            return t
        t = parent[t]
    return None


def resample(groups, rng):
    """Row indices after resampling whole groups."""
    return np.concatenate(
        [groups[i] for i in rng.integers(0, len(groups), len(groups))]
    )


def ci(values):
    return np.nanpercentile(values, [2.5, 97.5])


# %%
rows, order_rows = [], []
for g in st.GROUPS:
    taxid = dict(st.load_genomes(g).select("AN", "ncbi_taxid").iter_rows())
    pg = st.per_genome_prevalence(st.load_input(g, "seed1"))
    found = [order_of(taxid[an]) for an in pg["AN"]]
    # a genome without an order stands alone
    order = np.array([f or f"none:{an}" for f, an in zip(found, pg["AN"])])
    _, idx = np.unique(order, return_inverse=True)
    members = [np.flatnonzero(idx == i) for i in range(idx.max() + 1)]
    x = pg["prev_count"].to_numpy()

    for col, target in TARGETS.items():
        rng = np.random.default_rng(st.SEED)
        y = pg[col].to_numpy()
        rho = spearmanr(x, y)[0]
        boot = []
        for _ in range(st.N_BOOT):
            i = resample(members, rng)
            boot.append(spearmanr(x[i], y[i])[0])

        # within orders: cross-products of the centered ranks, one row per order
        rx, ry = rankdata(x), rankdata(y)
        s = []
        for m in members:
            if m.size > 1:
                a, b = rx[m] - rx[m].mean(), ry[m] - ry[m].mean()
                s.append((a @ b, a @ a, b @ b))
        s = np.array(s)
        total = s.sum(axis=0)
        within = total[0] / np.sqrt(total[1] * total[2])
        w = [s[rng.integers(0, len(s), len(s))].sum(axis=0) for _ in range(st.N_BOOT)]
        w = [t[0] / np.sqrt(t[1] * t[2]) for t in w]

        med = [m for m in members if m.size >= MIN_MEDIAN]
        among = (
            spearmanr([np.median(x[m]) for m in med], [np.median(y[m]) for m in med])[0]
            if len(med) >= 5
            else None
        )

        singles = []
        for m in members:
            if m.size >= MIN_ORDER:
                r, p = spearmanr(x[m], y[m])
                singles.append(r)
                order_rows.append(
                    {
                        "Dataset": st.long_label(g),
                        "Target": target,
                        "Order": names[order[m[0]]],
                        "Genomes": m.size,
                        "Median prevalence": round(float(np.median(x[m])), 3),
                        "Median target (bp or fraction)": round(
                            float(np.median(y[m])), 3
                        ),
                        "Spearman ρ": None if np.isnan(r) else round(float(r), 2),
                        "P": None if np.isnan(p) else f"{p:.2g}",
                    }
                )
        rows.append(
            {
                "Dataset": st.long_label(g),
                "Target": target,
                "Genomes": pg.height,
                "Orders": len({f for f in found if f}),
                "All genomes, ρ (95% CI, orders resampled)": st.fmt_ci(rho, *ci(boot)),
                "Within orders, ρ (95% CI)": st.fmt_ci(within, *ci(w)),
                f"Among order medians, ρ ({MIN_MEDIAN}+ genomes)": st.fmt_num(among),
                "Orders with medians": len(med),
                f"Orders with {MIN_ORDER}+ genomes": len(singles),
                "Of these, ρ > 0": int(sum(r > 0 for r in singles)),
            }
        )
    print(f"{g} done")

# %%
table = pl.DataFrame(rows)
st.save_table(table, "st_prevalence_lineages")
st.show(table)

# %%
order_table = pl.DataFrame(order_rows, infer_schema_length=None).sort(
    ["Dataset", "Target", "Genomes"],
    descending=[False, False, True],
    maintain_order=True,
)
st.save_table(order_table, "st_prevalence_lineages_orders")
st.show(order_table)
