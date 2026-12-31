# %% [markdown]
# # Do the polarity effects depend on the taxonomy-derived tree? (R2.6)
#
# The mixed models use a covariance matrix built from the NCBI topology. This check uses no tree:
# IGRs are compared only within their own genome (genome fixed effects), with the same covariates as
# the main model (longest flanking gene, flanking-gene type). Anything shared by a genome, and so by
# its genus, family or order, cancels out.
#
# Related genomes can still share gene order, so the 95% CI is computed three times, resampling
# whole genomes (= genera, as seed 1 has one genome per genus), whole families, or whole orders.
#
# The family-balanced fold averages the genomes of each family first and then the families, so
# species-rich families do not dominate.
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
# - `code/st_refits.tsv`: main mixed-model estimates (`code/st_refits.py`)
# - `taxonomy/nodes.dmp`, `taxonomy/merged.dmp`: ranks, from
#   https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
#
# **Outputs** (`code/`)
# - `st_taxon_robustness.tsv`

# %%
import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
TAXDUMP = st.BASE / "taxonomy"
RANKS = ["family", "order"]
CONTRASTS = {
    "Convergent/same": np.array([1.0, 0.0]),
    "Divergent/same": np.array([0.0, 1.0]),
    "Divergent/convergent": np.array([-1.0, 1.0]),
}
MODEL_COLUMNS = {
    "Convergent/same": "Convergent/same fold (95% CrI)",
    "Divergent/same": "Divergent/same fold (95% CrI)",
    "Divergent/convergent": "Divergent/convergent ratio (95% CrI)",
}
##################


def read_dmp(name, n):
    with open(TAXDUMP / name, encoding="utf-8") as fh:
        for line in fh:
            yield [x.strip() for x in line.split("|")[:n]]


parent, rank = {}, {}
for tid, par, rnk in read_dmp("nodes.dmp", 3):
    parent[tid], rank[tid] = par, rnk
merged = dict(read_dmp("merged.dmp", 2))


def ancestor(taxid, wanted):
    """Taxid of the ancestor with rank `wanted`, or None."""
    t = merged.get(taxid, taxid)
    if t not in parent:
        raise KeyError(f"taxid {taxid} not in nodes.dmp")
    while True:
        if rank[t] == wanted:
            return t
        if parent[t] == t:
            return None
        t = parent[t]


def load(g):
    d = pl.read_csv(
        st.run_dir(g, "seed1") / "brms_input.tsv",
        separator="\t",
        columns=[
            "AN",
            "polarity_3bin",
            "log10_igr_len",
            "log10_max_flanking_gene_len",
            "flanking_types",
            "ncbi_taxid",
        ],
        schema_overrides={"AN": pl.Utf8, "ncbi_taxid": pl.Utf8},
    )
    types = sorted(set(d["flanking_types"]) - {"gene-gene"})
    x = [
        (pl.col("polarity_3bin") == "conv").cast(pl.Float64).alias("x0"),
        (pl.col("polarity_3bin") == "div").cast(pl.Float64).alias("x1"),
        pl.col("log10_max_flanking_gene_len").alias("x2"),
    ] + [
        (pl.col("flanking_types") == t).cast(pl.Float64).alias(f"x{i}")
        for i, t in enumerate(types, start=3)
    ]
    return d.with_columns(pl.col("log10_igr_len").alias("y"), *x), [
        f"x{i}" for i in range(3 + len(types))
    ]


def solve(xtx, xty):
    """Polarity coefficients; lstsq copes with a covariate absent from a resample."""
    return np.linalg.lstsq(xtx, xty, rcond=None)[0]


def cluster_ci(xtx, xty, cluster, rng):
    """Bootstrap of the two polarity coefficients, resampling whole clusters."""
    _, idx = np.unique(cluster, return_inverse=True)
    n = idx.max() + 1
    k = xtx.shape[1]
    cx, cy = np.zeros((n, k, k)), np.zeros((n, k))
    np.add.at(cx, idx, xtx)
    np.add.at(cy, idx, xty)
    out = np.empty((st.N_BOOT, 2))
    for b in range(st.N_BOOT):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        out[b] = solve(np.tensordot(w, cx, 1), w @ cy)[:2]
    return out


def ci(draws, c):
    lo, hi = np.percentile(draws @ c, [2.5, 97.5])
    return f"{10**lo:.2f}, {10**hi:.2f}"


# %%
model = pl.read_csv(st.CODE_DIR / "st_refits.tsv", separator="\t").filter(
    pl.col("Run") == "Main analysis"
)
rows = []
for g in st.GROUPS:
    d, xs = load(g)
    rng = np.random.default_rng(st.SEED)

    # one row per genome: cross-products of the genome-centered variables
    centered = d.select(
        "AN", *[(pl.col(v) - pl.col(v).mean().over("AN")).alias(v) for v in ["y"] + xs]
    )
    pairs = [(a, b) for i, a in enumerate(xs) for b in xs[i:]]
    s = centered.group_by("AN", maintain_order=True).agg(
        *[(pl.col(a) * pl.col(b)).sum().alias(f"{a}*{b}") for a, b in pairs],
        *[(pl.col(a) * pl.col("y")).sum().alias(f"{a}*y") for a in xs],
    )
    k = len(xs)
    xtx = np.zeros((s.height, k, k))
    for a, b in pairs:
        i, j = xs.index(a), xs.index(b)
        xtx[:, i, j] = xtx[:, j, i] = s[f"{a}*{b}"].to_numpy()
    xty = np.stack([s[f"{a}*y"].to_numpy() for a in xs], axis=1)
    beta = solve(xtx.sum(axis=0), xty.sum(axis=0))

    # clusters; a taxon with no such rank stands alone
    ans = s["AN"].to_list()
    taxid = dict(d.select("AN", "ncbi_taxid").unique().iter_rows())
    clusters = {"genome": np.array(ans)}
    n_clusters, unranked = {}, {}
    for r in RANKS:
        found = [ancestor(taxid[an], r) for an in ans]
        clusters[r] = np.array([f or f"none:{an}" for f, an in zip(found, ans)])
        n_clusters[r] = len({f for f in found if f})
        unranked[r] = sum(f is None for f in found)
    draws = {r: cluster_ci(xtx, xty, c, rng) for r, c in clusters.items()}

    # family-balanced: covariate-adjusted class means per genome -> family -> all families
    adjusted = d.with_columns(
        (
            pl.col("y")
            - pl.sum_horizontal(
                pl.col(x) * b for x, b in zip(xs[2:], beta[2:].tolist())
            )
        ).alias("adj")
    )
    means = (
        adjusted.group_by("AN")
        .agg(
            pl.col("adj").filter(pl.col("polarity_3bin") == c).mean().alias(c)
            for c in st.CLASSES
        )
        .join(pl.DataFrame({"AN": ans, "family": clusters["family"].tolist()}), on="AN")
        .select(
            "family",
            (pl.col("conv") - pl.col("same")).alias("Convergent/same"),
            (pl.col("div") - pl.col("same")).alias("Divergent/same"),
            (pl.col("div") - pl.col("conv")).alias("Divergent/convergent"),
        )
        .group_by("family", maintain_order=True)
        .mean()
        .sort("family")
    )

    main = model.filter(pl.col("Dataset") == st.long_label(g)).row(0, named=True)
    for name, c in CONTRASTS.items():
        f = means[name].drop_nulls().to_numpy()
        boot = [rng.choice(f, f.size).mean() for _ in range(st.N_BOOT)]
        rows.append(
            {
                "Dataset": st.long_label(g),
                "Contrast": name,
                "Main mixed model (95% CrI)": main[MODEL_COLUMNS[name]],
                "Within-genome fold, no tree": round(float(10 ** (beta[:2] @ c)), 2),
                "95% CI, genomes resampled": ci(draws["genome"], c),
                "95% CI, families resampled": ci(draws["family"], c),
                "95% CI, orders resampled": ci(draws["order"], c),
                "Family-balanced fold (95% CI)": st.fmt_ci(
                    10 ** f.mean(), *(10 ** np.percentile(boot, [2.5, 97.5]))
                ),
                "Families with fold > 1 (%)": round(100 * float((f > 0).mean()), 1),
                "Genomes": len(ans),
                "Families": n_clusters["family"],
                "Orders": n_clusters["order"],
                "Genomes without a family": unranked["family"],
                "Genomes without an order": unranked["order"],
            }
        )
    print(
        f"{g}: {len(ans):,} genomes, {n_clusters['family']:,} families, {n_clusters['order']:,} orders"
    )

# %%
table = pl.DataFrame(rows)
st.save_table(table, "st_taxon_robustness")
st.show(table)
