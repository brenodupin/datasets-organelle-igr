# %% [markdown]
# # Leave-one-clade-out check (R2.1d)
#
# Descriptive, no model refit: the within-genome comparison behind Figure 1A, recomputed
# without the largest clades (vertebrates, arthropods, angiosperms) and within each of them.
#
# **Inputs** (`<g>` = `metazoans_mit`, `plants_mit`, `plants_plt`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
# - `<g>/<g>.tsv`: AN to NCBI taxid
# - `<g>/tree.nwk`: NCBI topology; clade members are the tips under the clade's taxid
#
# **Outputs** (`code/`)
# - `st_clade_exclusion.tsv`

# %%
import re

import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
# dataset: {clade name: NCBI taxid of its node in tree.nwk}
CLADES = {
    "metazoans_mit": {"Vertebrates": "7742", "Arthropods": "6656"},
    "plants_mit": {"Angiosperms": "3398"},
    "plants_plt": {"Angiosperms": "3398"},
}
RUNS = ["All IGRs", "Longest IGR per genome removed"]
CONTRASTS = {
    "Opposite/same": ("opposite", "same"),
    "Convergent/same": ("conv", "same"),
    "Divergent/same": ("div", "same"),
    "Divergent/convergent": ("div", "conv"),
}
##################


def clade_tips(g, taxid):
    """Taxids of the tips under one labelled node of <g>/tree.nwk."""
    nwk = (st.BASE / g / "tree.nwk").read_text()
    hits = list(re.finditer(rf"\){taxid}(?=[:;,)])", nwk))
    if len(hits) != 1:
        raise ValueError(f"{g}: node {taxid} found {len(hits)} times in tree.nwk")
    end = hits[0].start()
    depth = 0
    for start in range(end, -1, -1):
        if nwk[start] == ")":
            depth += 1
        elif nwk[start] == "(":
            depth -= 1
            if depth == 0:
                break
    return set(re.findall(r"[(,](\d+)", nwk[start : end + 1]))


def drop_longest(df):
    """Same rule and tie-break as the drop_longest refit (scripts/02a_refits)."""
    return (
        df.sort(["AN", "igr_len", "ID"], descending=[False, True, False])
        .with_columns(pl.int_range(pl.len()).over("AN").alias("_rank"))
        .filter(pl.col("_rank") > 0)
        .drop("_rank")
    )


def genome_medians(df):
    """One row per genome: median log10 IGR length of each class (null if absent)."""
    d = st.with_opposite(df).with_columns(pl.col("igr_len").log10().alias("l10"))
    return d.group_by("AN").agg(
        pl.col("l10").filter(pl.col("polarity_3bin") == c).median().alias(c)
        for c in ["same", "conv", "div", "opposite"]
    )


def boot_median_ci(x, rng):
    """Percentile 95% CI of the median, genomes resampled with replacement."""
    meds = [
        np.median(rng.choice(x, size=x.size, replace=True)) for _ in range(st.N_BOOT)
    ]
    return np.percentile(meds, [2.5, 97.5])


def stats(df, rng):
    out = {"Genomes": df["AN"].n_unique(), "IGRs": df.height}
    for c in st.CLASSES:
        x = df.filter(pl.col("polarity_3bin") == c)["igr_len"]
        out[f"{st.CLASS_NAMES[c]}, bp: median"] = st.fmt_num(x.median(), 1)
    med = genome_medians(df)
    for name, (a, b) in CONTRASTS.items():
        x = med.select((pl.col(a) - pl.col(b)).alias("d"))["d"].drop_nulls().to_numpy()
        lo, hi = boot_median_ci(x, rng)
        out[f"{name}: genomes compared"] = x.size
        out[f"{name}: median within-genome fold (95% CI)"] = st.fmt_ci(
            10 ** np.median(x), 10**lo, 10**hi
        )
        out[f"{name}: genomes with fold > 1 (%)"] = round(
            100 * float((x > 0).mean()), 1
        )
    return out


# %%
rows = []
for g, clades in CLADES.items():
    df = st.load_input(g, "seed1")
    genomes = st.load_genomes(g)
    taxid = dict(zip(genomes["AN"], genomes["ncbi_taxid"]))
    ans = df["AN"].unique().to_list()
    missing = [an for an in ans if an not in taxid]
    if missing:
        raise ValueError(f"{g}: {len(missing)} genomes not in {g}.tsv: {missing[:5]}")

    subsets = {"All genomes": ans}
    for clade, node in clades.items():
        tips = clade_tips(g, node)
        inside = [an for an in ans if taxid[an] in tips]
        outside = [an for an in ans if taxid[an] not in tips]
        print(f"{g}: {clade} = {len(inside):,} of {len(ans):,} genomes")
        subsets[f"Without {clade.lower()}"] = outside
        subsets[f"{clade} only"] = inside

    for run in RUNS:
        data = df if run == "All IGRs" else drop_longest(df)
        for subset, keep in subsets.items():
            sub = data.filter(pl.col("AN").is_in(keep))
            rng = np.random.default_rng(st.SEED)
            rows.append(
                {"Dataset": st.long_label(g), "Run": run, "Genome set": subset}
                | stats(sub, rng)
            )

# %%
table = pl.DataFrame(rows)
st.save_table(table, "st_clade_exclusion")
st.show(table)
