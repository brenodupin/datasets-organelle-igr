# %% [markdown]
# # Divergent/convergent ratio of every taxonomic order, in both organelles
#
# Are divergent IGRs longer than convergent ones in most lineages of an organelle, or only on average?
# The same calculation is run for every order of the eight datasets, as in `st_jakobids.py`: for each
# genome, median(divergent) / median(convergent) IGR length (IGRs of at least 1 bp), averaged on the
# log10 scale within genera, then across genera. All genomes are used, not only the seed 1
# representatives. Orders need at least `MIN_GENERA` genera with both classes.
#
# Versions:
# - main: ORFs removed by `tigre clean` ignored, as in the other analyses
# - ORFs as genes: IGRs are split at those ORFs (see `st_orfs.py`)
# - longest IGR removed: without the longest IGR of each genome
# - 3+ IGRs per class: only genomes with at least 3 convergent and 3 divergent IGRs
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/<g>.tsv`, `<g>/<g>_summary_igr.tsv`: genomes and extracted IGRs (`scripts/01_prepare_igr.sh`)
# - `<g>/**/<AN>.gff3`: original annotations, for the ORFs
# - `taxonomy/nodes.dmp`, `taxonomy/merged.dmp`, `taxonomy/names.dmp`, from
#   https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
#
# **Outputs** (`code/`)
# - `st_divconv_lineages_orders.tsv`: one row per dataset and order
# - `st_divconv_lineages.tsv`: number of orders with a ratio above 1, by lineage and version

# %%
import polars as pl

import _style as st
from _orfs import load_orfs, orfs_in, split_igr

# %%
#### SETTINGS ####
TAXDUMP = st.BASE / "taxonomy"
MIN_GENERA = 3
MIN_IGRS = 3  # per class, for the last version
# dataset: [(NCBI taxid, scientific name, label)]; orders outside them get the last label
LINEAGES = {
    "fungi_mit": ([], "Fungi"),
    "metazoans_mit": (
        [("6656", "Arthropoda", "Arthropods"), ("7742", "Vertebrata", "Vertebrates")],
        "Other metazoans",
    ),
    "plants_mit": ([("3398", "Magnoliopsida", "Angiosperms")], "Other plants"),
    "protists_mit": (
        [("2763", "Rhodophyta", "Red algae"), ("2870", "Phaeophyceae", "Brown algae")],
        "Other protists",
    ),
    "green_algae_mit": ([], "Green algae"),
}
LINEAGES["plants_plt"] = LINEAGES["plants_mit"]
LINEAGES["protists_plt"] = LINEAGES["protists_mit"]
LINEAGES["green_algae_plt"] = LINEAGES["green_algae_mit"]
VERSIONS = [
    "main",
    "ORFs as genes",
    "longest IGR removed",
    f"{MIN_IGRS}+ IGRs per class",
]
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
for clades, _ in LINEAGES.values():
    for tid, name, _ in clades:
        if names.get(tid) != name:
            raise ValueError(f"taxid {tid} is {names.get(tid)!r}, expected {name!r}")


def classify(taxid, g):
    """(order name or None, lineage label) of a taxid."""
    t = merged.get(taxid, taxid)
    clades, label = LINEAGES[g]
    wanted = {tid: lab for tid, _, lab in clades}
    order = None
    while parent[t] != t:
        if order is None and rank[t] == "order":
            order = names[t]
        label = wanted.get(t, label)
        t = parent[t]
    return order, label


def genome_ratios(igrs, min_igrs=1):
    """log10 divergent/convergent ratio of each genome with both classes (AN, pol, len)."""
    return (
        igrs.filter(pl.col("pol").is_in(["+-", "-+"]) & (pl.col("len") > 0))
        .with_columns(pl.col("len").log10().alias("y"))
        .group_by("AN")
        .agg(
            pl.col("y").filter(pl.col("pol") == "-+").median().alias("div"),
            pl.col("y").filter(pl.col("pol") == "+-").median().alias("conv"),
            (pl.col("pol") == "-+").sum().alias("n_div"),
            (pl.col("pol") == "+-").sum().alias("n_conv"),
        )
        .filter(pl.min_horizontal("n_div", "n_conv") >= min_igrs)
        .select("AN", (pl.col("div") - pl.col("conv")).alias("r"))
    )


def order_ratios(genomes, taxa):
    """Genera and mean log10 ratio of each order with at least MIN_GENERA genera."""
    return (
        genomes.join(taxa, on="AN")
        .drop_nulls("order")
        .group_by("lineage", "order", "ncbi_genus")
        .agg(pl.col("r").mean())
        .group_by("lineage", "order")
        .agg(pl.len().alias("genera"), pl.col("r").mean())
        .filter(pl.col("genera") >= MIN_GENERA)
    )


def split_at_orfs(igrs, g):
    """IGRs after treating the removed ORFs as genes."""
    size = dict(st.load_genomes(g).select("AN", "Genome_length").iter_rows())
    ans = set(igrs["AN"])
    files = {
        p.name.removesuffix(".gff3"): p
        for p in (st.BASE / g).rglob("*.gff3")
        if p.name.removesuffix(".gff3") in ans
    }
    missing = ans - files.keys()
    if missing:
        raise FileNotFoundError(
            f"{g}: {len(missing):,} genomes without a .gff3, e.g. {sorted(missing)[:3]}"
        )
    orfs = {an: o for an in sorted(ans) if (o := load_orfs(files[an]))}
    has_orfs = pl.col("AN").is_in(list(orfs))
    pieces = [
        (an, p, n)
        for an, pol, start, end in igrs.filter(has_orfs)
        .select("AN", "pol", "Start", "End")
        .iter_rows()
        for p, n in split_igr(orfs_in(orfs[an], start, end, size[an]), start, end, pol)
    ]
    return pl.concat(
        [
            igrs.filter(~has_orfs).select("AN", "pol", "len"),
            pl.DataFrame(
                pieces,
                schema={"AN": pl.Utf8, "pol": pl.Utf8, "len": pl.Int64},
                orient="row",
            ),
        ]
    )


# %%
tables = []
for g in st.GROUPS:
    taxa = pl.read_csv(
        st.BASE / g / f"{g}.tsv",
        separator="\t",
        columns=["AN", "ncbi_taxid", "ncbi_taxid_genus", "ncbi_genus"],
        infer_schema=False,
    ).drop_nulls("ncbi_genus")
    # taxids that NCBI has deleted since the download are placed by their genus
    use = []
    for an, taxid, genus in taxa.select(
        "AN", "ncbi_taxid", "ncbi_taxid_genus"
    ).iter_rows():
        if merged.get(taxid, taxid) not in parent:
            if merged.get(genus, genus) not in parent:
                raise KeyError(f"{an}: taxids {taxid} and {genus} not in nodes.dmp")
            print(f"  {an}: taxid {taxid} not in nodes.dmp, genus {genus} used")
            taxid = genus
        use.append(taxid)
    found = [classify(t, g) for t in use]
    taxa = taxa.select("AN", "ncbi_genus").with_columns(
        pl.Series("order", [f[0] for f in found], dtype=pl.Utf8),
        pl.Series("lineage", [f[1] for f in found], dtype=pl.Utf8),
    )
    igrs = (
        pl.read_csv(
            st.BASE / g / f"{g}_summary_igr.tsv",
            separator="\t",
            columns=["ID", "AN", "Polarity", "Start", "End", "Length"],
            schema_overrides={"ID": pl.Utf8, "AN": pl.Utf8, "Polarity": pl.Utf8},
        )
        .rename({"Polarity": "pol", "Length": "len"})
        .with_columns(pl.col("len").cast(pl.Int64))
        .filter((pl.col("len") > 0) & pl.col("pol").is_in(list(st.POLARITY_3BIN)))
        .join(taxa.select("AN"), on="AN", how="semi")
    )
    # same rule and tie-break as the drop_longest refit (scripts/02a_refits)
    shorter = igrs.sort(["AN", "len", "ID"], descending=[False, True, False]).filter(
        pl.int_range(pl.len()).over("AN") > 0
    )
    genomes = {
        "main": genome_ratios(igrs),
        "ORFs as genes": genome_ratios(split_at_orfs(igrs, g)),
        "longest IGR removed": genome_ratios(shorter),
        f"{MIN_IGRS}+ IGRs per class": genome_ratios(igrs, MIN_IGRS),
    }
    tables += [
        order_ratios(genomes[v], taxa).with_columns(
            pl.lit(st.long_label(g)).alias("dataset"), pl.lit(v).alias("version")
        )
        for v in VERSIONS
    ]
    print(f"{st.long_label(g)}: {igrs['AN'].n_unique():,} genomes done")

long = pl.concat(tables)

# %%
orders = (
    long.with_columns((10 ** pl.col("r")).round(2).alias("ratio"))
    .pivot("version", index=["dataset", "lineage", "order"], values=["genera", "ratio"])
    .rename({f"genera_{v}": f"Genera, {v}" for v in VERSIONS})
    .rename({f"ratio_{v}": f"Divergent/convergent ratio, {v}" for v in VERSIONS})
    .rename({"dataset": "Dataset", "lineage": "Lineage", "order": "Order"})
)
rank_of = {st.long_label(g): i for i, g in enumerate(st.GROUPS)}
orders = (
    orders.with_columns(pl.col("Dataset").replace_strict(rank_of).alias("_i"))
    .sort(
        ["_i", "Lineage", "Divergent/convergent ratio, main", "Order"], nulls_last=True
    )
    .drop("_i")
)
st.save_table(orders, "st_divconv_lineages_orders")

# check against the same calculation in st_jakobids.py
f = st.CODE_DIR / "st_jakobids_lineages.tsv"
if f.exists():
    old = pl.read_csv(f, separator="\t", null_values="-").filter(
        pl.col("Group") == "Other order"
    )
    both = old.join(
        orders.filter(pl.col("Dataset") == st.long_label("protists_mit")),
        left_on="Lineage",
        right_on="Order",
        how="left",
    )
    diff = (
        both["Divergent/convergent ratio, ORFs ignored"]
        - both["Divergent/convergent ratio, main"]
    )
    print(
        f"st_jakobids check: {both.height} protist orders, "
        f"{diff.null_count()} missing, largest difference {diff.abs().max()}"
    )

# %%
summary = (
    pl.concat([long, long.with_columns(pl.lit("All").alias("lineage"))])
    .group_by("dataset", "lineage", "version")
    .agg(
        (
            ((10 ** pl.col("r")).round(2) > 1).sum().cast(pl.Utf8)
            + " of "
            + pl.len().cast(pl.Utf8)
        ).alias("n")
    )
    .pivot("version", index=["dataset", "lineage"], values="n")
    .select(
        pl.col("dataset").alias("Dataset"),
        pl.col("lineage").alias("Lineage"),
        *[pl.col(v).alias(f"Orders with ratio > 1, {v}") for v in VERSIONS],
    )
    .with_columns(
        pl.col("Dataset").replace_strict(rank_of).alias("_i"),
        (pl.col("Lineage") != "All").alias("_all"),
    )
    .sort(["_i", "_all", "Lineage"])
    .drop("_i", "_all")
)
st.save_table(summary, "st_divconv_lineages")
for row in summary.iter_rows():
    print(*row, sep="\t")
st.show(summary)
