# %% [markdown]
# # Do jakobid mitochondria show the plastid pattern?
#
# Jakobids encode a bacterial-type RNA polymerase in their mtDNA, as plastids do. If polymerase type
# explained the longer divergent than convergent IGRs of plastids, jakobid mitochondria should show
# them too, and more so than other protists.
#
# For each genome, the ratio is median(divergent) / median(convergent) IGR length (IGRs of at least
# 1 bp). Ratios are averaged on the log10 scale within genera, then across genera. All protist
# mitochondrial genomes are used, not only the seed 1 representatives.
#
# - P (labels shuffled): two-sided; divergent and convergent labels are shuffled within each jakobid
#   genome.
# - P (random genera): share of random sets of other protist genera, as many as there are jakobid
#   genera, whose mean ratio is at least the jakobid one.
# - Other orders: orders with at least `MIN_GENERA` genera.
#
# The analysis with all genomes is the one reported in the main text. The second version keeps only
# genomes with at least 3 IGRs in both classes.
#
# **Inputs**
# - `protists_mit/protists_mit.tsv`, `protists_mit/protists_mit_summary_igr.tsv`
# - `taxonomy/nodes.dmp`, `taxonomy/merged.dmp`, `taxonomy/names.dmp`, from
#   https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
#
# **Outputs** (`code/`)
# - `st_jakobids.tsv`: the tests
# - `st_jakobids_lineages.tsv`: ratio of every jakobid genus and of every other order (all genomes)

# %%
import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
GROUP = "protists_mit"
TAXDUMP = st.BASE / "taxonomy"
JAKOBIDS = [
    "Andalucia",
    "Histiona",
    "Jakoba",
    "Ophirina",
    "Reclinomonas",
    "Seculamonas",
]
MIN_IGRS = [1, 3]  # per polarity class and genome; the first is the main version
MIN_GENERA = 3
N_RANDOM = 9999
SEED = 1  # seed of the exploratory run reported in the text
##################


def read_dmp(name, n):
    with open(TAXDUMP / name, encoding="utf-8") as fh:
        for line in fh:
            yield [x.strip() for x in line.split("|")[:n]]


parent, rank = {}, {}
for tid, par, rnk in read_dmp("nodes.dmp", 3):
    parent[tid], rank[tid] = par, rnk
merged = dict(read_dmp("merged.dmp", 2))


def order_of(taxid):
    """Taxid of the order, or None."""
    t = merged.get(str(taxid), str(taxid))
    if t not in parent:
        raise KeyError(f"taxid {taxid} not in nodes.dmp")
    while parent[t] != t:
        if rank[t] == "order":
            return t
        t = parent[t]
    return None


def log_ratio(y, is_div):
    return np.median(y[is_div]) - np.median(y[~is_div])


def genus_means(genomes, rng=None):
    """Mean log10 ratio per genus; with `rng`, labels are shuffled within genomes."""
    out = {}
    for g in genomes:
        v = g["is_div"] if rng is None else rng.permutation(g["is_div"])
        out.setdefault(g["genus"], []).append(log_ratio(g["y"], v))
    return {k: float(np.mean(r)) for k, r in out.items()}


# %%
taxa = pl.read_csv(st.BASE / GROUP / f"{GROUP}.tsv", separator="\t").select(
    "AN", "ncbi_taxid", "ncbi_genus"
)
igrs = (
    pl.read_csv(st.BASE / GROUP / f"{GROUP}_summary_igr.tsv", separator="\t")
    .filter(pl.col("Polarity").is_in(["+-", "-+"]) & (pl.col("Length") > 0))
    .join(taxa, on="AN")
)
genomes = [
    {
        "genus": d["ncbi_genus"][0],
        "taxid": d["ncbi_taxid"][0],
        "y": np.log10(d["Length"].to_numpy()),
        "is_div": (d["Polarity"] == "-+").to_numpy(),
    }
    for _, d in igrs.group_by("AN", maintain_order=True)
]
missing = set(JAKOBIDS) - {g["genus"] for g in genomes}
if missing:
    raise ValueError(f"Jakobid genera not found: {sorted(missing)}")

# %%
rng = np.random.default_rng(SEED)
rows, lineages = [], []
for k in MIN_IGRS:
    kept = [g for g in genomes if min(g["is_div"].sum(), (~g["is_div"]).sum()) >= k]
    jak = [g for g in kept if g["genus"] in JAKOBIDS]
    others = [g for g in kept if g["genus"] not in JAKOBIDS]
    jak_means, other_means = genus_means(jak), genus_means(others)
    j, o = np.array(list(jak_means.values())), np.array(list(other_means.values()))
    obs = j.mean()

    null = np.array(
        [np.mean(list(genus_means(jak, rng).values())) for _ in range(N_RANDOM)]
    )
    p_labels = (1 + (np.abs(null) >= abs(obs) - 1e-12).sum()) / (N_RANDOM + 1)
    draws = np.array(
        [rng.choice(o, j.size, replace=False).mean() for _ in range(N_RANDOM)]
    )
    p_genera = (1 + (draws >= obs).sum()) / (N_RANDOM + 1)

    taxid = {g["genus"]: g["taxid"] for g in others}
    by_order = {}
    for genus, r in other_means.items():
        found = order_of(taxid[genus])
        if found:
            by_order.setdefault(found, []).append(r)
    orders = {t: r for t, r in by_order.items() if len(r) >= MIN_GENERA}
    order_means = np.array([np.mean(r) for r in orders.values()])

    rows.append(
        {
            "Minimum IGRs per class": k,
            "Jakobid genomes": len(jak),
            "Jakobid genera": j.size,
            "Jakobid genera, divergent longer": int((j > 0).sum()),
            "Jakobid divergent/convergent ratio": round(float(10**obs), 2),
            "P (labels shuffled)": round(float(p_labels), 4),
            "P (random genera)": round(float(p_genera), 4),
            "Other genera": o.size,
            "Other genera, divergent longer": int((o > 0).sum()),
            "Other genera, divergent/convergent ratio": round(float(10 ** o.mean()), 2),
            f"Other orders ({MIN_GENERA}+ genera)": len(orders),
            "Other orders, divergent longer": int((order_means > 0).sum()),
            "Other orders reaching the jakobid ratio": int((order_means >= obs).sum()),
        }
    )
    if k == MIN_IGRS[0]:
        names = {
            r[0]: r[1] for r in read_dmp("names.dmp", 4) if r[3] == "scientific name"
        }
        for genus, r in jak_means.items():
            lineages.append(("Jakobid genus", genus, 1, r))
        for t, r in orders.items():
            lineages.append(("Other order", names[t], len(r), float(np.mean(r))))

# %%
table = pl.DataFrame(rows)
st.save_table(table, "st_jakobids")
st.show(table)

# %%
lineage_table = (
    pl.DataFrame(
        lineages, schema=["Group", "Lineage", "Genera", "log_ratio"], orient="row"
    )
    .sort(["Group", "log_ratio"], descending=[False, True])
    .select(
        "Group",
        "Lineage",
        "Genera",
        (10 ** pl.col("log_ratio")).round(2).alias("Divergent/convergent ratio"),
    )
)
st.save_table(lineage_table, "st_jakobids_lineages")
st.show(lineage_table)
