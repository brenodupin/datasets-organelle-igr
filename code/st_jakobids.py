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
# Every test is run with all genomes, and with only the genomes that have at least 3 IGRs in both
# classes. It is also run with the ORFs that `tigre clean` removed ignored (as in the other analyses)
# or treated as genes, which splits the IGRs at the ORFs (see `st_orfs.py`).
#
# **Inputs**
# - `protists_mit/protists_mit.tsv`, `protists_mit/protists_mit_summary_igr.tsv`
# - `protists_mit/**/<AN>.gff3`: original annotations, for the ORFs
# - `taxonomy/nodes.dmp`, `taxonomy/merged.dmp`, `taxonomy/names.dmp`, from
#   https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
#
# **Outputs** (`code/`)
# - `st_jakobids.tsv`: the tests
# - `st_jakobids_lineages.tsv`: ratio of every jakobid genus and of every other order (all genomes,
#   ORFs ignored and treated as genes)

# %%
import numpy as np
import polars as pl

import _style as st
from _orfs import load_orfs, orfs_in, split_igr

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
size = dict(st.load_genomes(GROUP).select("AN", "Genome_length").iter_rows())
summary = pl.read_csv(
    st.BASE / GROUP / f"{GROUP}_summary_igr.tsv", separator="\t"
).filter(pl.col("Length") > 0)
files = {p.name.removesuffix(".gff3"): p for p in (st.BASE / GROUP).rglob("*.gff3")}
missing = set(summary["AN"]) - files.keys()
if missing:
    raise FileNotFoundError(
        f"{len(missing):,} genomes without a .gff3, e.g. {sorted(missing)[:3]}"
    )
orfs = {an: load_orfs(files[an]) for an in summary["AN"].unique()}
pieces = [
    (an, p, n)
    for an, pol, start, end in summary.select(
        "AN", "Polarity", "Start", "End"
    ).iter_rows()
    for p, n in split_igr(orfs_in(orfs[an], start, end, size[an]), start, end, pol)
]
versions = {
    "ignored": summary.select("AN", "Polarity", "Length"),
    "treated as genes": pl.DataFrame(
        pieces, schema=["AN", "Polarity", "Length"], orient="row"
    ),
}


def load_genomes(igrs):
    """Convergent and divergent IGRs of each genome that has both."""
    d = igrs.filter(pl.col("Polarity").is_in(["+-", "-+"])).join(taxa, on="AN")
    return [
        {
            "genus": x["ncbi_genus"][0],
            "taxid": x["ncbi_taxid"][0],
            "y": np.log10(x["Length"].to_numpy()),
            "is_div": (x["Polarity"] == "-+").to_numpy(),
        }
        for _, x in d.group_by("AN", maintain_order=True)
    ]


# %%
names = {r[0]: r[1] for r in read_dmp("names.dmp", 4) if r[3] == "scientific name"}
rows, lineages = [], []
for treatment, k in [(v, k) for v in versions for k in MIN_IGRS]:
    if k == MIN_IGRS[0]:
        rng = np.random.default_rng(SEED)
        genomes = load_genomes(versions[treatment])
        missing = set(JAKOBIDS) - {g["genus"] for g in genomes}
        if missing:
            raise ValueError(f"Jakobid genera not found: {sorted(missing)}")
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
            "ORFs": treatment,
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
        for genus, r in jak_means.items():
            lineages.append((treatment, "Jakobid genus", genus, 1, r))
        for t, r in orders.items():
            lineages.append(
                (treatment, "Other order", names[t], len(r), float(np.mean(r)))
            )

# %%
table = pl.DataFrame(rows)
st.save_table(table, "st_jakobids")
st.show(table)

# %%
RATIO = "Divergent/convergent ratio, ORFs "
lineage_table = (
    pl.DataFrame(
        lineages,
        schema=["ORFs", "Group", "Lineage", "Genera", "log_ratio"],
        orient="row",
    )
    .with_columns((10 ** pl.col("log_ratio")).round(2).alias("ratio"))
    .pivot("ORFs", index=["Group", "Lineage"], values=["Genera", "ratio"])
    .rename({f"ratio_{v}": RATIO + v for v in versions})
    .rename({f"Genera_{v}": f"Genera, ORFs {v}" for v in versions})
    .sort(["Group", RATIO + "ignored"], descending=[False, True], nulls_last=True)
)
st.save_table(lineage_table, "st_jakobids_lineages")
st.show(lineage_table)
