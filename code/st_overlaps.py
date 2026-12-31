# %% [markdown]
# # Overlapping gene pairs, and what leaving them out does (R2.2)
#
# `tigre clean` merges features that overlap into one `overlapping_feature_set` before IGRs are
# extracted, so overlapping genes give no IGR. This notebook finds the genes behind each set in the
# original annotation, counts the overlapping pairs by polarity, and repeats the polarity
# comparison with those pairs included. No mixed model is refitted.
#
# **Counting.** Only sets whose leftmost and rightmost features differ are opened (the rest are
# one gene annotated twice, or a gene with others nested inside it). Within a set, features are read
# from `<AN>.gff3` with the same rules as `tigre clean` (gene, tRNA, rRNA; ORFs skipped); repeated
# annotations of one gene and nested genes are dropped, and each two consecutive genes left are one
# overlapping pair.
#
# **Sensitivity.** Three versions of the seed 1 data: positive-length IGRs only (as in the models),
# plus abutting genes, plus abutting and overlapping genes (both set to 1 bp). For each:
# - fold: difference in mean log10 length between classes within genomes (genome fixed effects, no
#   covariates), with a genome-bootstrap 95% CI. Comparable to the polarity-only model.
# - P(class > same): per genome, the chance that a random pair of that class is further apart than a
#   random same-polarity pair, averaged over genomes. Uses real distances (overlaps negative), so it
#   does not depend on the 1 bp floor.
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/**/<AN>.gff3` and `<AN>_clean.gff3`: original and cleaned annotations (`scripts/01_prepare_igr.sh`)
# - `<g>/<g>.tsv`, `<g>/<g>_summary_igr.tsv`: genomes and extracted IGRs (same script)
# - `<g>/brms_type_length/`: `genus_representatives.tsv`, `brms_input.tsv` (`scripts/02_prepare_brms`)
# - `metazoans_mit/tree.nwk`: clade members
#
# **Outputs** (`code/`)
# - `st_overlaps.tsv`: counts
# - `st_overlap_sensitivity.tsv`: comparison with and without the overlapping pairs, seed 1

# %%
import re
from collections import Counter

import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
CLADES = {"metazoans_mit": {"Vertebrates": "7742", "Arthropods": "6656"}}
SUFFIX = "_clean.gff3"
TYPES = {"gene", "tRNA", "rRNA"}
VERSIONS = {
    "Positive-length IGRs only": ["positive"],
    "+ abutting genes at 1 bp": ["positive", "zero"],
    "+ abutting and overlapping genes at 1 bp": ["positive", "zero", "overlap"],
}
##################
RX = {
    k: re.compile(rf"(?:^|;){k}=([^;]+)")
    for k in ("name_left", "name_right", "source_left", "source_right")
    + ("ID", "Parent", "gene", "Name")
}


def attr(attributes, key):
    m = RX[key].search(attributes)
    return m.group(1) if m else None


def gff_rows(path):
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line[0] != "#" and line.strip():
                yield line.rstrip("\n").split("\t")


def candidate_sets(clean_path):
    """(start, end) of the merged sets whose two end features are different genes."""
    out = []
    for r in gff_rows(clean_path):
        if r[2] != "overlapping_feature_set":
            continue
        a = r[8]
        if attr(a, "source_left") == attr(a, "source_right"):
            continue
        if attr(a, "name_left").upper() == attr(a, "name_right").upper():
            continue
        out.append((int(r[3]), int(r[4])))
    return out


def load_genes(path):
    """Annotated genes of one record, one row per gene (start, end, strand, name)."""
    feats = [
        (int(r[3]), int(r[4]), r[6], r[2], r[8])
        for r in gff_rows(path)
        if r[2] in TYPES and "Name=ORF" not in r[8] and "Name=orf" not in r[8]
    ]
    gene_ids = {attr(f[4], "ID") for f in feats if f[3] == "gene"}
    genes, seen = [], set()
    for start, end, strand, kind, a in sorted(feats, key=lambda f: f[3] != "gene"):
        if kind != "gene" and attr(a, "Parent") in gene_ids:
            continue
        if (start, end, strand) in seen:
            continue
        seen.add((start, end, strand))
        name = attr(a, "gene") or attr(a, "Name") or ""
        genes.append((start, end, strand, name.upper()))
    return genes


def overlapping_pairs(genes, start, end):
    """[(polarity class, overlap in bp)] of the consecutive genes inside one merged set."""
    inside = sorted(
        (g for g in genes if g[0] >= start and g[1] <= end),
        key=lambda g: (g[0], -g[1]),
    )
    chain = []
    for g in inside:
        if chain and g[1] <= chain[-1][1]:
            continue  # nested in the previous gene
        if chain and g[3] and g[3] == chain[-1][3]:
            continue  # same gene annotated twice with slightly different ends
        chain.append(g)
    return [
        (st.POLARITY_3BIN.get(a[2] + b[2], "unknown_strand"), a[1] - b[0] + 1)
        for a, b in zip(chain, chain[1:])
        if b[0] <= a[1]
    ]


def genome_overlaps(clean_path):
    """Overlapping pairs of one genome, and the number of sets that gave none."""
    sets = candidate_sets(clean_path)
    if not sets:
        return [], 0
    genes = load_genes(clean_path.with_name(clean_path.name.replace("_clean", "")))
    found = [overlapping_pairs(genes, s, e) for s, e in sets]
    return [p for f in found for p in f], sum(not f for f in found)


def clade_tips(g, taxid):
    """Taxids of the tips under one labelled node of <g>/tree.nwk."""
    nwk = (st.BASE / g / "tree.nwk").read_text()
    hits = list(re.finditer(rf"\){taxid}(?=[:;,)])", nwk))
    if len(hits) != 1:
        raise ValueError(f"{g}: node {taxid} found {len(hits)} times in tree.nwk")
    end = hits[0].start()
    depth = 0
    for start in range(end, -1, -1):
        depth += (nwk[start] == ")") - (nwk[start] == "(")
        if depth == 0:
            break
    return set(re.findall(r"[(,](\d+)", nwk[start : end + 1]))


def pct(n, total):
    return round(100 * n / total, 1) if total else None


# %%
def count_row(dataset, scope, pairs, unresolved, igr):
    """pairs: {AN: [(class, bp)]}; igr: Counter of extracted IGRs per class."""
    k = Counter(c for p in pairs.values() for c, _ in p)
    bp = [b for p in pairs.values() for _, b in p]
    total = sum(k[c] for c in st.CLASSES)
    row = {
        "Dataset": dataset,
        "Scope": scope,
        "Genomes": len(pairs),
        "Genomes with an overlap (%)": pct(
            sum(bool(p) for p in pairs.values()), len(pairs)
        ),
        "Overlapping pairs": total,
        "Overlap, bp: median": float(np.median(bp)) if bp else None,
    }
    for c in st.CLASSES:
        row[f"{st.CLASS_NAMES[c]}: overlapping pairs"] = k[c]
        row[f"{st.CLASS_NAMES[c]}: share of all junctions (%)"] = pct(
            k[c], k[c] + igr[c]
        )
    row["Overlapping pairs that are same-polarity (%)"] = pct(k["same"], total)
    row["Extracted IGRs that are same-polarity (%)"] = pct(
        igr["same"], sum(igr.values())
    )
    row["Unknown strand"] = k["unknown_strand"]
    row["Sets not resolved"] = unresolved
    return row


def within_genome_folds(df, rng):
    """Genome fixed-effects folds (95% CI) for conv/same, div/same and div/conv."""
    d = df.with_columns(
        pl.col("dist").clip(lower_bound=1).log10().alias("y"),
        (pl.col("cls") == "conv").cast(pl.Float64).alias("c"),
        (pl.col("cls") == "div").cast(pl.Float64).alias("d"),
    ).with_columns((pl.col(v) - pl.col(v).mean().over("AN")) for v in ("y", "c", "d"))
    s = (
        d.group_by("AN", maintain_order=True)
        .agg(
            (pl.col(a) * pl.col(b)).sum().alias(a + b)
            for a, b in ("cc", "cd", "dd", "cy", "dy")
        )
        .drop("AN")
        .to_numpy()
    )

    def solve(t):
        cc, cd, dd, cy, dy = t.T
        det = cc * dd - cd**2
        conv, div = (dd * cy - cd * dy) / det, (cc * dy - cd * cy) / det
        return np.stack([conv, div, div - conv])

    est = 10 ** solve(s.sum(axis=0, keepdims=True))[:, 0]
    boot = np.stack(
        [
            s.T @ np.bincount(rng.integers(0, len(s), len(s)), minlength=len(s))
            for _ in range(st.N_BOOT)
        ]
    )
    lo, hi = 10 ** np.percentile(solve(boot), [2.5, 97.5], axis=1)
    return [st.fmt_ci(*x) for x in zip(est, lo, hi)]


def p_longer(df, cls, rng):
    """Mean over genomes of P(cls > same), ties = 1/2 (95% CI)."""
    p = (
        df.filter(pl.col("cls").is_in([cls, "same"]))
        .with_columns(
            (pl.col("cls") == cls).alias("t"),
            pl.col("dist").rank("average").over("AN").alias("r"),
        )
        .group_by("AN", maintain_order=True)
        .agg(
            pl.col("t").sum().cast(pl.Float64).alias("n1"),
            (~pl.col("t")).sum().cast(pl.Float64).alias("n2"),
            pl.col("r").filter(pl.col("t")).sum().alias("r1"),
        )
        .filter((pl.col("n1") > 0) & (pl.col("n2") > 0))
        .select(
            (pl.col("r1") - pl.col("n1") * (pl.col("n1") + 1) / 2)
            / (pl.col("n1") * pl.col("n2"))
        )
        .to_series()
        .to_numpy()
    )
    boot = [rng.choice(p, p.size).mean() for _ in range(st.N_BOOT)]
    return st.fmt_ci(p.mean(), *np.percentile(boot, [2.5, 97.5]), digits=3)


# %%
counts, sensitivity = [], []
totals = {
    s: {"pairs": {}, "unresolved": 0, "igr": Counter()}
    for s in ("all extracted", "seed1")
}

for g in st.GROUPS:
    label = st.long_label(g)
    genomes = st.load_genomes(g)
    ans = set(genomes["AN"])
    reps = st.load_reps(g)
    if reps is None:
        raise FileNotFoundError(f"{g}: genus_representatives.tsv not found")
    files = {p.name.removesuffix(SUFFIX): p for p in (st.BASE / g).rglob(f"*{SUFFIX}")}
    missing = ans - files.keys()
    if missing:
        raise FileNotFoundError(
            f"{g}: {len(missing):,} genomes without a *{SUFFIX}, e.g. {sorted(missing)[:3]}"
        )
    found = {an: genome_overlaps(files[an]) for an in sorted(ans)}
    summary = st.load_summary(g).filter(pl.col("pclass").is_in(st.CLASSES))
    print(f"{g}: {len(ans):,} genomes read, {len(reps):,} in seed 1")

    # counts
    for scope, keep in (("all extracted", ans), ("seed1", reps)):
        pairs = {an: found[an][0] for an in sorted(keep)}
        unresolved = sum(found[an][1] for an in keep)
        igr = Counter(
            summary.filter(pl.col("AN").is_in(list(keep)))["pclass"].to_list()
        )
        counts.append(count_row(label, scope, pairs, unresolved, igr))
        totals[scope]["pairs"].update({(g, an): p for an, p in pairs.items()})
        totals[scope]["unresolved"] += unresolved
        totals[scope]["igr"] += igr

    # sensitivity, seed 1
    schema = {"AN": pl.Utf8, "cls": pl.Utf8, "dist": pl.Int64, "part": pl.Utf8}
    positive = st.load_input(g, "seed1").select(
        "AN",
        pl.col("polarity_3bin").alias("cls"),
        pl.col("igr_len").cast(pl.Int64).alias("dist"),
        pl.lit("positive").alias("part"),
    )
    zero = summary.filter(
        pl.col("AN").is_in(list(reps)) & (pl.col("Length") == 0)
    ).select(
        "AN",
        pl.col("pclass").alias("cls"),
        pl.lit(0, dtype=pl.Int64).alias("dist"),
        pl.lit("zero").alias("part"),
    )
    overlap = pl.DataFrame(
        [
            (an, c, -bp, "overlap")
            for an in sorted(reps)
            for c, bp in found[an][0]
            if c in st.CLASSES
        ],
        schema=schema,
        orient="row",
    )
    data = pl.concat([positive, zero, overlap])

    subsets = {label: reps}
    taxid = dict(zip(genomes["AN"], genomes["ncbi_taxid"]))
    for clade, node in CLADES.get(g, {}).items():
        tips = clade_tips(g, node)
        subsets[f"{label}: {clade.lower()}"] = {an for an in reps if taxid[an] in tips}
    for name, keep in subsets.items():
        sub = data.filter(pl.col("AN").is_in(list(keep)))
        for version, parts in VERSIONS.items():
            df = sub.filter(pl.col("part").is_in(parts))
            rng = np.random.default_rng(st.SEED)
            conv, div, ratio = within_genome_folds(df, rng)
            sensitivity.append(
                {
                    "Dataset": name,
                    "Version": version,
                    "Genomes": len(keep),
                    "Junctions": df.height,
                    "Convergent/same fold (95% CI)": conv,
                    "Divergent/same fold (95% CI)": div,
                    "Divergent/convergent ratio (95% CI)": ratio,
                    "P(convergent > same) (95% CI)": p_longer(df, "conv", rng),
                    "P(divergent > same) (95% CI)": p_longer(df, "div", rng),
                }
            )

for scope, t in totals.items():
    counts.append(count_row("Overall", scope, t["pairs"], t["unresolved"], t["igr"]))

# %%
counts = pl.DataFrame(counts, infer_schema_length=None).sort(
    "Scope", maintain_order=True
)
sensitivity = pl.DataFrame(sensitivity)
st.save_table(counts, "st_overlaps")
st.save_table(sensitivity, "st_overlap_sensitivity")
st.show(counts)
st.show(sensitivity)
