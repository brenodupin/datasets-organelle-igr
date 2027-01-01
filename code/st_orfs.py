# %% [markdown]
# # IGRs that contain unidentified ORFs, and what they do to the polarity comparison
#
# `tigre clean` removes features named only as open reading frames (`Name=ORF...` or `Name=orf...`)
# before IGRs are extracted, so their sequence counts as intergenic. This notebook finds those ORFs
# in the original annotations, counts the IGRs that contain them by polarity, and repeats the
# polarity comparison in three versions of the seed 1 data. No mixed model is refitted.
#
# - ORFs ignored: the IGRs analyzed in the paper.
# - IGRs with an ORF removed: every IGR that shares at least 1 bp with an ORF is dropped. Long IGRs
#   are more likely to contain an ORF, so this version also removes long IGRs preferentially.
# - ORFs treated as genes: each IGR is split at its ORFs, and the pieces get the polarity of their
#   new neighbors (pieces of at least 1 bp, nested ORFs skipped). This is the fairer test.
#
# Folds are differences in mean log10 length between classes within genomes (genome fixed effects,
# no covariates), with a genome-bootstrap 95% CI, as in `st_overlaps.py`.
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/**/<AN>.gff3`: original annotations
# - `<g>/<g>.tsv`, `<g>/<g>_summary_igr.tsv`: genomes and extracted IGRs (`scripts/01_prepare_igr.sh`)
# - `<g>/brms_type_length/brms_input.tsv`: fitted IGRs, seed 1 (`scripts/02_prepare_brms`)
#
# **Outputs** (`code/`)
# - `st_orfs.tsv`: counts by polarity, seed 1
# - `st_orf_sensitivity.tsv`: the three versions, seed 1

# %%
import numpy as np
import polars as pl

import _style as st
from _orfs import load_orfs, orfs_in, split_igr

# %%
#### SETTINGS ####
VERSIONS = {
    "ORFs ignored (main data)": "main",
    "IGRs with an ORF removed": "removed",
    "ORFs treated as genes": "split",
}
##################


def covered_bp(orfs, start, end):
    total, cursor = 0, start - 1
    for s, e, _ in orfs:
        lo, hi = max(s, cursor + 1), min(e, end)
        if hi >= lo:
            total += hi - lo + 1
            cursor = hi
    return total


def within_genome_folds(df, rng):
    """Genome fixed-effects folds (95% CI) for conv/same, div/same and div/conv."""
    d = df.with_columns(
        pl.col("len").log10().alias("y"),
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


# %%
counts, sensitivity = [], []
for g in st.GROUPS:
    label = st.long_label(g)
    fitted = st.load_input(g, "seed1").select(
        "AN", "ID", "igr_len", pl.col("polarity_3bin").alias("cls")
    )
    coords = pl.read_csv(
        st.BASE / g / f"{g}_summary_igr.tsv",
        separator="\t",
        columns=["ID", "AN", "Polarity", "Start", "End"],
        schema_overrides={"ID": pl.Utf8, "AN": pl.Utf8, "Polarity": pl.Utf8},
    )
    igrs = fitted.join(
        coords, on=["AN", "ID"], how="left", validate="1:1", maintain_order="left"
    )
    if (
        igrs["Start"].null_count()
        or (igrs["End"] - igrs["Start"] + 1 != igrs["igr_len"]).any()
    ):
        raise ValueError(f"{g}: brms_input.tsv and the IGR summary do not match")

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
    orfs = {an: load_orfs(files[an]) for an in sorted(ans)}

    bp, split = [], []
    for an, pol, start, end in igrs.select(
        "AN", "Polarity", "Start", "End"
    ).iter_rows():
        hits = orfs_in(orfs[an], start, end, size[an]) if orfs[an] else []
        bp.append(covered_bp(hits, start, end))
        split += [(an, p, n) for p, n in split_igr(hits, start, end, pol)]
    igrs = igrs.with_columns(pl.Series("orf_bp", bp, dtype=pl.Int64))

    main = igrs.select("AN", "cls", pl.col("igr_len").cast(pl.Int64).alias("len"))
    pieces = pl.DataFrame(
        split, schema={"AN": pl.Utf8, "pol": pl.Utf8, "len": pl.Int64}, orient="row"
    )
    data = {
        "main": main,
        "removed": main.filter(igrs["orf_bp"] == 0),
        "split": pieces.with_columns(
            pl.col("pol").replace_strict(st.POLARITY_3BIN, default=None).alias("cls")
        ).drop_nulls("cls"),
    }

    with_orfs = sum(bool(o) for o in orfs.values())
    for cls in st.CLASSES:
        d = igrs.filter(pl.col("cls") == cls)
        hit = (d["orf_bp"] > 0).sum()
        counts.append(
            {
                "Dataset": label,
                "Genomes": len(ans),
                "Genomes with removed ORFs": with_orfs,
                "Removed ORFs": sum(len(o) for o in orfs.values()),
                "Polarity": st.CLASS_NAMES[cls],
                "IGRs": d.height,
                "IGRs with an ORF": int(hit),
                "IGRs with an ORF (%)": round(100 * hit / d.height, 1),
                "ORF share of intergenic bp (%)": round(
                    100 * d["orf_bp"].sum() / d["igr_len"].sum(), 1
                ),
            }
        )
    for version, key in VERSIONS.items():
        conv, div, ratio = within_genome_folds(
            data[key], np.random.default_rng(st.SEED)
        )
        sensitivity.append(
            {
                "Dataset": label,
                "Version": version,
                "IGRs": data[key].height,
                "Convergent/same fold (95% CI)": conv,
                "Divergent/same fold (95% CI)": div,
                "Divergent/convergent ratio (95% CI)": ratio,
            }
        )
    print(f"{g}: {len(ans):,} genomes read, {with_orfs:,} with removed ORFs")

# %%
counts = pl.DataFrame(counts)
sensitivity = pl.DataFrame(sensitivity)
st.save_table(counts, "st_orfs")
st.save_table(sensitivity, "st_orf_sensitivity")
st.show(counts)
st.show(sensitivity)
