# %% [markdown]
# # Dataset overview (R2.3, Minor 1)
#
# One row per dataset × scope:
# - `all extracted`: every genome in `<g>.tsv` (after upstream QC) and every IGR TIGRE extracted (counts only;
#   the class counts exclude terminal and unknown-strand IGRs, which have their own columns). This row also gives the
#   genome records removed by upstream QC (`QC_ANS_removed.tsv`). Zero-length IGRs: `st_zero_length`.
# - `seed1` (one genome per genus, the data of every model) and `unfiltered` (all genomes): the fitted IGRs.
#
# Statistics (fitted IGRs only):
# - Median (IQR) IGR length in bp per class.
# - Within-genome Δ (opposite − same): Δlog10 = median log10(L_opp) − median log10(L_same); Δbp = median L_opp − median L_same.
#   Median (IQR) over genomes, and % of genomes with Δ > 0.
# - Mann-Whitney probability, per genome: P(an opposite-polarity IGR is longer than a same-polarity IGR), ties counted
#   as ½ (the normalised U statistic, 0.5 = no difference). Median (IQR) over genomes and % of genomes > 0.5;
#   also for convergent and divergent IGRs separately. Defined for every fitted genome (each has ≥ 1 IGR per class).
#
# The `Overall` rows pool all genomes of the eight datasets.

# %%
import polars as pl

import _style as st

# %%
SCOPES = ["seed1", "unfiltered"]
EXTRA_ALL = {
    "Terminal IGRs (linear records)": "terminal",
    "Unknown-strand IGRs": "unknown_strand",
}
qc_removed = pl.read_csv(
    st.CODE_DIR / "QC_ANS_removed.tsv", separator="\t", schema_overrides={"AN": pl.Utf8}
)


def per_genome_delta(df):
    d = st.with_opposite(df).with_columns(pl.col("igr_len").log10().alias("l10"))
    med = d.group_by(["AN", "polarity_3bin"]).agg(
        pl.col("l10").median().alias("ml"), pl.col("igr_len").median().alias("mb")
    )
    same = med.filter(pl.col("polarity_3bin") == "same").select(
        "AN", pl.col("ml").alias("ml_s"), pl.col("mb").alias("mb_s")
    )
    opp = med.filter(pl.col("polarity_3bin") == "opposite").select("AN", "ml", "mb")
    return opp.join(same, on="AN").select(
        (pl.col("ml") - pl.col("ml_s")).alias("delta_log10"),
        (pl.col("mb") - pl.col("mb_s")).alias("delta_bp"),
    )


def per_genome_mw(df, cls):
    """Per genome, P(IGR of `cls` > same-polarity IGR), ties = 1/2, via average ranks."""
    test = (
        pl.col("polarity_3bin") != "same"
        if cls == "opposite"
        else pl.col("polarity_3bin") == cls
    )
    d = df.filter(test | (pl.col("polarity_3bin") == "same")).with_columns(
        test.alias("is_c"),
        pl.col("igr_len").rank("average").over("AN").alias("r"),
    )
    return (
        d.group_by("AN")
        .agg(
            pl.col("is_c").sum().cast(pl.Float64).alias("n1"),
            (~pl.col("is_c")).sum().cast(pl.Float64).alias("n2"),
            pl.col("r").filter(pl.col("is_c")).sum().alias("r1"),
        )
        .filter((pl.col("n1") > 0) & (pl.col("n2") > 0))
        .select(
            (
                (pl.col("r1") - pl.col("n1") * (pl.col("n1") + 1) / 2)
                / (pl.col("n1") * pl.col("n2"))
            ).alias("p")
        )["p"]
    )


def q(x, p):
    return x.quantile(p, interpolation="linear")


def stats(df, taxa):
    out = {
        "Genomes": df["AN"].n_unique(),
        "Taxa": taxa,
        "IGRs": df.height,
    }
    for c in st.CLASSES:
        out[f"{st.CLASS_NAMES[c]} IGRs"] = df.filter(
            pl.col("polarity_3bin") == c
        ).height
    for c in st.CLASSES:
        x = df.filter(pl.col("polarity_3bin") == c)["igr_len"]
        out[f"{st.CLASS_NAMES[c]} length, bp: median (IQR)"] = st.fmt_iqr(
            x.median(), q(x, 0.25), q(x, 0.75), 0
        )
    dlt = per_genome_delta(df)
    out["Δlog10 (opposite − same): median (IQR)"] = st.fmt_iqr(
        dlt["delta_log10"].median(),
        q(dlt["delta_log10"], 0.25),
        q(dlt["delta_log10"], 0.75),
        3,
    )
    out["Δbp (opposite − same): median (IQR)"] = st.fmt_iqr(
        dlt["delta_bp"].median(), q(dlt["delta_bp"], 0.25), q(dlt["delta_bp"], 0.75), 1
    )
    out["Genomes with Δ > 0 (%)"] = round(100 * (dlt["delta_log10"] > 0).mean(), 1)
    for cls, label in (
        ("opposite", "opposite"),
        ("conv", "convergent"),
        ("div", "divergent"),
    ):
        p = per_genome_mw(df, cls)
        out[f"P({label} > same): median (IQR)"] = st.fmt_iqr(
            p.median(), q(p, 0.25), q(p, 0.75), 3
        )
        out[f"Genomes with P({label} > same) > 0.5 (%)"] = round(
            100 * (p > 0.5).mean(), 1
        )
    return out


# %%
rows = []
pooled = {s: [] for s in SCOPES}
taxa_all = {s: set() for s in SCOPES + ["all extracted"]}

for g in st.GROUPS:
    genomes = st.load_genomes(g)
    taxid = dict(zip(genomes["AN"], genomes["ncbi_taxid"]))
    summ = st.load_summary(g)

    taxa_all["all extracted"].update(genomes["ncbi_taxid"].to_list())
    row = {
        "Dataset": st.long_label(g),
        "Scope": "all extracted",
        "Genomes": genomes["AN"].n_unique(),
        "Taxa": genomes["ncbi_taxid"].n_unique(),
        "IGRs": summ.height,
    }
    for c in st.CLASSES:
        row[f"{st.CLASS_NAMES[c]} IGRs"] = summ.filter(pl.col("pclass") == c).height
    for col, c in EXTRA_ALL.items():
        row[col] = summ.filter(pl.col("pclass") == c).height
    row["Genomes removed by upstream QC"] = qc_removed.filter(
        pl.col("Groups") == g
    ).height
    rows.append(row)

    for s in SCOPES:
        df = st.load_input(g, s)
        tx = {taxid.get(a) for a in df["AN"].unique()}
        taxa_all[s].update(tx)
        pooled[s].append(df)
        rows.append({"Dataset": st.long_label(g), "Scope": s} | stats(df, len(tx)))
    print(f"{g} done")

for s in SCOPES:
    rows.append(
        {"Dataset": "Overall", "Scope": s}
        | stats(pl.concat(pooled[s]), len(taxa_all[s]))
    )
overall_all = {
    "Dataset": "Overall",
    "Scope": "all extracted",
    "Genomes": sum(r["Genomes"] for r in rows if r["Scope"] == "all extracted"),
    "Taxa": len(taxa_all["all extracted"]),
    "IGRs": sum(r["IGRs"] for r in rows if r["Scope"] == "all extracted"),
}
for k in [f"{st.CLASS_NAMES[c]} IGRs" for c in st.CLASSES] + [
    *EXTRA_ALL,
    "Genomes removed by upstream QC",
]:
    overall_all[k] = sum(
        r[k]
        for r in rows
        if r["Scope"] == "all extracted" and r["Dataset"] != "Overall"
    )
rows.append(overall_all)

order = {"all extracted": 0, "seed1": 1, "unfiltered": 2}
labels = [st.long_label(g) for g in st.GROUPS] + ["Overall"]
overview = (
    pl.DataFrame(rows, infer_schema_length=None)
    .with_columns(
        pl.col("Dataset")
        .replace_strict({label: i for i, label in enumerate(labels)})
        .alias("_d"),
        pl.col("Scope").replace_strict(order).alias("_s"),
    )
    .sort("_d", "_s")
    .drop("_d", "_s")
)
st.save_table(overview, "st_dataset_overview")
st.show(overview.filter(pl.col("Scope") == "seed1"))
