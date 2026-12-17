# %% [markdown]
# # Table 1: dataset composition and raw IGR length (main text; R2.3, Minor 6)
#
# Per dataset, seed 1 (one genome per genus, the data of every model): genomes, IGRs, median genome size,
# ICC_taxon of the Figure 2 ("both") model, and the median (IQR) length in bp of same-polarity, convergent
# and divergent IGRs. All from the fitted IGRs (`<g>/brms_type_length/brms_input.tsv`) and
# `<g>/brms_type_length/brms_sigma_icc_row.tsv`. Fuller version with all genomes: `st_dataset_overview`.

# %%
import polars as pl

import _style as st

# %%
rows = []
for g in st.GROUPS:
    df = st.load_input(g, "seed1")
    icc = st.read_row(st.run_dir(g, "seed1") / "brms_sigma_icc_row.tsv")
    if icc is None:
        raise FileNotFoundError(f"{g}: brms_sigma_icc_row.tsv not found")
    if icc["N_regions"] != df.height:
        raise ValueError(
            f"{g}: ICC row has {icc['N_regions']:,} IGRs, brms_input.tsv {df.height:,}"
        )

    row = {
        "Dataset": st.long_label(g),
        "Genomes": df["AN"].n_unique(),
        "IGRs": df.height,
        "Median genome size (bp)": int(df.unique("AN")["genome_length"].median()),
        "ICC_taxon (95% CrI)": st.fmt_ci(
            icc["icc_both_median"], icc["icc_both_lo"], icc["icc_both_hi"], 3
        ),
    }
    for c in st.CLASSES:
        x = df.filter(pl.col("polarity_3bin") == c)["igr_len"]
        row[f"{st.CLASS_NAMES[c]} IGR length, bp: median (IQR)"] = st.fmt_iqr(
            x.median(),
            x.quantile(0.25, interpolation="linear"),
            x.quantile(0.75, interpolation="linear"),
            digits=0,
        )
    rows.append(row)

table1 = pl.DataFrame(rows)
st.save_table(table1, "table1")
display(table1)
