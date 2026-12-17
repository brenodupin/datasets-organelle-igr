# %% [markdown]
# # Share of the excess opposite-polarity length from the top 1% of IGRs (R2.1c)
#
# Per dataset (fitted IGRs; seed 1 and unfiltered), for class c ∈ {convergent, divergent, opposite}:
# - **excess length** E_c = ΣL_c − n_c × mean(L_same): the bp beyond what the same number of same-polarity IGRs would take;
# - **count-share excess** E′_c = ΣL_c − n_c × (ΣL_all / n_all): beyond the class's share of IGRs (the Figure 1B logic);
# - **share from the top 1%** = 1 − E(without top 1%) / E(all), with the top 1% = IGRs above the dataset's 99th percentile
#   (linear interpolation, the `drop_top1pct` cutoff).
#
# A share of 0: the class has no IGR in the top 1%. Negative: its excess grows once the top 1% is removed (the reference
# shrinks more than the class). `-`: the class has no excess to begin with.
# Also: the cutoff in bp, the % of all intergenic bp in the top 1%, and the polarity mix of the top 1%.

# %%
import polars as pl

import _style as st

# %%
TOP_QUANTILE = 0.99
SCOPES = ["seed1", "unfiltered"]
TEST = {
    "conv": pl.col("polarity_3bin") == "conv",
    "div": pl.col("polarity_3bin") == "div",
    "opposite": pl.col("polarity_3bin") != "same",
}


def excess(df, cls):
    mean_same = df.filter(pl.col("polarity_3bin") == "same")["igr_len"].mean()
    sub = df.filter(TEST[cls])
    n_c, l_c = sub.height, sub["igr_len"].sum()
    return l_c - n_c * mean_same, l_c - n_c * df["igr_len"].sum() / df.height


def share(e_all, e_wo):
    return None if e_all is None or e_all <= 0 else 1 - e_wo / e_all


# %%
rows = []
for s in SCOPES:
    for g in st.GROUPS:
        df = st.load_input(g, s)
        cut = df["igr_len"].quantile(TOP_QUANTILE, interpolation="linear")
        top = df.filter(pl.col("igr_len") > cut)
        rest = df.filter(pl.col("igr_len") <= cut)
        row = {
            "Dataset": st.long_label(g),
            "Scope": s,
            "Top-1% cutoff (bp)": round(cut, 1),
            "IGRs in top 1%": top.height,
            "Intergenic bp in top 1% (%)": round(
                100 * top["igr_len"].sum() / df["igr_len"].sum(), 1
            ),
        }
        for c in st.CLASSES:
            row[f"Top 1% that is {st.CLASS_NAMES[c].lower()} (%)"] = round(
                100 * (top["polarity_3bin"] == c).sum() / max(top.height, 1), 1
            )
        for cls in ("conv", "div", "opposite"):
            ea, eas = excess(df, cls)
            ew, ews = excess(rest, cls)
            name = st.CLASS_NAMES[cls]
            row[f"{name}: excess (bp)"] = round(ea)
            row[f"{name}: share of excess from top 1%"] = st.fmt_num(share(ea, ew), 3)
            row[f"{name}: share of count-share excess from top 1%"] = st.fmt_num(
                share(eas, ews), 3
            )
        rows.append(row)

top1 = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(top1, "st_top1pct_share")
display(top1.filter(pl.col("Scope") == "seed1"))
