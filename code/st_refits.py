# %% [markdown]
# # Robustness refits (R2.1a, R2.1b, R2.2, R2.7)
#
# The numbers behind `sf_refits_forest`: per dataset × run, genomes and IGRs fitted, and the convergent/same,
# divergent/same and divergent/convergent folds (95% CrI).
# - `main`: `<g>/brms_type_length/`; refits: `<g>/brms_refits/<run>/`.
# - Folds: `brms_type_length_row.tsv`, `both` row; div/conv: `brms_contrast_row.tsv`, `both` row.
# - `gene_gene_only` was fitted with the polarity model only (`brms_polarity_row.tsv`), which has no div/conv.
# A run that is not found is listed as missing.
#
# Top-1% columns (R2.1c), on the `drop_top1pct` rows only, from the seed 1 fitted IGRs of the main run:
# - the cutoff (the dataset's 99th percentile of IGR length, linear interpolation: the `drop_top1pct` cutoff) and the
#   % of all intergenic bp held by IGRs above it;
# - for class c ∈ {convergent, divergent, opposite}, the **share of the excess length from the top 1%**
#   = 1 − E_c(without top 1%) / E_c(all), with E_c = ΣL_c − n_c × mean(L_same): the bp beyond what the same number of
#   same-polarity IGRs would take. 0: no IGR of c in the top 1%. Negative: E_c grows once the top 1% is removed.
#   `-`: c has no excess to begin with.

# %%
import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUNS = {
    "main": "Main (seed 1)",
    "drop_longest": "Longest IGR per genome removed",
    "drop_top1pct": "Top 1% of IGRs removed",
    "gene_gene_only": "Gene-gene pairs only (polarity-only model)",
    "floor_1bp": "Zero-length IGRs floored at 1 bp",
    "ir_dedup": "Plastid IR IGRs counted once",
}
POLARITY_ONLY = {"gene_gene_only"}
TOP_RUN = "drop_top1pct"
TOP_QUANTILE = 0.99
##################


def run_folder(g, run):
    return st.BASE / g / ("brms_type_length" if run == "main" else f"brms_refits/{run}")


def excess(df, cls):
    """E_c = sum of L_c - n_c * mean(L_same); cls = conv, div or opposite."""
    test = (
        pl.col("polarity_3bin") != "same"
        if cls == "opposite"
        else pl.col("polarity_3bin") == cls
    )
    mean_same = df.filter(pl.col("polarity_3bin") == "same")["igr_len"].mean()
    sub = df.filter(test)
    return sub["igr_len"].sum() - sub.height * mean_same


def top1_columns(g):
    """Top-1% columns of one dataset, and the number of IGRs left without the top 1%."""
    df = st.load_input(g, "seed1")
    cut = df["igr_len"].quantile(TOP_QUANTILE, interpolation="linear")
    top = df.filter(pl.col("igr_len") > cut)
    rest = df.filter(pl.col("igr_len") <= cut)
    out = {
        "Top-1% cutoff (bp)": round(cut, 1),
        "Intergenic bp in top 1% (%)": round(
            100 * top["igr_len"].sum() / df["igr_len"].sum(), 1
        ),
    }
    for cls in ("conv", "div", "opposite"):
        e_all, e_rest = excess(df, cls), excess(rest, cls)
        sh = None if e_all <= 0 else 1 - e_rest / e_all
        out[f"{st.CLASS_NAMES[cls]}: share of excess from top 1%"] = st.fmt_num(sh, 3)
    return out, rest.height


# %%
rows, missing = [], []
for g in st.GROUPS:
    for run, label in RUNS.items():
        if run == "ir_dedup" and not g.endswith("_plt"):
            continue
        d = run_folder(g, run)
        if run in POLARITY_ONLY:
            r, c = st.read_row(d / "brms_polarity_row.tsv"), None
        else:
            r = st.read_row(d / "brms_type_length_row.tsv", predictor_type="both")
            c = st.read_row(d / "brms_contrast_row.tsv", model="both")
        inp = d / "brms_input.tsv"
        if r is None:
            missing.append((g, run))
            continue
        genomes = (
            pl.read_csv(inp, separator="\t", columns=["AN"])["AN"].n_unique()
            if inp.exists()
            else None
        )
        top_cols = {}
        if run == TOP_RUN:
            top_cols, n_rest = top1_columns(g)
            if n_rest != r["N_regions"]:
                print(
                    f"WARNING {g}: {n_rest} IGRs at or below the top-1% cutoff, "
                    f"but the {TOP_RUN} refit has {r['N_regions']}"
                )
        rows.append(
            {
                "Dataset": st.long_label(g),
                "Run": label,
                "Genomes": genomes,
                "IGRs": r["N_regions"],
                "Convergent/same fold (95% CrI)": st.fmt_ci(
                    r["fold_convergent_over_same"],
                    r["fold_convergent_lo"],
                    r["fold_convergent_hi"],
                ),
                "Divergent/same fold (95% CrI)": st.fmt_ci(
                    r["fold_divergent_over_same"],
                    r["fold_divergent_lo"],
                    r["fold_divergent_hi"],
                ),
                "Divergent/convergent ratio (95% CrI)": (
                    None
                    if c is None
                    else st.fmt_ci(
                        c["ratio_div_over_conv"], c["ratio_lo"], c["ratio_hi"]
                    )
                ),
            }
            | top_cols
        )

print(f"missing runs ({len(missing)}): {missing if missing else 'none'}")
refits = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(refits, "st_refits")
st.show(refits)
