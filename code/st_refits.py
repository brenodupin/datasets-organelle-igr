# %% [markdown]
# # Robustness refits
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/brms_type_length/`: main run (`scripts/02_prepare_brms`, `scripts/03_run_brms.sh`)
# - `<g>/brms_polarity/`: polarity-only model on the main data (`scripts/03_run_brms.sh`)
# - `<g>/brms_refits/<run>/`: refits (`scripts/02a_refits`, `scripts/03a_refits.sh`)
# - from each run folder: `brms_type_length_row.tsv` and `brms_contrast_row.tsv` (`both` rows),
#   `brms_polarity_row.tsv` and `brms_polarity_contrast_row.tsv`
#   (polarity-only models; `code/st_polarity_contrasts.R`), `brms_input.tsv` (genome counts)
# - `<g>/brms_type_length/brms_input.tsv`: top-1% columns
#
# **Outputs** (`code/`)
# - `st_refits.tsv`

# %%
import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUNS = {
    "main": "Main analysis",
    "drop_longest": "Longest IGR per genome removed",
    "drop_top1pct": "Longest 1% of IGRs removed",
    "floor_1bp": "Zero-length IGRs (abutting genes) set to 1 bp",
    "ir_dedup": "Inverted repeat counted once (plastids)",
    "main_polarity": "Main analysis, polarity-only model",
    "gene_gene_only": "Gene–gene pairs only, polarity-only model",
}
# main_polarity is the like-for-like reference for gene_gene_only
POLARITY_ONLY = {"main_polarity", "gene_gene_only"}
FOLDERS = {"main": "brms_type_length", "main_polarity": "brms_polarity"}
TOP_RUN = "drop_top1pct"
TOP_QUANTILE = 0.99
##################


def run_folder(g, run):
    return st.BASE / g / FOLDERS.get(run, f"brms_refits/{run}")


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
rows, missing, n_igrs = [], [], {}
for g in st.GROUPS:
    for run, label in RUNS.items():
        if run == "ir_dedup" and not g.endswith("_plt"):
            continue
        d = run_folder(g, run)
        if run in POLARITY_ONLY:
            r = st.read_row(d / "brms_polarity_row.tsv")
            c = st.read_row(d / "brms_polarity_contrast_row.tsv")
            if r is not None and c is None:
                print(
                    f"WARNING {g} {run}: no brms_polarity_contrast_row.tsv, "
                    "run code/st_polarity_contrasts.R"
                )
        else:
            r = st.read_row(d / "brms_type_length_row.tsv", predictor_type="both")
            c = st.read_row(d / "brms_contrast_row.tsv", model="both")
        inp = d / "brms_input.tsv"
        if r is None:
            missing.append((g, run))
            continue
        n_igrs[g, run] = r["N_regions"]
        if c is not None and c["N_regions"] != r["N_regions"]:
            raise ValueError(
                f"{g} {run}: contrast row has {c['N_regions']:,} IGRs, "
                f"results row has {r['N_regions']:,}"
            )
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

for g in st.GROUPS:
    a, b = n_igrs.get((g, "main")), n_igrs.get((g, "main_polarity"))
    if None not in (a, b) and a != b:
        raise ValueError(f"{g}: main has {a:,} IGRs, polarity-only model has {b:,}")

print(f"missing runs ({len(missing)}): {missing if missing else 'none'}")
refits = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(refits, "st_refits")
st.show(refits)
