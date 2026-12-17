# %% [markdown]
# # Robustness refits (R2.1a, R2.1b, R2.2, R2.7)
#
# The numbers behind `sf_refits_forest`: per dataset × run, genomes and IGRs fitted, and the convergent/same,
# divergent/same and divergent/convergent folds (95% CrI).
# - `main`: `<g>/brms_type_length/`; refits: `<g>/brms_refits/<run>/`.
# - Folds: `brms_type_length_row.tsv`, `both` row; div/conv: `brms_contrast_row.tsv`, `both` row.
# - `gene_gene_only` was fitted with the polarity model only (`brms_polarity_row.tsv`), which has no div/conv.
# A run that is not found is listed as missing.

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
##################


def run_folder(g, run):
    return st.BASE / g / ("brms_type_length" if run == "main" else f"brms_refits/{run}")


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
        )

print(f"missing runs ({len(missing)}): {missing if missing else 'none'}")
refits = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(refits, "st_refits")
st.show(refits)
