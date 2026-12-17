# %% [markdown]
# # Model comparison: polarity-only, +length, +type, +both
#
# Per dataset (seed 1), the convergent/same and divergent/same folds (95% CrI) of the four models, and the k-fold
# comparison of the three covariate models (difference in expected log predictive density from the best model, and its SE).
# - Folds, N and the ELPD difference: `brms_polarity/brms_polarity_row.tsv` and `brms_type_length/brms_type_length_row.tsv`
#   (ELPD difference = `kfold_elpd` − the best `kfold_elpd`).
# - SE of the ELPD difference: not in the TSV (it needs pointwise ELPDs), so it is read from the k-fold block of
#   `brms_type_length.txt` by row label (`m_len`, `m_type`, `m_both`). The block's `elpd_diff` must match the TSV-derived
#   value (it is rounded to 0.1), otherwise the notebook stops: the `.txt` would be from another run.

# %%
import re

import polars as pl

import _style as st

# %%
MODELS = {  # predictor_type in the TSV -> (k-fold row label in the .txt, table label)
    "gene_length": ("m_len", "Polarity + maximum flanking-gene length"),
    "gene_type": ("m_type", "Polarity + flanking-gene type"),
    "both": ("m_both", "Polarity + length + type"),
}
KFOLD_TOL = 0.05 + 1e-9  # .txt values are rounded to 0.1


def kfold_from_txt(path):
    """{row label: (elpd_diff, se_diff)} from the k-fold block of brms_type_length.txt."""
    out, in_block = {}, False
    for line in path.read_text().splitlines():
        if line.strip().startswith("--- K-fold"):
            in_block = True
            continue
        if in_block and line.strip().startswith("---"):
            break
        m = (
            re.match(r"^\s*(m_len|m_type|m_both)\s+(-?[\d.]+)\s+(-?[\d.]+)", line)
            if in_block
            else None
        )
        if m:
            out[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    if set(out) != {v[0] for v in MODELS.values()}:
        raise ValueError(f"{path}: k-fold rows found: {sorted(out)}")
    return out


# %%
rows = []
for g in st.GROUPS:
    d = st.BASE / g
    pol = st.read_row(d / "brms_polarity" / "brms_polarity_row.tsv")
    tl = pl.read_csv(
        d / "brms_type_length" / "brms_type_length_row.tsv",
        separator="\t",
        null_values=["NA", "NaN"],
        infer_schema_length=None,
    )
    kf = kfold_from_txt(d / "brms_type_length" / "brms_type_length.txt")
    best = tl["kfold_elpd"].max()

    def fold_cols(r):
        return {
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
        }

    rows.append(
        {
            "Dataset": st.long_label(g),
            "Model": "Polarity only",
            "IGRs": pol["N_regions"],
        }
        | fold_cols(pol)
        | {"ELPD difference": None, "SE of ELPD difference": None}
    )
    for ptype, (label, name) in MODELS.items():
        r = tl.filter(pl.col("predictor_type") == ptype).row(0, named=True)
        diff = r["kfold_elpd"] - best
        txt_diff, se_diff = kf[label]
        if abs(diff - txt_diff) > KFOLD_TOL:
            raise ValueError(
                f"{g} {label}: elpd_diff {diff:.2f} (TSV) vs {txt_diff} (.txt)"
            )
        rows.append(
            {"Dataset": st.long_label(g), "Model": name, "IGRs": r["N_regions"]}
            | fold_cols(r)
            | {"ELPD difference": round(diff, 1), "SE of ELPD difference": se_diff}
        )
    print(f"{g}: k-fold .txt consistent with the TSV")

model_comparison = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(model_comparison, "st_model_comparison")
display(model_comparison)
