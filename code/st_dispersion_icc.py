# %% [markdown]
# # Dispersion and ICC (R2.6)
#
# Per dataset (seed 1), from `brms_type_length/brms_sigma_icc_row.tsv`:
# - residual-SD ratios of convergent and divergent vs same-polarity IGRs from the distributional model
#   (`sigma ~ polarity_3bin`), with the direction of the 95% CrI (increased / decreased / n.s.), and the baseline SD;
# - ICC_taxon (share of variance from the taxon effect) of the +length, +type and +both models.

# %%
import polars as pl

import _style as st


# %%
def direction(lo, hi):
    if lo is None or hi is None:
        return None
    if lo > 1.0:
        return "increased"
    if hi < 1.0:
        return "decreased"
    return "n.s."


rows = []
for g in st.GROUPS:
    r = st.read_row(st.run_dir(g, "seed1") / "brms_sigma_icc_row.tsv")
    rows.append(
        {
            "Dataset": st.long_label(g),
            "IGRs": r["N_regions"],
            "Taxa": r["N_taxa"],
            "SD ratio, convergent/same (95% CrI)": st.fmt_ci(
                r["sigma_ratio_conv"],
                r["sigma_ratio_conv_lo"],
                r["sigma_ratio_conv_hi"],
                3,
            ),
            "Convergent dispersion": direction(
                r["sigma_ratio_conv_lo"], r["sigma_ratio_conv_hi"]
            ),
            "SD ratio, divergent/same (95% CrI)": st.fmt_ci(
                r["sigma_ratio_div"],
                r["sigma_ratio_div_lo"],
                r["sigma_ratio_div_hi"],
                3,
            ),
            "Divergent dispersion": direction(
                r["sigma_ratio_div_lo"], r["sigma_ratio_div_hi"]
            ),
            "Baseline SD (log10)": st.fmt_num(r["sigma_baseline_sd"], 3),
            "ICC_taxon, +length (95% CrI)": st.fmt_ci(
                r["icc_len_median"], r["icc_len_lo"], r["icc_len_hi"], 3
            ),
            "ICC_taxon, +type (95% CrI)": st.fmt_ci(
                r["icc_type_median"], r["icc_type_lo"], r["icc_type_hi"], 3
            ),
            "ICC_taxon, +both (95% CrI)": st.fmt_ci(
                r["icc_both_median"], r["icc_both_lo"], r["icc_both_hi"], 3
            ),
        }
    )

dispersion_icc = pl.DataFrame(rows)
st.save_table(dispersion_icc, "st_dispersion_icc")
display(dispersion_icc)
