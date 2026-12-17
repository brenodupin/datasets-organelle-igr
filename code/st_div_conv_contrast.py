# %% [markdown]
# # Divergent vs convergent contrast (R1.3)
#
# Per dataset (seed 1), the divergent/convergent length ratio of the Figure 2 ("both") model, with its 95% CrI and
# P(divergent > convergent), from `brms_type_length/brms_contrast_row.tsv` (the `both` row).

# %%
import polars as pl

import _style as st


# %%
def contrast_direction(lo, hi):
    if lo is None or hi is None:
        return None
    if lo > 1.0:
        return "divergent longer"
    if hi < 1.0:
        return "convergent longer"
    return "n.s."


rows = []
for g in st.GROUPS:
    r = st.read_row(st.run_dir(g, "seed1") / "brms_contrast_row.tsv", model="both")
    rows.append(
        {
            "Dataset": st.long_label(g),
            "IGRs": r["N_regions"],
            "Divergent/convergent length ratio (95% CrI)": st.fmt_ci(
                r["ratio_div_over_conv"], r["ratio_lo"], r["ratio_hi"], 3
            ),
            "P(divergent > convergent)": st.fmt_p(r["P_div_gt_conv"]),
            "Direction": contrast_direction(r["ratio_lo"], r["ratio_hi"]),
        }
    )

div_conv = pl.DataFrame(rows)
st.save_table(div_conv, "st_div_conv_contrast")
display(div_conv)
