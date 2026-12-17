# %% [markdown]
# # Zero-length IGRs
#
# **Inputs** (`<g>` = each of the 8 datasets, e.g. `plants_plt/`)
# - `<g>/<g>_summary_igr.tsv`: every extracted IGR (`scripts/01_prepare_igr.sh`)
# - `<g>/brms_type_length/genus_representatives.tsv`: seed 1 genomes (`scripts/02_prepare_brms`)
#
# **Outputs** (`code/`)
# - `st_zero_length.tsv`

# %%
import polars as pl

import _style as st

# %%
rows = []
for scope in ("all extracted", "seed1"):
    for g in st.GROUPS:
        s = st.load_summary(g)
        if scope == "seed1":
            s = s.filter(pl.col("AN").is_in(list(st.load_reps(g))))
        row = {"Dataset": st.long_label(g), "Scope": scope}
        for c in st.CLASSES:
            sub = s.filter(pl.col("pclass") == c)
            n0 = (sub["Length"] == 0).sum()
            row[f"{st.CLASS_NAMES[c]} IGRs"] = sub.height
            row[f"{st.CLASS_NAMES[c]}: zero-length, n (%)"] = (
                f"{n0:,} ({100 * n0 / sub.height:.1f}%)" if sub.height else None
            )
        rows.append(row)

zero_length = pl.DataFrame(rows)
st.save_table(zero_length, "st_zero_length")
st.show(zero_length)
