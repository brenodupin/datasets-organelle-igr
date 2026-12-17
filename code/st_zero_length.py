# %% [markdown]
# # Zero-length IGRs (R2.2)
#
# Abutting gene pairs (IGR length 0) per dataset and polarity class, among all extracted IGRs (`all extracted`) and within
# the seed 1 genomes (`seed1`). They are excluded from the main models and floored at 1 bp in the `floor_1bp` refit.
# Overlapping genes produce no IGR at all (TIGRE merges them before extraction) and are not counted here.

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
display(zero_length)
