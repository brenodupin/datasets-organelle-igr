# %% [markdown]
# # Zero-length IGRs (abutting genes)
#
# A zero-length IGR is a junction between two genes that abut (0 bp apart). Overlapping features are
# merged by `tigre clean` before extraction, so they give no IGR and are not counted here.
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
def columns(c, n, n0):
    return {
        f"{st.CLASS_NAMES[c]} IGRs": n,
        f"{st.CLASS_NAMES[c]}: zero-length, n (%)": (
            f"{n0:,} ({100 * n0 / n:.1f}%)" if n else None
        ),
    }


rows = []
for scope in ("all extracted", "seed1"):
    total = {c: [0, 0] for c in st.CLASSES}  # class -> [IGRs, zero-length IGRs]
    for g in st.GROUPS:
        s = st.load_summary(g)
        if scope == "seed1":
            s = s.filter(pl.col("AN").is_in(list(st.load_reps(g))))
        row = {"Dataset": st.long_label(g), "Scope": scope}
        for c in st.CLASSES:
            sub = s.filter(pl.col("pclass") == c)
            n0 = (sub["Length"] == 0).sum()
            row |= columns(c, sub.height, n0)
            total[c][0] += sub.height
            total[c][1] += n0
        rows.append(row)
    overall = {"Dataset": "Overall", "Scope": scope}
    for c, (n, n0) in total.items():
        overall |= columns(c, n, n0)
    rows.append(overall)

zero_length = pl.DataFrame(rows)
st.save_table(zero_length, "st_zero_length")
st.show(zero_length)
