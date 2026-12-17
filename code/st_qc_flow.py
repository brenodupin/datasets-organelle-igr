# %% [markdown]
# # QC flow: genomes and IGRs removed at each step (R2.7)
#
# Steps are applied in order, and each IGR is counted at the first step that removes it:
# 1. upstream QC (genome records removed: `QC_ANS_removed.tsv`)
# 2. genomes in `<g>.tsv` with no extracted IGR
# 3. terminal IGRs (`T`, ends of linear records)
# 4. unknown-strand IGRs (`?`)
# 5. zero-length IGRs (abutting genes)
# 6. genomes without ≥ 1 same, ≥ 1 convergent and ≥ 1 divergent IGR
# 7. one genome per genus (seed 1)
#
# After step 6 the IGRs must equal the unfiltered `brms_input.tsv`, and after step 7 the seed 1 one (checked by `(AN, ID)`;
# the notebook stops on a mismatch, which would mean these steps differ from `02_prepare_brms`).

# %%
import polars as pl

import _style as st

# %%
qc_removed = pl.read_csv(
    st.CODE_DIR / "QC_ANS_removed.tsv", separator="\t", schema_overrides={"AN": pl.Utf8}
)


def ids(df):
    return set(zip(df["AN"], df["ID"]))


rows = []
for g in st.GROUPS:
    summ = st.load_summary(g)
    ans = set(st.load_genomes(g)["AN"])
    reps = st.load_reps(g)
    steps = [
        (
            "Upstream QC (genome records)",
            qc_removed.filter(pl.col("Groups") == g).height,
            None,
        )
    ]
    steps.append(("No IGR extracted", len(ans - set(summ["AN"])), 0))

    cur = summ.filter(pl.col("AN").is_in(list(ans)))
    for label, cond in (
        ("Terminal IGRs (linear records)", pl.col("pclass") == "terminal"),
        ("Unknown-strand IGRs", pl.col("pclass") == "unknown_strand"),
        ("Zero-length IGRs", pl.col("Length") == 0),
    ):
        g0 = cur["AN"].n_unique()
        n_rm = cur.filter(cond).height
        cur = cur.filter(~cond)
        steps.append((label, g0 - cur["AN"].n_unique(), n_rm))

    present = cur.group_by("AN").agg(
        *[(pl.col("pclass") == c).sum().alias(c) for c in st.CLASSES]
    )
    keep = present.filter(pl.all_horizontal([pl.col(c) > 0 for c in st.CLASSES]))[
        "AN"
    ].to_list()
    g0, n0 = cur["AN"].n_unique(), cur.height
    cur = cur.filter(pl.col("AN").is_in(keep))
    steps.append(
        ("Genomes lacking a polarity class", g0 - cur["AN"].n_unique(), n0 - cur.height)
    )
    unf = cur

    if reps is None:
        raise FileNotFoundError(f"{g}: genus_representatives.tsv not found")
    g0, n0 = cur["AN"].n_unique(), cur.height
    cur = cur.filter(pl.col("AN").is_in(list(reps)))
    steps.append(
        ("One genome per genus (seed 1)", g0 - cur["AN"].n_unique(), n0 - cur.height)
    )

    for scope, df in (("unfiltered", unf), ("seed1", cur)):
        ref = st.load_input(g, scope)
        if ids(ref) != ids(df):
            raise ValueError(
                f"{g}: QC flow does not reproduce the {scope} brms_input.tsv "
                f"({len(ids(df) - ids(ref))} IGRs only here, {len(ids(ref) - ids(df))} only in the input)"
            )

    for i, (label, g_rm, i_rm) in enumerate(steps, start=1):
        rows.append(
            {
                "Dataset": st.long_label(g),
                "Step": i,
                "Filter": label,
                "Genomes removed": g_rm,
                "IGRs removed": i_rm,
            }
        )
    for label, df in (
        ("Remaining: all genomes (unfiltered models)", unf),
        ("Remaining: seed 1 (main models)", cur),
    ):
        rows.append(
            {
                "Dataset": st.long_label(g),
                "Step": None,
                "Filter": label,
                "Genomes remaining": df["AN"].n_unique(),
                "IGRs remaining": df.height,
            }
        )
    print(f"{g}: flow reproduces both brms_input.tsv files")

qc_flow = pl.DataFrame(rows, infer_schema_length=None)
st.save_table(qc_flow, "st_qc_flow")
display(qc_flow)
