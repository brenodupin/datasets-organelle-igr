# %% [markdown]
# # Plastid vs mitochondrial divergent/convergent contrasts (R2.8, quick version)
#
# **The formal R2.8 test is the combined interaction model in `brms_combined/`.** This table is its bridge: posterior
# contrasts between the separate per-dataset fits of the Figure 2 ("both") model, computed by `st_organelle_contrasts.R`
# from the draws (separate fits are independent, so draws are randomly paired and subtracted).
#
# Δ = log10(div/conv)_plastid − log10(div/conv)_mito; ratio = 10^Δ = (div/conv in plastids) / (div/conv in mitochondria).
# Contrasts: the three paired lineages (plastid vs mitochondrion of the same lineage) and two pooled ones (mean of all
# plastid datasets vs all mitochondrial ones, and paired lineages only). Two variants:
# - `seed1`: every dataset from `<g>/brms_type_length/brms_model_cache_both.rds`;
# - `ir_dedup`: the same mitochondrial fits, plastids from `<g>/brms_refits/ir_dedup/brms_model_cache_both.rds`.
#
# Reads every fit (slow for plants_plt and metazoans_mit). Raw R outputs go to `code/tables/`.

# %%
import subprocess

import polars as pl

import _style as st

# %%
#### SETTINGS ####
RUN_R = True  # False: only re-format the raw outputs of a previous run
##################
R_SCRIPT = st.CODE_DIR / "st_organelle_contrasts.R"
RAW = st.CODE_DIR / "tables"
RAW.mkdir(exist_ok=True)
PREFIX = RAW / "st_organelle_contrasts"
PLASTIDS = [g for g in st.GROUPS if g.endswith("_plt")]
VARIANTS = {
    "seed1": lambda g: st.BASE / g / "brms_type_length",
    "ir_dedup": lambda g: st.BASE
    / g
    / ("brms_refits/ir_dedup" if g in PLASTIDS else "brms_type_length"),
}

# %%
if RUN_R:
    man = []
    for variant, folder in VARIANTS.items():
        for g in st.GROUPS:
            lineage, organelle = g.rsplit("_", 1)
            rds = folder(g) / "brms_model_cache_both.rds"
            if rds.exists():
                man.append(
                    dict(
                        model=variant,
                        group=g,
                        lineage=lineage,
                        organelle=organelle,
                        rds=str(rds),
                    )
                )
            else:
                print(f"missing {variant} fit for {g}: {rds}")
    manifest = pl.DataFrame(man)
    manifest_path = RAW / "st_organelle_contrasts_manifest.tsv"
    manifest.write_csv(manifest_path, separator="\t")
    print(
        f"{manifest.height} fits listed ({manifest['rds'].n_unique()} distinct files)"
    )
    res = subprocess.run(
        ["Rscript", str(R_SCRIPT), str(manifest_path), str(PREFIX)],
        capture_output=True,
        text=True,
    )
    print(res.stderr[-3000:])
    if res.returncode != 0:
        raise RuntimeError("st_organelle_contrasts.R failed; see the log above")

# %%
per_ds = pl.read_csv(f"{PREFIX}_per_dataset.tsv", separator="\t")
contr = pl.read_csv(f"{PREFIX}_contrasts.tsv", separator="\t")

# Check: per-dataset div/conv from the draws vs each fit's brms_contrast_row.tsv (should match to ~1%)
chk = []
for r in per_ds.iter_rows(named=True):
    ref = st.read_row(
        VARIANTS[r["model"]](r["group"]) / "brms_contrast_row.tsv", model="both"
    )
    if ref is not None:
        chk.append(
            dict(
                variant=r["model"],
                group=r["group"],
                from_draws=r["fold_div_over_conv"],
                contrast_row=ref["ratio_div_over_conv"],
                pct_diff=100
                * (r["fold_div_over_conv"] / ref["ratio_div_over_conv"] - 1),
            )
        )
chk = pl.DataFrame(chk)
display(chk)
if chk.height and (chk["pct_diff"].abs() > 1).any():
    print(
        "WARNING: some per-dataset div/conv medians differ from brms_contrast_row.tsv by > 1%"
    )

table = pl.DataFrame(
    [
        {
            "Variant": r["model"],
            "Contrast": r["contrast"],
            "Complete": r["complete"],
            "Plastid/mitochondrial div/conv ratio (95% CrI)": st.fmt_ci(
                r["ratio"], r["ratio_lo"], r["ratio_hi"]
            ),
            "P(plastid > mitochondrial)": st.fmt_p(r["P_plastid_gt_mito"]),
            "Draws": r["n_draws"],
        }
        for r in contr.iter_rows(named=True)
    ]
)
st.save_table(table, "st_organelle_contrasts")
display(table)
