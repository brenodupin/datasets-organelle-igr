# %% [markdown]
# # Posterior predictive checks (Minor 5)
#
# Observed vs posterior-predictive log10 IGR length, per polarity class, for the Figure 2 ("both") model
# and the distributional sigma model (`sigma ~ polarity_3bin`), side by side.
# Reads the raw draws written by `scripts/04_brms_ppc.sh` (`<g>/brms_ppc/`): a stratified sample of IGRs
# (`ppc_rows.tsv`) and the simulated log10 lengths of each draw (`ppc_yrep_*.tsv.gz`, one column per draw).
#
# Each panel: observed density (line) and the 95% pointwise band of the simulated densities, per class.
# Densities are histograms on a shared grid, lightly smoothed with a Gaussian kernel.

# %%
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import polars as pl

import _style as st

# %%
#### SETTINGS ####
PPC_FOLDER = "brms_ppc"
MODELS = {"both": "Figure 2 model", "sigma": "sigma ~ polarity model"}
N_BINS = 120
SMOOTH_BINS = 1.5  # Gaussian smoothing, sd in bins (0 = none)
CLASS_COLORS = {"same": st.COLOR_SAME, "conv": st.COLOR_CONV, "div": st.COLOR_DIV}
CLASS_NAMES = {"same": "Same-polarity", "conv": "Convergent", "div": "Divergent"}
##################

# %%
# Data check
for g in st.GROUPS:
    d = st.BASE / g / PPC_FOLDER
    files = ["ppc_rows.tsv"] + [f"ppc_yrep_{m}.tsv.gz" for m in MODELS]
    missing = [f for f in files if not (d / f).exists()]
    print(f"{g:16s} {'ok' if not missing else 'MISSING ' + ', '.join(missing)}")


# %%
def kernel(sd):
    if sd <= 0:
        return np.array([1.0])
    x = np.arange(-int(4 * sd) - 1, int(4 * sd) + 2)
    k = np.exp(-0.5 * (x / sd) ** 2)
    return k / k.sum()


K = kernel(SMOOTH_BINS)


def density(values, edges):
    h, _ = np.histogram(values, bins=edges, density=True)
    return np.convolve(h, K, mode="same")


PPC = {}
for g in st.GROUPS:
    d = st.BASE / g / PPC_FOLDER
    rows = pl.read_csv(d / "ppc_rows.tsv", separator="\t", infer_schema_length=10000)
    obs = rows["log10_igr_len"].to_numpy()
    pol = rows["polarity_3bin"].to_numpy()
    yrep = {
        m: pl.read_csv(d / f"ppc_yrep_{m}.tsv.gz", separator="\t").to_numpy()
        for m in MODELS
    }
    for m, y in yrep.items():
        if y.shape[0] != len(obs):
            raise ValueError(
                f"{g}: ppc_yrep_{m} has {y.shape[0]} rows, ppc_rows.tsv has {len(obs)}"
            )

    lo = min(obs.min(), *(np.quantile(y, 0.001) for y in yrep.values()))
    hi = max(obs.max(), *(np.quantile(y, 0.999) for y in yrep.values()))
    edges = np.linspace(lo, hi, N_BINS + 1)
    mids = (edges[:-1] + edges[1:]) / 2

    out = {"x": mids, "n": {c: int((pol == c).sum()) for c in CLASS_COLORS}}
    for m, y in yrep.items():
        for c in CLASS_COLORS:
            sel = pol == c
            if not sel.any():
                continue
            sims = np.array([density(y[sel, j], edges) for j in range(y.shape[1])])
            out[(m, c)] = dict(
                obs=density(obs[sel], edges),
                lo=np.quantile(sims, 0.025, axis=0),
                hi=np.quantile(sims, 0.975, axis=0),
                med=np.median(sims, axis=0),
            )
    PPC[g] = out
    print(f"{g:16s} sampled IGRs per class: {out['n']}  draws: {yrep['both'].shape[1]}")

# %%
fig, axes = plt.subplots(
    len(st.GROUPS), len(MODELS), figsize=(12, 3 * len(st.GROUPS)), dpi=300, sharex="row"
)

for i, g in enumerate(st.GROUPS):
    for j, m in enumerate(MODELS):
        ax = axes[i, j]
        p = PPC[g]
        for c, color in CLASS_COLORS.items():
            if (m, c) not in p:
                continue
            v = p[(m, c)]
            ax.fill_between(p["x"], v["lo"], v["hi"], color=color, alpha=0.25, lw=0)
            ax.plot(p["x"], v["obs"], color=color, lw=1.5)
        ax.grid(alpha=0.2)
        if i == 0:
            ax.set_title(MODELS[m], fontsize=13)
        if j == 0:
            ax.set_ylabel(f"{st.long_label(g)}\nDensity", fontsize=11)
        if i == len(st.GROUPS) - 1:
            ax.set_xlabel(r"$\log_{10}$ IGR length (bp)", fontsize=12)

handles = [
    mpatches.Patch(color=c, alpha=0.25, label=f"{CLASS_NAMES[k]}: simulated (95% band)")
    for k, c in CLASS_COLORS.items()
]
handles += [
    plt.Line2D([], [], color=c, lw=1.5, label=f"{CLASS_NAMES[k]}: observed")
    for k, c in CLASS_COLORS.items()
]
fig.legend(
    handles=handles,
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, -0.03),
    fontsize=11,
)
fig.tight_layout(rect=(0, 0.02, 1, 1))

# %%
st.save_figure(fig, "sf_ppc", "seed1")
