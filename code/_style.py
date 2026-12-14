"""Shared settings and helpers for the figure notebooks in code/.

Every figure is built from the IGRs that were fitted, read from a run folder's
brms_input.tsv:
  seed1      = one genome per genus (main data, Figure 2 model): brms_type_length/
  unfiltered = all genomes (supplementary versions): brms_polarity_sensitivity_unfiltered/
"""

from pathlib import Path

import numpy as np
import polars as pl

CODE_DIR = Path(__file__).resolve().parent  # <repo>/code
BASE = CODE_DIR.parent  # <repo>: group folders

GROUPS = [
    # mitochondria
    "fungi_mit",
    "metazoans_mit",
    "plants_mit",
    "protists_mit",
    "green_algae_mit",
    # plastids
    "plants_plt",
    "protists_plt",
    "green_algae_plt",
]
N_MITO = sum(g.endswith("_mit") for g in GROUPS)
POSITIONS = list(range(1, len(GROUPS) + 1))
XLIM = (0.5, len(GROUPS) + 0.5)

LABELS = {
    "fungi_mit": "Fungi",
    "metazoans_mit": "Metazoans",
    "plants_mit": "Plants",
    "protists_mit": "Protists",
    "green_algae_mit": "Green algae",
    "plants_plt": "Plants",
    "protists_plt": "Protists",
    "green_algae_plt": "Green algae",
}

ORGANELLE = {g: "mitochondria" if g.endswith("_mit") else "plastids" for g in GROUPS}


def long_label(g):
    """e.g. 'Plants (plastids)'."""
    return f"{LABELS[g]} ({ORGANELLE[g]})"


SCOPES = {
    "seed1": "brms_type_length",
    "unfiltered": "brms_polarity_sensitivity_unfiltered",
}
FIG_SUFFIX = {"seed1": "", "unfiltered": "_unfiltered"}

POLARITY_2BIN = {"same": "same", "conv": "opposite", "div": "opposite"}

# Okabe-Ito based palette
COLOR_SAME = "#D55E00"  # vermillion
COLOR_CONV = "#56B4E9"  # sky blue
COLOR_DIV = "#03045E"  # deep navy
VIOLIN_COLOR = "#009E73"  # teal green
COLOR_SIZE = "#E69F00"  # orange (genome size)
COLOR_IGF = "#CC79A7"  # reddish purple (intergenic fraction)
COLOR_GREY = "#8a8984"
COLOR_HIGHLIGHT = "#F0E442"  # yellow

# R1.4 / Figure 3 settings (also used by extra_tables §8)
MIN_PAIRS = 5
N_BOOT = 2000
SEED = 42


def run_dir(g, scope):
    return BASE / g / SCOPES[scope]


def load_input(g, scope):
    """Fitted IGRs of one dataset: AN, ID, polarity_3bin, igr_len, genome_length."""
    f = run_dir(g, scope) / "brms_input.tsv"
    if not f.exists():
        raise FileNotFoundError(f"{f} not found (scope '{scope}')")
    return pl.read_csv(
        f,
        separator="\t",
        columns=["AN", "ID", "polarity_3bin", "igr_len", "genome_length"],
        schema_overrides={"AN": pl.Utf8, "ID": pl.Utf8, "polarity_3bin": pl.Utf8},
    )


def out_path(name, scope):
    return CODE_DIR / f"{name}{FIG_SUFFIX[scope]}.png"


def tick_label(g, an=None, igr=None):
    """Dataset name, optionally with genome (AN) and IGR counts."""
    name = LABELS[g]
    if an is None:
        return name
    igr_txt = f"IGR≈{igr / 1e6:.1f}M" if igr > 1e6 else f"IGR={igr:,}"
    return f"{name}\n(AN={an:,}\n{igr_txt})"


def organelle_divider(ax):
    ax.axvline(N_MITO + 0.5, color="gray", linestyle="--", alpha=0.3, linewidth=1.5)


def organelle_labels(ax, y, fontsize=15):
    """'Mitochondria' / 'Plastids' under the x axis (y in axes coordinates)."""
    for xs, label in (
        (POSITIONS[:N_MITO], "Mitochondria"),
        (POSITIONS[N_MITO:], "Plastids"),
    ):
        ax.text(
            float(np.mean(xs)),
            y,
            label,
            ha="center",
            va="top",
            fontweight="bold",
            fontsize=fontsize,
            transform=ax.get_xaxis_transform(),
        )


def per_genome_prevalence(df, min_pairs=MIN_PAIRS):
    """Per genome: count- and length-based opposite-polarity prevalence, intergenic fraction.

    Intergenic fraction = summed fitted IGR length / genome length
    (terminal IGRs of linear records are not fitted, so they are not counted).
    """
    return (
        df.group_by("AN")
        .agg(
            pl.col("genome_length").first().alias("genome_size_bp"),
            pl.len().alias("n_pairs"),
            (pl.col("polarity_3bin") != "same").sum().alias("n_opp"),
            pl.col("igr_len").sum().alias("igr_bp"),
            pl.col("igr_len")
            .filter(pl.col("polarity_3bin") != "same")
            .sum()
            .alias("opp_bp"),
        )
        .filter(pl.col("n_pairs") >= min_pairs)
        .with_columns(
            (pl.col("n_opp") / pl.col("n_pairs")).alias("prev_count"),
            (pl.col("opp_bp") / pl.col("igr_bp")).alias("prev_length"),
            (pl.col("igr_bp") / pl.col("genome_size_bp")).alias("intergenic_fraction"),
        )
        .sort("AN")
    )


def boot_ci(x, y, fn, rng, n_boot=N_BOOT):
    """Estimate and percentile 95% CI of fn(x, y)[0], resampling pairs with replacement."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    est = fn(x, y)[0]
    vals = np.empty(n_boot)
    for b in range(n_boot):
        i = rng.integers(0, n, n)
        vals[b] = fn(x[i], y[i])[0]
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return est, lo, hi, n


def save_figure(fig, name, scope):
    path = out_path(name, scope)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    print(f"Saved figure to: {path}")
