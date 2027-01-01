# Organelle Intergenic Region Analysis

Data and analysis scripts accompanying the manuscript on organelle intergenic regions across eukaryotic lineages.

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.18614283-blue)](https://doi.org/10.5281/zenodo.18614283)

## Repository Structure

```
.
├── code/                              # Figures and tables (jupytext .py notebooks, see below)
│   ├── _style.py                      # Shared settings, loaders and formatting helpers
│   ├── figure1.py                     # Figure 1: within-genome length difference and intergenic occupancy
│   ├── figure2.py                     # Figure 2: polarity fold changes vs same-polarity IGRs
│   ├── figure3.py                     # Figure 3: polarity ratios in the main analysis and the refits
│   ├── figure4.py                     # Figure 4: divergent/convergent ratio in mitochondria and plastids
│   ├── figure5.py                     # Figure 5: opposite-polarity prevalence vs genome size and intergenic fraction
│   ├── table1.py                      # Table 1: dataset composition, IGR length and divergent/convergent ratio
│   ├── sf_*.py                        # Supplementary figures (one notebook per figure)
│   ├── st_*.py                        # Supplementary tables (one notebook per table)
│   ├── st_organelle_contrasts.R       # Separate-fit plastid vs mitochondrial contrasts (called by st_organelle_divconv)
│   ├── st_polarity_contrasts.R        # Divergent/convergent ratio of the polarity-only fits (run before st_refits)
│   └── QC_ANS_removed.tsv             # List of ANs removed after quality control
│
├── scripts/                           # Main pipeline
│   ├── 01_prepare_igr.sh              # Extracts intergenic regions (calls summary_igs.py)
│   ├── 02_prepare_brms.ipynb          # Builds a brms run folder (brms_input.tsv + tree.nwk) per group
│   ├── 02a_refits.ipynb               # Builds the robustness refit inputs (<group>/brms_refits/<run>/)
│   ├── 03_run_brms.sh                 # Runs the Bayesian (brms) analyses
│   ├── 03a_refits.sh                  # Runs the models of each robustness refit
│   ├── 04_brms_ppc.sh                 # Posterior predictive draws from the cached fits (calls brms_ppc.R)
│   ├── brms_contrast.R                # Divergent vs convergent posterior contrast
│   ├── brms_divergence.R              # MCMC diagnostics (divergences, treedepth, Rhat, ESS)
│   ├── brms_polarity.R                # Polarity model
│   ├── brms_polarity_sensitivity.R    # Polarity model for the genus-filter sensitivity runs
│   ├── brms_ppc.R                     # Posterior predictive draws (raw data only; plots are made in code/)
│   ├── brms_sigma_icc.R               # Sigma + ICC companion analysis
│   ├── brms_type_length.R             # Type/Length models (with k-fold comparison)
│   ├── brms_type_length_parallel.R    # Parallel version of brms_type_length.R
│   ├── compile_all_txts.sh            # Gathers all per-group brms result txts into one file (optional, after 03)
│   ├── summary_igs.py                 # Summarizes intergenic region data (called by 01_prepare_igr.sh)
│   └── taxonomy_tree.ipynb            # Documents how the NCBI topology trees were built (tree.nwk / all_tree.nwk)
│
├── brms_draws/                        # Genus-filter sensitivity: seeds 1-5 (one genome per genus) and all genomes
│   ├── 01_prepare_draws.ipynb         # Draws the genus representatives and inputs per seed
│   ├── 02_brms_run.sh                 # Full model per seed (calls brms_full_draw.R)
│   ├── 03_brms_polarity_run.sh        # Polarity-only model per seed (calls scripts/brms_polarity_sensitivity.R)
│   ├── 04_compile_polarity_sensitivity.ipynb  # Compiles every seed and the unfiltered run (compiled_polarity/)
│   └── brms_full_draw.R               # Full model for one seed
│
├── brms_combined/                     # Combined mitochondrial + plastid interaction model (plants, protists, green algae)
│   ├── prepare_combined.ipynb         # Builds the combined input and tree
│   ├── brms_combined.R                # Stock brms version of the model
│   ├── brms_combined_custom_stan.R    # Faster version used for the results (same model, custom Stan code, rstan)
│   └── run_combined.sh                # Slurm job script
│
├── jupytext.toml                      # Pairs each notebook with a .py script (see Notebooks and Scripts)
├── all_tree.nwk                       # Phylogenetic tree spanning all taxonomic groups combined
│
├── <group>_compressed.tar.zst         # Full per-group archive (8 total), everything except logs and fitted models
├── all_groups_lean.tar.zst            # All groups, essentials only: no gff3, no fasta, no fitted models
└── all_groups_models.tar.zst          # Fitted brms models (.rds) for all groups
```

## Data Groups

- **Mitochondria**: `fungi_mit`, `green_algae_mit`, `protists_mit`, `metazoans_mit`, `plants_mit`
- **Plastid**: `green_algae_plt`, `plants_plt`, `protists_plt`

## Requirements

The pipeline has four stages, each with its own dependencies. Install whatever applies to the steps you intend to run.
Python ([3.12+](https://www.python.org/downloads)) is required for all stages, with [R](https://www.r-project.org/) (4.5.2) only needed for the Bayesian analysis stage.

**1. IGR extraction** (`01_prepare_igr.sh`):

Python packages:
```bash
pip install "tigre[all]==3.0.0" polars
```

**2. Bayesian analysis** (`02_prepare_brms.ipynb` + `03_run_brms.sh`):

Python packages:
```bash
pip install polars
```
R packages:
```r
install.packages(c("brms", "ape", "posterior", "loo", "callr", "matrixStats"))
```
The combined model (`brms_combined/`) also needs `rstan`, and `prepare_combined.ipynb` needs `ete4`.

**3. Rebuilding the NCBI trees** (`taxonomy_tree.ipynb`, not normally needed):

Only relevant if you want to reproduce how the shipped trees were generated. Use the provided trees for the analysis itself, see [NCBI Topology Tree](#ncbi-topology-tree).
```bash
pip install polars ete4 biopython python-dotenv
```
This notebook queries NCBI, so it expects `ENTREZ_EMAIL` and `ENTREZ_API_KEY` in a `.env` file at the project root.

**4. Figures and tables** (`code/`):

```bash
pip install polars numpy matplotlib scipy jupytext
```
`st_organelle_divconv.py` only needs R (with `brms`) if you rerun the separate-fit contrasts (`RUN_R = True`).

## Reproducing the Analysis

### Full Pipeline (from raw data)

**1. Decompress data archives**

Each taxonomic group has its own archive containing the whole group folder (gff3, fasta, tsv, gdict, summary and brms results; see [Data Archives](#data-archives)):
```bash
tar -xf fungi_mit_compressed.tar.zst
tar -xf green_algae_mit_compressed.tar.zst
```

To decompress all groups:
```bash
for file in *_compressed.tar.zst; do tar -xf "$file"; done
```

**2. Extract intergenic regions**

```bash
./scripts/01_prepare_igr.sh 2>&1 | tee prepare_igr.log
```

This extracts intergenic regions using `tigre` and generates summary statistics.

**3. Prepare brms input**

Run `scripts/02_prepare_brms.ipynb` once per run folder, setting `brms_run_name` (and `UNFILTERED`) in its settings cell:

| `brms_run_name` | `UNFILTERED` | Data |
|---|---|---|
| `brms_polarity` | `False` | seed 1 (one genome per genus): polarity model |
| `brms_type_length` | `False` | seed 1: the main models (Figure 2) |
| `brms_polarity_sensitivity_unfiltered` | `True` | all genomes: the unfiltered SI versions |

Each run builds a `<group>/<brms_run_name>/` folder with `brms_input.tsv` (the fitted IGRs), a copy of `tree.nwk` and, for seed 1, `genus_representatives.tsv`. Seed 1 is rebuilt from, and checked against, `brms_draws/<group>/seed_1/`, so run `brms_draws/01_prepare_draws.ipynb` first (see [Genus-filter sensitivity](#genus-filter-sensitivity-brms_draws)).

**4. Run Bayesian analysis**

```bash
./scripts/03_run_brms.sh 2>&1 | tee run_brms.log
```

Runtimes vary a lot between groups, from several hours to a few days for the larger ones (`plants_plt` and `metazoans_mit`). We do recommend running it with `nohup` to avoid interruptions:

```bash
nohup ./scripts/03_run_brms.sh > run_brms_nohup.log 2>&1 &
```

For each group, this runs five stages in order:

| Stage | Script | Reads from | Outputs |
|---|---|---|---|
| Polarity | `brms_polarity.R` | `brms_polarity/` | `brms_polarity.txt`, `brms_polarity_row.tsv` |
| Type_Length | `brms_type_length.R` | `brms_type_length/` | `brms_type_length.txt`, `brms_type_length_row.tsv` |
| Sigma_ICC | `brms_sigma_icc.R` | `brms_type_length/` | `brms_sigma_icc.txt`, `brms_sigma_icc_row.tsv` |
| Contrast | `brms_contrast.R` | `brms_type_length/` | `brms_contrast.txt`, `brms_contrast_row.tsv` |
| Divergence | `brms_divergence.R` | both folders | `brms_divergence_row.tsv` in each folder |

The Polarity and Type_Length stages fit the models and cache each fit as `brms_model_cache_*.rds` next to the results. Sigma_ICC reloads the Type_Length fits to compute the sigma ratios and the taxon-level intraclass correlation coefficient (ICC), and fits one additional distributional model (`sigma ~ polarity_3bin`), cached as `brms_model_cache_sigma.rds`; Type_Length must therefore have run first. Contrast does not fit anything: it reads the Type_Length fits together with that sigma fit to compute the divergent-minus-convergent posterior contrast, so both Type_Length and Sigma_ICC must have run before it. Divergence is a diagnostics pass over every cached fit, reporting divergent transitions, treedepth hits, Rhat and ESS.

If any stage fails, the script keeps going and prints a summary of failed runs at the end, exiting with a non-zero status.

**5. Combine the result summaries (optional)**

Once `03_run_brms.sh` has finished, this optional step gathers every per-group human-readable summary into a single file for easier reading:

```bash
./scripts/compile_all_txts.sh
```

It writes `all_groups_brms_results.txt` at the project root, with one section per group covering the Polarity, Type_Length, Sigma_ICC and Contrast summaries. Any summary that has not been produced yet is reported as missing rather than causing a failure. The Divergence stage is not included, since it only writes a `_row.tsv`. Like the other scripts, it accepts group names as arguments and defaults to all groups.

**6. Robustness refits**

`scripts/02a_refits.ipynb` builds one input per refit in `<group>/brms_refits/<run>/`: `drop_longest` (longest IGR per genome removed), `drop_top1pct` (IGRs above the dataset's 99th percentile removed), `gene_gene_only` (gene-gene pairs only), `floor_1bp` (zero-length IGRs kept at 1 bp) and `ir_dedup` (plastids only: inverted-repeat IGRs counted once). Then fit them:

```bash
nohup ./scripts/03a_refits.sh > run_refits_nohup.log 2>&1 &
RUNS="floor_1bp ir_dedup" ./scripts/03a_refits.sh plants_plt   # specific runs and groups
```

Then compute the divergent/convergent ratio of the polarity-only model, for the main data and `gene_gene_only`. It reads the cached fits (nothing is refitted) and writes `brms_polarity_contrast_row.tsv` in each run folder:

```bash
Rscript code/st_polarity_contrasts.R
```

**7. Posterior predictive checks**

```bash
./scripts/04_brms_ppc.sh
```

No model is refitted: `brms_ppc.R` reads the cached Type_Length "both" and Sigma_ICC fits and writes raw draws to `<group>/brms_ppc/` (`ppc_rows.tsv`, `ppc_yrep_both.tsv.gz`, `ppc_yrep_sigma.tsv.gz`). The plots are made by `code/sf_ppc.py`.

### Genus-filter sensitivity (`brms_draws/`)

The main models use one genome per genus (seed 1). To check that this choice does not drive the results:

1. `01_prepare_draws.ipynb` draws the genus representatives for seeds 1-5 (`brms_draws/<group>/seed_<n>/`).
2. `02_brms_run.sh <seed>` fits the full model and `03_brms_polarity_run.sh <seed>` the polarity-only model, for one seed at a time (run several seeds in parallel).
3. `04_compile_polarity_sensitivity.ipynb` compiles every seed and the unfiltered run (`<group>/brms_polarity_sensitivity_unfiltered/`) into `brms_draws/compiled_polarity/`, which `code/sf_seed_robustness.py` reads.

### Combined mitochondrial + plastid model (`brms_combined/`)

One model for the mitochondrial (seed 1) and plastid (`ir_dedup`) IGRs of plants, protists and green algae, testing whether the divergent/convergent ratio differs between organelles: `log10_igr_len ~ polarity × organelle × lineage + flank + flanking_types`, with a phylogenetic effect per organelle, correlated across them.

1. `prepare_combined.ipynb` builds `brms_input.tsv` and the pruned tree in `brms_combined/`.
2. `run_combined.sh` fits it (a Slurm job). It runs `brms_combined_custom_stan.R`, which is the same model as `brms_combined.R` but replaces brms's phylogenetic-effect code with an equivalent matrix product (each gradient about 14× faster), fitted with `rstan`. `cmdstanr` cannot be used here, as the phylogenetic matrix exceeds its JSON size limit.

It writes `brms_combined.txt` (diagnostics and every estimate), `brms_combined_row.tsv` (one row per group) and `brms_combined_reversal.tsv` (one row per lineage, plus two averages), which `code/st_organelle_divconv.py` reads.

### Data Archives

Three kinds of archive are provided, pick whichever matches what you want to do:

- **`<group>_compressed.tar.zst`** (one per taxonomic group): the complete group folder: gff3 and fasta files, `<group>.tsv`, `<group>.gdict`, `<group>_summary_igr.tsv`, `tree.nwk`, and the contents of `brms_polarity/` and `brms_type_length/`. Log files and fitted models (`.rds`) are excluded. **Use these to replicate the analysis in full**, from step 1.
- **`all_groups_lean.tar.zst`**: the same essentials for every group at once: `<group>.tsv`, `<group>.gdict`, `<group>_summary_igr.tsv`, `tree.nwk`, and everything in the two brms folders apart from the fitted models, plus the combined `all_tree.nwk`. **Use it to inspect the results**, or to rerun the analysis straight from step 4 (`03_run_brms.sh`). This is the minimum you need to run the figure and table generation notebooks in `code/`.
- **`all_groups_models.tar.zst`**: the fitted brms models (`.rds`) only, which none of the other archives contain. **Use it to inspect the models.**

`all_groups_models.tar.zst` is only available in [Zenodo](https://doi.org/10.5281/zenodo.18614283).

### Processing Specific Groups

Both scripts accept group names as arguments. If no arguments are provided, all groups are processed.

**Process all groups (default):**
```bash
./scripts/01_prepare_igr.sh
./scripts/03_run_brms.sh
```

**Process specific groups:**
```bash
# Process only fungi and plants
./scripts/01_prepare_igr.sh fungi_mit plants_mit plants_plt
./scripts/03_run_brms.sh fungi_mit plants_mit plants_plt
```

### NCBI Topology Tree

The `brms` pipeline uses the NCBI Topology Tree provided at `<group>/tree.nwk` (copied into `<group>/<brms_run_name>/tree.nwk` by `02_prepare_brms.ipynb`, then pruned to the taxa present in the filtered data).

**We recommend using the trees provided with the data.** They were built on **July 7th 2026, 14h**, and every model in the manuscript was fitted against them. `scripts/taxonomy_tree.ipynb` is included to document how they were generated, not as a step you need to run: it queries NCBI Taxonomy through `ete4` and Entrez, validates that every taxon id in `<group>.tsv` is present in the resulting topology, and writes the per-group `tree.nwk` files along with the combined `all_tree.nwk`.

Because NCBI Taxonomy changes continuously, rebuilding the trees against a newer release can produce topologies that no longer match the taxon ids in the shipped `<group>.tsv` files, which will cause incompatibilities downstream. If you do rebuild them and an AN needs a different taxon id, change it in the `<group>.tsv` file, column `ncbi_taxid`, before re-running `02_prepare_brms.ipynb`. Alternatively, you can drop the AN from the `<group>.tsv` file entirely, which removes it from the analysis.

Note that any change to a group's `<group>.tsv` requires re-running the pipeline from the start (`01_prepare_igr.sh`), because `<group>_summary_igr.tsv` is derived from it and has to be rebuilt before `02_prepare_brms.ipynb` can pick the change up.

Contact us if you need help with this step!


### Figures and Tables Generation

The notebooks in `code/` make every figure and table from the pipeline outputs. Each writes its output next to itself in `code/` (`figure1.png`, `st_refits.tsv`, and so on). The header of each notebook lists the exact files it reads, the step that makes each of them, and what it writes.

| Notebook | Output | Reads (per group unless noted) |
|---|---|---|
| `figure1.py` | Figure 1 | `brms_type_length/brms_input.tsv` |
| `figure2.py` | Figure 2 | `brms_type_length/brms_input.tsv`, `brms_type_length_row.tsv` |
| `figure3.py` | Figure 3 | `brms_type_length/`, `brms_polarity/`, `brms_refits/<run>/` |
| `figure4.py` | Figure 4 | `code/st_organelle_divconv.tsv` (no per-group input) |
| `figure5.py` | Figure 5 | `brms_type_length/brms_input.tsv` |
| `table1.py` | Table 1 | `brms_type_length/`: `brms_input.tsv`, `brms_sigma_icc_row.tsv`, `brms_contrast_row.tsv` |
| `st_clade_exclusion.py` | Within-genome length ratios without the largest clades | `brms_type_length/brms_input.tsv`, `<group>.tsv`, `tree.nwk` |
| `st_dataset_overview.py` | Dataset overview, incl. QC counts | `<group>.tsv`, `<group>_summary_igr.tsv`, `code/QC_ANS_removed.tsv`, both `brms_input.tsv` |
| `st_zero_length.py` | Zero-length IGRs | `<group>_summary_igr.tsv`, `genus_representatives.tsv` |
| `st_overlaps.py` | Overlapping gene pairs, and comparison with them included | `<AN>.gff3`, `<AN>_clean.gff3`, `<group>_summary_igr.tsv`, `brms_type_length/` |
| `st_orfs.py` | IGRs that contain removed ORFs, and comparison with them removed or treated as genes | `<AN>.gff3`, `<group>.tsv`, `<group>_summary_igr.tsv`, `brms_type_length/brms_input.tsv` |
| `st_model_comparison.py` | Model comparison (folds, k-fold) | `brms_polarity/`, `brms_type_length/` |
| `st_dispersion_icc.py` | Residual-SD ratios and ICC | `brms_type_length/brms_sigma_icc_row.tsv` |
| `st_refits.py` | Robustness refits, incl. top-1% share | `brms_type_length/`, `brms_refits/<run>/` |
| `st_taxon_robustness.py` | Polarity contrasts without a tree, with family- and order-level intervals | `brms_type_length/brms_input.tsv`, `code/st_refits.tsv`, `taxonomy/*.dmp` (NCBI taxdump) |
| `st_jakobids.py` | Divergent/convergent ratio in jakobid mitochondria vs other protists | `protists_mit/`: `<AN>.gff3`, `protists_mit.tsv`, `protists_mit_summary_igr.tsv`; `taxonomy/*.dmp` (NCBI taxdump) |
| `st_divconv_lineages.py` | Divergent/convergent ratio of every taxonomic order | `<AN>.gff3`, `<group>.tsv`, `<group>_summary_igr.tsv`; `taxonomy/*.dmp` (NCBI taxdump) |
| `st_prevalence_correlations.py` | Prevalence vs genome size and intergenic fraction | `brms_type_length/brms_input.tsv` |
| `st_prevalence_lineages.py` | The same correlations within and among taxonomic orders | `brms_type_length/brms_input.tsv`, `<group>.tsv`, `taxonomy/*.dmp` (NCBI taxdump) |
| `st_organelle_divconv.py` | Plastid vs mitochondrial divergent/convergent ratio | `brms_combined/` outputs, `code/tables/` (separate-fit contrasts) |
| `sf_occupancy_scatter.py` | Count share vs bp share per genome | `brms_type_length/brms_input.tsv` |
| `sf_seed_robustness.py` | Seed 1 vs all genomes, seeds 1-5 | `brms_draws/compiled_polarity/metrics_long.tsv` (no per-group input) |
| `sf_ppc.py` | Posterior predictive checks | `brms_ppc/` |
| `sf_divconv_lineages.py` | Divergent/convergent ratio of taxonomic orders in both organelles | `code/st_divconv_lineages_orders.tsv` (no per-group input) |

Run them from the repository root:

```bash
python code/figure1.py
for f in code/st_*.py code/sf_*.py; do python "$f"; done
```

**Unfiltered versions.** `figure1`, `figure2`, `figure5`, `sf_occupancy_scatter` and `st_prevalence_correlations` read the `SCOPE` environment variable (default `seed1`). With `SCOPE=unfiltered` they read `<group>/brms_polarity_sensitivity_unfiltered/` and add `_unfiltered` to their output names, so the main outputs are never overwritten:

```bash
SCOPE=unfiltered python code/figure1.py   # writes figure1_unfiltered.png
```

**Separate-fit contrasts.** `st_organelle_divconv.py` reads the outputs of `st_organelle_contrasts.R` from `code/tables/`. To recompute them, set `RUN_R = True` in its settings; this reads every cached "both" fit and is slow.

### Notebooks and Scripts (jupytext)

The notebooks in `code/` are stored in git as plain Python scripts in [jupytext](https://jupytext.readthedocs.io) "percent" format (cells start with `# %%`). The `.ipynb` files are not tracked: they are local copies, paired with the scripts by `jupytext.toml`, so diffs only show code. The notebooks in `scripts/`, `brms_draws/` and `brms_combined/` are still tracked as `.ipynb`.

```bash
pip install jupytext
jupytext --sync code/figure*.py code/table1.py code/st_*.py code/sf_*.py   # after cloning or pulling: (re)create the .ipynb
```

- **Interactive:** open the `.ipynb`. In JupyterLab / Notebook, saving updates both files. In VS Code, install the "Jupytext Sync" extension so saving updates both files; without it, run `jupytext --sync <notebook>.ipynb` before committing.
- **Unattended:** run the `.py` with `python`, as above. Tables are shown only in Jupyter (`st.show`); the output files are written either way.
- Don't run `jupytext --sync code/*.py`: it would also pair `_style.py`, which is a module, not a notebook.
