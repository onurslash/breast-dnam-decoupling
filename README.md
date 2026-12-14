# breast-dnam-decoupling

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
![R ≥ 4.1](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3)
![Snakemake ≥ 8](https://img.shields.io/badge/Snakemake-%E2%89%A5%208-039475)

A paired mixture location–scale model for DNA methylation (DNAm) age in breast tumours and matched benign breast tissue.
This repository contains the model code, the derived per-sample data from TCGA-BRCA and GEO GSE287331, and the scripts
that reproduce every table, figure and number of the [accompanying article](https://doi.org/10.3390/biology15242307). No methylation beta values
are needed.

| | What it does | Needs | Time |
|---|---|---|---|
| [Demo](#demo) | Simulates data from the model, fits it and writes an HTML report | R, Snakemake | about 1 min |
| [Reproduce](#reproducing-the-results) | Rebuilds all tables, figures and numbers from `data/` | R | about 45 min |
| [Your data](#using-the-model-on-your-own-data) | Fits the model to your own paired samples | R | seconds |

## Contents

- [Quick start](#quick-start)
- [Installation](#installation)
- [Demo](#demo)
- [Reproducing the results](#reproducing-the-results)
- [Using the model on your own data](#using-the-model-on-your-own-data)
- [The model](#the-model)
- [Repository layout](#repository-layout)
- [Troubleshooting](#troubleshooting)
- [Data, license and citation](#data-license-and-citation)

## Quick start

On macOS or Linux, with R (and `data.table`) and Python ≥ 3.11 installed:

```sh
git clone https://github.com/onurslash/breast-dnam-decoupling.git
cd breast-dnam-decoupling
python3 -m venv .venv
.venv/bin/python -m pip install snakemake
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4
```

Then open `demo_out/report.html`. On Windows, follow [Installation](#installation) and [Demo](#demo).

## Installation

### R (required)

R ≥ 4.1 with the `data.table` package. The reference results were produced with R 4.3.3 and data.table 1.14.10 on Linux.

1. Install R from [CRAN](https://cran.r-project.org) (Debian/Ubuntu: `sudo apt install r-base`).
2. Install `data.table` and check the installation:

   ```sh
   Rscript -e "install.packages('data.table', repos = 'https://cloud.r-project.org')"
   Rscript -e "library(data.table); cat(R.version.string, '\n')"
   ```

> **Windows.** The R installer does not add `Rscript` to the PATH. List the installed versions with
> `Get-ChildItem "C:\Program Files\R"` and call Rscript by its full path, for example
> `& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" --version`, or add its `bin` folder to the PATH and open a new terminal.

### Python and Snakemake (demo only)

The demo runs with Snakemake 8 or 9 (tested with 8.30.0 and 9.27.1), which require **Python ≥ 3.11**; with an older
Python, pip silently installs Snakemake 7. Install [Python](https://www.python.org/downloads/) if needed, then create a
virtual environment in the repository folder.

macOS / Linux:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install snakemake
.venv/bin/python -m snakemake --version
```

Windows (PowerShell):

```powershell
py -m venv .venv
.venv\Scripts\python.exe -m pip install snakemake
.venv\Scripts\python.exe -m snakemake --version
```

conda or mamba:

```sh
conda create -c conda-forge -c bioconda -n snakemake snakemake
conda activate snakemake
```

The environment's Python is called directly, so the environment never needs to be activated and PowerShell's script
execution policy does not matter. `.venv/` is ignored by git.

## Demo

The demo simulates paired benign and tumour DNAm age for 200 women from the model with known parameters (close to the
TCGA-BRCA estimates), fits the model, repeats the fit on 20 further simulated data sets to check parameter recovery, and
summarises the results in a self-contained HTML report. Nothing is downloaded.

**1. Preview.** Lists the 26 jobs without running them.

```sh
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4 -n
```

**2. Run.**

```sh
# macOS / Linux
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4
```

```powershell
# Windows (PowerShell); adjust the R version in the path
.venv\Scripts\python.exe -m snakemake -s demo/Snakefile --cores 4 --force-use-threads --config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
```

On Windows, `--force-use-threads` runs every step inside the main Snakemake process, which is more reliable there, and
`--config rscript=...` can be dropped if `Rscript` is on the PATH. With conda, write `snakemake` instead of
`.venv/bin/python -m snakemake`.

**3. Open `demo_out/report.html`.** The report shows

1. the estimates from one simulated data set against the true values, with 95% intervals;
2. bias, empirical SD and interval coverage over the 20 replicate data sets;
3. the simulated data: DNAm age against age, and the tumour scatter that grows with purity.

| Output | Content |
|---|---|
| `demo_out/report.html` | the report |
| `demo_out/results/` | `estimates.csv` (one data set) and `recovery.csv` (over the replicates) |
| `demo_out/data/` | `simulated.csv` and `truth.csv` |
| `demo_out/figures/` | `data.png` and `estimates.png` |
| `demo_out/logs/` | one log per step |

**Options.** The settings in `demo/config.yaml` (`women`, `seed`, `replicates`, `bootstrap`, `out`, `rscript`) can be
overridden on the command line, for example `--config replicates=100 bootstrap=200`; `bootstrap` adds woman-level
bootstrap intervals and takes longer. Snakemake reruns only what changed; delete `demo_out/` or add `--forceall` to start
over. A run takes under a minute with 4 cores.

## Reproducing the results

Only R is needed. From the repository root:

| Command | What it does | Time |
|---|---|---|
| `Rscript tests/test_model.R` | unit tests of the model code | seconds |
| `QUICK=1 Rscript run_all.R` | smoke test with few replicates, written to `results_quick/` | about 1 min |
| `Rscript run_all.R` | full analysis, written to `results/` | about 45 min on one core |

In PowerShell, set the switch with `$env:QUICK = "1"; Rscript run_all.R; Remove-Item Env:QUICK`.

`results/` holds the reference output and a full run overwrites it, so `git diff --stat results/` shows whether the
numbers were reproduced (no output means identical). On another platform or BLAS library, results that come from
numerical optimisation can differ in the last digit. QUICK runs never touch `results/`, and their intervals are not the
reported ones.

Random number streams derive from `SEED = 1923` in `R/config.R` (`SEED + 1` for the TCGA-BRCA bootstrap that draws R
from GSE287331 and for the model with a separate age line for the non-malignant cells, `SEED + 2` for the paired
bootstrap of the tumour covariate models). The null predictors were drawn with NumPy `default_rng(1923)`. Figures use the Cairo PNG device and
the DejaVu Sans font (another font is substituted if it is missing); run R in a UTF-8 locale, the default on Windows since
R 4.2, so that λ and κ render.

### Where each result comes from

| Item | Script (`analysis/`) | Output in `results/` |
|---|---|---|
| Table 1, Figure 1, sample flow (Section 2.1) | `07_sensitivity.R` | `sens_parameters.csv`, `figures/en_fig_model.png`, `sens_sample_flow.csv` |
| Table 2 | `01_descriptive.R` | `table1_descriptive.csv` |
| Table 3 | `02_joint_gse.R`, `03_joint_tcga.R` | `gse_joint_main.csv`, `tcga_joint_main_CPE.csv`, `tcga_joint_main_ABSOLUTE.csv` |
| Table 4 | `03_joint_tcga.R` | `tcga_joint_grid.csv` (rows with `R` = 0.492), `tcga_subtype_variance.csv` |
| Table 5 | `03_joint_tcga.R`, `07_sensitivity.R` | `tcga_covariate_models.csv`, `tcga_covariate_effects.csv`, `tcga_covariate_reduction.csv`, `sens_proliferation.csv`, `sens_proliferation_correlations.csv` |
| Table S1 | `01_descriptive.R` | `tableS1_multiclock.csv` |
| Table S2, purity-error simulation | `04_identifiability.R` | `identifiability.csv`, `purity_error.csv` |
| Table S3: clock CpGs without measured values | none (shipped table) | `data/clock_cpgs_missing.csv` |
| Table S4, Figure S3: separate age line for the non-malignant cells, fixed λ_TME, high-purity tumours | `07_sensitivity.R` | `sens_tme.csv`, `sens_tme_grid.csv`, `sens_high_purity.csv`, `figures/en_figS_tme.png` |
| Table S5: copy number at the clock CpGs, refilled gaps | `07_sensitivity.R` | `sens_copy_number.csv`, `sens_copy_number_component.csv`, `sens_fill_counts.csv`, `sens_fill_sensitivity.csv` |
| Table S6, Figure S2: null predictors from non-clock CpGs | `07_sensitivity.R` | `sens_null_lp.csv`, `sens_null_summary.csv`, `figures/en_figS_null.png` |
| Table S7: level at age 55 by reference, harmonised CpGs and ER status | `07_sensitivity.R` | `sens_level55.csv`, `sens_level55_gap.csv`, `sens_er_composition.csv` |
| Table S8: Shapley shares across the 40 specifications | `07_sensitivity.R` | `sens_shapley_grid.csv`, `sens_shapley_ranges.csv` |
| Figures 2–6, S1 | `06_figures.R` | `figures/en_fig1.png` … `figures/en_fig5.png` (Figures 2–6), `figures/en_figS1.png` (`tr_*.png`: same figures, Turkish labels) |
| Bulk slopes, preprocessing, observed sign changes | `01_descriptive.R` | `tcga_bulk_slopes.csv`, `preprocessing_levels.csv`, `signflip_observed.csv` |
| Same-batch reliability | `02_joint_gse.R` | `gse_joint_samebatch.csv` |
| Two-stage λ, sensitivity to R, subtype-specific dispersion, both purity estimates in the same tumours | `03_joint_tcga.R` | `tcga_two_stage_lambda.csv`, `tcga_joint_grid.csv`, `tcga_subtype_variance.csv`, `tcga_same_tumours.csv` |
| Residual agreement, predicted sign changes, dispersion by purity, standardised residuals, influence | `05_model_checks.R` | `gse_benign_residuals.csv`, `signflip_model.csv`, `signflip_simulated.csv`, `dispersion_by_purity.csv`, `dispersion_model_curves.csv`, `tcga_standardized_residuals.csv`, `tcga_influence.csv` |

Column conventions:

- `est` point estimate; `lo`, `hi` delta-method 95% limits; `boot_lo`, `boot_hi` woman-level bootstrap percentile limits.
- `bootR_lo`, `bootR_hi` (TCGA-BRCA): bootstrap limits with R drawn from the GSE287331 bootstrap in each replicate, so
  that they carry the uncertainty of the transferred reliability; these are the intervals reported in the manuscript.
- `hc3_lo`, `hc3_hi`: HC3 limits with a t(n − 2) quantile.
- Slopes are years of DNAm age per 10 years of age and SDs are in years. `unexplained_sd_years` is the SD of
  E[Var(ε_i)] over tumours; `structured_sd_years` is the SD of the purity, subtype and covariate terms not explained by age.
- Covariate models: `years_full_purity` is the coefficient × 21 with delta-method `lo`, `hi`; `reduction` is the
  proportional fall in E[Var(ε_i)] relative to the subtype-only model, with paired bootstrap limits, the number of
  replicates in which both fits converged (`valid`) and the likelihood-ratio p value (`lrt_p`).

Descriptive statistics (Table 2) are computed on the LP scale multiplied by 21, like the model. Inverse-transformed DNAm
age gives the same values except for one GSE287331 tumour with DNAm age below 20 years, which moves the GSE287331 tumour
slope from 5.062 to 5.066 years per decade.

## Using the model on your own data

`Rscript example/run_example.R` fits the model to a small simulated data set and compares the estimates with the true
values. The same steps on your own data:

```r
library(data.table); source("R/jm_model.R")
d <- fread("example/example_data.csv")    # one row per sample
X <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")
spec <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)
fit <- jm_fit(X, spec)
jm_table(fit, X, spec)                     # derived quantities with delta-method 95% intervals
jm_boot(X, spec, fit, B = 1000)            # woman-level bootstrap replicates
```

Input, one row per sample:

| Column | Content |
|---|---|
| `patient` | woman identifier |
| `region` | benign region code (here `CUB`, `OQ`) or `TU` for the tumour |
| `age` | chronological age, years |
| `lp` | Horvath linear predictor, not DNAm age in years |
| `purity` | tumour purity between 0 and 1 (tumours only) |
| `NL` | 1 for a non-luminal subtype (tumours only) |

From DNAm age in years, LP = (DNAm age − 20)/21 above 20 years and log(DNAm age + 1) − log(21) below. Estimates are
converted back to years with `YR = 21`.

To repeat the paper's analyses in another cohort with one command:

```bash
Rscript fit_cohort.R my_cohort.csv            # writes my_cohort_fit.csv
Rscript fit_cohort.R example/example_data.csv  # the simulated example
```

The input has the columns above (`lp` may be replaced by `dnam_age` in years; `purity` and `NL` are optional). The
script fits what the cohort allows: the paired descriptive statistics when women have a tumour and a benign sample, the
joint model when tumours have a purity estimate and benign samples exist (R is estimated when some women have two or
more benign samples and otherwise fixed at 0.49, the GSE287331 estimate, or at a value given as the third argument),
and the tumour-only purity exponent κ when tumours have a purity estimate, with or without benign samples. A purity
estimate that does not come from the methylation data (copy number, sequencing) gives the cleaner test of κ.
Intervals come from 1,000 woman-level bootstrap replicates.

| `spec` option | Values |
|---|---|
| `purity` | `TRUE`: purity-scaled malignant term and λ; `FALSE`: bulk tumour term and bulk slope ratio |
| `rho` | `"const"`: constant ρ; `"mix"`: ρ_i = 1 − π_i(1 − h) |
| `disp` | `"pow"`, `"age"`, `"mix"` or `"const"` |
| `R` | `NA` estimates σe² (needs some women with two or more benign samples); a value in (0, 1) fixes it through the reliability |
| `zvar` | optional; `TRUE` lets the covariates in `zt` also enter the log-variance |

## The model

For woman *i*, benign sample *j* from region *r* and tumour sample *T*, on the Horvath linear predictor (LP) scale with
*A* = (age − 55)/10:

```
benign   N_ij = α + β A_i + δ_r + u_i + e_ij                               u_i ~ N(0, σu²),  e_ij ~ N(0, σe²)
tumour   T_i  = α + β A_i + π_i (γ0 + γ1 A_i + γ2 Z_i) + ρ u_i + ε_i       Var(ε_i) = σT² π_i^(2κ) exp(2θ A_i)
```

π_i is tumour purity and Z_i indicates a non-luminal PAM50 subtype. Further tumour covariates enter the malignant term
in the same way (π_i × covariate), so their coefficients are effects at full purity.

- λ = 1 + γ1/β is the age slope of the malignant component relative to the benign slope.
- R = σu²/(σu² + σe²) is the reliability of a single benign sample. It is estimated in GSE287331, where most women have
  three benign regions, and transferred to TCGA-BRCA: fixed at the estimate for point estimates and drawn from the
  GSE287331 bootstrap in each TCGA-BRCA bootstrap replicate.
- κ is the exponent with which the tumour-specific SD scales with purity (κ = 1: dilution alone).
- The likelihood is evaluated in closed form as p(N_i) p(T_i | N_i); see the header of `R/jm_model.R`.
- The fall in r² from benign to tumour tissue is split into slope, woman-level, structured (purity × subtype) and
  unexplained parts with Shapley values.
- One LP unit corresponds to 21 years above age 20.

## Repository layout

```
run_all.R                     runs analysis/00-07 in order and writes results/sessionInfo.txt
fit_cohort.R                  repeats the analyses in another cohort (see Using the model on your own data)
R/config.R                    seed, numbers of bootstrap and simulation replicates, QUICK switch
R/jm_model.R                  joint model: data preparation, likelihood, fit, derived quantities, delta method,
                              simulation, woman-level bootstrap
R/descriptive.R               paired descriptive statistics, HC3 intervals, Horvath inverse transformation
R/figures.R                   base-R figures
R/figures_sensitivity.R       model schematic, null predictors, non-malignant-cell sensitivity
analysis/00_data.R            loads the shipped tables
analysis/01_descriptive.R     Table 2, Table S1, preprocessing check, observed sign changes, bulk slopes
analysis/02_joint_gse.R       GSE287331 joint model, same-batch sensitivity
analysis/03_joint_tcga.R      TCGA-BRCA specification grid, main fits (CPE, ABSOLUTE), subtype-specific dispersion,
                              both purity estimates in the same tumours, tumour covariate models, two-stage estimator
analysis/04_identifiability.R parameter recovery in data simulated from the fitted models; classical error in purity
analysis/05_model_checks.R    benign residual agreement, predicted sign changes, dispersion by purity fifths,
                              standardised residuals, refit without |z| > 3
analysis/06_figures.R         Figures 2-6 and S1
analysis/07_sensitivity.R     sensitivity analyses, parameter table and model schematic (see the table above)
data/                         derived per-sample tables (see data/README.md)
results/                      output of the reference run
demo/                         one-minute Snakemake demo on simulated data (see demo/README.md)
example/                      simulated example data, its generating script and a fitting example
tests/test_model.R            likelihood against a brute-force multivariate normal, Shapley efficiency,
                              parameter recovery, HC3 identity, Horvath inverse transformation,
                              tumour-only purity exponent
workflow/                     optional wrapper around the author's local upstream project (see workflow/README.md)
```

`workflow/` cannot run from this repository alone: the raw data, the upstream code and some upstream-derived inputs it
needs are not included, and it does not download public data. The standalone route is
[Reproducing the results](#reproducing-the-results).

## Troubleshooting

| Problem | Fix |
|---|---|
| `snakemake: command not found` or `not recognized` | Call it through the environment's Python: `.venv/bin/python -m snakemake` (Windows: `.venv\Scripts\python.exe -m snakemake`). |
| `FileNotFoundError` or `[WinError 2]` when a step starts | R is not on the PATH: add `--config rscript="<full path to Rscript>"`. |
| `there is no package called 'data.table'` | Install it in the R that runs the steps (see [R](#r-required)). |
| `LockException: Directory cannot be locked` | An earlier run was interrupted: run the same command once with `--unlock`, then again without it. |
| A step fails | Read its log in `demo_out/logs/`. |
| pip installs Snakemake 7, or the install fails | Python is older than 3.11 (see [Python and Snakemake](#python-and-snakemake-demo-only)). |
| λ or κ appear as boxes in the figures | Run R in a UTF-8 locale. |

## Data, license and citation

`data/README.md` describes the sources, columns and MD5 checksums of the per-sample tables. All tables are derived from
open-access data (TCGA-BRCA through UCSC Xena and cBioPortal; GEO GSE287331), and no methylation beta values are
redistributed.

The code is released under the MIT license (see `LICENSE`). If you use the code or the derived data, please cite this
repository (`CITATION.cff`) and the original data sources listed in `data/README.md`.

**Article:** Öztornacı, R. O. (2026). Purity-Dependent Epigenetic Heterogeneity Weakens the Link Between DNA Methylation Age and Chronological Age in Breast Cancer. *Biology*, 15(24), 2307. [doi:10.3390/biology15242307](https://doi.org/10.3390/biology15242307).
