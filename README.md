# breast-dnam-decoupling

Code and derived per-sample data for a paired mixture location–scale model of DNA methylation (DNAm) age in breast
tumours and benign breast tissue, applied to TCGA-BRCA and GEO GSE287331. The repository reproduces every table, figure
and reported number of the accompanying manuscript (under review) from small per-sample tables: Horvath linear
predictor, age, tumour purity, PAM50 subtype and, for TCGA-BRCA tumours, aneuploidy, tumour mutation burden, TP53 status
and the epiTOC2 mitotic score. No methylation beta values are needed or redistributed.

Türkçe kurulum ve çalıştırma rehberi en altta: [Türkçe](#türkçe).

| Goal | Needs | Time | Section |
|---|---|---|---|
| See the model work on simulated data, with an HTML report | R + `data.table`, Python ≥ 3.11 + Snakemake | about 1 min | [3. Demo](#3-run-the-demo) |
| Reproduce all tables, figures and numbers | R + `data.table` | about 20 min on one core | [4. Reproduce](#4-reproduce-the-results) |
| Fit the model to your own data | R + `data.table` | seconds | [5. Your own data](#5-fit-the-model-to-your-own-data) |
| Rerun the upstream processing of the raw data | the author's local project | hours | [Optional wrapper](#optional-upstream-wrapper-snakemake) |

## 1. Get the repository

```sh
git clone https://github.com/onurslash/breast-dnam-decoupling.git
cd breast-dnam-decoupling
```

Without git: on GitHub, **Code → Download ZIP**, unzip, and open a terminal in the unzipped folder.
All commands below are run from this folder (the repository root).

## 2. Install the software

### 2.1 R (needed for everything)

R ≥ 4.1 with the `data.table` package (reference run: R 4.3.3, data.table 1.14.10, Linux).

1. Install R from CRAN: <https://cran.r-project.org>. Windows: run the installer with the default options. macOS: install
   the `.pkg`. Debian/Ubuntu: `sudo apt install r-base`.
2. Install `data.table`. In R: `install.packages("data.table")`, or from a terminal:

   ```sh
   Rscript -e "install.packages('data.table', repos = 'https://cloud.r-project.org')"
   ```

3. Check:

   ```sh
   Rscript -e "library(data.table); cat(R.version.string, '\n')"
   ```

**Windows:** the R installer does not put `Rscript` on the PATH. Find the installed version with
`Get-ChildItem "C:\Program Files\R"` (PowerShell) and call Rscript with its full path, for example
`& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" --version`. Alternatively, add `C:\Program Files\R\R-4.6.1\bin` to the
PATH (System → Environment variables) and open a new terminal.

### 2.2 Python and Snakemake (needed only for the demo)

Snakemake 8 or 9 (tested: 8.30.0 and 9.27.1). Both need **Python ≥ 3.11**; with an older Python, pip silently installs
an old Snakemake.

1. Install Python ≥ 3.11 if needed: <https://www.python.org/downloads/> (Windows: the installer also installs the `py`
   launcher). Check with `py --version` (Windows) or `python3 --version` (macOS, Linux).
2. Create a virtual environment inside the repository folder and install Snakemake into it.

   Windows (PowerShell):

   ```powershell
   py -m venv .venv
   .venv\Scripts\python.exe -m pip install --upgrade pip
   .venv\Scripts\python.exe -m pip install snakemake
   .venv\Scripts\python.exe -m snakemake --version
   ```

   macOS / Linux:

   ```sh
   python3 -m venv .venv
   .venv/bin/python -m pip install --upgrade pip
   .venv/bin/python -m pip install snakemake
   .venv/bin/python -m snakemake --version
   ```

   With conda or mamba instead:

   ```sh
   conda create -c conda-forge -c bioconda -n snakemake snakemake
   conda activate snakemake
   snakemake --version
   ```

Calling the environment's Python directly, as above, needs no activation, so PowerShell's script execution policy, which
can block `Activate.ps1`, does not matter. `.venv/` is ignored by git.

## 3. Run the demo

The demo simulates paired benign and tumour DNAm age for 200 women from the model with known parameters (close to the
TCGA-BRCA fit), fits the model, refits it to 20 further simulated data sets to check parameter recovery, and writes a
self-contained HTML report. Nothing is downloaded.

1. **Preview the plan** (nothing is run). It lists 26 jobs: `simulate`, `fit`, 20 × `replicate`, `recovery`,
   `figures`, `report` and `all`.

   ```sh
   .venv/bin/python -m snakemake -s demo/Snakefile --cores 4 -n
   ```

2. **Run.** macOS / Linux:

   ```sh
   .venv/bin/python -m snakemake -s demo/Snakefile --cores 4
   ```

   Windows (PowerShell); change the R version in the path to yours, or drop `--config rscript=...` if Rscript is on the
   PATH. `--force-use-threads` runs each step as a thread of the main Snakemake process instead of a separate process,
   which is more reliable on Windows.

   ```powershell
   .venv\Scripts\python.exe -m snakemake -s demo/Snakefile --cores 4 --force-use-threads --config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
   ```

   With conda, replace `.venv/bin/python -m snakemake` by `snakemake`.

3. **Open** `demo_out/report.html` in a browser. It shows:
   1. the estimates of one simulated data set against the true values, with 95% intervals;
   2. bias, empirical SD and interval coverage over the 20 replicate data sets;
   3. the simulated data: DNAm age against age, and the tumour scatter that grows with purity.

Output folder:

```
demo_out/data/            simulated.csv, truth.csv
demo_out/results/         estimates.csv (one data set), recovery.csv (bias, SD and coverage over the replicates)
demo_out/recovery/        rep1.csv ... rep20.csv
demo_out/figures/         data.png, estimates.png
demo_out/logs/            one log per step
demo_out/report.html      the report
```

Settings are in `demo/config.yaml` (`women`, `seed`, `replicates`, `bootstrap`, `out`, `rscript`) and can be changed on
the command line, for example `--config replicates=100 bootstrap=200` (`bootstrap` adds woman-level bootstrap intervals
for the main data set and takes longer). Snakemake reruns only steps whose inputs or settings changed; to start again,
delete `demo_out/` or add `--forceall`. The run takes under a minute with 4 cores (tested on Linux with Snakemake 8.30.0 and
9.27.1).

## 4. Reproduce the results

Snakemake is not needed. From the repository root:

```sh
Rscript tests/test_model.R        # checks of the model code                               (seconds)
QUICK=1 Rscript run_all.R         # smoke test with few replicates -> results_quick/       (about 1 min)
Rscript run_all.R                 # full analysis -> results/                             (about 20 min on one core)
```

In PowerShell, set the QUICK switch with `$env:QUICK = "1"; Rscript run_all.R; Remove-Item Env:QUICK`.

`results/` holds the output of the reference run, and a full run overwrites it, so `git diff --stat results/` shows
whether a run reproduced the published numbers (no output: identical). On another platform or BLAS library, results that
come from numerical optimisation can differ in the last printed digits. QUICK output goes to `results_quick/` and never
overwrites the reference results; its intervals are not the published ones.

Random number streams (bootstraps, simulations) are derived from the base seed `SEED = 1923` in `R/config.R`
(`SEED + 1` for the TCGA-BRCA bootstrap that draws R from GSE287331, `SEED + 2` for the paired bootstrap of the tumour
covariate models). Figures use the Cairo PNG device with the DejaVu Sans font; run R in a UTF-8 locale (the default on
Windows from R 4.2) so that λ, κ and the Turkish labels render. If DejaVu Sans is not installed, another font is used.

### Tables and figures to code

| Item | Script | Output in `results/` |
|---|---|---|
| Table 1 | `01_descriptive.R` | `table1_descriptive.csv` |
| Table 2 | `02_joint_gse.R`, `03_joint_tcga.R` | `gse_joint_main.csv`, `tcga_joint_main_CPE.csv`, `tcga_joint_main_ABSOLUTE.csv` |
| Table 3 | `03_joint_tcga.R` | `tcga_joint_grid.csv` (rows with `R` = 0.492), `tcga_subtype_variance.csv` |
| Table 4 (tumour covariates) | `03_joint_tcga.R` | `tcga_covariate_models.csv`, `tcga_covariate_effects.csv`, `tcga_covariate_reduction.csv` |
| Table S1 | `01_descriptive.R` | `tableS1_multiclock.csv` |
| Table S2, purity-error simulation | `04_identifiability.R` | `identifiability.csv`, `purity_error.csv` |
| Figures 1–5, Figure S1 | `06_figures.R` | `figures/en_fig1.png` … `figures/en_fig5.png`, `figures/en_figS1.png` (`tr_` for Turkish labels) |
| Bulk slopes, preprocessing, observed sign changes | `01_descriptive.R` | `tcga_bulk_slopes.csv`, `preprocessing_levels.csv`, `signflip_observed.csv` |
| Same-batch reliability | `02_joint_gse.R` | `gse_joint_samebatch.csv` |
| Two-stage λ, sensitivity to R, subtype-dependent variance, CPE vs ABSOLUTE in the same tumours | `03_joint_tcga.R` | `tcga_two_stage_lambda.csv`, `tcga_joint_grid.csv`, `tcga_subtype_variance.csv`, `tcga_same_tumours.csv` |
| Residual agreement, predicted sign changes, dispersion by purity, standardised residuals, influence | `05_model_checks.R` | `gse_benign_residuals.csv`, `signflip_model.csv`, `signflip_simulated.csv`, `dispersion_by_purity.csv`, `dispersion_model_curves.csv`, `tcga_standardized_residuals.csv`, `tcga_influence.csv` |

Columns: `est` point estimate; `lo`, `hi` delta-method 95% limits; `boot_lo`, `boot_hi` woman-level bootstrap percentile
limits; `bootR_lo`, `bootR_hi` (TCGA-BRCA) the same with R drawn from the GSE287331 bootstrap in each replicate, so that
the intervals carry the uncertainty of the transferred reliability (the intervals reported in the manuscript);
`hc3_lo`, `hc3_hi` HC3 limits with a t(n − 2) quantile. Slopes are years of DNAm age per 10 years of age; SDs are in
years. `unexplained_sd_years` is the SD of E[Var(ε_i)] over tumours and `structured_sd_years` the SD of the purity and
subtype (and covariate) terms not explained by age. Covariate outputs: `years_full_purity` (coefficient × 21, with
delta-method `lo`, `hi`); `reduction` is the proportional fall in E[Var(ε_i)] relative to the subtype-only model, with
paired bootstrap limits, the number of replicates in which both fits converged (`valid`) and the likelihood-ratio
p value (`lrt_p`).

Descriptive statistics (Table 1) are computed on the LP scale multiplied by 21, like the model. The inverse-transformed
DNAm age in years gives the same values except for one GSE287331 tumour with DNAm age below 20 years, which moves the
GSE287331 tumour slope from 5.062 to 5.066 years per decade (5.06 vs 5.07 at two decimals).

## 5. Fit the model to your own data

```sh
Rscript example/run_example.R     # fits a small simulated data set and compares the estimates with the true values
```

```r
library(data.table); source("R/jm_model.R")
d <- fread("example/example_data.csv")    # one row per sample: patient, region, age, lp (+ purity, NL for tumours)
X <- jm_prep(d, regions = c("CUB", "OQ"), purity = "purity", zt = "NL")   # tumour rows have region "TU"
spec <- list(purity = TRUE, rho = "const", disp = "pow", R = NA)
fit <- jm_fit(X, spec)
jm_table(fit, X, spec)                     # derived quantities with delta-method intervals
jm_boot(X, spec, fit, B = 1000)            # woman-level bootstrap replicates
```

Input: one row per sample with `patient`, `region` (benign region codes, `"TU"` for the tumour), `age` (years), `lp`
and, for tumours, `purity` (0–1) and `NL` (1 = non-luminal subtype). `lp` must be the clock's linear predictor, not DNAm
age in years. Horvath's clock predicts a transformed age, F(age) = log(age + 1) − log(21) up to 20 years and
(age − 20)/21 above; from DNAm age in years, LP = (DNAm age − 20)/21 above 20 years and log(DNAm age + 1) − log(21)
otherwise. Results are converted back to years with `YR = 21`.

`spec` options:

- `purity`: `TRUE` gives the purity-scaled malignant term and λ; `FALSE` gives a bulk tumour term and λ_bulk.
- `rho`: `"const"` for a constant ρ; `"mix"` for ρ_i = 1 − π_i(1 − h).
- `disp`: `"pow"`, `"age"`, `"mix"` or `"const"`.
- `R`: `NA` estimates σe² and needs some women with two or more benign samples; a value in (0, 1) fixes σe² through the
  reliability.
- `zvar = TRUE` (optional): the tumour covariates in `zt` also enter the log-variance (subtype-specific dispersion).

## Model

Woman *i*, benign sample *j* from region *r*, tumour sample *T*; Horvath linear predictor (LP) scale; *A* = (age − 55)/10.

```
benign   N_ij = α + β A_i + δ_r + u_i + e_ij                               u_i ~ N(0, σu²),  e_ij ~ N(0, σe²)
tumour   T_i  = α + β A_i + π_i (γ0 + γ1 A_i + γ2 Z_i) + ρ u_i + ε_i       Var(ε_i) = σT² π_i^(2κ) exp(2θ A_i)
```

π_i is tumour purity and Z_i indicates a non-luminal PAM50 subtype. Further tumour covariates enter the malignant term in
the same way (π_i × covariate), so their coefficients are effects at full purity.

- λ = 1 + γ1/β is the age slope of the malignant component relative to the benign slope.
- R = σu²/(σu² + σe²) is the reliability of a single benign sample. It is estimated in GSE287331, where most women
  have three benign regions, and transferred to TCGA-BRCA: fixed at the estimate for point estimates and drawn from the
  GSE287331 bootstrap in each TCGA-BRCA bootstrap replicate.
- κ is the exponent with which the tumour-specific SD scales with purity (κ = 1: dilution alone).
- The likelihood is evaluated in closed form as p(N_i) p(T_i | N_i); see the header of `R/jm_model.R`.
- The fall in r² from benign to tumour tissue is split into slope, woman-level, structured (purity × subtype)
  and unexplained parts with Shapley values.
- One LP unit corresponds to 21 years above age 20.

## Repository layout

```
run_all.R             runs analysis/00-06 in order and writes results/sessionInfo.txt
R/config.R            seed, numbers of bootstrap and simulation replicates, QUICK switch
R/jm_model.R          joint model: data preparation, likelihood, fit, derived quantities, delta method,
                      simulation, woman-level bootstrap
R/descriptive.R       paired descriptive statistics, HC3 intervals, Horvath inverse transformation
R/figures.R           base-R figures (English and Turkish labels)
analysis/00_data.R            load the shipped tables
analysis/01_descriptive.R     Table 1, Table S1, preprocessing check, observed sign changes, bulk slopes
analysis/02_joint_gse.R       GSE287331 joint model, same-batch sensitivity
analysis/03_joint_tcga.R      TCGA-BRCA specification grid, main fits (CPE, ABSOLUTE), subtype-specific dispersion,
                              same tumours with both purity estimates, tumour covariate models, two-stage estimator
analysis/04_identifiability.R parameter recovery in data simulated from the fitted models (real designs);
                              effect of classical error in purity
analysis/05_model_checks.R    benign residual agreement, predicted sign changes, dispersion by purity fifths,
                              standardised residuals and a refit without |z| > 3
analysis/06_figures.R         Figures 1-5 and S1
data/                 derived per-sample tables (see data/README.md)
results/              output of the reference run
demo/                 one-minute Snakemake demo on simulated data with an HTML report (section 3)
example/              simulated example data, the script that generated it, and a fitting example (section 5)
tests/test_model.R    likelihood against brute-force multivariate normal, Shapley efficiency,
                      parameter recovery, HC3 identity, Horvath inverse transformation
workflow/             optional Snakemake wrapper around the author's local upstream project; not runnable from this
                      repository alone (see workflow/README.md)
```

## Optional upstream wrapper (Snakemake)

`workflow/` is an optional Snakemake wrapper around the author's original local project. It cannot run from this
repository alone: the locally stored raw data, the upstream R code and some upstream-derived inputs it needs are not
included, and it does not download the public data (see `workflow/README.md`). Its steps from the upstream outputs
onwards were tested and reproduce `data/` and `results/` exactly; a complete raw-data run has not been verified. The
standalone reproduction route is section 4.

## Troubleshooting

| Message | Fix |
|---|---|
| `snakemake: command not found` / `not recognized` | Call it through the environment's Python: `.venv/bin/python -m snakemake` (Windows: `.venv\Scripts\python.exe -m snakemake`). |
| `FileNotFoundError` or `[WinError 2]` when a step starts | R is not on the PATH: add `--config rscript="<full path to Rscript>"`. |
| `there is no package called 'data.table'` | Install it in the R that runs the steps (section 2.1). |
| `LockException: Directory cannot be locked` | An earlier run was interrupted: run the same command once with `--unlock`, then again without it. |
| A step fails | Read its log in `demo_out/logs/`. |
| pip installs Snakemake 7 or fails | Python is older than 3.11 (section 2.2). |
| λ or κ shown as boxes in figures | Run R in a UTF-8 locale (section 4). |

## Data

`data/README.md` describes the sources, the columns and the MD5 checksums. All tables are derived from open-access data
(TCGA-BRCA through UCSC Xena and cBioPortal; GEO GSE287331). No methylation beta values are redistributed.

## License and citation

Code: MIT (see `LICENSE`). If you use the code or the derived data, please cite this repository (`CITATION.cff`) and the
original data sources listed in `data/README.md`. The reference of the accompanying article will be added on
publication.

## Türkçe

Bu repo, meme tümörü ve benign meme dokusunda DNA metilasyon (DNAm) yaşı için eşleşmiş karışım konum-ölçek modelinin
kodunu ve türetilmiş örnek düzeyindeki verilerini içerir (TCGA-BRCA ve GEO GSE287331). Değerlendirme aşamasındaki
makalenin bütün tablo, şekil ve sayıları `data/` klasöründeki küçük tablolardan yeniden üretilir; metilasyon beta
değerleri gerekmez.

**1. Repoyu indirin.** `git clone https://github.com/onurslash/breast-dnam-decoupling.git` ve
`cd breast-dnam-decoupling`; ya da GitHub'da **Code → Download ZIP**. Aşağıdaki bütün komutlar repo klasöründe çalıştırılır.

**2. R'ı kurun (her şey için gerekli).** R ≥ 4.1: <https://cran.r-project.org>. Sonra
`Rscript -e "install.packages('data.table', repos = 'https://cloud.r-project.org')"`. Windows'ta kurulum Rscript'i
PATH'e eklemez: kurulu sürümü PowerShell'de `Get-ChildItem "C:\Program Files\R"` ile bulun ve tam yolu kullanın
(ör. `& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" --version`) ya da `bin` klasörünü PATH'e ekleyin.

**3. Python ve Snakemake'i kurun (yalnız demo için).** Snakemake 8 ve 9 **Python ≥ 3.11** ister (eski Python'da pip eski
bir Snakemake kurar). Python: <https://www.python.org/downloads/>; sürüm kontrolü `py --version` (Windows) ya da
`python3 --version`. Sonra repo klasöründe bir sanal ortam açıp Snakemake'i kurun:

```powershell
py -m venv .venv                                          # Windows (PowerShell)
.venv\Scripts\python.exe -m pip install snakemake
.venv\Scripts\python.exe -m snakemake --version
```
```sh
python3 -m venv .venv                                     # macOS / Linux
.venv/bin/python -m pip install snakemake
.venv/bin/python -m snakemake --version
```

Conda ile: `conda create -c conda-forge -c bioconda -n snakemake snakemake`, `conda activate snakemake`.

**4. Demoyu çalıştırın (yaklaşık 1 dakika, indirme yok).** Demo, bilinen parametrelerle (TCGA-BRCA uyumuna yakın) 200 kadın
için eşleşmiş benign ve tümör DNAm yaşı simüle eder, modeli uyumlar, 20 ek simüle veri setinde parametrelerin geri
kazanımını kontrol eder ve tarayıcıda açılan tek dosyalık bir rapor yazar.

```sh
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4 -n      # yalnız plan: 26 iş, hiçbir şey çalışmaz
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4         # macOS / Linux
```
```powershell
.venv\Scripts\python.exe -m snakemake -s demo/Snakefile --cores 4 --force-use-threads --config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
```

Windows'ta yoldaki R sürümünü kendi sürümünüzle değiştirin; Rscript PATH'teyse `--config rscript=...` kısmı gerekmez.
Rapor: `demo_out/report.html`. İçinde (1) tek veri setinde tahminler ve gerçek değerler, %95 aralıklarıyla; (2) 20 veri
setinde yanlılık, ampirik SD ve kapsama; (3) simüle verinin grafikleri vardır. Ayarlar `demo/config.yaml` dosyasındadır
ya da komut satırından değiştirilir (ör. `--config replicates=100 bootstrap=200`). Baştan çalıştırmak için `demo_out/`
klasörünü silin ya da `--forceall` ekleyin.

**5. Makalenin sonuçlarını yeniden üretin (Snakemake gerekmez).**

```sh
Rscript tests/test_model.R        # model kodunun testleri (saniyeler)
QUICK=1 Rscript run_all.R         # az tekrarlı hızlı deneme -> results_quick/ (yaklaşık 1 dk)
Rscript run_all.R                 # tam analiz -> results/ (tek çekirdekte yaklaşık 20 dk)
```

PowerShell'de QUICK: `$env:QUICK = "1"; Rscript run_all.R; Remove-Item Env:QUICK`. Tam koşudan sonra
`git diff --stat results/` boş çıkıyorsa sonuçlar birebir üretilmiştir; başka platformda optimizasyondan gelen
sonuçların son basamakları değişebilir.

**6. Kendi verinize uygulayın.** `Rscript example/run_example.R` küçük bir simüle veri setinde modeli uyumlar. Girdi:
örnek başına bir satır; `patient`, `region` (benign bölge kodları, tümör için `"TU"`), `age`, `lp` ve tümörler için `purity`
(0–1) ile `NL` (1 = luminal olmayan alt tip). `lp` yıl cinsinden DNAm yaşı değil, saatin doğrusal öngörücüsüdür: 20 yaşın
üzerinde LP = (DNAm yaşı − 20)/21. Ayrıntılar için yukarıdaki 5. bölüme bakın.

**Sorun giderme.** `snakemake` bulunamıyorsa ortamın Python'u üzerinden çağırın (`.venv\Scripts\python.exe -m snakemake`).
Bir adım `FileNotFoundError`/`[WinError 2]` verirse Rscript yolunu `--config rscript=...` ile verin. Yarıda kalan bir
koşudan sonra `LockException` alırsanız komutu bir kez `--unlock` ile çalıştırın. Hata veren adımın kaydı
`demo_out/logs/` klasöründedir.
