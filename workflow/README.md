# Optional upstream wrapper

This folder is an optional Snakemake wrapper around the author's original local project (`clock-paper`), which holds
the raw data and the upstream R code that produced the per-sample tables in `data/`.

> **It cannot run from this repository alone.** The raw data, the upstream code and some upstream-derived inputs are not
> included, and the wrapper does not download public data. To reproduce the results, use the standalone route in the
> [main README](../README.md#reproducing-the-results): `Rscript tests/test_model.R` and `Rscript run_all.R` on the tables
> in `data/`.

## Required local files

The `clock_paper` folder set in `config.yaml` must contain:

- the upstream R and Python scripts in `analysis_v2/` and their reference package;
- the locally stored raw data used by those scripts (GSE69914 series matrix, GSE287331 IDAT archive, TCGA-BRCA 450K
  matrix) and their small inputs;
- earlier analysis outputs and inputs in `kongre_2026_epigenetik/revizyon_2026_10_15/analysis/`;
- the extracted GSE287331 clock-CpG matrix `gse287331_clock_pilot_v14/GSE287331_clock_CpGs.csv` and
  `GSE287331_meta.csv.gz`.

`scripts/upstream.py` lists the exact paths.

## Stages

1. **stage_inputs** copies the required files into a separate run directory and checks them by SHA-256. The source
   project is only read, and its hashes are checked again at the end. Files whose names point to protected allocation
   or salt files are refused before they are opened.
2. **reference, B1–B5** run the original upstream R scripts on the copies (clock scores, IDAT preprocessing, six clocks,
   TCGA covariates); `reference` must reproduce the 119 locked reference values exactly.
3. **gse_lp** computes the Horvath linear predictor of the 446 GSE287331 samples.
4. **make_data** writes the five per-sample tables of `data/`.
5. **paper_tests, paper_results** run `tests/test_model.R` and `run_all.R` on those tables.
6. **compare, report** compare the regenerated `data/` and `results/` with the repository copies (identical bytes, or
   numerically equal within a relative tolerance of 1e-4 after sorting) and write `report/workflow_report.md`.

The steps from the upstream outputs onwards have been tested and reproduce `data/` and `results/` exactly; a complete run
from the raw data has not been verified. A run should be judged by its logs and comparison report.

## Requirements and commands

R with `data.table`, `R.utils`, `nlme`, `minfi`, `wateRmelon`, `RPMM` and the EPIC manifest and annotation packages;
Python ≥ 3.11 with Snakemake 8 (configured for 8.30.0: `python -m pip install snakemake==8.30.0`); about 25 GB of free
disk and 3–4 hours. The paths in `config.yaml` are the author's and must be adapted.

```powershell
cd workflow
python -m snakemake -n --cores 4                         # plan only
python -m snakemake --cores 4 --force-use-threads        # run (Windows)
```

An interrupted run continues with the same command and reuses completed steps. Logs are written to
`<run directory>/logs/`; use a new, empty run directory for a fresh run. Every comparison should report `identical` or
`equal within tolerance`; inspect any `CHECK` before claiming reproduction.

## Inputs of the sensitivity analyses

Two scripts build the per-sample tables used by `analysis/07_sensitivity.R`; like the wrapper, they need data that are not
in this repository.

- `scripts/null_lp.py` reads the full TCGA-BRCA 450K beta matrix (UCSC Xena, `TCGA.BRCA.sampleMap/HumanMethylation450`)
  and writes the 600 null linear predictors, their CpG sets and the epiTOC2 CpG betas (Python 3 with NumPy, about one
  minute and 1 GB of disk).
- `scripts/sensitivity_inputs.R` reads the 353-CpG beta tables of both cohorts, the GEO metadata of GSE287331, the clock
  reference values, the cBioPortal files of `brca_tcga_pan_can_atlas_2018` (`data_cna_hg19.seg`,
  `data_mrna_seq_v2_rsem.txt`), the TCGA clinical matrix and the HM450 hg19 manifest, and writes
  `data/tcga_brca_sensitivity.csv`, `data/gse287331_sensitivity.csv`, `data/tcga_null_lp.csv.gz` and
  `data/clock_cpgs_missing.csv`. It first checks that it reproduces the shipped Horvath LPs exactly.
