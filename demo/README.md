# Demo

Simulates paired benign and tumour DNAm age from the model with known parameters (close to the TCGA-BRCA estimates),
fits the model, checks parameter recovery over 20 further simulated data sets and writes a self-contained report,
`demo_out/report.html`. It takes under a minute and downloads nothing.

Installation and full instructions are in the [main README](../README.md#demo). From the repository root:

```sh
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4 -n    # preview: 26 jobs
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4       # run (macOS / Linux)
```

```powershell
# Windows (PowerShell); adjust the R version in the path
.venv\Scripts\python.exe -m snakemake -s demo/Snakefile --cores 4 --force-use-threads --config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
```

| File | Role |
|---|---|
| `Snakefile` | the workflow: simulate → fit, 20 × replicate → recovery → figures → report |
| `config.yaml` | number of women, seed, replicate data sets, bootstrap replicates, output folder, path to Rscript |
| `scripts/demo_lib.R` | true parameters, simulation and fitting, built on `R/jm_model.R` |
| `scripts/simulate.R`, `fit.R`, `replicate.R`, `recovery.R`, `figures.R` | one script per step |
| `scripts/report.py` | the HTML report |

Tested with Snakemake 8.30.0 and 9.27.1 and R 4.3.3 on Linux.
