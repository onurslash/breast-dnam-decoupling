# Quick demo (about one minute, no downloads)

Simulates paired benign and tumour DNAm age from the model with known parameters (close to the TCGA-BRCA fit),
fits the model, repeats this on 20 further simulated data sets to check parameter recovery, and writes a
self-contained report: `demo_out/report.html` (open it in any browser).

Türkçe açıklama aşağıda.

## Install

1. **R ≥ 4.1** with `data.table`: in R, `install.packages("data.table")`.
2. **Python ≥ 3.11** with **Snakemake 8 or 9** (both need Python ≥ 3.11), in a virtual environment:

   Windows (PowerShell), from the repository folder:
   ```powershell
   py -m venv .venv
   .venv\Scripts\python.exe -m pip install snakemake
   ```
   macOS / Linux:
   ```sh
   python3 -m venv .venv
   .venv/bin/python -m pip install snakemake
   ```
   (or with conda: `conda create -c conda-forge -c bioconda -n snakemake snakemake`)

## Run

From the repository folder:

```powershell
# Windows: give the path of Rscript.exe unless R is on the PATH
.venv\Scripts\python.exe -m snakemake -s demo/Snakefile --cores 4 --force-use-threads --config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
```
```sh
# macOS / Linux
.venv/bin/python -m snakemake -s demo/Snakefile --cores 4
```

Add `-n` first to see the plan (26 jobs) without running anything. Settings are in `demo/config.yaml`
(`women`, `seed`, `replicates`, `bootstrap`); they can also be changed on the command line, for example
`--config replicates=100 bootstrap=200`. Delete `demo_out/` to start again.

## What the report shows

1. The estimates of one simulated data set against the true values, with 95% intervals.
2. Bias, empirical SD and interval coverage over the replicate data sets.
3. The simulated data: DNAm age against age, and the tumour scatter that grows with purity.

Tested with Snakemake 8.30.0 and 9.27.1, R 4.3.3, on Linux; under a minute with 4 cores.

## Türkçe

Bu demo, modeli gerçek veriye gerek olmadan bir dakikada denemek isteyenler için. Bilinen parametrelerle
(TCGA-BRCA uyumuna yakın) eşleşmiş benign ve tümör DNAm yaşı simüle eder, modeli uyumlar, 20 ek simüle veri setinde
parametrelerin geri kazanımını kontrol eder ve tarayıcıda açılan tek dosyalık bir rapor yazar: `demo_out/report.html`.

Kurulum: R'da `install.packages("data.table")`; Python ≥ 3.11 ile bir sanal ortam açıp `pip install snakemake`
(yukarıdaki komutlar). Adım adım kurulum ve sorun giderme ana `README.md` dosyasındadır. Çalıştırma: repo klasöründe yukarıdaki tek satır. Windows'ta R PATH'te değilse
`--config rscript="C:/Program Files/R/R-4.6.1/bin/Rscript.exe"` ile Rscript'in yerini verin. Önce `-n` eklenirse
hiçbir şey çalıştırmadan planı (26 iş) gösterir. Ayarlar `demo/config.yaml` dosyasında.
