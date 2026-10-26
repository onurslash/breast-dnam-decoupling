"""Self-contained HTML report of the demo (figures embedded, no external files or network)."""
import base64, csv, datetime, html, platform
from pathlib import Path

KEY = {"b_years_per_decade": "Benign slope (years per decade)", "lambda": "Malignant slope ratio, λ",
       "R": "Reliability of one benign sample, R", "rho": "Tumour loading on woman-level deviation, ρ",
       "kappa": "Purity exponent of dispersion, κ", "tumour_specific_sd_years": "Total tumour-specific SD (years)",
       "shapley_unexplained": "Share of fall in r²: unexplained tumour-specific", "shapley_slope": "Share of fall in r²: bulk age slope"}


def _rows(p):
    with open(p, encoding="utf-8") as f:
        return {r["quantity"]: r for r in csv.DictReader(f)}


def _img(p):
    return f'<img alt="{Path(p).stem}" src="data:image/png;base64,{base64.b64encode(Path(p).read_bytes()).decode()}">'


def write(out, estimates, recovery, figures, log_sim, log_fit, config, r_version):
    e, r = _rows(estimates), _rows(recovery)
    f = lambda x, k=3: f"{float(x):.{k}f}"
    boot = "boot_lo" in next(iter(e.values()))
    bcol = lambda q: f"<td>{f(e[q]['boot_lo'])} to {f(e[q]['boot_hi'])}</td>" if boot else ""
    est = "".join(f"<tr><td>{KEY[q]}</td><td>{f(e[q]['truth'])}</td><td>{f(e[q]['est'])}</td>"
                  f"<td>{f(e[q]['lo'])} to {f(e[q]['hi'])}</td>{bcol(q)}<td>{'yes' if e[q]['covered'] == 'TRUE' else 'no'}</td></tr>" for q in KEY)
    rec = "".join(f"<tr><td>{KEY[q]}</td><td>{f(r[q]['truth'])}</td><td>{f(r[q]['mean_est'])}</td><td>{f(r[q]['bias'])}</td>"
                  f"<td>{f(r[q]['emp_sd'])}</td><td>{f(r[q]['coverage'], 2)}</td></tr>" for q in KEY)
    n_cov = sum(e[q]["covered"] == "TRUE" for q in KEY)
    reps = int(r["lambda"]["replicates"])
    sim = html.escape(Path(log_sim).read_text(encoding="utf-8").strip().splitlines()[-1])
    conv = html.escape(Path(log_fit).read_text(encoding="utf-8").strip().splitlines()[0])
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Demo report</title><style>
body{{font:15px/1.55 Georgia,serif;max-width:960px;margin:2rem auto;padding:0 16px;color:#222;background:#fff}}
h1{{font-size:1.5rem}} h2{{font-size:1.15rem;margin-top:2rem}} table{{border-collapse:collapse;width:100%;font-size:.9rem}}
th,td{{border-bottom:1px solid #ddd;padding:.3rem .5rem;text-align:right}} th:first-child,td:first-child{{text-align:left}}
img{{max-width:100%;height:auto;margin:.5rem 0}} .note{{color:#555;font-size:.88rem}} code{{background:#f3f3f3;padding:0 .2rem}}
</style></head><body>
<h1>Paired mixture location–scale model: simulation demo</h1>
<p>Data were simulated from the model with known parameters close to the TCGA-BRCA fit ({html.escape(sim)}; seed {config['seed']}).
Most women have one or two benign samples (CUB, OQ), so the reliability of a single benign sample, R, is estimated rather than fixed.
The model was then fitted by maximum likelihood; intervals are delta-method 95% intervals.</p>
<h2>1. Estimates against the true values (one data set)</h2>
<table><tr><th>Quantity</th><th>Truth</th><th>Estimate</th><th>95% interval</th>{'<th>Bootstrap 95% interval</th>' if boot else ''}<th>Covers truth</th></tr>{est}</table>
<p class="note">{n_cov} of {len(KEY)} delta-method intervals cover the true value. Fit: {conv}.</p>
{_img(figures[1])}
<h2>2. Parameter recovery over {reps} simulated data sets</h2>
<table><tr><th>Quantity</th><th>Truth</th><th>Mean estimate</th><th>Bias</th><th>Empirical SD</th><th>Coverage</th></tr>{rec}</table>
<p class="note">Coverage is the share of replicates whose 95% interval contains the truth; with {reps} replicates it is itself uncertain
(about ±{100 * 1.96 * (0.95 * 0.05 / reps) ** 0.5:.0f} percentage points). Increase <code>replicates</code> in <code>demo/config.yaml</code> for a sharper check.</p>
<h2>3. The simulated data</h2>
{_img(figures[0])}
<p class="note">A: DNAm age against chronological age; the dotted line is identity. B: tumour DNAm age minus the benign regression line;
its spread grows with purity because κ = 1.8.</p>
<h2>4. Run</h2>
<p class="note">{datetime.datetime.now().isoformat(timespec='seconds')} · {html.escape(platform.platform())} · Python {platform.python_version()} ·
{html.escape(r_version)} · women {config['women']}, replicates {config['replicates']}, bootstrap {config['bootstrap']}.
Model code: <code>R/jm_model.R</code>; demo code: <code>demo/</code>.</p>
</body></html>"""
    Path(out).write_text(page, encoding="utf-8")
