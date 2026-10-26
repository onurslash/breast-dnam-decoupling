"""Upstream stages (raw public data -> per-sample clock scores and covariates).

Orchestration only: every statistic is computed by the original R scripts of the analysis_v2 pipeline, which run on
copies of their inputs inside the run directory. Sources are only read and are hash-checked again at the end.
No discovery/held-out allocation, salt or confirmatory model is opened or used.
"""
from pathlib import Path
import datetime, hashlib, json, os, shutil, subprocess, sys

FORBIDDEN = ("discovery", "heldout", "held-out", "holdout", "salt")
REFERENCE_SHA256 = "74cd63f3e45d0a02a326f0a87878fad7c38535d19bbfbc3503b1e053dfcb7d29"   # 119-row congress reference values
CONGRESS = "kongre_2026_epigenetik/revizyon_2026_10_15/analysis"
CONGRESS_FILES = ["results/TCGA_sample_ages_years.csv", "results/TCGA_female_primary_pairs_years.csv",
                  "results/GSE_CUB_primary_pairs_years.csv", "results/TCGA_female_primary_estimates.csv",
                  "results/GSE_CUB_primary_estimates.csv", "results/influence_sensitivity.csv",
                  "inputs/GSE287331_meta.csv", "inputs/gse_clock_probe_matrix.csv"]
TOP_CODE = ["00_stage0_report_v2.R", "01_B1_GSE69914_v2.R", "02_B2_lambda_v2.R"]
SMALL_SOURCES = ["B2_v2/data_v2", "B4_v2/sources_v2", "B5_v2/data_v2"]
GENERATED = {"TCGA_epiTOC2_v2.csv", "TCGA_TP53_v2.csv", "TCGA_methylation_cluster_v2.csv"}
LARGE = {"B1_v2/data_v2/GSE69914_series_matrix_v2.txt.gz": 1607996605,
         "B3_v2/data_v2/GSE287331_RAW_v2.tar": 6732718080,
         "B4_v2/data_v2/TCGA_BRCA_full_beta_v2.tsv.gz": 783161707}
GSE_LP_INPUTS = {"gse287331_clock_pilot_v14/GSE287331_clock_CpGs.csv": "gse_lp/GSE287331_clock_CpGs.csv",
                 "GSE287331_meta.csv.gz": "gse_lp/GSE287331_meta.csv.gz"}
STAGES = {
    "B1": [("01_B1_GSE69914_v2.R", ["analysis_v2"])],
    "B2": [("02_B2_lambda_v2.R", ["analysis_v2"])],
    "B3": [("data_recon_v2/01_build_GSE287331_IDAT_manifest_v2.R", ["."]), ("B3_v2/01_extract_IDATs_v2.R", ["analysis_v2"]),
           ("B3_v2/02_preprocess_IDATs_v2.R", ["analysis_v2", "all", "{threads}"]), ("B3_v2/04_compare_preprocessing_v2.R", ["analysis_v2"])],
    "B4": [("B4_v2/01_extract_clock_matrices_v2.R", ["analysis_v2", "reference"]), ("B4_v2/01_extract_clock_matrices_v2.R", ["analysis_v2", "TCGA"])]
          + [(s, ["analysis_v2", co]) for co in ("TCGA", "GSE") for s in ("B4_v2/02_score_basic_clocks_v2.R", "B4_v2/04_score_PC_v2.R", "B4_v2/05_analyze_multiclock_v2.R")]
          + [("B4_v2/06_PC_direct_contrast_v2.R", ["analysis_v2"]), ("B4_v2/07_clock_coverage_summary_v2.R", ["analysis_v2"])],
    "B5": [("B5_v2/convert_TP53_json_v2.py", []), ("B5_v2/04_prepare_TP53_v2.R", ["analysis_v2"]),
           ("B5_v2/08_prepare_methylation_clusters_v2.R", ["analysis_v2"]), ("B5_v2/05_B5_dispersion_sources_v2.R", ["analysis_v2"])],
}


def resolve(config, base):
    """Absolute, forward-slash paths; refuse a run directory that would overlap the source pipeline."""
    c = dict(config)
    c["repo"] = Path(base).resolve().parent.as_posix()
    c["clock_paper"] = Path(c["clock_paper"]).resolve().as_posix()
    run = Path(c["run_directory"])
    c["run"] = (run if run.is_absolute() else Path(base) / run).resolve().as_posix()
    src, run = Path(c["clock_paper"]), Path(c["run"])
    if run == src or src.is_relative_to(run) or run.is_relative_to(src / "analysis_v2"):
        raise ValueError("run_directory must be a new folder outside clock-paper/analysis_v2")
    c["threads"] = int(c.get("threads", 4))
    return c


def sha256(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json(p, d):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(d, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _safe(p):
    if any(x in Path(p).name.lower() for x in FORBIDDEN):
        raise ValueError(f"protected file name refused before opening: {p}")


def staging_pairs(c):
    """(source, copy) pairs; the same list is the DAG input of stage_inputs, so every copied file is a declared input."""
    w, run = Path(c["clock_paper"]), Path(c["run"])
    a, t = w / "analysis_v2", run / "analysis_v2"
    pairs = [(w / CONGRESS / f, run / CONGRESS / f) for f in CONGRESS_FILES]
    pairs += [(a / f, t / f) for f in TOP_CODE]
    for rel in ("reference_package_v2", "data_recon_v2"):
        pairs += [(p, t / p.relative_to(a)) for p in sorted((a / rel).rglob("*"))
                  if p.is_file() and p.suffix.lower() in (".r", ".csv", ".txt", ".json", ".md")]
    for rel in ("B3_v2", "B4_v2", "B5_v2"):
        pairs += [(p, t / p.relative_to(a)) for p in sorted((a / rel).iterdir()) if p.is_file() and p.suffix.lower() in (".r", ".py")]
    for rel in SMALL_SOURCES:
        pairs += [(p, t / p.relative_to(a)) for p in sorted((a / rel).iterdir())
                  if p.is_file() and p.name not in GENERATED and p.stat().st_size <= 25 * 2**20
                  and p.suffix.lower() in (".csv", ".tsv", ".txt", ".json", ".rda", ".rd", ".rds", ".r")]
    pairs += [(a / f, t / f) for f in LARGE]
    pairs += [(w / s, run / d) for s, d in GSE_LP_INPUTS.items()]
    for s, _ in pairs:
        _safe(s)
    return pairs


def source_inputs(c):
    return [s.as_posix() for s, _ in staging_pairs(c)]


def stage(c, receipt):
    manifest, a = [], Path(c["clock_paper"]) / "analysis_v2"
    sizes = {(a / f).as_posix(): n for f, n in LARGE.items()}
    for s, d in staging_pairs(c):
        if not s.is_file():
            raise FileNotFoundError(s)
        if s.as_posix() in sizes and s.stat().st_size != sizes[s.as_posix()]:
            raise ValueError(f"unexpected size for {s}: {s.stat().st_size} (expected {sizes[s.as_posix()]})")
        d.parent.mkdir(parents=True, exist_ok=True)
        h = sha256(s)
        if not d.exists():
            shutil.copy2(s, d)
        if sha256(d) != h:
            raise ValueError(f"copy differs from source: {d}")
        manifest.append({"source": s.as_posix(), "copy": d.as_posix(), "bytes": s.stat().st_size, "sha256": h})
    t = Path(c["run"]) / "analysis_v2"
    for p in ("reference_run_v2", "B1_v2/results_v2", "B2_v2/results_v2", "B3_v2/results_v2", "B3_v2/data_v2",
              "B4_v2/results_v2", "B5_v2/results_v2"):
        (t / p).mkdir(parents=True, exist_ok=True)
    write_json(receipt, {"input_copies": manifest, "timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat()})


def r_env(c):
    env = dict(os.environ)
    libs = [Path(c["run"]) / "R_lib", Path(c["clock_paper"]) / "analysis_v2/R_library_v2", c.get("r_user_library", "")]
    env["R_LIBS_USER"] = os.pathsep.join(str(x) for x in libs if str(x))
    return env


def run_cmd(c, cmd, cwd, log, env=None):
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    with Path(log).open("w", encoding="utf-8") as f:
        subprocess.run([str(x) for x in cmd], cwd=cwd, env=env or r_env(c), stdout=f, stderr=subprocess.STDOUT, check=True)


def _script(c, script, args, log):
    run = Path(c["run"]); path = run / "analysis_v2" / script
    exe = c["rscript"] if path.suffix.lower() == ".r" else sys.executable
    env = r_env(c); env["LC_ALL"] = "C"                       # as in the original upstream runs
    run_cmd(c, [exe, path, *args], run, log, env)


def run_stage(name, c):
    run = Path(c["run"])
    if name == "reference":
        a = run / "analysis_v2"
        _script(c, "reference_package_v2/R/00_reference_values.R", ["analysis_v2/reference_package_v2/data", "analysis_v2/reference_run_v2"],
                run / "logs/reference.log")
        p = a / "reference_run_v2/reference_values.csv"
        b = p.read_bytes(); (a / "reference_run_v2/reference_values_native_v2.csv").write_bytes(b); p.write_bytes(b.replace(b"\r\n", b"\n"))
        if sha256(p) != REFERENCE_SHA256:
            raise ValueError("reference values were not reproduced byte for byte")
        _script(c, "00_stage0_report_v2.R", ["analysis_v2"], run / "logs/stage0_report.log")
        return
    for i, (script, args) in enumerate(STAGES[name], 1):
        _script(c, script, [str(x).replace("{threads}", str(c["threads"])) for x in args], run / "logs" / f"{name}_{i:02d}.log")


def sources_unchanged(c):
    staged = json.loads((Path(c["run"]) / "markers/staged.json").read_text(encoding="utf-8"))
    changed = [x["source"] for x in staged["input_copies"] if sha256(x["source"]) != x["sha256"]]
    if changed:
        raise ValueError("source files changed during the run: " + ", ".join(changed))
    return len(staged["input_copies"])


def report(c, out, data_check, results_check, packages, logs):
    """One-page summary of the run; PASS needs unchanged sources and agreement except the files expected to change."""
    import csv, platform
    rows = lambda p: list(csv.DictReader(Path(p).open(encoding="utf-8")))
    bad = lambda rs: [r["file"] for r in rs if not (r["status"] in ("identical", "equal within tolerance") or "expected" in r["status"])]
    d, r, pk = rows(data_check), rows(results_check), rows(packages)
    n_src = sources_unchanged(c)
    tail = lambda p, k: [l for l in Path(p).read_text(encoding="utf-8", errors="replace").splitlines() if l.strip()][-k:]
    fails = bad(d) + bad(r)
    table = lambda rs: ["| file | status | max rel. diff |", "|---|---|---|"] + [f"| {x['file']} | {x['status']} | {x.get('max_rel_diff') or ''} |" for x in rs]
    lines = [f"# Workflow run: {'PASS' if not fails else 'CHECK'}", "",
             f"- Finished: {datetime.datetime.now().isoformat(timespec='seconds')} on {platform.node()} ({platform.platform()})",
             f"- Python {platform.python_version()}; " + "; ".join(f"{x['package']} {x['version']}" for x in pk),
             f"- Run directory: {c['run']}", f"- Source files read: {n_src}, all unchanged (SHA-256 before and after)", "",
             "## Per-sample tables (data/) against the repository", *table(d), "",
             "## Results (results/) against the repository", *table(r), "",
             "## Unit tests", *tail(logs["tests"], 1), "", "## Paper analysis", *tail(logs["run_all"], 1), ""]
    if fails:
        lines += ["## Needs a look", *[f"- {f}" for f in fails], ""]
    Path(out).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
