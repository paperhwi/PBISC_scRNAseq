"""Run all comparator full-cell annotations + baseline pre-PCA iLISI with bounded parallelism (max 3 workers)."""
import concurrent.futures
import os
import subprocess
import sys
import time
from pathlib import Path

PY = r"C:\Users\scott\AppData\Local\Programs\Python\Python312\python.exe"
SCRIPT = r"F:\PBISC\comparator_bulkonly_fig5_6_analysis_20261207\code\01_annotate_comparators.py"
LOG_DIR = Path(r"F:\PBISC\comparator_bulkonly_fig5_6_analysis_20261207\annotated\logs")
LOG_DIR.mkdir(parents=True, exist_ok=True)

JOBS = [
    ("sepsis_bulk2sc", ["sepsis", "bulk2sc"]),
    ("sepsis_bulk2scdiff_cal", ["sepsis", "bulk2scdiff_cal"]),
    ("covid_bulk2sc", ["covid", "bulk2sc"]),
    ("covid_bulk2scdiff_cal", ["covid", "bulk2scdiff_cal"]),
    ("ilisi_baselines", ["ilisi_baselines"]),
    ("sepsis_bulk2scdiff_measured_60k", ["sepsis", "bulk2scdiff_measured", "--pub60k-only"]),
    ("covid_bulk2scdiff_measured_60k", ["covid", "bulk2scdiff_measured", "--pub60k-only"]),
]


def run_job(item):
    name, args = item
    t0 = time.time()
    env = os.environ.copy()
    env["PYTHONPATH"] = r"F:\PBISC\.analysis_runtime"
    env["OMP_NUM_THREADS"] = "4"
    env["OPENBLAS_NUM_THREADS"] = "4"
    env["MKL_NUM_THREADS"] = "4"
    env["NUMEXPR_NUM_THREADS"] = "4"
    log_path = LOG_DIR / f"{name}.log"
    print(f"START {name} -> {log_path}", flush=True)
    with log_path.open("w", encoding="utf-8") as lf:
        res = subprocess.run([PY, SCRIPT] + args, env=env, stdout=lf, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    print(f"END   {name} rc={res.returncode} ({dt:.1f}s)", flush=True)
    if res.returncode != 0:
        tail = log_path.read_text(encoding="utf-8", errors="ignore")[-1500:]
        raise RuntimeError(f"Job {name} failed rc={res.returncode}:\n{tail}")
    return name, dt


def main():
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(run_job, j) for j in JOBS]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()
    print(f"\nALL {len(JOBS)} annotation jobs completed in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
