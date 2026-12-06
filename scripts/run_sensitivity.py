import os
n_cores = os.cpu_count()
n_jobs = max(1, n_cores - 2)
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"
os.environ["NUMBA_NUM_THREADS"] = str(n_jobs)
os.environ["OMP_NUM_THREADS"] = str(n_jobs)
os.environ["OPENBLAS_NUM_THREADS"] = str(n_jobs)
os.environ["MKL_NUM_THREADS"] = str(n_jobs)
os.environ["NUMEXPR_MAX_THREADS"] = str(n_jobs)
import scanpy as sc
sc.settings.n_jobs = n_jobs
print(f"🚀 Using {n_jobs} cores")
exec(open("05_sensitivity_analysis.py", encoding="utf-8").read())
