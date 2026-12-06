import os
# تشخیص خودکار تعداد هسته‌ها و رزرو ۲ هسته برای سیستم
n_cores = os.cpu_count()
n_jobs = max(1, n_cores - 2)

# این متغیرها باید حتماً قبل از ایمپورت numpy و scanpy تنظیم شوند
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"
os.environ["NUMBA_NUM_THREADS"] = str(n_jobs)
os.environ["OMP_NUM_THREADS"] = str(n_jobs)
os.environ["OPENBLAS_NUM_THREADS"] = str(n_jobs)
os.environ["MKL_NUM_THREADS"] = str(n_jobs)
os.environ["NUMEXPR_MAX_THREADS"] = str(n_jobs)

import scanpy as sc
sc.settings.n_jobs = n_jobs
print(f"🚀 Using {n_jobs} cores for parallel computation")

# حالا اسکریپت اصلی خود را اجرا کنید (مثلاً با exec یا ایمپورت)
exec(open("03_leiden_umap_and_plots.py", encoding="utf-8").read())
