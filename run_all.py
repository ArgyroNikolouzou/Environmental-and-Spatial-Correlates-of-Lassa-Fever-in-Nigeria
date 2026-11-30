"""run_all.py -- runs the complete pipeline in order (about 5-10 minutes)."""
import runpy
import time

for script in ["00_build_datasets.py", "01_multicollinearity.py", "02_correlation_deseasonalized.py",
               "03_lag_sensitivity.py", "04_population_normalization.py",
               "05_spatial_autocorrelation.py", "06_figures.py"]:
    t = time.time()
    print(f"\n===== {script} =====")
    runpy.run_path(script, run_name="__main__")
    print(f"----- {script} done in {time.time() - t:.0f} s")
