"""Measure each R process separately on macOS or Linux, including input loading."""
import os
import resource
import subprocess
import sys
import time

mode, directory = sys.argv[1:]
env = dict(os.environ, VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
start = time.monotonic()
subprocess.run(["Rscript", "--vanilla", "-e", 'source("inst/benchmarks/epoch_maps.R")', mode, directory],
               env=env, check=True)
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
mib = rss / (1024 ** 2 if sys.platform == "darwin" else 1024)
print(f"{mode}: {mib:.1f} MiB peak RSS, {time.monotonic() - start:.1f} s", flush=True)
