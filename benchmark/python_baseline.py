"""Benchmark the original Python texture function with a NumPy grid adapter.

Run: python3 benchmark/python_baseline.py /path/to/python/textures [100000]
The adapter uses geometric x,y axis order; no data transpose is timed.
"""
import importlib.util
from pathlib import Path
import sys
import time
import tracemalloc

import numpy as np

spec = importlib.util.spec_from_file_location("reference", Path(__file__).parents[1] / "test" / "python_reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)
_, core = reference.original_modules(sys.argv[1])
n = int(sys.argv[2]) if len(sys.argv) > 2 else 100_000
rng = np.random.default_rng(42)
points = rng.uniform(-1, 1, (n+1, 2))
links = np.c_[np.arange(n), np.arange(1, n+1)]
grid = reference.GridAdapter((40, 40))
run = lambda: core.bin_texture_sum(points, links, grid)
run()
times = []
for _ in range(5):
    start = time.perf_counter()
    run()
    times.append(time.perf_counter()-start)
tracemalloc.start()
run()
_, peak = tracemalloc.get_traced_memory()
tracemalloc.stop()
print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}; {n} 2D links, 3 samples/link, 40 × 40 grid")
print(f"Original texture: {min(times)*1000:.3f} ms; {n/min(times)/1e6:.2f} M links/s; {peak:,} peak traced bytes")
