"""Time the drift engines on the same inputs. Run: python benchmarks/benchmark_drift.py"""
from pathlib import Path
import platform
import time

import numpy as np

from evo_sim.drift import simulate_drift
from evo_sim.fast_drift import backends, simulate_drift_fast

GENERATIONS = 200
REPEATS = 7


def processor():
    info = Path("/proc/cpuinfo")
    if info.exists():
        for line in info.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def best_time(function, *settings):
    """Return the fastest of several runs in milliseconds, and the counts."""
    times = []
    for _ in range(REPEATS):
        rng = np.random.default_rng(42)
        start = time.perf_counter()
        counts = function(*settings, rng)
        times.append(time.perf_counter() - start)
    return min(times) * 1000, counts


def main():
    available = backends()
    print(f"Processor: {processor()}\nSystem: {platform.system()} {platform.machine()}")
    print(f"Python {platform.python_version()}, NumPy {np.__version__}\nBackends: {', '.join(available)}\n")
    if "avx2" not in available:
        print("The AVX2 comparison needs an x86-64 processor with AVX2 and a C compiler at installation.")
        return
    print("| Individuals | Replicates | Plain C (ms) | AVX2 (ms) | Speed-up | NumPy engine (ms) |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: |")
    for size, replicates in ((25, 8000), (250, 800), (2500, 80), (25000, 20)):
        settings = (size, 0.4, GENERATIONS, replicates)
        plain, expected = best_time(lambda *a: simulate_drift_fast(*a, backend="c"), *settings)
        fast, counts = best_time(lambda *a: simulate_drift_fast(*a, backend="avx2"), *settings)
        if not np.array_equal(expected, counts):
            raise SystemExit("The engines disagree.")
        numpy_time, _ = best_time(simulate_drift, *settings)
        print(f"| {size} | {replicates} | {plain:.1f} | {fast:.1f} | {plain / fast:.1f}x | {numpy_time:.1f} |")
    print("\nPlain C and AVX2 gave identical counts for every row.")


if __name__ == "__main__":
    main()
