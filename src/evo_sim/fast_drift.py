"""Drift that draws one random number per gene copy, with an optional AVX2 version.

Every backend does the same integer steps, so a seed gives the same counts on any computer.
"""
import math

import numpy as np

try:
    from . import _fast
except ImportError:  # Installed without a C compiler.
    _fast = None

LANES = 8


def backends():
    """List the backends this computer can use, fastest first."""
    names = ["python"]
    if _fast is not None:
        names.insert(0, "c")
        if _fast.has_avx2():
            names.insert(0, "avx2")
    return names


def rotate(values, bits):
    return (values << np.uint32(bits)) | (values >> np.uint32(32 - bits))


def run_python(counts, state, copies):
    """The same steps as _fast.c, for computers where the C code was not built."""
    a, b, c, d = (state[:, index].copy() for index in range(4))
    for generation in range(1, counts.shape[1]):
        now = counts[:, generation - 1]
        active = (now > 0) & (now < copies)
        counts[:, generation] = np.where(active, 0, now)
        threshold = ((now.astype(np.uint64) << np.uint64(32)) // np.uint64(copies))[:, None]
        for done in range(0, copies, LANES):
            value = rotate(a + d, 7) + a
            shifted = b << np.uint32(9)
            c ^= a
            d ^= b
            b ^= c
            a ^= d
            c ^= shifted
            d = rotate(d, 11)
            below = (value < threshold)[:, :copies - done].sum(axis=1)
            counts[:, generation] += np.where(active, below, 0)


def simulate_drift_fast(size, frequency, generations, replicates, rng, backend=None):
    """Return focal allele counts in the same layout as simulate_drift."""
    if size < 1 or generations < 0 or replicates < 1:
        raise ValueError("Size and replicates must be positive, and generations nonnegative.")
    if not 0 <= frequency <= 1:
        raise ValueError("Starting frequency must be between 0 and 1.")
    copies = 2 * size
    if copies >= 2**31:
        raise ValueError("The per-copy engines support fewer than 2**30 individuals.")
    available = backends()
    backend = backend or available[0]
    if backend not in available:
        raise ValueError(f"Backend {backend!r} is unavailable. Choose from: {', '.join(available)}.")

    counts = np.zeros((replicates, generations + 1), dtype=np.int64)
    counts[:, 0] = math.floor(copies * frequency + 0.5)
    # Four state words for each of the eight generators of every replicate.
    state = rng.integers(0, 2**32, size=(replicates, 4, LANES), dtype=np.uint32)
    state[:, 0] |= 1  # xoshiro must never start from all zeros.
    if backend == "python":
        run_python(counts, state, copies)
    else:
        _fast.run(counts, state, replicates, generations, copies, backend == "avx2")
    return counts
