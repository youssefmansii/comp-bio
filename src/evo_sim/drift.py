import math

import numpy as np


def simulate_drift(size, frequency, generations, replicates, rng):
    """Return focal allele counts for every replicate, including generation zero."""
    if size < 1 or generations < 0 or replicates < 1:
        raise ValueError("Size and replicates must be positive, and generations nonnegative.")
    if not 0 <= frequency <= 1:
        raise ValueError("Starting frequency must be between 0 and 1.")

    copies = 2 * size
    counts = np.empty((replicates, generations + 1), dtype=np.int64)
    counts[:, 0] = math.floor(copies * frequency + 0.5)
    for generation in range(1, generations + 1):
        counts[:, generation] = rng.binomial(copies, counts[:, generation - 1] / copies)
    return counts


def drift_summary(counts, size):
    """Return the final status and first absorbing generation for each replicate."""
    summary = []
    for replicate, track in enumerate(counts, start=1):
        status = "segregating"
        first_generation = None
        if track[-1] == 0:
            status = "lost"
            first_generation = int(np.argmax(track == 0))
        elif track[-1] == 2 * size:
            status = "fixed"
            first_generation = int(np.argmax(track == 2 * size))
        summary.append((replicate, status, first_generation, track[-1] / (2 * size)))
    return summary
