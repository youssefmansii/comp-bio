import numpy as np

from .alleles import introduce, select_and_mutate, validate_alleles


def simulate_demes(demography, alleles, replicates, rng, start=None):
    """Return (replicate, time, deme, size, allele counts) for each active census."""
    if start is None:
        start = demography.default_start
    if start < demography.end or replicates < 1:
        raise ValueError("Choose a start time at or before the final census and at least one replicate.")
    validate_alleles(alleles, demography, start)

    sizes_by_time = {
        time: demography.sizes_at(time)
        for time in range(start, demography.end - 1, -1)
    }
    weights_by_time = {
        time: demography.parent_weights(time, sizes_by_time[time], sizes_by_time[time - 1])
        for time in range(start, demography.end, -1)
    }
    fitness = np.array([1.0] + [1 + allele.selection for allele in alleles])
    reverse = np.array([allele.to_wild for allele in alleles], dtype=float)
    forward = np.array([allele.from_wild for allele in alleles], dtype=float)
    allele_times = np.array([allele.time for allele in alleles], dtype=int)
    wild = np.zeros(len(fitness))
    wild[0] = 1

    for replicate in range(1, replicates + 1):
        counts = {
            name: np.array([2 * size] + [0] * len(alleles))
            for name, size in sizes_by_time[start].items()
        }
        for time, sizes in sizes_by_time.items():
            introduce(counts, alleles, time)
            for name, size in sizes.items():
                yield replicate, time, name, size, counts[name]

            if time == demography.end:
                break
            active_forward = forward * (time <= allele_times)
            gametes = {
                name: select_and_mutate(copies, fitness, active_forward, reverse)
                for name, copies in counts.items()
            }
            gametes[None] = wild
            counts = {}
            for dest, mixture in weights_by_time[time].items():
                probabilities = sum(weight * gametes[source] for source, weight in mixture.items())
                probabilities /= probabilities.sum()
                copies = 2 * sizes_by_time[time - 1][dest]
                counts[dest] = rng.multinomial(copies, probabilities)
