from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Allele:
    name: str
    deme: str
    time: int
    copies: int = 1
    selection: float = 0.0
    from_wild: float = 0.0
    to_wild: float = 0.0


def load_alleles(filename):
    data = json.loads(Path(filename).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or set(data) != {"alleles"} or not isinstance(data["alleles"], list):
        raise ValueError('The allele file must contain an "alleles" list.')
    try:
        return [Allele(**entry) for entry in data["alleles"]]
    except TypeError as error:
        raise ValueError(f"Invalid allele entry: {error}") from error


def validate_alleles(alleles, demography, start):
    names = {"wild"}
    for allele in alleles:
        if not isinstance(allele.name, str) or not allele.name.strip() or allele.name in names:
            raise ValueError("Allele names must be unique and nonempty. 'wild' is reserved.")
        names.add(allele.name)
        if type(allele.time) is not int or not demography.end <= allele.time <= start:
            raise ValueError(f"{allele.name}: time must be a census within the simulation.")
        if not isinstance(allele.deme, str) or allele.deme not in demography.sizes_at(allele.time):
            raise ValueError(f"{allele.name}: deme {allele.deme!r} is absent at time {allele.time}.")
        if type(allele.copies) is not int or allele.copies < 1:
            raise ValueError(f"{allele.name}: copies must be a positive integer.")
        if not isinstance(allele.selection, (int, float)) or not np.isfinite(allele.selection):
            raise ValueError(f"{allele.name}: selection must be a finite number.")
        if allele.selection <= -1:
            raise ValueError(f"{allele.name}: selection must be greater than -1.")
        for rate in (allele.from_wild, allele.to_wild):
            if not isinstance(rate, (float, int)) or not 0 <= rate <= 1:
                raise ValueError(f"{allele.name}: mutation rates must be between 0 and 1.")

    if sum(allele.from_wild for allele in alleles) > 1 + 1e-12:
        raise ValueError("Total wild-to-allele mutation rates must be at most 1.")


def introduce(counts, alleles, time):
    """Turn wild copies into the alleles introduced at this census."""
    for index, allele in enumerate(alleles, start=1):
        if allele.time == time:
            population = counts[allele.deme]
            copies = min(allele.copies, population[0])
            population[0] -= copies
            population[index] += copies


def select_and_mutate(counts, fitness, forward, reverse):
    """Calculate gamete frequencies after selection and simultaneous mutation."""
    selected = (counts / counts.sum()) * fitness
    selected /= selected.sum()
    result = selected.copy()
    result[1:] = selected[1:] * (1 - reverse) + selected[0] * forward
    result[0] = selected[0] * max(0.0, 1 - forward.sum()) + selected[1:] @ reverse
    return result
