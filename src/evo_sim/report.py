import csv
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .drift import drift_summary


def write_drift(folder, counts, size):
    copies = 2 * size
    with (folder / "frequencies.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["replicate", "generation", "copies", "frequency"])
        for replicate, track in enumerate(counts, start=1):
            for generation, count in enumerate(track):
                writer.writerow([replicate, generation, count, count / copies])

    summary = drift_summary(counts, size)
    with (folder / "summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["replicate", "status", "first_fixed_or_lost_generation", "final_frequency"])
        writer.writerows(summary)

    figure, axis = plt.subplots(figsize=(8, 4), layout="constrained")
    for track in counts:
        axis.plot(track / copies, color="tab:blue", alpha=0.45)
    if counts.shape[1] == 1:
        axis.scatter([0], [counts[0, 0] / copies], color="tab:blue")
    axis.set(xlabel="Generation", ylabel="Focal allele frequency", ylim=(-0.04, 1.04))
    axis.grid(alpha=0.2)
    figure.savefig(folder / "frequencies.png", dpi=150)
    plt.close(figure)
    return summary


def write_demes(folder, records, alleles):
    tracks = defaultdict(lambda: defaultdict(list))
    with (folder / "frequencies.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["replicate", "time_ago", "deme", "population_size", "allele", "copies", "frequency"])
        for replicate, time, deme, size, counts in records:
            for allele, count in zip(alleles, counts):
                frequency = count / (2 * size)
                writer.writerow([replicate, time, deme, size, allele, count, frequency])
                tracks[deme][replicate, allele].append((time, frequency))

    if not tracks:
        raise ValueError("No populations are present in the selected simulation window.")
    figure, panels = plt.subplots(
        len(tracks), 1, squeeze=False, sharex=True,
        figsize=(9, 2.5 * len(tracks) + 0.6), layout="constrained",
    )
    colors = dict(zip(alleles, [f"C{index % 10}" for index in range(len(alleles))]))
    for axis, (deme, paths) in zip(panels[:, 0], tracks.items()):
        labelled = set()
        for (_, allele), points in paths.items():
            times, frequencies = zip(*points)
            axis.plot(
                times, frequencies, color=colors[allele],
                alpha=0.6, marker="." if len(points) == 1 else None,
                label=allele if allele not in labelled else None,
            )
            labelled.add(allele)
        axis.set(title=deme, ylabel="Frequency", ylim=(-0.04, 1.04))
        axis.grid(alpha=0.2)
    panels[-1, 0].set_xlabel("Generations ago")
    panels[-1, 0].invert_xaxis()
    panels[0, 0].legend(loc="center right", ncols=min(len(alleles), 4))
    figure.savefig(folder / "frequencies.png", dpi=150)
    plt.close(figure)
