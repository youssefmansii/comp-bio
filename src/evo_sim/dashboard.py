"""Build an interactive HTML page from the CSV files of a finished run."""
import csv
from collections import Counter
from importlib import resources
import json

# Large runs stay readable and quick to open. The CSV files keep every replicate.
MAX_REPLICATES = 50


def read_rows(filename):
    with filename.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def plural(count, word):
    return [count, word if count == 1 else word + "s"]


def drift_data(folder):
    """Group a drift run into one line per replicate, coloured by its outcome."""
    summary = read_rows(folder / "summary.csv")
    status = {row["replicate"]: row["status"].capitalize() for row in summary}
    tracks = {}
    for row in read_rows(folder / "frequencies.csv"):
        tracks.setdefault(row["replicate"], []).append(float(row["frequency"]))

    generations = len(next(iter(tracks.values()))) - 1
    totals = Counter(status.values())
    lines = [
        {"s": status[replicate], "r": replicate, "x": 0, "v": track}
        for replicate, track in list(tracks.items())[:MAX_REPLICATES]
    ]
    return {
        "kind": "drift",
        "x0": 0,
        "steps": generations,
        "series": ["Fixed", "Lost", "Segregating"],
        "reps": [],
        "shown": [len(lines), len(tracks)],
        "panels": [{
            "name": "Allele frequency in every generation",
            "note": "One line per replicate, coloured by how it ended",
            "lines": lines,
        }],
        "cards": [
            [totals["Fixed"], "fixed (reached 100%)"],
            [totals["Lost"], "lost (reached 0%)"],
            [totals["Segregating"], "still segregating"],
            plural(generations, "generation"),
        ],
        "table": {
            "title": "Result of each replicate",
            "head": ["Replicate", "Result", "Generation reached", "Final frequency"],
            "rows": [
                [row["replicate"], status[row["replicate"]],
                 row["first_fixed_or_lost_generation"] or "-", f"{float(row['final_frequency']):.1%}"]
                for row in summary[:MAX_REPLICATES]
            ],
        },
    }


def demes_data(folder):
    """Group a Demes run into one panel per population and one line per allele and replicate."""
    rows = read_rows(folder / "frequencies.csv")
    alleles = list(dict.fromkeys(row["allele"] for row in rows))
    replicates = list(dict.fromkeys(row["replicate"] for row in rows))
    shown = replicates[:MAX_REPLICATES]
    visible = set(shown)

    sizes = {}
    tracks = {}
    for row in rows:
        time = int(row["time_ago"])
        sizes.setdefault(row["deme"], {})[time] = int(row["population_size"])
        if row["replicate"] in visible:
            line = tracks.setdefault(row["deme"], {}).setdefault(
                (row["allele"], row["replicate"]),
                {"s": row["allele"], "r": row["replicate"], "x": time, "v": []},
            )
            line["v"].append(float(row["frequency"]))

    start = max(max(times) for times in sizes.values())
    end = min(min(times) for times in sizes.values())
    return {
        "kind": "demes",
        "x0": start,
        "steps": start - end,
        "series": alleles,
        "reps": shown,
        "shown": [len(shown), len(replicates)],
        "panels": [
            {
                "name": deme,
                "note": f"{max(times)} to {min(times)} generations ago",
                "lines": list(tracks[deme].values()),
            }
            for deme, times in sizes.items()
        ],
        "sizes": [
            {"name": deme, "x": max(times), "v": [times[time] for time in sorted(times, reverse=True)]}
            for deme, times in sizes.items()
        ],
        "cards": [
            plural(len(sizes), "population"),
            plural(len(alleles), "allele"),
            plural(start - end, "generation"),
            plural(len(replicates), "replicate"),
        ],
        "table": {
            "title": "Final generation",
            "head": ["Population", "Replicate", "Allele", "Copies", "Frequency"],
            "rows": [
                [row["deme"], row["replicate"], row["allele"], row["copies"], f"{float(row['frequency']):.1%}"]
                for row in rows
                if int(row["time_ago"]) == end and row["replicate"] in visible
            ],
        },
    }


def write_dashboard(folder, command, description):
    """Write dashboard.html beside the CSV files and return its path."""
    data = drift_data(folder) if command == "drift" else demes_data(folder)
    shown, total = data.pop("shown")
    if shown < total:
        description += f" (showing the first {shown} of {total} replicates)"
    data["sub"] = description

    # Escaping "<" stops a name in the data from closing the script tag early.
    text = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    template = resources.files("evo_sim").joinpath("dashboard.html").read_text(encoding="utf-8")
    page = folder / "dashboard.html"
    page.write_text(template.replace("__DATA__", text), encoding="utf-8")
    return page
