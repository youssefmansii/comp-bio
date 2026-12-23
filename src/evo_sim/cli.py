import argparse
from collections import Counter
from itertools import chain
from pathlib import Path

import numpy as np
from ruamel.yaml import YAMLError

from .alleles import load_alleles
from .demography import Demography
from .drift import simulate_drift
from .fast_drift import simulate_drift_fast
from .report import write_demes, write_drift
from .simulator import simulate_demes


def main(argv=None):
    parser = argparse.ArgumentParser(description="Simulate allele frequencies across generations.")
    commands = parser.add_subparsers(dest="command", required=True)

    drift = commands.add_parser("drift", help="One fixed-size population with two alleles.")
    drift.add_argument("--size", type=int, required=True, help="Number of diploid individuals.")
    drift.add_argument("--frequency", type=float, required=True, help="Initial focal allele frequency.")
    drift.add_argument("--generations", type=int, required=True, help="Number of generations to simulate.")
    drift.add_argument(
        "--engine", choices=["numpy", "fast", "plain"], default="numpy",
        help="numpy: binomial draws. fast: per-copy draws with AVX2 when available. plain: fast without AVX2.",
    )

    demography = commands.add_parser("demes", help="A Demes YAML model with optional allele settings.")
    demography.add_argument("model", type=Path, help="Path to a Demes YAML file.")
    demography.add_argument("--alleles", type=Path, help="Path to a JSON file of derived alleles.")
    demography.add_argument("--start-time", type=int, help="Initial census in generations ago.")

    for command in (drift, demography):
        command.add_argument("--replicates", type=int, default=1, help="Number of independent runs.")
        command.add_argument("--seed", type=int, help="Seed for reproducible sampling.")
        command.add_argument("--out", type=Path, default=Path("results"), help="Output folder.")

    args = parser.parse_args(argv)
    try:
        rng = np.random.default_rng(args.seed)
        if args.command == "drift":
            settings = (args.size, args.frequency, args.generations, args.replicates, rng)
            if args.engine == "numpy":
                counts = simulate_drift(*settings)
            else:
                counts = simulate_drift_fast(*settings, backend="python" if args.engine == "plain" else None)
            args.out.mkdir(parents=True, exist_ok=True)
            statuses = Counter(row[1] for row in write_drift(args.out, counts, args.size))
            print(f"Fixed: {statuses['fixed']} | Lost: {statuses['lost']} | Segregating: {statuses['segregating']}")
        else:
            model = Demography.load(args.model)
            alleles = load_alleles(args.alleles) if args.alleles else []
            records = simulate_demes(model, alleles, args.replicates, rng, args.start_time)
            first = next(records, None)
            if first is None:
                raise ValueError("No populations are present in the selected simulation window.")
            args.out.mkdir(parents=True, exist_ok=True)
            write_demes(args.out, chain([first], records), ["wild"] + [allele.name for allele in alleles])
        print(f"Saved results to {args.out.resolve()}")
    except (OSError, ValueError, TypeError, OverflowError, YAMLError) as error:
        parser.exit(2, f"evo-sim: {error}\n")


if __name__ == "__main__":
    main()
