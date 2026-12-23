# Evolutionary Simulator

This program follows one genetic locus through time. Use `drift` for two alleles in one population and `demes` for changing population sizes, migration, or more alleles. Both commands save a CSV and a PNG.

## Install

You need Python 3.10 or newer and Git. In a terminal, create a virtual environment:

```sh
python -m venv .venv
```

Activate it on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

On macOS or Linux, use `source .venv/bin/activate`. If PowerShell blocks activation, use `.\.venv\Scripts\python.exe` in place of `python` and `.\.venv\Scripts\evo-sim.exe` in place of `evo-sim`.

To install from the group repository and obtain the examples, run the following commands.

```sh
python -m pip install "git+https://github.com/youssefmansii/comp-bio.git"
git clone "https://github.com/youssefmansii/comp-bio.git" evolutionary-simulator
cd evolutionary-simulator
```

The clone supplies the examples and tests. If you already downloaded or cloned the project, open its root folder and run `python -m pip install .` instead. Check the installation with `evo-sim --help`.

## User manual

Run the examples from the root of the clone.

1. [Genetic drift and output files](docs/drift.md) compares two fixed population sizes and explains fixation, loss and sampling.
2. [Demography and migration](docs/demography.md) covers both YAML examples, population sizes, ancestry, migration and pulses.
3. [Alleles, mutation and selection](docs/alleles.md) explains the allele file, selection coefficients, references and equations.
4. [Hardware-optimised drift](docs/performance.md) explains the optional AVX2 engine and its benchmark.

## Common options

- Both commands accept `--replicates` (default 1), `--seed` (any nonnegative integer), and `--out` (default `results`). Use separate output folders for runs you want to keep. With the same inputs, seed, and NumPy version, the sampled counts are reproducible.

## Equations and generation order

The simulator samples allele copies. A deme of size $N$ has $2N$ copies. It tracks no diploid genotypes or dominance.

The first guide gives the fixed-size equation. For a Demes run, introduce the scheduled alleles and record the census. Apply selection and mutation, mix parental frequencies using migration and ancestry weights, and sample the next generation. The second and third guides explain the equations for these steps.

## Run the tests

Run from the project root after installation:

```sh
python -m unittest discover -s tests -v
```

The tests cover fixed and lost alleles, reproducible runs, size changes and unit conversion, splits and merges, continuous migration and pulses, introductions, selection and mutation, the command-line output files, and the matching optimised and plain drift engines.
