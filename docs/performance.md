# Hardware-optimised drift

[Return to the user manual](../README.md)

The `drift` command has three engines. The default is `numpy`, so earlier results do not change.

```sh
evo-sim drift --size 25 --frequency 0.4 --generations 150 --replicates 12 --seed 42 --engine fast --out results/fast
```

| Engine | How it draws the next generation |
| --- | --- |
| `numpy` (default) | One binomial draw for each replicate and generation |
| `fast` | One random number for each gene copy, using AVX2 if available, then plain C, then Python |
| `plain` | The same steps as `fast`, always in Python |

`fast` and `plain` give identical counts for the same seed. The `numpy` engine uses its random numbers differently, so its counts for a seed differ, but it samples the same model.

## Method

A replicate has $2N$ copies, and $X_g$ of them carry the focal allele. For each copy in the next generation, draw a random 32-bit integer $U$. The copy inherits the focal allele when

$$
U < T, \qquad T = \left\lfloor \frac{2^{32} X_g}{2N} \right\rfloor .
$$

The next count is the number of copies that pass, so $X_{g+1} \sim \operatorname{Binomial}(2N, T/2^{32})$. Rounding changes the probability by less than $2^{-32}$. A fixed or lost allele is copied forward with no draws.

Each replicate has eight independent xoshiro128++ generators, seeded from `--seed`. An AVX2 register holds eight 32-bit integers, so one instruction updates all eight generators or compares eight copies with $T$. Plain C does the same integer steps one generator at a time. No floating-point numbers are used after the starting count, which is why the counts match exactly. [xoshiro generators](https://prng.di.unimi.it/)

The C code is in `src/evo_sim/_fast.c`. The main AVX2 intrinsics are `_mm256_add_epi32`, `_mm256_xor_si256` and `_mm256_cmpgt_epi32`.

## Computers without AVX2 or a compiler

The program checks the processor when it runs. Without AVX2 it uses plain C. If no C compiler is present during installation, the C code is skipped and the Python version is used. Check what is available with:

```sh
python -c "from evo_sim.fast_drift import backends; print(backends())"
```

A list containing `avx2` means the optimised code is active. On Windows, building the C code needs Microsoft C++ Build Tools.

## Benchmark

From the project root, run `python benchmarks/benchmark_drift.py`. Each time is the best of 7 runs with 200 generations, a starting frequency of 0.4 and seed 42. Plain C is compiled without automatic vectorisation so that it is a true scalar version. All runs use one thread.

### Laptop

- Processor: 11th Gen Intel Core i5-1135G7 at 2.40 GHz
- Software: Linux virtual machine on the laptop, GCC 11.4, Python 3.10.12, NumPy 2.2.6

| Individuals | Replicates | Plain C (ms) | AVX2 (ms) | Speed-up | NumPy engine (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 8000 | 47.5 | 11.5 | 4.1x | 98.0 |
| 250 | 800 | 100.0 | 18.6 | 5.4x | 15.2 |
| 2500 | 80 | 95.0 | 18.0 | 5.3x | 2.9 |
| 25000 | 20 | 250.3 | 44.4 | 5.6x | 2.1 |

### Cloud server

- Processor: Intel Xeon at 2.10 GHz
- Software: Linux virtual machine, GCC 13.3, Python 3.13.18, NumPy 2.5.5

| Individuals | Replicates | Plain C (ms) | AVX2 (ms) | Speed-up | NumPy engine (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 8000 | 52.7 | 16.3 | 3.2x | 122.6 |
| 250 | 800 | 114.0 | 27.1 | 4.2x | 17.4 |
| 2500 | 80 | 115.9 | 26.5 | 4.4x | 2.6 |
| 25000 | 20 | 296.8 | 66.1 | 4.5x | 1.8 |

Times on another computer will differ.

**AVX2 is about 3 to 5.5 times faster than plain C, with identical counts.** Against the default engine it is faster for the small population here (25 individuals) and slower for the larger ones. Its work grows with $2N$, while a binomial draw takes about the same time for any large $N$. Use `fast` for small populations with many replicates, and keep `numpy` for large populations.
