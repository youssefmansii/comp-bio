# Genetic drift and output files

[Return to the user manual](../README.md)

Run the commands from the project root after installation. Each run produces `frequencies.csv`, `frequencies.png` and `summary.csv`.

## Worked example 1 – genetic drift

```sh
evo-sim drift --size 25 --frequency 0.4 --generations 150 --replicates 12 --seed 42 --out results/drift
```

The starting frequency is 0.4, which is 20 copies out of 50. The plot shows one line per replicate from generation 0 through 150. The CSV gives the sampled count and frequency at each generation. In `summary.csv`, each replicate is **fixed** at frequency 1, **lost** at frequency 0, or **segregating** if it finishes between 0 and 1. An empty first-hit generation means neither boundary was reached. The terminal prints the number of replicates in each group.

`--size`, `--frequency`, and `--generations` are required. Size is a positive integer, the frequency is between 0 and 1, and generations can be zero.

To compare population sizes, keep the frequency and seed the same, change the size, and choose a new output folder:

```sh
evo-sim drift --size 100 --frequency 0.4 --generations 150 --replicates 12 --seed 42 --out results/drift-large
```

Compare the two summary files. The smaller population usually fluctuates more because its sampling variance is $p(1-p)/(2N)$.

## Fixed-size drift

With initial frequency $p_0$, set $X_0 = \lfloor 2Np_0 + 0.5 \rfloor$. At each generation, the next count is a binomial draw:

$$
p_g = X_g/(2N), \qquad X_{g+1} \sim \operatorname{Binomial}(2N, p_g).
$$

Every copy in the next generation independently samples the focal allele with probability $p_g$. If $X_g$ is 0 or $2N$, subsequent generations stay at that count.
