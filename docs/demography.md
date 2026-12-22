# Demography and migration

[Return to the user manual](../README.md)

## Worked example 2 – demography and multiple alleles

Run from the project root so the example paths resolve.

```sh
evo-sim demes examples/split_and_merge.yaml --alleles examples/alleles.json --replicates 3 --seed 42 --out results/demes
```

Ancestral splits into East and West at the boundary 60 generations ago. East grows exponentially. East and West exchange migrants and receive a one-way pulse from East to West at the boundary 25. At boundary 15, they contribute 65% and 35% of the ancestry of Present. In the CSV, East and West first appear at census 59 and Present at census 14. The plot has one panel per deme, with the oldest census on the left. Replicates share colors for the same allele.

The output CSV has a row for each allele, deme, census, and replicate. `population_size` counts individuals, while `copies` counts alleles. Frequencies in each deme and census sum to 1. Check the example by finding replicate 1 at time 58 in East. Allele A has 10 copies there. Look at the rows with `time_ago=0` for the most recent generation.

A second Demes example uses years and converts them to generations. With no allele settings all copies are wild type, so use the CSV's size column to see the bottleneck and subsequent growth.

```sh
evo-sim demes examples/bottleneck.yaml --seed 42 --out results/bottleneck
```

## Demes inputs

- The Demes command needs a YAML filename. Use the optional `--start-time` to set the first census in generations ago. The default starts one generation older than the oldest finite demographic boundary or event. For a graph with no boundaries or events older than its most recent end, the default starts 100 generations before that end. The simulation ends at the youngest deme end time.
- Demes converts time units using the graph's `generation_time`. This is a discrete model. It rounds ages to the nearest generation, with halves rounded up. It supports constant and exponential epochs, single or multiple ancestors, continuous migration, and pulses. It reports an error if rounding erases an epoch or migration interval, or makes a pulse's source or destination unavailable. Selfing, cloning, and other size functions are outside this single-locus model. [Demes specification](https://popsim-consortium.github.io/demes-spec-docs/main/specification.html)

See [allele settings](alleles.md) for the JSON file used in the first command.

## Population sizes and parental demes

At a census of age $t$, use the epoch for which $t_{\text{end}} \le t < t_{\text{start}}$. An event at $t$ changes how the offspring at $t-1$ are produced. Thus an ending deme can still supply parents at $t$. Ongoing demes start with their own parents. A new deme uses the listed ancestor proportions, which covers both a split and a merge. With no ancestors, a new deme starts with wild-type ancestry. All demes present at the first simulated census begin as wild type, before any introductions at that census.

For a constant epoch the size is $N_0$. For an exponential epoch with start size $N_0$ and end size $N_1$, compute:

$$
u = \frac{t_{\text{start}} - t}{t_{\text{start}} - t_{\text{end}}}, \qquad
N(t) = \exp\big((1-u)\log N_0 + u\log N_1\big).
$$

The sampling size is $\max(1, \lfloor N(t)+0.5 \rfloor)$. [Demes size functions and time conventions](https://popsim-consortium.github.io/demes-spec-docs/main/specification.html)

## Migration, pulses and sampling

Let $W_{ds}$ be the parental weight of source deme $s$ for destination $d$. For ongoing migration, if $m_{sd}$ is the incoming rate from $s$ to $d$, set:

$$
W_{ds} = m_{sd}\ (s\ne d), \qquad W_{dd} = 1-\sum_{s\ne d}m_{sd}.
$$

For a pulse that replaces ancestry fractions $a_s$ from its sources, update every source weight for that destination by:

$$
W_{ds} \gets \left(1-\sum_j a_j\right)W_{ds}+a_s.
$$

For demes outside the pulse's source list, $a_s=0$. Pulses at the same census are applied in file order. All source contributions refer to the parent census, which also handles a pulse from a deme that ends at that boundary. [Demes migration and pulse rules](https://popsim-consortium.github.io/demes-spec-docs/main/specification.html)

Mix the selected and mutated parental frequencies, then sample the offspring:

$$
P_{di} = \sum_s W_{ds}\, q'_{si}, \qquad
(X_{d1},\ldots,X_{dk}) \sim \operatorname{Multinomial}(2N_d, P_{d1},\ldots,P_{dk}).
$$

Each offspring deme is sampled independently given its parental mixture. The implementation normalizes the final probabilities to absorb floating-point rounding. Changes in size enter through the number of copies drawn.
