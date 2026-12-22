# Alleles, mutation and selection

[Return to the user manual](../README.md)

Use [the split and merge example](demography.md) with `examples/alleles.json` to try these settings.

## Allele configuration

- Pass `--alleles FILE.json` to list derived alleles. The JSON has one top-level key, `alleles`, containing a list. Each allele needs a unique `name`, an originating `deme`, and an integer census `time` measured in generations ago. The name `wild` is reserved.

| Optional allele field | Default | Meaning |
| --- | --- | --- |
| `copies` | 1 | Initial copies converted from wild type in the origin deme |
| `selection` | 0 | Selection coefficient, greater than -1 |
| `from_wild` | 0 | Per-generation probability a wild copy mutates to this allele |
| `to_wild` | 0 | Per-generation probability this allele mutates to wild type |

Rates must be between 0 and 1, and the sum of all `from_wild` rates must be at most 1. An allele introduction converts up to the requested number of wild copies. If fewer wild copies are present, it uses the ones available. Multiple introductions at the same census use the order in the JSON. Forward mutation to an allele begins in the transition after its introduction census and can occur in any deme. If all derived alleles are omitted, every deme stays wild type.

## Selection values in the example

A uses `s = 0.02`, B uses `s = -0.005`, and C uses `s = 0`. Bersaglieri and colleagues estimated a positive coefficient in the range 0.014 to 0.15 for a lactase persistence-associated allele in one human sample. Boyko and colleagues used 0.0001 to 0.01 for the absolute coefficient of moderately deleterious human amino-acid changes. Those studies provide a scale for the example values. The example's A, B, and C are fictional and the model uses copy-level fitness. [Bersaglieri et al. (2004)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1182075/) · [Boyko et al. (2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2377339/)

## Allele introduction, selection and mutation

Introductions are applied before recording the current census. If $k_i$ copies of a derived allele are requested, move $\min(k_i, X_{\mathrm{wild}})$ wild copies to that allele.

For the next generation, let $X_i$ be the count of allele $i$ in a parent deme and $s_i$ be its selection coefficient. Wild type has $s_{\mathrm{wild}}=0$. The selection step gives:

$$
w_i = 1+s_i, \qquad q_i = \frac{X_i w_i}{\sum_j X_j w_j}.
$$

A larger $w_i$ increases an allele's sampling weight at the same starting count. Write $\mu_i$ for mutation from wild type to derived allele $i$ and $\nu_i$ for its reverse mutation. For alleles that have yet to be introduced, use $\mu_i = 0$.

$$
q'_i = q_i(1-\nu_i) + q_{\mathrm{wild}}\mu_i, \qquad
q'_{\mathrm{wild}} = q_{\mathrm{wild}}\left(1-\sum_i\mu_i\right) + \sum_i q_i\nu_i.
$$

Here the sums run over derived alleles. Both directions use the same pre-mutation frequencies.
