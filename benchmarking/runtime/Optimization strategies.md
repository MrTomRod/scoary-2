# Comparing different optimization strategies

> **Note:** This document has two parts. [Part 1](#part-1-strategies-at-the-time-of-publication) describes Scoary2 as
> published (up to version 0.0.16). [Part 2](#part-2-changes-after-publication) describes changes that were made **after
> publication**. They are not part of the published benchmarks, and the cache recommended in part 1 no longer exists.

# Part 1: Strategies at the time of publication

I also tried original [Scoary's optimization](https://github.com/AdmiralenOla/Scoary/blob/b713e10fc1968488132f62652c6dba35636ca3e6/scoary/methods.py#L1360-L1363)
(breaking the permutations) instead of my approach, caching confidence intervals.

## Results

**Scoary:**

- break disabled: 41 minutes
- normal: 22 minutes

**Scoary2 (1 CPU):**

- cache disabled: 2:01
- normal: 1:12
- break instead of cache: 1:46

**Scoary2 (8 CPUs):**

- cache: 26 sec
- break: 39 sec

## Summary

My caching optimization appears to be better. (No longer true after the changes in part 2.)

## Code

The code below replaces the permute_picking function in
[permutations.py](https://github.com/MrTomRod/scoary-2/blob/2c69322/scoary/permutations.py) (version 0.0.16)

Note: I have not thoroughly tested this code, so it may contain bugs.

```python
import scipy.stats as ss


def permute_picking(
        trait: str,
        tree: ScoaryTree,
        label_to_trait: pd.Series | dict,
        result_df: pd.DataFrame,
        genes_bool_df: pd.DataFrame,
        n_permut: int,
        random_state: int = None,
        batch_size: int = 50
) -> np.array:
    if type(label_to_trait) is dict:
        label_to_trait = pd.Series(label_to_trait, dtype='boolean')
    n_tot = len(label_to_trait)
    n_pos = sum(label_to_trait)
    n_neg = n_tot - n_pos
    labels = label_to_trait.keys()

    n_reused = 0

    pvals = []
    for _, row in result_df.iterrows():
        label_to_gene = genes_bool_df.loc[row.Gene]

        is_positively_correlated = row.supporting >= row.opposing
        estimator = (row.supporting if is_positively_correlated else row.opposing) / row.contrasting
        n_pos_assoc = n_pos if is_positively_correlated else n_neg

        r = 0
        for batch_start in range(0, n_permut, batch_size):
            batch_end = min(batch_start + batch_size, n_permut)
            batch_size_current = batch_end - batch_start
            # print(f"Processing {batch_start + 1}-{batch_end} ({batch_size_current} of {n_permut} items)")

            permuted_df = create_permuted_df(
                labels=labels, n_positive=n_pos_assoc,
                n_permut=batch_size_current, random_state=random_state
            )
            max_contr, max_suppo, max_oppos = pick(
                tree=tree.to_list, label_to_trait_a=label_to_gene,
                trait_b_df=permuted_df, calc_pvals=False
            )

            # Check how many estimators are higher than the unpermuted
            r += sum((max_suppo / max_contr) >= estimator)

            # If r indicates a p > 0.1 with a probability of 95%, abort
            if batch_end >= 30 and (1 - ss.binom.cdf(r, batch_end, 0.1)) < 0.05:
                pval = (r + 1) / (batch_end + 1)
                break

        else:
            pval = (r + 1) / (n_permut + 1)

        pvals.append(pval)

    return pvals
```

# Part 2: Changes after publication

These changes were made in December 2026, after version 0.0.16.

## Results

Dataset and parameters: see [README.md](README.md) (100 traits, 44 isolates, 1000 permutations), but with 1 CPU. The
steps are cumulative. The timings come from a different setup than those in part 1 and must not be compared with them.

| Step                                                   | Runtime (1 CPU) |
|--------------------------------------------------------|-----------------|
| Version 0.0.16, empty cache                            | 25.5 sec        |
| 1) New pair picking kernel                             | 8.4 sec         |
| 2) Faster shuffling                                    | 4.6 sec         |
| 3) No cache, reuse permutations and p-values per trait | 2.5 sec         |

With 8 CPUs, the final version takes 5.2 sec: on a dataset this small, starting the processes takes longer than the
calculation.

## What changed

**1) New pair picking kernel** ([picking.py](/scoary/picking.py)): The number of contrasting pairs and the number of
supporting (or opposing) pairs are packed into one 32-bit integer. Combining two branches then only requires additions
and maxima, which the CPU can calculate for many traits at once (SIMD). A Rust version of this kernel was equally fast
in the full pipeline, so Scoary2 still uses Numba.

**2) Faster shuffling** ([permutations.py](/scoary/permutations.py)): All permutations are shuffled with one call to
`numpy.random.Generator.permuted` instead of one call to `numpy.random.permutation` per permutation.

**3) No more cache:** The confidence interval cache was removed. Instead, within each trait, the permutations are created
only once per direction of association, and genes with the same presence/absence pattern are calculated only once.

## Why the cache was removed

- After steps 1 and 2, it was slower than the alternative: 4.6 sec with an empty cache. Only repeated runs on the same
  data were slightly faster (2.3 sec).
- 96 % of the cache hits were genes with the same pattern in the same trait, which do not require a cache.
- It gets less useful with more isolates, because identical patterns become rarer: 82 % of genes were cache hits with
  12 isolates, 50 % with 44 isolates (random subsets of this dataset). Calculating the cache key also takes longer.
- It made results irreproducible: the empirical p-values depended on which trait was processed first, and `random_state`
  was not part of the cache key.

## Effect on results

- **Bug fix:** The numbers of supporting and opposing pairs were sometimes too high, because pairings that do not reach the
  maximum number of contrasting pairs were counted, too. Scoary 1 has the same bug. In the tetracycline test dataset, 18
  of 337 genes are affected. In the dataset used here, only empirical p-values changed.
- Empirical p-values also change slightly because the permutations are drawn differently.
- With a fixed `random_state`, results no longer depend on the number of CPUs or the order of traits.
