"""
Compare the pair picking algorithms of Scoary, Scoary2 as published (0.0.16) and the current Scoary2.

Usage: uv run python benchmark_picking_2026.py
"""
import random
import sys
from pathlib import Path
from timeit import default_timer as timer

import numpy as np
import pandas as pd

from scoary.picking import pick
from scoary.scoary_1_picking import convert_upgma_to_phylotree
from scoary_2_original_picking import pick as pick_original

OUT = Path(__file__).parent / 'data' / 'benchmark_2026.tsv'
N_GENES = 1000
N_ISOLATES = [10, 20, 50, 100, 200, 500, 1000]
N_TIMES = 3


def scoary_1_pick(tree: list, label_to_trait_a: dict, trait_b_df: pd.DataFrame, calc_pvals=False):
    res = []
    for _, label_to_trait_b in trait_b_df.iterrows():
        gtc = {l: f"{'A' if label_to_trait_a[l] else 'a'}{'B' if label_to_trait_b[l] else 'b'}"
               for l in trait_b_df.columns}
        _, d = convert_upgma_to_phylotree(tree, gtc)
        res.append((d['Total'], d['Pro'], d['Anti']))
    return tuple(np.array(x) for x in zip(*res))


def generate_dataset(n_isolates: int, n_genes: int):
    isolates = [f'i{i}' for i in range(n_isolates)]
    tree = isolates.copy()
    while len(tree) > 1:  # join random nodes
        i, j = sorted(random.sample(range(len(tree)), 2))
        right, left = tree.pop(j), tree.pop(i)
        tree.append([left, right])
    genes_df = pd.DataFrame(np.random.random((n_genes, n_isolates)) < np.random.random((n_genes, 1)), columns=isolates)
    trait = {isolate: bool(has_trait) for isolate, has_trait in zip(isolates, np.random.random(n_isolates) < 0.5)}
    return tree[0], trait, genes_df


def main():
    sys.setrecursionlimit(20_000)
    random.seed(42)
    np.random.seed(42)

    versions = {'scoary': scoary_1_pick, 'scoary2_original': pick_original, 'scoary2_now': pick}
    for fn in versions.values():
        fn(*generate_dataset(5, 5), calc_pvals=False)  # warm up

    rows = []
    for n_isolates in N_ISOLATES:
        tree, trait, genes_df = generate_dataset(n_isolates, N_GENES)
        row, results = dict(n_isolates=n_isolates, n_genes=N_GENES), {}
        for version, fn in versions.items():
            times = []
            for _ in range(N_TIMES):
                start = timer()
                results[version] = fn(tree, trait, genes_df, calc_pvals=False)
                times.append(timer() - start)
            row[version] = np.median(times)

        s1, original, now = results.values()
        for i in range(3):
            assert (s1[i] == original[i]).all(), 'Scoary and Scoary2 as published must be equivalent'
            # the current version fixes a bug: supporting/opposing pairs were sometimes overestimated
            assert (now[i] == s1[i]).all() if i == 0 else (now[i] <= s1[i]).all()

        rows.append(row)
        print(row, flush=True)

    pd.DataFrame(rows).to_csv(OUT, sep='\t', index=False, float_format='%.6f')


if __name__ == '__main__':
    main()
