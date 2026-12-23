from itertools import combinations, count

import numpy as np
import pandas as pd
import pytest
from scipy.stats import binomtest

from scoary.picking import pick, pick_single, pick_nonrecursive, _flatten
from scoary.ScoaryTree import ScoaryTree
from scoary.scoary_1_picking import convert_upgma_to_phylotree


def scoary_1_pick(tree: list, label_to_trait_a: dict, trait_b_df: pd.DataFrame):
    """
    Reference implementation: the original Scoary 1 pair-picking algorithm, except for the last step.

    Scoary 1 maximizes supporting/opposing pairs over all conditions of the root node, even over those that do not reach
    the maximum number of contrasting pairs. Here, only the latter are considered.
    """
    boolify = lambda a, b: f"{'A' if a else 'a'}{'B' if b else 'b'}"
    res = []
    for _, label_to_trait_b in trait_b_df.iterrows():
        gtc = {l: boolify(label_to_trait_a[l], label_to_trait_b[l]) for l in trait_b_df.columns}
        root, d = convert_upgma_to_phylotree(tree, gtc)
        optimal = [cond for cond, n_pairs in root.maxvalues.items() if n_pairs == d['Total']]
        res.append((
            d['Total'],
            max(root.max_propairs[cond] for cond in optimal),
            max(root.max_antipairs[cond] for cond in optimal)
        ))
    return tuple(np.array(x) for x in zip(*res))


def random_tree(labels: list, rng) -> list:
    labels = list(labels)
    rng.shuffle(labels)
    nodes = labels
    while len(nodes) > 1:
        i, j = sorted(rng.choice(len(nodes), 2, replace=False))
        b, a = nodes.pop(j), nodes.pop(i)
        nodes.append([a, b])
    return nodes[0]


def brute_force_pick(tree: list, label_to_trait_a: dict, label_to_trait_b: dict) -> (int, int, int):
    """Independent reference: try all sets of contrasting pairs whose paths through the tree do not touch."""
    parent, leaves, ids = {}, {}, count()

    def walk(node, parent_id):
        node_id = next(ids)
        parent[node_id] = parent_id
        if type(node) is str:
            leaves[node] = node_id
        else:
            for child in node:
                walk(child, node_id)

    walk(tree, None)

    def ancestors(node_id):
        res = []
        while node_id is not None:
            res.append(node_id)
            node_id = parent[node_id]
        return res

    pairs = []
    for x, y in combinations(leaves, 2):
        if label_to_trait_a[x] != label_to_trait_a[y] and label_to_trait_b[x] != label_to_trait_b[y]:
            path_x, path_y = ancestors(leaves[x]), ancestors(leaves[y])
            last_common_ancestor = next(node for node in path_x if node in path_y)
            path = (set(path_x) ^ set(path_y)) | {last_common_ancestor}
            pairs.append((path, label_to_trait_a[x] == label_to_trait_b[x]))

    solutions = []

    def extend(start, used, n_suppo, n_oppos):
        solutions.append((n_suppo + n_oppos, n_suppo, n_oppos))
        for i in range(start, len(pairs)):
            path, supports = pairs[i]
            if not path & used:
                extend(i + 1, used | path, n_suppo + supports, n_oppos + (not supports))

    extend(0, set(), 0, 0)
    max_contr = max(s[0] for s in solutions)
    return max_contr, max(s[1] for s in solutions if s[0] == max_contr), max(s[2] for s in solutions if s[0] == max_contr)


TREE = [['i1', 'i2'], [['i3', 'i4'], ['i5', 'i6']]]
ALTERNATING = {'i1': True, 'i2': False, 'i3': True, 'i4': False, 'i5': True, 'i6': False}


def test_perfect_support():
    r = pick_single(TREE, ALTERNATING, ALTERNATING)
    assert (r['max_contrasting_pairs'], r['max_supporting_pairs'], r['max_opposing_pairs']) == (3, 3, 0)
    assert r['best_pval'] == pytest.approx(binomtest(3, 3).pvalue)
    assert r['worst_pval'] == pytest.approx(binomtest(3, 3).pvalue)


def test_perfect_opposition():
    inverse = {k: not v for k, v in ALTERNATING.items()}
    r = pick_single(TREE, ALTERNATING, inverse)
    assert (r['max_contrasting_pairs'], r['max_supporting_pairs'], r['max_opposing_pairs']) == (3, 0, 3)


def test_no_contrast_when_gene_is_constant():
    r = pick_single(TREE, ALTERNATING, {k: True for k in ALTERNATING}, calc_pvals=False)
    assert (r['max_contrasting_pairs'], r['max_supporting_pairs'], r['max_opposing_pairs']) == (0, 0, 0)


def test_calc_pvals_false_returns_three_arrays():
    res = pick(TREE, ALTERNATING, pd.DataFrame([ALTERNATING]), calc_pvals=False)
    assert len(res) == 3


def test_nan_is_rejected():
    df = pd.DataFrame([ALTERNATING], dtype=object)
    df.iloc[0, 0] = np.nan
    with pytest.raises(AssertionError):
        pick(TREE, ALTERNATING, df)


@pytest.mark.parametrize('seed', range(5))
def test_matches_scoary_1_and_nonrecursive(seed):
    rng = np.random.default_rng(seed)
    labels = [f'i{i}' for i in range(16)]
    tree = random_tree(labels, rng)
    trait_a = {l: bool(rng.integers(2)) for l in labels}
    trait_b_df = pd.DataFrame(rng.integers(0, 2, size=(30, len(labels))).astype(bool), columns=labels)

    expected = scoary_1_pick(tree, trait_a, trait_b_df)
    recursive = pick(tree, trait_a, trait_b_df, calc_pvals=False)
    nonrecursive = pick_nonrecursive(ScoaryTree.from_list(tree), trait_a, trait_b_df, calc_pvals=False)

    for name, e, r, n in zip(['contrasting', 'supporting', 'opposing'], expected, recursive, nonrecursive):
        np.testing.assert_array_equal(r, e, err_msg=f'pick vs scoary 1: {name}')
        np.testing.assert_array_equal(n, e, err_msg=f'pick_nonrecursive vs scoary 1: {name}')


def test_pvals_recursive_vs_nonrecursive():
    rng = np.random.default_rng(42)
    labels = [f'i{i}' for i in range(12)]
    tree = random_tree(labels, rng)
    trait_a = {l: bool(rng.integers(2)) for l in labels}
    trait_b_df = pd.DataFrame(rng.integers(0, 2, size=(10, len(labels))).astype(bool), columns=labels)
    r = pick(tree, trait_a, trait_b_df)
    n = pick_nonrecursive(ScoaryTree.from_list(tree), trait_a, trait_b_df)
    for a, b in zip(r, n):
        np.testing.assert_allclose(a, b)


def test_supporting_pairs_only_from_optimal_pairings():
    """The only pairing with 2 contrasting pairs has 0 supporting pairs. Used to return 1 supporting pair."""
    tree = [['s5', ['s2', 's3']], [['s4', ['s6', 's7']], ['s0', 's1']]]
    trait_a = dict(s0=True, s1=False, s2=False, s3=False, s4=False, s5=False, s6=True, s7=True)
    trait_b = dict(s0=False, s1=False, s2=False, s3=True, s4=True, s5=False, s6=False, s7=True)
    assert brute_force_pick(tree, trait_a, trait_b) == (2, 0, 2)
    res = pick(tree, trait_a, pd.DataFrame([trait_b]), calc_pvals=False)
    assert tuple(r[0] for r in res) == (2, 0, 2)


@pytest.mark.parametrize('seed', range(5))
def test_matches_brute_force(seed):
    rng = np.random.default_rng(seed)
    for n_isolates in range(2, 10):
        labels = [f'i{i}' for i in range(n_isolates)]
        tree = random_tree(labels, rng)
        trait_a = {l: bool(rng.integers(2)) for l in labels}
        trait_b_df = pd.DataFrame(rng.integers(0, 2, size=(25, n_isolates)).astype(bool), columns=labels)
        expected = [brute_force_pick(tree, trait_a, row.to_dict()) for _, row in trait_b_df.iterrows()]
        np.testing.assert_array_equal(np.transpose(pick(tree, trait_a, trait_b_df, calc_pvals=False)), expected)


def ladder(labels: list, leaf_first: bool) -> list:
    tree = labels[0]
    for label in labels[1:]:
        tree = [label, tree] if leaf_first else [tree, label]
    return tree


@pytest.mark.parametrize('leaf_first', [True, False])
def test_unbalanced_tree_needs_small_stack(leaf_first):
    labels = [f'i{i}' for i in range(5000)]
    tree = ladder(labels, leaf_first)  # deeper than the default recursion limit
    ops, leaves = _flatten(tree, lambda node: None if type(node) is str else node)
    assert sorted(leaves) == sorted(labels)
    stack_sizes = np.cumsum(np.where(ops >= 0, 1, -1))
    assert stack_sizes.min() == 1 and stack_sizes.max() == 2 and stack_sizes[-1] == 1

    # neighbors contrast -> everything can be paired
    trait = {label: i % 2 == 0 for i, label in enumerate(labels)}
    res = pick(tree, trait, pd.DataFrame([trait, {k: not v for k, v in trait.items()}]), calc_pvals=False)
    n_contr, n_suppo, n_oppos = (r.tolist() for r in res)
    assert n_contr[0] == n_contr[1] == n_suppo[0] == n_oppos[1] > 0
    assert n_suppo[1] == n_oppos[0] == 0
