import numpy as np
import pandas as pd
import pytest

from scoary import permutations
from scoary.ScoaryTree import ScoaryTree
from scoary.permutations import create_permuted_df, permute_picking
from scoary.picking import pick

LABELS = [f'i{i}' for i in range(10)]


def test_permuted_df_shape_and_number_of_positives():
    df = create_permuted_df(LABELS, n_positive=3, n_permut=500, random_state=42)
    assert df.shape == (500, 10)
    assert df.columns.to_list() == LABELS
    assert (df.sum(axis=1) == 3).all()


def test_rows_are_shuffled_independently_and_uniformly():
    df = create_permuted_df(LABELS, n_positive=3, n_permut=20_000, random_state=42)
    assert len(df.drop_duplicates()) == 120  # all 10 choose 3 combinations occur
    np.testing.assert_allclose(df.mean(), 0.3, atol=0.02)


@pytest.mark.parametrize('random_state', [0, 42])
def test_random_state_is_reproducible(random_state):
    a, b = (create_permuted_df(LABELS, 3, 100, random_state=random_state) for _ in range(2))
    assert a.equals(b)


def test_without_random_state_permutations_differ():
    a, b = (create_permuted_df(LABELS, 3, 100) for _ in range(2))
    assert not a.equals(b)


@pytest.fixture
def dataset():
    rng = np.random.default_rng(1)
    tree = ScoaryTree.from_list([[['i0', 'i1'], ['i2', ['i3', 'i4']]], [['i5', 'i6'], [['i7', 'i8'], 'i9']]])
    trait = pd.Series([i % 3 == 0 for i in range(10)], index=LABELS, dtype='boolean')
    genes = pd.DataFrame(rng.integers(0, 2, size=(20, 10)).astype(bool), columns=LABELS)
    genes = pd.concat([genes, genes.iloc[:5]], ignore_index=True)  # genes 20-24 duplicate genes 0-4
    genes.index = [f'g{i}' for i in range(25)]
    result_df = pd.DataFrame({'Gene': genes.index})
    result_df['contrasting'], result_df['supporting'], result_df['opposing'] = \
        pick(tree.to_list, trait, genes, calc_pvals=False)
    assert (result_df.contrasting > 0).all()
    return dict(trait='t', tree=tree, label_to_trait=trait, genes_bool_df=genes, n_permut=200), result_df


def test_pvals_do_not_depend_on_other_genes(dataset):
    """Order of genes, or which genes are tested together, must not matter."""
    kwargs, result_df = dataset
    pvals = permute_picking(result_df=result_df, random_state=42, **kwargs)
    assert pvals[20:] == pvals[:5]
    assert permute_picking(result_df=result_df[::-1], random_state=42, **kwargs) == pvals[::-1]
    one_by_one = [permute_picking(result_df=result_df.iloc[[i]], random_state=42, **kwargs)[0] for i in range(25)]
    assert one_by_one == pvals


def test_each_pattern_is_calculated_once(dataset, monkeypatch):
    kwargs, result_df = dataset
    calls = []
    monkeypatch.setattr(permutations, 'pick', lambda *a, **k: calls.append(1) or pick(*a, **k))
    permute_picking(result_df=result_df, random_state=42, **kwargs)
    assert len(calls) == len(kwargs['genes_bool_df'].drop_duplicates()) < len(result_df)
