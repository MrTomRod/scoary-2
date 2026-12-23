import logging
import numpy as np
import pandas as pd

from .picking import pick
from .ScoaryTree import ScoaryTree

logger = logging.getLogger('scoary.permutations')


def create_permuted_df(labels: [str], n_positive: int, n_permut: int, random_state: int = None):
    arr = np.zeros((n_permut, len(labels)), dtype='bool')
    arr[:, :n_positive] = True

    # shuffle each row independently
    np.random.default_rng(random_state).permuted(arr, axis=1, out=arr)

    return pd.DataFrame(arr, columns=labels)


def permute_picking(
        trait: str,
        tree: ScoaryTree,
        label_to_trait: pd.Series | dict,
        result_df: pd.DataFrame,
        genes_bool_df: pd.DataFrame,
        n_permut: int,
        random_state: int = None,
) -> np.array:
    if type(label_to_trait) is dict:
        label_to_trait = pd.Series(label_to_trait, dtype='boolean')
    n_tot = len(label_to_trait)
    n_pos = sum(label_to_trait)
    n_neg = n_tot - n_pos
    labels = label_to_trait.keys()

    # All genes are tested against the same permutations of the trait
    n_pos_to_permuted_df = {}
    # Genes with the same presence/absence pattern have the same p-value
    pattern_to_pval = {}

    # rows: same order as result_df; columns: same order as labels
    genes = genes_bool_df.loc[result_df.Gene, labels].to_numpy(dtype='bool')

    pvals = []
    for gene, supporting, opposing, contrasting in zip(
            genes, result_df.supporting, result_df.opposing, result_df.contrasting
    ):
        pattern = gene.tobytes()

        if pattern not in pattern_to_pval:
            is_positively_correlated = supporting >= opposing
            estimator = (supporting if is_positively_correlated else opposing) / contrasting
            n_pos_assoc = n_pos if is_positively_correlated else n_neg

            if n_pos_assoc not in n_pos_to_permuted_df:
                n_pos_to_permuted_df[n_pos_assoc] = create_permuted_df(
                    labels=labels, n_positive=n_pos_assoc,
                    n_permut=n_permut, random_state=random_state
                )

            max_contr, max_suppo, max_oppos = pick(
                tree=tree.to_list, label_to_trait_a=dict(zip(labels, gene)),
                trait_b_df=n_pos_to_permuted_df[n_pos_assoc], calc_pvals=False
            )

            permuted_estimators = max_suppo / max_contr
            pattern_to_pval[pattern] = ((permuted_estimators >= estimator).sum() + 1) / (n_permut + 1)

        pvals.append(pattern_to_pval[pattern])

    logger.debug(f'{trait}: {len(pattern_to_pval)} unique patterns in {len(result_df)} genes')

    return pvals
