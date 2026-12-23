from functools import cache

from numba import njit, types
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from .ScoaryTree import ScoaryTree


def pick(
        tree: [],
        label_to_trait_a: {str: bool},
        trait_b_df: pd.DataFrame,
        calc_pvals: bool = True
) -> (np.array,):
    """
    Traverse the tree and perform pair picking

    :param tree: Tree in list form
    :param label_to_trait_a: maps each label of the tree to whether it has trait a
    :param trait_b_df: DataFrame (dtype:bool); columns: labels of the tree; rows: whether trait b is present
    :param calc_pvals: If False, binomial test will not be applied and best/worst will be None
    :return: (max_contr, max_suppo, max_oppos, best, worst) if calc_pvals else (max_contr, max_suppo, max_oppos)
    """

    assert not trait_b_df.isna().values.any()

    return _pick(*_flatten(tree, lambda node: None if type(node) is str else node),
                 label_to_trait_a, trait_b_df, calc_pvals)


def pick_single(
        tree: [],
        label_to_trait_a: {str: bool},
        label_to_trait_b: {str: bool},
        calc_pvals: bool = True
) -> {str: int | float}:
    res = pick(
        tree=tree,
        label_to_trait_a=label_to_trait_a,
        trait_b_df=pd.DataFrame([label_to_trait_b]),
        calc_pvals=calc_pvals
    )
    return dict(zip(
        ['max_contrasting_pairs', 'max_supporting_pairs', 'max_opposing_pairs', 'best_pval', 'worst_pval'],
        [v[0] for v in res]
    ))


def pick_nonrecursive(
        tree: [],
        label_to_trait_a: {str: bool},
        trait_b_df: pd.DataFrame,
        calc_pvals: bool = True
) -> (np.array, np.array, np.array, np.array, np.array):
    """Same as pick, but takes a ScoaryTree and never recurses, i.e. is not subject to Python's recursion limit."""
    assert not trait_b_df.isna().values.any()

    ops, leaves = _flatten(tree, lambda node: None if node.is_leaf else (node.left, node.right))
    return _pick(ops, [leaf.label for leaf in leaves], label_to_trait_a, trait_b_df, calc_pvals)


def _flatten(tree, get_children) -> (np.array, []):
    """
    Convert a tree to a program for a stack machine (post-order traversal), see _pick_kernel.

    The child that needs the bigger stack is visited first (the order of children does not affect the result). This
    limits the stack to log2(n_leaves) + 1 states, even if the tree is completely unbalanced.

    :param tree: root node
    :param get_children: function that returns the two children of a node, or None if the node is a leaf
    :return: (ops, leaves); ops: i >= 0 -> push leaves[i]; -1 -> combine the two topmost states
    """
    # list nodes such that parents precede their children
    nodes, children = [tree], []
    for node in nodes:  # nodes grows during iteration
        pair = get_children(node)
        if pair is None:
            children.append(None)
        else:
            children.append((len(nodes), len(nodes) + 1))
            nodes.extend(pair)

    # calculate required stack size of each node, children first
    stack_size = [1] * len(nodes)
    for i in reversed(range(len(nodes))):
        if children[i] is not None:
            left, right = (stack_size[child] for child in children[i])
            stack_size[i] = left + 1 if left == right else max(left, right)

    # writing parents before children and reversing the result yields post-order
    ops, leaves, stack = [], [], [0]
    while stack:
        i = stack.pop()
        if children[i] is None:
            ops.append(len(leaves))
            leaves.append(nodes[i])
        else:
            ops.append(-1)
            # the child that is popped last here comes first in the reversed program
            stack.extend(sorted(children[i], key=stack_size.__getitem__, reverse=True))

    return np.array(ops[::-1], dtype=np.int32), leaves


def _pick(ops: np.array, labels: [str], label_to_trait_a: {str: bool}, trait_b_df: pd.DataFrame, calc_pvals: bool):
    assert len(labels) < MAX_ISOLATES, f'Pair picking supports less than {MAX_ISOLATES} isolates, got {len(labels)}.'

    trait_a = np.array([bool(label_to_trait_a[label]) for label in labels], dtype='bool')
    trait_b = np.ascontiguousarray(trait_b_df[labels].to_numpy(dtype='bool').T)  # rows: isolates; columns: traits

    max_contr, max_suppo, max_oppos = _pick_kernel(ops, trait_a, trait_b)

    if not calc_pvals:
        return max_contr, max_suppo, max_oppos

    best, worst = apply_binomtest(max_contr, max_suppo, max_oppos)

    return max_contr, max_suppo, max_oppos, best, worst


@cache
def _binomtest(k: int, n: int) -> float:
    # caching this function increases speed ~ 40x
    return binomtest(k=k, n=n).pvalue


def apply_binomtest(max_contr, max_suppo, max_oppos):
    n_traits = max_contr.shape[0]
    result = np.empty(shape=(2, n_traits), dtype='float')

    for i in range(n_traits):
        b = _binomtest(max_suppo[i], n=max_contr[i])
        w = _binomtest(max_oppos[i], n=max_contr[i])

        if b < w:
            result[0][i] = b
            result[1][i] = w
        else:
            result[0][i] = w
            result[1][i] = b
    return result


# HOW THE KERNEL WORKS
#
# The state of a subtree is an array: state[<2 KEYS>, <5 CONDITIONS>, <TRAITS>]
#
# Conditions: which kind of isolate (trait a, trait b) is still free, i.e. can be paired with an isolate outside the
# subtree. 0: 11; 1: 10; 2: 01; 3: 00; 4: nf (no free isolate)
#
# Keys: two numbers are packed into one int32, so that `+` adds both, and `max` maximizes the number of contrasting
# pairs first and uses the number of supporting/opposing pairs as a tie-breaker:
#   key 0 = contrasting * 2^14 + supporting
#   key 1 = contrasting * 2^14 + opposing
# Impossible conditions are INVALID, a number so low that it stays negative no matter how many pairs are added.
#
# As there are only additions and maxima, without any branches, the compiler can process many traits at once (SIMD).

KEY_BITS = 14
ONE_PAIR = 1 << KEY_BITS
MAX_ISOLATES = 2 * ONE_PAIR  # n_pairs <= n_isolates / 2 must fit into KEY_BITS
INVALID = -(1 << 29)


@njit('void(int32[:, ::1], int32[:, ::1], int32, int32)',
      cache=True, nogil=True, boundscheck=False)
def _combine(left: np.array, right: np.array, pair_11_00: int, pair_10_01: int):
    """
    Combine two subtrees. The result is written to left.

    :param left: one key of the state of the left subtree
    :param right: one key of the state of the right subtree
    :param pair_11_00: value of a supporting pair for this key
    :param pair_10_01: value of an opposing pair for this key
    """
    invalid = np.int32(INVALID)
    l_11, l_10, l_01, l_00, l_nf = left[0], left[1], left[2], left[3], left[4]
    r_11, r_10, r_01, r_00, r_nf = right[0], right[1], right[2], right[3], right[4]

    for i in range(left.shape[1]):
        l0, l1, l2, l3, l4 = l_11[i], l_10[i], l_01[i], l_00[i], l_nf[i]
        r0, r1, r2, r3, r4 = r_11[i], r_10[i], r_01[i], r_00[i], r_nf[i]
        l_max = max(l0, l1, l2, l3, l4)
        r_max = max(r0, r1, r2, r3, r4)

        # the free isolate is in one subtree, the other subtree may be in any condition
        # np.int32: numba would promote to int64, which halves the number of traits per SIMD instruction
        l_11[i] = max(np.int32(l0 + r_max), np.int32(r0 + l_max), invalid)
        l_10[i] = max(np.int32(l1 + r_max), np.int32(r1 + l_max), invalid)
        l_01[i] = max(np.int32(l2 + r_max), np.int32(r2 + l_max), invalid)
        l_00[i] = max(np.int32(l3 + r_max), np.int32(r3 + l_max), invalid)

        # no free isolate: either there was none, or the free isolates of both subtrees form a new pair
        l_nf[i] = max(
            np.int32(l4 + r4),
            np.int32(max(l0 + r3, l3 + r0) + pair_11_00),
            np.int32(max(l1 + r2, l2 + r1) + pair_10_01),
            invalid
        )


# trait_b is read-only: pandas >= 3 (copy-on-write) returns read-only arrays from .to_numpy()
@njit(types.int64[:, ::1](types.int32[::1], types.boolean[::1], types.Array(types.boolean, 2, 'C', readonly=True)),
      cache=True, nogil=True, boundscheck=False)
def _pick_kernel(ops: np.array, trait_a: np.array, trait_b: np.array) -> np.array:
    """
    :param ops: tree as created by _flatten
    :param trait_a: whether each leaf has trait a
    :param trait_b: whether each leaf (row) has trait b (columns)
    :return: array with rows: max_contr, max_suppo, max_oppos; columns: traits
    """
    n_traits = trait_b.shape[1]

    size, max_size = 0, 0
    for op in ops:
        size += 1 if op >= 0 else -1
        max_size = max(max_size, size)

    stack = np.empty((max_size, 2, 5, n_traits), dtype=np.int32)

    size = 0
    for op in ops:
        if op >= 0:
            # push leaf
            state = stack[size]
            state[:] = INVALID
            with_b = 0 if trait_a[op] else 2  # 11 or 01; without b: 10 or 00
            for key in range(2):
                for i in range(n_traits):
                    has_b = trait_b[op, i]
                    state[key, with_b, i] = 0 if has_b else INVALID
                    state[key, with_b + 1, i] = INVALID if has_b else 0
            size += 1
        else:
            size -= 1
            left, right = stack[size - 1], stack[size]
            _combine(left[0], right[0], np.int32(ONE_PAIR + 1), np.int32(ONE_PAIR))
            _combine(left[1], right[1], np.int32(ONE_PAIR), np.int32(ONE_PAIR + 1))

    result = np.empty((3, n_traits), dtype=np.int64)
    for i in range(n_traits):
        suppo, oppos = stack[0, 0, :, i].max(), stack[0, 1, :, i].max()
        result[0, i] = suppo >> KEY_BITS
        result[1, i] = suppo & (ONE_PAIR - 1)
        result[2, i] = oppos & (ONE_PAIR - 1)
    return result
