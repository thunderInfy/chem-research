"""The blocks of the stoichiometric matrix (its matroid components). Every elementary cycle lies in one block, so N is the sum over blocks.
Elimination is modulo a prime: a wrong zero would be a wrong split, which is unlikely, and no certificate relies on the split."""
import numpy as np

PRIME = 2147483629


def blocks(matrix):
    """Sorted lists of row numbers of an integer matrix, one per block. Two elements of a matroid are in one block exactly if
    they are connected through the circuits of any one basis."""
    a = np.rint(matrix.T).astype(np.int64) % PRIME
    if not np.array_equal(matrix, np.rint(matrix)):
        raise ValueError("non-integer coefficients: scale the rows first")
    n, row, pivots = a.shape[1], 0, []
    for column in range(n):
        if row == len(a):
            break
        found = np.flatnonzero(a[row:, column])
        if not len(found):
            continue
        a[[row, row + found[0]]] = a[[row + found[0], row]]
        a[row] = a[row] * pow(int(a[row, column]), -1, PRIME) % PRIME
        others = np.flatnonzero(a[:, column])
        others = others[others != row]
        a[others] = (a[others] - a[others, column][:, None] * a[row] % PRIME) % PRIME
        pivots.append(column)
        row += 1
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for r, pivot in enumerate(pivots):
        for j in np.flatnonzero(a[r]):
            parent[root(int(j))] = root(pivot)
    groups = {}
    for i in range(n):
        groups.setdefault(root(i), []).append(i)
    return sorted(groups.values(), key=len, reverse=True)
