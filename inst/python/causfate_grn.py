"""State means after KO on a named expression layer, using fitted CellOracle weights."""

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


def state_means(oracle, state, genes, expression, targets, steps):
    """Apply CellOracle's clipped recurrence, sharing the unedited trajectory across KOs."""
    axis = pd.Index(genes)
    fitted = oracle.coef_matrix_per_cluster[state]
    if not (fitted.index.is_unique and fitted.columns.is_unique
            and axis.is_unique and len(fitted) == len(axis)
            and fitted.shape[1] == len(axis) and axis.isin(fitted.index).all()
            and axis.isin(fitted.columns).all()):
        raise ValueError("Fitted GRN axes must match the propagation genes.")
    if not (axis.equals(fitted.index) and axis.equals(fitted.columns)):
        fitted = fitted.loc[axis, axis]
    weights = csr_matrix(fitted.to_numpy())
    weights.eliminate_zeros()
    x = np.asarray(expression, dtype=np.float64)
    if x.ndim != 2 or not x.shape[0] or x.shape[1] != len(axis) or not np.isfinite(x).all():
        raise ValueError("Expected finite cell-by-gene propagation input.")
    target_indices = axis.get_indexer(targets)
    if (target_indices < 0).any():
        raise ValueError("Unknown KO target on propagation axis.")

    # Before the last step only genes with outgoing edges can pass a change on.
    active = np.flatnonzero(np.diff(weights.indptr))
    allowed = [active] * (steps - 1) + [np.arange(len(axis))]
    preclip, baseline_delta = [], []
    for step, cols in enumerate(allowed):
        before = x[:, cols]
        if step:
            before = before + (weights[active][:, cols].T @ baseline_delta[-1].T).T
        preclip.append(before)
        baseline_delta.append(np.maximum(before, 0) - x[:, cols])
    means = np.repeat(np.maximum(preclip[-1], 0).mean(axis=0)[:, None],
                      len(targets), axis=1)

    for j, target in enumerate(target_indices):
        edited = x[:, target] != 0
        if weights.indptr[target] == weights.indptr[target + 1]:
            # Only the edited cells are clamped; cells already at zero can receive input.
            post = np.maximum(preclip[-1][:, target], 0).copy()
            post[edited] = 0
            means[target, j] = post.mean()
            continue
        rows = np.array([target])
        difference = -x[:, rows]
        for step, eligible in enumerate(allowed):
            cols = np.union1d(weights[rows].indices, [target])
            if step < steps - 1:
                cols = np.intersect1d(cols, eligible)
            pos = np.searchsorted(eligible, cols)
            before = preclip[step][:, pos] + (weights[rows][:, cols].T @ difference.T).T
            before[edited, np.searchsorted(cols, target)] = 0
            difference = np.maximum(before, 0) - x[:, cols] - baseline_delta[step][:, pos]
            rows = cols
        means[rows, j] += difference.mean(axis=0)
    return means
