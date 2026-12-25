"""Finite-sample bounds for one arbitrary replacement of a measurement block."""
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


def amplification(response, blocks):
    """Largest TV / max surviving contrast after deleting any two blocks.

    Optimize a signed subset sum with sum(delta)=0 and ||A delta||_inf <= 1.
    A subset and its complement give the same maximum by central symmetry.
    """
    worst = 0.
    for lost in combinations(np.unique(blocks), 2):
        rows = response[~np.isin(blocks, lost)]
        if np.linalg.matrix_rank(np.vstack((rows, np.ones(4))), tol=1e-9) < 4:
            return np.inf
        for mask in list(product([0., 1.], repeat=3))[1:]:
            sol = linprog([0., *mask], A_ub=np.vstack((rows, -rows)),
                          b_ub=np.ones(2 * len(rows)), A_eq=np.ones((1, 4)),
                          b_eq=[0.], bounds=(None, None), method="highs")
            if not sol.success:
                raise RuntimeError(sol.message)
            worst = max(worst, -sol.fun)
    return worst


def radius(features, shots_per_arm, alpha=0.05):
    return 2 * np.sqrt(np.log(2 * features / alpha) / shots_per_arm)


def summarize(block_scores, tau, factor, tolerance):
    # Largest bounds the runner-up under a spurious increase. Third largest
    # is the smallest possible runner-up after replacing any one block by zero.
    third, second, first = np.sort(block_scores, axis=0)[-3:]
    summary = {"reject": np.mean(second > tau), "masked": np.mean(third > tau),
               "inflated": np.mean(first > tau), "median_score": np.median(second)}
    if factor is not None:
        upper = np.minimum(1, factor * (second + tau))
        lower = np.maximum(0, (second - tau) / 2)
        summary.update(close=np.mean(upper <= tolerance),
                       far=np.mean(lower > tolerance), median_upper=np.median(upper))
    return summary
