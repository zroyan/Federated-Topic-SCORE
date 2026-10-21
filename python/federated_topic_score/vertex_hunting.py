from itertools import combinations

import numpy as np
from scipy.optimize import minimize
from sklearn.cluster import KMeans


def simplex_dist(theta, V):
    K = len(V)
    result = minimize(
        lambda w: np.sum((theta - w @ V) ** 2),
        np.repeat(1 / K, K),
        bounds=[(0, None)] * K,
        constraints={"type": "eq", "fun": lambda w: w.sum() - 1},
        method="SLSQP",
    )
    return result.fun


def vertices_est(R, K0, m, nstart=1, seed=None):
    K = R.shape[1] + 1
    centers = np.unique(np.round(R, 3), axis=0)
    theta_all = KMeans(
        n_clusters=m, n_init=nstart, max_iter=100, random_state=seed
    ).fit(centers).cluster_centers_

    inner = theta_all @ theta_all.T
    dist = np.diag(inner)[:, None] + np.diag(inner)[None, :] - 2 * inner
    top2 = np.unravel_index(np.argmax(dist), dist.shape)
    chosen = theta_all[list(top2)]
    remaining = np.delete(theta_all, top2, axis=0)

    for k0 in range(2, K0):
        inner = remaining @ remaining.T
        dist = np.diag(inner)[None, :] - 2 * chosen @ remaining.T
        idx = np.argmax(dist.mean(axis=0))
        chosen = np.vstack([chosen, remaining[idx]])
        remaining = np.delete(remaining, idx, axis=0)

    comb = list(combinations(range(K0), K))
    max_dist = [
        max(simplex_dist(chosen[j], chosen[list(idx)]) for j in range(K0))
        for idx in comb
    ]
    return {"V": chosen[list(comb[np.argmin(max_dist)])], "theta": theta_all}

