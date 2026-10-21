from itertools import permutations

import numpy as np


def normalize_cols(A):
    return A / A.sum(axis=0, keepdims=True)


def normalize_simplex_cols(W):
    W = np.maximum(W, 0)
    return W / W.sum(axis=0, keepdims=True)


def balanced_sizes(n_total, M):
    sizes = np.repeat(n_total // M, M)
    sizes[: n_total - sizes.sum()] += 1
    return sizes


def first_site_prop_sizes(n_total, M, prop):
    if M == 1:
        return np.array([n_total])
    first_n = max(1, round(prop * n_total))
    return np.r_[first_n, balanced_sizes(n_total - first_n, M - 1)]


def safe_anchor_count(p, K, divisor):
    return max(1, min(p // divisor, (p - 1) // K))


def aligned_l1_error(A, A_hat):
    return min(np.abs(A[:, idx] - A_hat).sum() for idx in permutations(range(A.shape[1])))


def as_result_row(method, fit, A):
    if isinstance(fit, Exception):
        return {"method": method, "dist": np.nan, "status": "error", "message": str(fit)}
    return {
        "method": method,
        "dist": aligned_l1_error(A, fit["A_hat"]),
        "status": "ok",
        "message": "",
    }


def as_rng(seed):
    return seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)

