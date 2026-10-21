import numpy as np
from scipy.linalg import null_space
from scipy.sparse.linalg import eigsh, svds

from .utils import normalize_cols
from .vertex_hunting import vertices_est


def leading_left_vectors(D, rank):
    U, s, _ = svds(D, k=rank)
    return U[:, np.argsort(s)[::-1]]


def topic_score(D, K, K0=None, m=20, nstart=1, seed=None):
    K0 = K + 3 if K0 is None else K0
    M = D.mean(axis=1)
    M[M <= 0] = M[M > 0].min()

    Xi = leading_left_vectors(D / np.sqrt(M)[:, None], K)
    Xi[:, 0] = np.abs(Xi[:, 0])
    R = Xi[:, 1:K] / Xi[:, [0]]

    vh = vertices_est(R, K0=K0, m=m, nstart=nstart, seed=seed)
    Pi = np.c_[R, np.ones(len(R))] @ np.linalg.inv(
        np.c_[vh["V"], np.ones(K)]
    )
    Pi = np.maximum(Pi, 0)
    Pi = Pi / Pi.sum(axis=1, keepdims=True)
    A_hat = np.sqrt(M)[:, None] * Xi[:, [0]] * Pi

    return {
        "A_hat": normalize_cols(A_hat),
        "R": R,
        "V": vh["V"],
        "Pi": Pi,
        "theta": vh["theta"],
    }


def site_projector(D, local_rank, global_mean):
    M = global_mean.copy()
    M[M <= 0] = M[M > 0].min()
    local_rank = min(local_rank, min(D.shape) - 1)
    U = leading_left_vectors(D / np.sqrt(M)[:, None], local_rank)
    return U @ U.T


def fed_topic_score(
    sites_D, K, K0=None, m=20, nstart=1, local_rank=None, seed=None
):
    K0 = K + 3 if K0 is None else K0
    local_rank = K if local_rank is None else local_rank
    D_full = np.hstack(sites_D)
    global_mean = D_full.mean(axis=1)
    site_sizes = np.array([D.shape[1] for D in sites_D])
    weights = site_sizes / site_sizes.sum()
    projectors = [
        site_projector(D, local_rank, global_mean) for D in sites_D
    ]
    Pbar = sum(w * P for w, P in zip(weights, projectors))
    return fed_score_from_projector(
        Pbar, global_mean, K, K0=K0, m=m, nstart=nstart, seed=seed
    )


def fed_score_from_projector(
    Pbar, global_mean, K, K0=None, m=20, nstart=1, seed=None
):
    K0 = K + 3 if K0 is None else K0
    M = global_mean.copy()
    M[M <= 0] = M[M > 0].min()

    _, U = eigsh(Pbar, k=K, which="LA")
    xi1 = U @ (U.T @ np.sqrt(M))
    xi1 = xi1 / np.linalg.norm(xi1)
    if xi1.sum() < 0:
        xi1 = -xi1

    a = U.T @ xi1
    a = a / np.linalg.norm(a)
    Xi_perp = U @ null_space(a[None, :])
    Xi_perp = Xi_perp - xi1[:, None] * (xi1 @ Xi_perp)[None, :]
    Xi_perp = np.linalg.qr(Xi_perp)[0]

    denom = xi1.copy()
    denom[np.abs(denom) < 1e-12] = 1e-12
    R = Xi_perp / denom[:, None]

    vh = vertices_est(R, K0=K0, m=m, nstart=nstart, seed=seed)
    Pi = np.c_[R, np.ones(len(R))] @ np.linalg.inv(
        np.c_[vh["V"], np.ones(K)]
    )
    Pi = np.maximum(Pi, 0)
    Pi = Pi / Pi.sum(axis=1, keepdims=True)
    A_hat = np.sqrt(M)[:, None] * xi1[:, None] * Pi

    return {
        "A_hat": normalize_cols(A_hat),
        "R": R,
        "V": vh["V"],
        "Pi": Pi,
        "theta": vh["theta"],
    }

