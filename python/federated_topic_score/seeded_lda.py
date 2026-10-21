import numpy as np
from sklearn.cluster import KMeans
from sklearn.decomposition import LatentDirichletAllocation
from sklearn.utils.parallel import Parallel

from .utils import normalize_cols


def to_count_matrix(D, N):
    n = D.shape[1]
    N = np.repeat(N, n) if np.ndim(N) == 0 else np.asarray(N)
    return np.rint(D * N[None, :]).astype(int)


def fit_lda(X, K, max_iter, seed, word_prior=None):
    X = X.T.astype(float)
    fit = LatentDirichletAllocation(
        n_components=K,
        learning_method="batch",
        max_iter=max_iter,
        random_state=seed,
        n_jobs=1,
    )
    fit._init_latent_vars(X.shape[1], dtype=X.dtype)
    if word_prior is not None:
        fit.topic_word_prior_ = word_prior
    with Parallel(n_jobs=1) as parallel:
        for _ in range(max_iter):
            fit._em_step(
                X, total_samples=X.shape[0], batch_update=True, parallel=parallel
            )
    return fit


def extract_phi(fit):
    return normalize_cols(np.maximum(fit.components_.T, 0))


def make_seed_dictionary(local_phi, K, top_terms=15, seed=None):
    rows = np.vstack([phi.T for phi in local_phi])
    rows = rows / np.sqrt((rows**2).sum(axis=1, keepdims=True))
    clusters = KMeans(
        n_clusters=K, n_init=30, max_iter=100, random_state=seed
    ).fit_predict(rows)

    used = set()
    terms = []
    for k in range(K):
        idx = np.flatnonzero(clusters == k)
        if len(idx) == 0:
            idx = np.array([k])
        score = rows[idx].mean(axis=0)
        ordered = np.argsort(score)[::-1]
        selected = [i for i in ordered if i not in used]
        selected = list(dict.fromkeys(selected + ordered.tolist()))[:top_terms]
        terms.append(np.array(selected))
        used.update(selected)
    return terms


def fed_seeded_lda(
    sites_D,
    K,
    N,
    top_terms=15,
    local_max_iter=500,
    seeded_max_iter=500,
    seed_weight=0.05,
    seed=None,
):
    p = sites_D[0].shape[0]
    counts = [to_count_matrix(D, N) for D in sites_D]
    local_fits = [
        fit_lda(X, K, local_max_iter, None if seed is None else seed + i)
        for i, X in enumerate(counts)
    ]
    local_phi = [extract_phi(fit) for fit in local_fits]
    dictionary = make_seed_dictionary(local_phi, K, top_terms, seed)

    word_prior = np.repeat((1 / K), K * p).reshape(K, p)
    for k, terms in enumerate(dictionary):
        word_prior[k, terms] += seed_weight
    seeded_fits = [
        fit_lda(
            X,
            K,
            seeded_max_iter,
            None if seed is None else seed + 1000 + i,
            word_prior,
        )
        for i, X in enumerate(counts)
    ]
    seeded_phi = [extract_phi(fit) for fit in seeded_fits]
    weights = np.array([D.shape[1] for D in sites_D])
    weights = weights / weights.sum()
    A_hat = sum(w * phi for w, phi in zip(weights, seeded_phi))
    return {
        "A_hat": normalize_cols(A_hat),
        "dictionary": dictionary,
        "site_weights": weights,
    }
