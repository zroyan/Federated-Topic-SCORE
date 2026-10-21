import numpy as np

from .utils import as_rng, normalize_cols, normalize_simplex_cols


def generate_A(p, K, m_p, delta_p, seed=None):
    rng = as_rng(seed)
    if K * m_p >= p:
        raise ValueError("K * m_p must be smaller than p.")

    A = np.zeros((p, K))
    for k in range(K):
        A[k * m_p : (k + 1) * m_p, k] = delta_p
    rest = np.arange(K * m_p, p)
    A[rest] = (1 - m_p * delta_p) * normalize_cols(
        rng.uniform(size=(len(rest), K))
    )
    return normalize_cols(A)


def generate_homogeneous_W(K, n, pure_per_topic=0, seed=None):
    rng = as_rng(seed)
    W = np.zeros((K, n))
    pure_per_topic = min(int(pure_per_topic), n // K)
    next_col = 0
    for k in range(K):
        W[k, next_col : next_col + pure_per_topic] = 1
        next_col += pure_per_topic
    if next_col < n:
        W[:, next_col:] = normalize_simplex_cols(
            rng.uniform(size=(K, n - next_col))
        )
    return W


def generate_dirichlet_W(
    K, n, topic_weights, concentration=10, skew_prop=1, seed=None
):
    rng = as_rng(seed)
    topic_weights = np.asarray(topic_weights) / np.sum(topic_weights)
    skew_n = round(skew_prop * n)
    W = np.zeros((K, n))

    if skew_n > 0:
        shape = np.maximum(topic_weights * concentration, 1e-4)
        W[:, :skew_n] = normalize_simplex_cols(
            rng.gamma(shape, size=(skew_n, K)).T
        )
    if skew_n < n:
        shape = np.repeat(concentration / K, K)
        W[:, skew_n:] = normalize_simplex_cols(
            rng.gamma(shape, size=(n - skew_n, K)).T
        )
    return W


def sample_documents(A, W, N, seed=None):
    rng = as_rng(seed)
    n = W.shape[1]
    N = np.repeat(N, n) if np.ndim(N) == 0 else np.asarray(N)
    D0 = A @ W
    X = np.column_stack(
        [rng.multinomial(int(N[j]), D0[:, j]) for j in range(n)]
    )
    return {"D": X / N[None, :], "X": X, "D0": D0, "W": W}


def homogeneous_sites(
    p, K, site_sizes, N, m_p, delta_p, pure_per_topic=0, seed=None
):
    rng = as_rng(seed)
    A = generate_A(p, K, m_p, delta_p, rng)
    if np.ndim(pure_per_topic) == 0:
        pure_per_topic = np.repeat(pure_per_topic, len(site_sizes))
    sites_D = [
        sample_documents(
            A,
            generate_homogeneous_W(K, int(n), pure_per_topic[i], rng),
            N,
            rng,
        )["D"]
        for i, n in enumerate(site_sizes)
    ]
    return {"A": A, "sites_D": sites_D}


def one_skewed_site(
    p,
    K,
    M,
    n_site,
    N,
    m_p,
    delta_p,
    skew_weight,
    skew_prop=1,
    skew_site=0,
    skew_topic=0,
    concentration=10,
    seed=None,
):
    rng = as_rng(seed)
    A = generate_A(p, K, m_p, delta_p, rng)
    balanced = np.repeat(1 / K, K)
    skew = np.repeat((1 - skew_weight) / (K - 1), K)
    skew[skew_topic] = skew_weight
    sites_D = []
    for i in range(M):
        weights = skew if i == skew_site else balanced
        prop = skew_prop if i == skew_site else 0
        W = generate_dirichlet_W(
            K, n_site, weights, concentration, prop, rng
        )
        sites_D.append(sample_documents(A, W, N, rng)["D"])
    return {"A": A, "sites_D": sites_D}


def all_sites_skewed(
    p,
    K,
    M,
    n_site,
    N,
    m_p,
    delta_p,
    skew_weight,
    skew_prop=1,
    concentration=10,
    seed=None,
):
    rng = as_rng(seed)
    A = generate_A(p, K, m_p, delta_p, rng)
    sites_D = []
    for i in range(M):
        weights = np.repeat((1 - skew_weight) / (K - 1), K)
        weights[i % K] = skew_weight
        W = generate_dirichlet_W(
            K, n_site, weights, concentration, skew_prop, rng
        )
        sites_D.append(sample_documents(A, W, N, rng)["D"])
    return {"A": A, "sites_D": sites_D}

