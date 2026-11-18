"""Shared conformal-prediction helpers."""
import numpy as np

def qhat(scores, alpha):
    n = len(scores)
    level = min(1.0, np.ceil((n + 1) * (1 - alpha)) / n)
    return np.quantile(scores, level, method="higher")


def aps_scores(P, labels, u, lam=0.0, kreg=0):
    K = P.shape[1]
    """Score of each candidate label: randomised cumulative mass up to and including it."""
    order = np.argsort(-P, axis=1)
    sorted_p = np.take_along_axis(P, order, 1)
    cum = np.cumsum(sorted_p, 1)
    rank = np.empty_like(order)
    np.put_along_axis(rank, order, np.arange(K)[None, :].repeat(len(P), 0), 1)
    pen = lam * np.maximum(0, np.arange(1, K + 1) - kreg)  # RAPS penalty by rank (1-based)
    if labels is None:  # all labels
        r = rank
        s = np.take_along_axis(cum, r, 1) - u[:, None] * np.take_along_axis(sorted_p, r, 1)
        return s + pen[r]
    r = rank[np.arange(len(P)), labels]
    return cum[np.arange(len(P)), r] - u * sorted_p[np.arange(len(P)), r] + pen[r]


def sets_for(method, Pc, yc, P, alpha, rng=np.random.default_rng(0)):
    K = P.shape[1]
    if method == "LAC":
        q = qhat(1 - Pc[np.arange(len(yc)), yc], alpha)
        return P >= 1 - q
    if method == "Mondrian":
        S = np.zeros_like(P, dtype=bool)
        for k in range(K):
            sc = 1 - Pc[yc == k, k]
            q = qhat(sc, alpha) if len(sc) else 1.0
            S[:, k] = P[:, k] >= 1 - q
        return S
    lam, kreg = (0.0, 0) if method == "APS" else (0.01, 2)
    q = qhat(aps_scores(Pc, yc, rng.random(len(yc)), lam, kreg), alpha)
    return aps_scores(P, None, rng.random(len(P)), lam, kreg) <= q


def ece(P, yy, bins=15):
    conf, pred = P.max(1), P.argmax(1)
    e = 0.0
    for lo in np.linspace(0, 1, bins + 1)[:-1]:
        m = (conf > lo) & (conf <= lo + 1 / bins)
        if m.any():
            e += m.mean() * abs((pred[m] == yy[m]).mean() - conf[m].mean())
    return e


