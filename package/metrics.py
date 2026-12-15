"""Metrics for scRevert benchmark (benchmark_plan §3)."""
from __future__ import annotations
import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr


def e_distance(X: np.ndarray, Y: np.ndarray, n_sub: int = 300, seed: int = 0) -> float:
    """Energy distance between two cell sets (subsampled, on chosen gene space)."""
    rng = np.random.default_rng(seed)
    if len(X) > n_sub: X = X[rng.choice(len(X), n_sub, replace=False)]
    if len(Y) > n_sub: Y = Y[rng.choice(len(Y), n_sub, replace=False)]
    xy = cdist(X, Y).mean(); xx = cdist(X, X).mean(); yy = cdist(Y, Y).mean()
    return float(2 * xy - xx - yy)


def de_vector(adata, pert: str, genes: np.ndarray, ctrl_mask) -> np.ndarray:
    """Pseudobulk log fold-change of perturbation vs control on `genes`."""
    pm = adata.obs["perturbation"].eq(pert).values
    gidx = adata.var_names.get_indexer(genes)
    a = np.asarray(adata[pm][:, gidx].X.mean(axis=0)).ravel()
    b = np.asarray(adata[ctrl_mask][:, gidx].X.mean(axis=0)).ravel()
    return a - b


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else 0.0


def hit_rate_at_k(ranked: list[str], truth: set[str], k: int) -> float:
    return float(any(g in truth for g in ranked[:k]))


def spearman(x, y) -> float:
    return float(spearmanr(x, y).statistic)
