"""Baselines including the B-layer key negative control: pure signature reversal."""
from __future__ import annotations
import numpy as np
from .metrics import cosine


def signature_reversal_rank(disease_vec: np.ndarray, cand_vecs: dict[str, np.ndarray]) -> list[str]:
    """Rank candidates by cosine(candidate_DE, -disease_DE): the 'reverse the signature' heuristic.
    No learned perturbation mapping — any model must beat this (benchmark_plan §4, negative control)."""
    scores = {g: cosine(v, -disease_vec) for g, v in cand_vecs.items()}
    return sorted(scores, key=scores.get, reverse=True)


def magnitude_rank(cand_vecs: dict[str, np.ndarray]) -> list[str]:
    """Rank by perturbation effect size only (no direction information)."""
    scores = {g: float(np.linalg.norm(v)) for g, v in cand_vecs.items()}
    return sorted(scores, key=scores.get, reverse=True)


def random_rank(cand_vecs: dict[str, np.ndarray], seed: int = 0) -> list[str]:
    rng = np.random.default_rng(seed)
    genes = list(cand_vecs); rng.shuffle(genes)
    return genes
