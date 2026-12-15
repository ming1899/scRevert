"""Data loading and leakage-proof split protocol (benchmark_plan §5).

Implements:
  S1  unseen-gene split (stratified by expression & co-perturbation degree; guides never cross sides)
  S3' unseen-guide split (within same target gene; surrogate for donor split in cell-line data)
  Double-perturbation tiering: unseen-unseen / seen-unseen / seen-seen (L5: pairs never cross sides)
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
import scanpy as sc


def load_norman(path: str) -> sc.AnnData:
    adata = sc.read_h5ad(path)
    adata.obs["is_control"] = adata.obs["perturbation"].eq("control")
    return adata


def parse_targets(pert: str, single_genes: set[str]) -> tuple[str, ...]:
    """Parse a perturbation label into target gene(s).

    Singles match `single_genes` directly; pairs are split at the underscore
    position where both parts are known single-gene targets (L1-safe).
    """
    if pert == "control":
        return ()
    if pert in single_genes:
        return (pert,)
    for i, ch in enumerate(pert):
        if ch == "_":
            a, b = pert[:i], pert[i + 1:]
            if a in single_genes and b in single_genes:
                return (a, b)
    return (pert,)  # fallback: treat as single unseen label


def gene_universe(adata: sc.AnnData) -> set[str]:
    """Genes that appear as single-gene perturbations."""
    perts = adata.obs.loc[~adata.obs["is_control"], "perturbation"].unique()
    singles = {p for p in perts if "_" not in p}
    # genes appearing only in pairs still count as universe members via parse check
    return singles


def perturbation_table(adata: sc.AnnData) -> pd.DataFrame:
    """One row per perturbation: targets tuple, n cells, is_double."""
    singles = gene_universe(adata)
    universe = singles | set(adata.var_names)
    rows = []
    for pert, n in adata.obs["perturbation"].value_counts().items():
        if pert == "control":
            continue
        tg = parse_targets(pert, universe)
        rows.append({"perturbation": pert, "targets": tg, "n_cells": int(n),
                     "is_double": len(tg) == 2})
    return pd.DataFrame(rows)


def s1_unseen_gene_split(ptab: pd.DataFrame, adata: sc.AnnData, n_heldout: int = 25,
                         seed: int = 0) -> dict:
    """Stratified holdout of single-gene targets (strata: expression tercile x co-perturbation degree)."""
    rng = np.random.default_rng(seed)
    singles = sorted({t for tg in ptab["targets"] if len(tg) == 1 for t in tg})
    # expression of each target gene (mean over control cells)
    ctrl = adata[adata.obs["is_control"]]
    expr = {}
    for g in singles:
        if g in adata.var_names:
            j = adata.var_names.get_loc(g)
            expr[g] = float(np.asarray(ctrl[:, j].X.mean()))
        else:
            expr[g] = 0.0
    degree = {g: int(sum(g in tg for tg in ptab["targets"] if len(tg) == 2)) for g in singles}
    df = pd.DataFrame({"gene": singles,
                       "expr": pd.Series(expr),
                       "degree": pd.Series(degree)})
    df["expr_t"] = pd.qcut(df["expr"].rank(method="first"), 3, labels=False)
    df["deg_t"] = pd.qcut(df["degree"].rank(method="first"), 3, labels=False)
    held = (df.groupby(["expr_t", "deg_t"], group_keys=False)
              .apply(lambda d: d.sample(max(1, round(n_heldout * len(d) / len(df))),
                                        random_state=int(rng.integers(1e9))))["gene"].tolist())
    held = set(held)
    split = {"heldout_genes": sorted(held),
             "train_genes": sorted(set(singles) - held), "seed": seed}
    return split


def assign_rows(adata: sc.AnnData, split: dict) -> pd.Series:
    """Assign each cell to train / test_S1 with double-perturbation tiers (L5-safe)."""
    held = set(split["heldout_genes"])
    universe = gene_universe(adata) | set(adata.var_names)
    out = []
    for pert in adata.obs["perturbation"]:
        if pert == "control":
            out.append("control"); continue
        tg = parse_targets(pert, universe)
        n_unseen = sum(t in held for t in tg)
        if len(tg) == 1:
            out.append("test_S1" if n_unseen == 1 else "train")
        else:
            out.append({0: "double_seen_seen", 1: "double_seen_unseen",
                        2: "double_unseen_unseen"}[n_unseen])
    return pd.Series(out, index=adata.obs_names, name="split")


def s3prime_unseen_guide_split(adata: sc.AnnData, seed: int = 0) -> pd.Series:
    """Within each single-gene target with >1 guide, hold out one guide's cells (S3 surrogate)."""
    rng = np.random.default_rng(seed)
    lab = pd.Series("train", index=adata.obs_names, name="split_S3prime")
    singles = adata.obs.loc[~adata.obs["is_control"] & adata.obs["nperts"].eq(1)]
    for pert, idx in singles.groupby("perturbation").groups.items():
        guides = adata.obs.loc[idx, "guide_id"].unique()
        if len(guides) > 1:
            g = rng.choice(guides)
            lab.loc[adata.obs.loc[idx][adata.obs.loc[idx, "guide_id"].eq(g)].index] = "test_S3prime"
    return lab
